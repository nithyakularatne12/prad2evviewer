//=============================================================================
// gem_monitor — multi-threaded GEM strip monitoring from raw EVIO files
//=============================================================================

#include "Replay.h"
#include "ConfigSetup.h"
#include "InstallPaths.h"
#include "PipelineBuilder.h"
#include "load_daq_config.h"

#include <TClass.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH1.h>
#include <TH1F.h>
#include <TROOT.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <getopt.h>
#include <iostream>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#ifndef DATABASE_DIR
#define DATABASE_DIR "."
#endif

using namespace analysis;
namespace fs = std::filesystem;

struct FiredStripInfo {
    int   strip_id     = -1;
    float total_charge = 0.f; // sum over all time samples
    float position     = 0.f; // detector-local position in mm
    short max_timebin  = -1;
    bool  cross_talk   = false;
    float peak_adc     = 0.f; // maximum ADC among all time samples
};

using HistGrid = std::array<std::array<std::unique_ptr<TH1F>, 2>, 4>;

struct GemMonitorResult {
    HistGrid h_strip_peak;
    HistGrid h_strip_charge;
    HistGrid h_fired_strip_count;
    HistGrid occupancy_per_strip_id;
    HistGrid occupancy_per_strip_pos;
    HistGrid h_max_timebin;
    std::unique_ptr<TH1F> occupancy;
    std::array<std::array<int, 2>, 4> strip_counts{};
    long long processed = 0;
};

// ── forward declarations ────────────────────────────────────────────────────
static std::vector<std::string> collectEvioFiles(const std::string &path);
static std::unique_ptr<GemMonitorResult> makeResult(const gem::GemSystem &gem_sys);
static void mergeResult(GemMonitorResult &dst, const GemMonitorResult &src);
static void updateOccupancySummary(GemMonitorResult &result);
static void writeResult(const GemMonitorResult &result, const std::string &output_file);

static bool ProcessEVIO(const std::string &input_evio,
                        const RunConfig &run_config,
                        const std::string &db_dir,
                        const std::string &run_config_file,
                        const std::string &daq_config_file,
                        const std::string &hycal_map_file,
                        const std::string &gem_ped_file,
                        float zerosup_override,
                        uint32_t trigger_mask,
                        int max_events,
                        std::atomic<long long> &claimed_events,
                        std::unique_ptr<GemMonitorResult> &result);

// ── file helpers ────────────────────────────────────────────────────────────────────────
static std::vector<std::string> collectEvioFiles(const std::string &path)
{
    std::vector<std::string> files;
    if (fs::is_directory(path)) {
        for (const auto &entry : fs::directory_iterator(path)) {
            if (entry.is_regular_file()
                && entry.path().filename().string().find(".evio") != std::string::npos)
                files.push_back(entry.path().string());
        }
        std::sort(files.begin(), files.end());
    } else {
        files.push_back(path);
    }
    return files;
}

static void detach(TH1 *hist)
{
    if (hist) hist->SetDirectory(nullptr);
}

static std::unique_ptr<GemMonitorResult> makeResult(const gem::GemSystem &gem_sys)
{
    auto result = std::make_unique<GemMonitorResult>();
    const auto &detectors = gem_sys.GetDetectors();
    for (int det = 0; det < 4; ++det) {
        for (int plane = 0; plane < 2; ++plane) {
            int n_strips = (plane == 0) ? 12 * 128 : 24 * 128;
            float plane_size = n_strips * 0.4f;
            if (det < static_cast<int>(detectors.size())) {
                const auto &cfg = detectors[det].planes[plane];
                n_strips = std::max(1, cfg.n_apvs * 128);
                plane_size = (cfg.size > 0.f) ? cfg.size : n_strips * cfg.pitch;
            }
            result->strip_counts[det][plane] = n_strips;
            const std::string suffix = std::to_string(det) + "_" + std::to_string(plane);
            const std::string label = "GEM" + std::to_string(det)
                                    + ((plane == 0) ? " X" : " Y");

            result->h_strip_peak[det][plane] = std::make_unique<TH1F>(
                ("h_strip_peak_" + suffix).c_str(),
                (label + " strip peak;Peak ADC;Fired strips").c_str(),
                4096, -0.5, 4095.5);
            result->h_strip_charge[det][plane] = std::make_unique<TH1F>(
                ("h_strip_charge_" + suffix).c_str(),
                (label + " strip total charge;Total charge (ADC);Fired strips").c_str(),
                1500, -6000., 24000.);
            result->h_fired_strip_count[det][plane] = std::make_unique<TH1F>(
                ("h_fired_strip_count_" + suffix).c_str(),
                (label + " fired-strip count;Fired strips/event;Events").c_str(),
                n_strips + 1, -0.5, n_strips + 0.5);
            result->occupancy_per_strip_id[det][plane] = std::make_unique<TH1F>(
                ("h_occupancy_per_strip_id_" + suffix).c_str(),
                (label + " occupancy per strip ID;Strip ID;Fire probability/event").c_str(),
                n_strips, -0.5, n_strips - 0.5);
            result->occupancy_per_strip_pos[det][plane] = std::make_unique<TH1F>(
                ("h_occupancy_per_strip_pos_" + suffix).c_str(),
                (label + " occupancy per strip position;Position (mm);Fire probability/event").c_str(),
                n_strips, -0.5 * plane_size, 0.5 * plane_size);
            result->h_max_timebin[det][plane] = std::make_unique<TH1F>(
                ("h_max_timebin_" + suffix).c_str(),
                (label + " maximum time bin;Time bin;Fired strips").c_str(),
                6, -0.5, 5.5);

            detach(result->h_strip_peak[det][plane].get());
            detach(result->h_strip_charge[det][plane].get());
            detach(result->h_fired_strip_count[det][plane].get());
            detach(result->occupancy_per_strip_id[det][plane].get());
            detach(result->occupancy_per_strip_pos[det][plane].get());
            detach(result->h_max_timebin[det][plane].get());
        }
    }

    result->occupancy = std::make_unique<TH1F>(
        "occupancy",
        "Average strip occupancy per event;GEM plane;Occupancy (%)",
        8, 0.5, 8.5);
    for (int det = 0; det < 4; ++det) {
        for (int plane = 0; plane < 2; ++plane) {
            const int bin = det * 2 + plane + 1;
            const std::string label = "GEM" + std::to_string(det)
                                    + ((plane == 0) ? " X" : " Y");
            result->occupancy->GetXaxis()->SetBinLabel(bin, label.c_str());
        }
    }
    detach(result->occupancy.get());
    return result;
}

static void mergeResult(GemMonitorResult &dst, const GemMonitorResult &src)
{
    for (int det = 0; det < 4; ++det) {
        for (int plane = 0; plane < 2; ++plane) {
            dst.h_strip_peak[det][plane]->Add(src.h_strip_peak[det][plane].get());
            dst.h_strip_charge[det][plane]->Add(src.h_strip_charge[det][plane].get());
            dst.h_fired_strip_count[det][plane]->Add(src.h_fired_strip_count[det][plane].get());
            dst.occupancy_per_strip_id[det][plane]->Add(src.occupancy_per_strip_id[det][plane].get());
            dst.occupancy_per_strip_pos[det][plane]->Add(src.occupancy_per_strip_pos[det][plane].get());
            dst.h_max_timebin[det][plane]->Add(src.h_max_timebin[det][plane].get());
        }
    }
    dst.processed += src.processed;
}

static void updateOccupancySummary(GemMonitorResult &result)
{
    if (result.processed > 0) {
        const double n_events = static_cast<double>(result.processed);
        for (int det = 0; det < 4; ++det) {
            for (int plane = 0; plane < 2; ++plane) {
                TH1F *occupancy_hists[] = {
                    result.occupancy_per_strip_id[det][plane].get(),
                    result.occupancy_per_strip_pos[det][plane].get()
                };
                for (TH1F *hist : occupancy_hists) {
                    for (int bin = 1; bin <= hist->GetNbinsX(); ++bin) {
                        const double probability = hist->GetBinContent(bin) / n_events;
                        const double variance = probability * (1. - probability) / n_events;
                        hist->SetBinContent(bin, probability);
                        hist->SetBinError(bin, std::sqrt(std::max(0., variance)));
                    }
                }
            }
        }
    }

    result.occupancy->Reset();
    for (int det = 0; det < 4; ++det) {
        for (int plane = 0; plane < 2; ++plane) {
            const int bin = det * 2 + plane + 1;
            const TH1F *count_hist = result.h_fired_strip_count[det][plane].get();
            const int n_strips = result.strip_counts[det][plane];
            const double percent_scale = (n_strips > 0) ? 100. / n_strips : 0.;
            result.occupancy->SetBinContent(
                bin, count_hist->GetMean() * percent_scale);
            result.occupancy->SetBinError(
                bin, count_hist->GetMeanError() * percent_scale);
        }
    }
}

static void writeResult(const GemMonitorResult &result, const std::string &output_file)
{
    TFile outfile(output_file.c_str(), "RECREATE");
    if (outfile.IsZombie()) {
        std::cerr << "Cannot create output ROOT file: " << output_file << "\n";
        return;
    }

    result.occupancy->Write();
    for (int det = 0; det < 4; ++det) {
        TDirectory *det_dir = outfile.mkdir(("GEM" + std::to_string(det)).c_str());
        for (int plane = 0; plane < 2; ++plane) {
            TDirectory *plane_dir = det_dir->mkdir((plane == 0) ? "X" : "Y");
            plane_dir->cd();
            result.h_strip_peak[det][plane]->Write();
            result.h_strip_charge[det][plane]->Write();
            result.h_fired_strip_count[det][plane]->Write();
            result.occupancy_per_strip_id[det][plane]->Write();
            result.occupancy_per_strip_pos[det][plane]->Write();
            result.h_max_timebin[det][plane]->Write();
        }
        outfile.cd();
    }
    outfile.Close();
}

// ── Main ─────────────────────────────────────────────────────────────────────────
int main(int argc, char *argv[])
{
    ROOT::EnableThreadSafety();
    TH1::AddDirectory(kFALSE);
    TClass::GetClass("TFile");
    TClass::GetClass("TH1F");

    std::string daq_config, daq_map, gem_ped_file, output_dir, run_config;
    float zerosup_override = -1.f;
    int max_files = -1;
    int num_threads = 4;
    int max_events = -1;
    uint32_t trigger_mask = 0;

    static const struct option long_opts[] = {
        {"output",       required_argument, nullptr, 'o'},
        {"max-files",    required_argument, nullptr, 'f'},
        {"max-events",   required_argument, nullptr, 'n'},
        {"threads",      required_argument, nullptr, 'j'},
        {"run-config",   required_argument, nullptr, 'c'},
        {"daq-config",   required_argument, nullptr, 'C'},
        {"hycal-map",    required_argument, nullptr, 'd'},
        {"gem-pedestal", required_argument, nullptr, 'g'},
        {"zerosup",      required_argument, nullptr, 'z'},
        {"trigger",      required_argument, nullptr, 't'},
        {nullptr, 0, nullptr, 0}
    };

    int longidx = 0;
    int opt = 0;
    while ((opt = getopt_long(argc, argv, "o:f:n:j:c:C:d:g:z:t:", long_opts, &longidx)) != -1) {
        switch (opt) {
            case 'o': output_dir = optarg; break;
            case 'f': max_files = std::atoi(optarg); break;
            case 'n': max_events = std::atoi(optarg); break;
            case 'j': num_threads = std::atoi(optarg); break;
            case 'c': run_config = optarg; break;
            case 'C': daq_config = optarg; break;
            case 'd': daq_map = optarg; break;
            case 'g': gem_ped_file = optarg; break;
            case 'z': zerosup_override = std::atof(optarg); break;
            case 't': {
                static constexpr uint32_t trigger_masks[] = {
                    prad2::TBIT_sum,
                    prad2::TBIT_1cl,
                    prad2::TBIT_2cl,
                    prad2::TBIT_3cl
                };
                auto add_trigger = [&](const char *value) {
                    char *end = nullptr;
                    const long selection = std::strtol(value, &end, 10);
                    if (!end || *end != '\0' || selection < 0 || selection > 3) {
                        std::cerr << "Invalid -t value '" << value
                                  << "' (expected 0, 1, 2, or 3)\n";
                        return false;
                    }
                    trigger_mask |= trigger_masks[selection];
                    return true;
                };

                if (!add_trigger(optarg)) return 1;
                while (optind < argc) {
                    char *end = nullptr;
                    std::strtol(argv[optind], &end, 10);
                    if (!end || *end != '\0') break;
                    if (!add_trigger(argv[optind])) return 1;
                    ++optind;
                }
                break;
            }
            default: return 1;
        }
    }

    std::vector<std::string> evio_files;
    for (int i = optind; i < argc; ++i) {
        auto files = collectEvioFiles(argv[i]);
        evio_files.insert(evio_files.end(), files.begin(), files.end());
    }

    if (evio_files.empty() || output_dir.empty()) {
        std::cerr
            << "Usage: gem_monitor <evio_file_or_dir> [more files/dirs...] -o output_dir\n"
            << "       [-f max_files] [-j threads] [-n max_events]\n"
            << "       [-C daq_config.json] [-d hycal_map.json]\n"
            << "       [-c run_config.json] [-g gem_ped_file] [-z zerosup]\n"
            << "       [-t 0 1 2 3]  (one or more selections, OR logic)\n";
        return 1;
    }

    if (max_files > 0 && max_files < static_cast<int>(evio_files.size()))
        evio_files.resize(max_files);
    const int num_files = static_cast<int>(evio_files.size());
    num_threads = std::max(1, std::min(num_threads, num_files));

    const std::string db_dir = prad2::resolve_data_dir(
        "PRAD2_DATABASE_DIR",
        {"../share/prad2evviewer/database"},
        DATABASE_DIR);
    if (daq_config.empty()) daq_config = db_dir + "/daq_config.json";
    if (daq_map.empty()) daq_map = db_dir + "/hycal_map.json";
    if (run_config.empty()) run_config = db_dir + "/runinfo/general.json";

    const int run_num = get_run_int(evio_files.front());
    const std::string run_str = get_run_str(evio_files.front());
    gRunConfig = LoadRunConfig(run_config, run_num);

    fs::create_directories(output_dir);
    const std::string output_file = output_dir + "/prad_" + run_str + "_gem_monitor.root";

    std::cout << "Processing " << num_files << " EVIO file(s) with "
              << num_threads << " thread(s)\n"
              << "DAQ config: " << daq_config << "\n"
              << "Output: " << output_file << "\n"
              << "Trigger selection: ";
    if (trigger_mask == 0) {
        std::cout << "all events\n";
    } else {
        bool first = true;
        const std::array<std::pair<uint32_t, const char *>, 4> trigger_names = {{
            {prad2::TBIT_sum, "raw sum"},
            {prad2::TBIT_1cl, "1-cluster"},
            {prad2::TBIT_2cl, "2-cluster"},
            {prad2::TBIT_3cl, "3-cluster"}
        }};
        for (const auto &[mask, name] : trigger_names) {
            if ((trigger_mask & mask) == 0) continue;
            if (!first) std::cout << " OR ";
            std::cout << name;
            first = false;
        }
        std::cout << "\n";
    }

    std::vector<std::unique_ptr<GemMonitorResult>> results(num_files);
    std::atomic<int> next_file{0};
    std::atomic<int> errors{0};
    std::atomic<long long> claimed_events{0};
    std::mutex io_mtx;
    std::vector<std::thread> threads;
    threads.reserve(num_threads);

    for (int worker_id = 0; worker_id < num_threads; ++worker_id) {
        threads.emplace_back([&]() {
            while (true) {
                const int idx = next_file.fetch_add(1);
                if (idx >= num_files) break;
                if (max_events > 0 && claimed_events.load() >= max_events) break;

                {
                    std::lock_guard<std::mutex> lock(io_mtx);
                    std::cerr << "Processing file [" << (idx + 1) << "/"
                              << num_files << "]: " << evio_files[idx] << "\n";
                }

                bool ok = ProcessEVIO(
                    evio_files[idx], gRunConfig, db_dir, run_config,
                    daq_config, daq_map, gem_ped_file, zerosup_override,
                    trigger_mask, max_events, claimed_events, results[idx]);
                if (!ok) ++errors;
            }
        });
    }
    for (auto &thread : threads) thread.join();

    if (errors > 0) {
        std::cerr << errors.load() << " input file(s) failed\n";
        return 1;
    }

    std::unique_ptr<GemMonitorResult> merged;
    for (auto &result : results) {
        if (!result) continue;
        if (!merged) {
            merged = std::move(result);
        } else {
            mergeResult(*merged, *result);
        }
    }
    if (!merged) {
        std::cerr << "No events were processed\n";
        return 1;
    }

    updateOccupancySummary(*merged);
    writeResult(*merged, output_file);
    std::cerr << "Processed " << merged->processed << " event(s)\n"
              << "Result saved -> " << output_file << "\n";
    return 0;
}

// ── EVIO processing ────────────────────────────────────────────────────────────
static bool ProcessEVIO(const std::string &input_evio,
                        [[maybe_unused]] const RunConfig &run_config,
                        const std::string &db_dir,
                        const std::string &run_config_file,
                        const std::string &daq_config_file,
                        const std::string &hycal_map_file,
                        const std::string &gem_ped_file,
                        float zerosup_override,
                        uint32_t trigger_mask,
                        int max_events,
                        std::atomic<long long> &claimed_events,
                        std::unique_ptr<GemMonitorResult> &result)
{
    evc::DaqConfig daq_cfg;
    if (!evc::load_daq_config(daq_config_file, daq_cfg)) {
        std::cerr << "Cannot load DAQ config: " << daq_config_file << "\n";
        return false;
    }

    const std::string gem_map_override = daq_cfg.gem_map_file;
    try {
        prad2::Pipeline pipeline = prad2::PipelineBuilder()
            .set_database_dir(db_dir)
            .set_loaded_daq_config(std::move(daq_cfg))
            .set_daq_config(daq_config_file)
            .set_runinfo(run_config_file)
            .set_hycal_map(hycal_map_file)
            .set_gem_map(gem_map_override)
            .set_gem_pedestal(gem_ped_file)
            .set_run_number_from_evio(input_evio)
            .set_log_stream(nullptr)
            .build();

        daq_cfg = std::move(pipeline.daq_cfg);
        gem::GemSystem gem_sys = std::move(pipeline.gem);
        if (zerosup_override >= 0.f)
            gem_sys.SetZeroSupThreshold(zerosup_override);

        result = makeResult(gem_sys);

        evc::EvChannel channel;
        channel.SetConfig(daq_cfg);
        if (channel.OpenAuto(input_evio) != evc::status::success) {
            std::cerr << "Cannot open EVIO file: " << input_evio << "\n";
            return false;
        }

        auto event = std::make_unique<fdec::EventData>();
        auto ssp_evt = std::make_unique<ssp::SspEventData>();
        bool limit_reached = false;

        while (!limit_reached && channel.Read() == evc::status::success) {
            if (!channel.Scan()) continue;

            for (int event_index = 0; event_index < channel.GetNEvents(); ++event_index) {
                event->clear();
                ssp_evt->clear();
                if (!channel.DecodeEvent(event_index, *event, ssp_evt.get())) continue;

                // No -t means no trigger cut.  Multiple -t selections are
                // combined in trigger_mask and therefore use OR logic.
                if (trigger_mask != 0
                    && (event->info.trigger_bits & trigger_mask) == 0)
                    continue;

                if (max_events > 0) {
                    const long long ticket = claimed_events.fetch_add(1);
                    if (ticket >= max_events) {
                        limit_reached = true;
                        break;
                    }
                }

                // ProcessEvent applies pedestal subtraction, common-mode
                // correction, zero suppression, and strip-level cuts from
                // the configured gem_map.json.
                gem_sys.Clear();
                gem_sys.ProcessEvent(*ssp_evt);

                std::array<std::array<std::vector<FiredStripInfo>, 2>, 4> fired_strips;
                int gem_ch[4][2] = {};

                const int n_gems = std::min(gem_sys.GetNDetectors(), 4);
                for (int det = 0; det < n_gems; ++det) {
                    for (int plane = 0; plane < 2; ++plane) {
                        const auto &hits = gem_sys.GetPlaneHits(det, plane);
                        auto &strips = fired_strips[det][plane];
                        strips.reserve(hits.size());

                        for (const auto &hit : hits) {
                            float total_charge = 0.f;
                            for (float adc : hit.ts_adc)
                                total_charge += adc;

                            strips.push_back({
                                static_cast<int>(hit.strip),
                                total_charge,
                                hit.position,
                                hit.max_timebin,
                                hit.cross_talk,
                                hit.charge
                            });
                        }

                        gem_ch[det][plane] = static_cast<int>(strips.size());
                        result->h_fired_strip_count[det][plane]->Fill(gem_ch[det][plane]);

                        // Occupancy is a per-event probability, so a mapped
                        // strip ID contributes at most once in this event.
                        std::vector<bool> strip_fired(
                            result->strip_counts[det][plane], false);
                        for (const auto &strip : strips) {
                            result->h_strip_peak[det][plane]->Fill(strip.peak_adc);
                            result->h_strip_charge[det][plane]->Fill(strip.total_charge);
                            result->h_max_timebin[det][plane]->Fill(strip.max_timebin);

                            if (strip.strip_id < 0
                                || strip.strip_id >= static_cast<int>(strip_fired.size())
                                || strip_fired[strip.strip_id])
                                continue;
                            strip_fired[strip.strip_id] = true;
                            result->occupancy_per_strip_id[det][plane]->Fill(strip.strip_id);
                            result->occupancy_per_strip_pos[det][plane]->Fill(strip.position);
                        }
                    }
                }

                // Detectors absent from a non-standard configuration still
                // contribute zero to their per-event count distributions.
                for (int det = n_gems; det < 4; ++det) {
                    result->h_fired_strip_count[det][0]->Fill(0.);
                    result->h_fired_strip_count[det][1]->Fill(0.);
                }
                ++result->processed;
            }
        }
        return true;
    } catch (const std::exception &error) {
        std::cerr << "Failed to process " << input_evio << ": "
                  << error.what() << "\n";
        return false;
    }
}
