

#include "Replay.h"
#include "PhysicsTools.h"
#include "HyCalSystem.h"
#include "EventData.h"
#include "EventData_io.h"
#include "ConfigSetup.h"
#include "InstallPaths.h"

#include <TClass.h>
#include <TROOT.h>
#include <TFile.h>
#include <TTree.h>
#include <TChain.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TString.h>
#include <TSystem.h>
#include <TLatex.h>
#include <TCanvas.h>
#include <TF1.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <getopt.h>
#include <iostream>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#ifndef DATABASE_DIR
#define DATABASE_DIR "."
#endif

using namespace analysis;
namespace fs = std::filesystem;

using EventVars_Recon = prad2::ReconEventData;

struct FiredStripInfo {
    int   strip_id     = -1;
    float total_charge = 0.f; // sum over all time samples
    float position     = 0.f; // detector-local position in mm
    short max_timebin  = -1;
    bool  cross_talk   = false;
    float peak_adc     = 0.f; // maximum ADC among all time samples
};

// ── file helpers ──────────────────────────────────────────────────────────
static std::vector<std::string> collectEvioFiles(const std::string &path)
{
    std::vector<std::string> files;
    if (fs::is_directory(path)) {
        for (auto &e : fs::directory_iterator(path)) {
            if (e.is_regular_file() &&
                e.path().filename().string().find(".evio") != std::string::npos)
                files.push_back(e.path().string());
        }
        std::sort(files.begin(), files.end());
    } else {
        files.push_back(path);
    }
    return files;
}

// ── Main ──────────────────────────────────────────────────────────────────
int main(int argc, char *argv[])
{
    //The histograms want to draw
    TH1F *h_strip_peak[4][2] = {};
    TH1F *h_strip_charge[4][2] = {};
    TH1F *h_fired_strip_count[4][2] = {};
    TH1F *occupancy_per_strip_id[4][2] = {};
    TH1F *occupancy_per_strip_pos[4][2] = {};
    TH1F *h_max_timebin[4][2] = {};
    TH1F *occupancy;

    for (int det = 0; det < 4; ++det) {
        for (int plane = 0; plane < 2; ++plane) {
            h_strip_peak[det][plane] = new TH1F(Form("h_strip_peak_%d_%d", det, plane),
                                                Form("Strip Peak %d_%d;ADC", det, plane),
                                                100, 0, 1000);
            h_strip_charge[det][plane] = new TH1F(Form("h_strip_charge_%d_%d", det, plane),
                                                   Form("Strip Charge %d_%d;Charge (ADC)", det, plane),
                                                   100, 0, 1000);
            h_fired_strip_count[det][plane] = new TH1F(Form("h_fired_strip_count_%d_%d", det, plane),
                                                        Form("Fired Strip Count %d_%d;Count", det, plane),
                                                        100, 0, 100);
            occupancy_per_strip_id[det][plane] = new TH1F(Form("h_occupancy_per_strip_id_%d_%d", det, plane),
                                                       Form("Occupancy Per Strip ID %d_%d;Occupancy", det, plane),
                                                       100, 0, 100);
            occupancy_per_strip_pos[det][plane] = new TH1F(Form("h_occupancy_per_strip_pos_%d_%d", det, plane),
                                                           Form("Occupancy Per Strip Position %d_%d;Position (mm)", det, plane),
                                                           100, -50, 50);
            h_max_timebin[det][plane] = new TH1F(Form("h_max_timebin_%d_%d", det, plane),
                                                 Form("Max Timebin %d_%d;Timebin", det, plane),
                                                 10, 0, 10);
        }
    }

    ROOT::EnableThreadSafety();
    TClass::GetClass("TTree");
    TClass::GetClass("TFile");
    TClass::GetClass("TBranch");

    std::string daq_config, daq_map, gem_ped_file, output_dir, run_config;
    float zerosup_override = -1.f;
    int  max_files   = -1;
    int  num_threads = 4;
    int  max_events  = -1;

    int longidx = 0, opt;
    while ((opt = getopt_long(argc, argv, "o:f:n:j:c:C:d:g:z:", long_opts, &longidx)) != -1) {
        switch (opt) {
            case 'o': output_dir       = optarg; break;
            case 'f': max_files        = std::atoi(optarg); break;
            case 'n': max_events       = std::atoi(optarg); break;
            case 'j': num_threads      = std::atoi(optarg); break;
            case 'c': run_config       = optarg; break;
            case 'C': daq_config       = optarg; break;
            case 'd': daq_map          = optarg; break;
            case 'g': gem_ped_file     = optarg; break;
            case 'z': zerosup_override = std::atof(optarg); break;
        }
    }

    // collect input EVIO files (files, directories, or mixed)
    std::vector<std::string> evio_files;
    for (int i = optind; i < argc; ++i) {
        auto f = collectEvioFiles(argv[i]);
        evio_files.insert(evio_files.end(), f.begin(), f.end());
    }

    if (evio_files.empty() || output_dir.empty()) {
        std::cerr <<
            "Usage: det_calib <evio_file_or_dir> [more files/dirs...] -o output_dir\n"
            "       [-f max_files] [-j threads] [-n max_events]\n"
            "       [-C daq_config.json] [-d hycal_map.json]\n"
            "       [-c run_config.json] [-g gem_ped_file] [-z zerosup]\n";
        return 1;
    }

    int num_files = static_cast<int>(evio_files.size());
    if (max_files > 0) num_files = std::min(num_files, max_files);
    num_threads = std::max(1, std::min(num_threads, num_files));

    std::string db_dir = prad2::resolve_data_dir(
        "PRAD2_DATABASE_DIR",
        {"../share/prad2evviewer/database"},
        DATABASE_DIR);
    if (daq_config.empty()) daq_config = db_dir + "/daq_config.json";
    if (daq_map.empty())    daq_map    = db_dir + "/hycal_map.json";
    if (run_config.empty()) run_config = db_dir + "/runinfo/general.json";

    int run_num = get_run_int(evio_files[0]);
    std::string run_str = get_run_str(evio_files[0]);
    gRunConfig = LoadRunConfig(run_config, run_num);


}

bool ProcessEVIO(const std::string &input_evio, RunConfig &gRunConfig,
                 const std::string &db_dir, int max_events = -1, const std::string &daq_config_file = "");
{
    fdec::HyCalSystem                 hycal;
    gem::GemSystem                    gem_sys;
    fdec::ClusterConfig               cluster_cfg;
    prad2::HyCalTimeCuts              hc_time_cuts;
    prad2::HyCalRfOffsets             hc_rf_offsets;
    DetectorTransform                 hycal_transform;
    std::array<DetectorTransform, 4>  gem_transforms;
    std::unordered_map<int, int>      roc_to_crate;

    std::string hycal_map_override = daq_cfg_.hycal_map_file;
    std::string gem_map_override   = daq_cfg_.gem_map_file;

    prad2::Pipeline pipeline = prad2::PipelineBuilder()
        .set_database_dir(db_dir)
        .set_loaded_daq_config(std::move(daq_cfg_))
        .set_daq_config(daq_config_file)        // logging only
        .set_hycal_map(std::move(hycal_map_override))
        .set_gem_map(std::move(gem_map_override))
        .set_gem_pedestal(gem_ped_file)         // empty falls back to RunConfig default
        .set_run_number_from_evio(input_evio)
        .set_log_stream(&std::cerr)
        .build();

    daq_cfg_         = std::move(pipeline.daq_cfg);
    hycal            = std::move(pipeline.hycal);
    gem_sys          = std::move(pipeline.gem);
    cluster_cfg      = pipeline.hycal_cluster_cfg;
    hc_time_cuts     = std::move(pipeline.hycal_time_cuts);
    hc_rf_offsets    = std::move(pipeline.hycal_rf_offsets);
    hycal_transform  = pipeline.hycal_transform;
    gem_transforms   = pipeline.gem_transforms;

    // ROC→crate map from the same daq_cfg the builder consumed.
    for (const auto &re : daq_cfg_.roc_tags) {
        if (re.crate < 0) continue;
        if (!re.type.empty() && re.type != "roc" && re.type != "gem") continue;
        roc_to_crate[re.tag] = re.crate;
    }

    if (zerosup_override >= 0.f) {
        gem_sys.SetZeroSupThreshold(zerosup_override);
        std::cerr << "Zero-sup : " << zerosup_override << " sigma (override)\n";
    }

    evc::EvChannel ch;
    ch.SetConfig(daq_cfg_);

    if (ch.OpenAuto(input_evio) != evc::status::success) {
        std::cerr << "Replay: cannot open " << input_evio << "\n";
        return false;
    }

    auto event = std::make_unique<fdec::EventData>();
    auto ssp_evt = std::make_unique<ssp::SspEventData>();
    fdec::WaveAnalyzer ana(daq_cfg_.wave_cfg);
    fdec::PulseTemplateStore template_store;
    if (daq_cfg_.wave_cfg.nnls_deconv.enabled
        && !daq_cfg_.wave_cfg.nnls_deconv.template_file.empty()) {
        template_store.LoadFromFile(
            db_dir + "/" + daq_cfg_.wave_cfg.nnls_deconv.template_file,
            daq_cfg_.wave_cfg);
    }
    ana.SetTemplateStore(&template_store);
    fdec::WaveResult wres;

    int run_num = get_run_int(input_evio);
    auto gain_corr_ts = prad2::LoadGainCorrTimeSeries(
        gRunConfig.gain_data_dir + "/gain_correction", run_num);

    int total = 0;

    // Per-detector lab transforms — set up by either branch of the detector
    // wiring above (PipelineBuilder for PRad-II, BuildLabTransforms for PRad-1).
    const auto &hc_xform = hycal_transform;
    const auto &g_xform  = gem_transforms;

    while (ch.Read() == evc::status::success) {
        if (!ch.Scan()) continue;

        for (int ie = 0; ie < ch.GetNEvents(); ++ie) {
            event->clear();
            ssp_evt->clear();
            if (!ch.DecodeEvent(ie, *event, ssp_evt.get())) continue;
            if (max_events > 0 && total >= max_events) break;

            // decode GEM SSP data
            // After common mode and zero-suppression and pedestal subtraction, get the fired strips IDs and counts
            // need to past the cuts in database/gem_map.json:/L 7-15
            // [detector][plane], where plane 0 is X and plane 1 is Y.
            std::array<std::array<std::vector<FiredStripInfo>, 2>, 4> fired_strips;
            int gem_ch[4][2] = {}; // fired-strip counts for GEM0..3, X/Y

            gem_sys.Clear();
            gem_sys.ProcessEvent(*ssp_evt);

            const int n_gems = std::min(gem_sys.GetNDetectors(),
                                        static_cast<int>(fired_strips.size()));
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
                }
            }

            total++;

            if (total % 10000 == 0)
                std::cerr << "\rReplay: " << total << " events processed" << std::flush;
        }
        if (max_events > 0 && total >= max_events) break;
    }
    return true;
}
