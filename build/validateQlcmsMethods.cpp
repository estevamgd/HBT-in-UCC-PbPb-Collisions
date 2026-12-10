#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <regex>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "TCanvas.h"
#include "TDirectory.h"
#include "TFile.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TSystem.h"

namespace {

namespace fs = std::filesystem;

constexpr int kFirstEdge = 3200;
constexpr int kLastEdge = 3800;
constexpr int kBinWidth = 10;
constexpr int kNumberOfBins = (kLastEdge - kFirstEdge) / kBinWidth;
constexpr int kOnePassWorkers = 30;

struct Config {
    fs::path regularDirectory = "./data/signal_mix/set_8";
    fs::path onePassDirectory =
        "./data/signal_mix_one_pass_parallel/run_2026-08-20_23-16-35";
    fs::path benchmarkDirectory = "./benchmarks";
    fs::path imageDirectory = "./imgs/qlcms_method_validation";
    fs::path outputRoot =
        "./data/qlcms_method_validation/qlcms_method_validation.root";
    fs::path summaryFile =
        "./data/qlcms_method_validation/validation_summary.tsv";
};

struct Benchmark {
    double signalSeconds = 0.0;
    double mixSeconds = 0.0;
    double totalSeconds = 0.0;
    std::uint64_t signalEvents = 0;
    std::uint64_t mixedEvents = 0;
    bool hasMeasuredTotal = false;
    fs::path source;
};

struct HistogramPair {
    std::unique_ptr<TH1D> signal;
    std::unique_ptr<TH1D> mix;
};

struct BinResult {
    int low = 0;
    int high = 0;
    double signalYieldRatio = 0.0;
    double signalYieldRatioError = 0.0;
    double mixYieldRatio = 0.0;
    double mixYieldRatioError = 0.0;
    double maxSignalRelativeDifference = 0.0;
    double maxMixRelativeDifference = 0.0;
    std::uint64_t mismatchedSignalBins = 0;
    std::uint64_t mismatchedMixBins = 0;
    Benchmark regularTiming;
    Benchmark onePassTiming;
};

std::string requireValue(
    int& index,
    int argc,
    char** argv,
    const std::string& option) {
    if (index + 1 >= argc) {
        throw std::invalid_argument("Missing value for " + option);
    }
    return argv[++index];
}

void printUsage(const char* program) {
    std::cout
        << "Usage: " << program << " [options]\n"
        << "  --regular-dir PATH    Regular makeSignal ROOT directory\n"
        << "  --one-pass-dir PATH   OnePass ROOT directory\n"
        << "  --benchmarks PATH     Per-bin benchmark directory\n"
        << "  --image-dir PATH      PNG/PDF output directory\n"
        << "  --output-root PATH    ROOT validation output\n"
        << "  --summary PATH        TSV validation summary\n"
        << "  --help                Show this message\n";
}

Config parseArguments(int argc, char** argv) {
    Config config;
    for (int index = 1; index < argc; ++index) {
        const std::string option = argv[index];
        if (option == "--regular-dir") {
            config.regularDirectory = requireValue(index, argc, argv, option);
        } else if (option == "--one-pass-dir") {
            config.onePassDirectory = requireValue(index, argc, argv, option);
        } else if (option == "--benchmarks") {
            config.benchmarkDirectory = requireValue(index, argc, argv, option);
        } else if (option == "--image-dir") {
            config.imageDirectory = requireValue(index, argc, argv, option);
        } else if (option == "--output-root") {
            config.outputRoot = requireValue(index, argc, argv, option);
        } else if (option == "--summary") {
            config.summaryFile = requireValue(index, argc, argv, option);
        } else if (option == "--help") {
            printUsage(argv[0]);
            std::exit(0);
        } else {
            throw std::invalid_argument("Unknown option: " + option);
        }
    }
    return config;
}

void configureRootStyle() {
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    gStyle->SetCanvasColor(kWhite);
    gStyle->SetPadColor(kWhite);
    gStyle->SetFrameFillColor(kWhite);
    gStyle->SetTitleFont(42, "XYZ");
    gStyle->SetLabelFont(42, "XYZ");
    gStyle->SetLegendFont(42);
    gStyle->SetTitleSize(0.050, "XYZ");
    gStyle->SetLabelSize(0.040, "XYZ");
    gStyle->SetTitleOffset(1.15, "X");
    gStyle->SetTitleOffset(1.35, "Y");
    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);
    gStyle->SetEndErrorSize(4);
}

void configurePad(TVirtualPad& pad, bool logY = false) {
    pad.SetLeftMargin(0.13);
    pad.SetRightMargin(0.04);
    pad.SetTopMargin(0.11);
    pad.SetBottomMargin(0.13);
    pad.SetTicks(1, 1);
    pad.SetLogy(logY);
}

void drawHeaders(const std::string& rightText, double scale = 1.0) {
    if (!gPad) return;
    TLatex left;
    left.SetNDC();
    left.SetTextFont(42);
    left.SetTextSize(0.042 * scale);
    left.DrawLatex(
        gPad->GetLeftMargin(),
        1.0 - gPad->GetTopMargin() + 0.018,
        "#bf{CMS} #it{Work in Progress}");

    TLatex right;
    right.SetNDC();
    right.SetTextFont(42);
    right.SetTextAlign(31);
    right.SetTextSize(0.031 * scale);
    right.DrawLatex(
        1.0 - gPad->GetRightMargin(),
        1.0 - gPad->GetTopMargin() + 0.018,
        rightText.c_str());
}

void saveCanvas(TCanvas& canvas, const fs::path& baseName) {
    fs::create_directories(baseName.parent_path());
    canvas.SaveAs((baseName.string() + ".png").c_str());
    canvas.SaveAs((baseName.string() + ".pdf").c_str());
}

fs::path newestMatchingFile(
    const fs::path& directory,
    const std::function<bool(const fs::path&)>& matches) {
    if (!fs::is_directory(directory)) {
        throw std::runtime_error(
            "Input directory does not exist: " + directory.string());
    }

    std::vector<fs::path> candidates;
    for (const fs::directory_entry& entry : fs::directory_iterator(directory)) {
        if (entry.is_regular_file() && matches(entry.path())) {
            candidates.push_back(entry.path());
        }
    }
    if (candidates.empty()) {
        throw std::runtime_error(
            "No matching file in directory: " + directory.string());
    }
    std::sort(candidates.begin(), candidates.end());
    return candidates.back();
}

fs::path findRootFile(const fs::path& directory, int low, int high) {
    const std::string interval =
        "CENTHF_" + std::to_string(low) + "-" + std::to_string(high) +
        "_corrected";
    const std::string centrality =
        "cent" + std::to_string(low) + "to" + std::to_string(high) + "-";
    return newestMatchingFile(directory, [&](const fs::path& path) {
        const std::string name = path.filename().string();
        return path.extension() == ".root" &&
               name.find(interval) != std::string::npos &&
               name.find(centrality) != std::string::npos;
    });
}

fs::path findBenchmarkFile(
    const fs::path& directory,
    int low,
    int high,
    bool onePass) {
    const std::string interval =
        "CENTHF_" + std::to_string(low) + "-" + std::to_string(high) +
        "_corrected";
    return newestMatchingFile(directory, [&](const fs::path& path) {
        const std::string name = path.filename().string();
        const bool isOnePass =
            name.find("one_pass_parallel") != std::string::npos;
        return path.extension() == ".txt" &&
               name.find(interval) != std::string::npos &&
               isOnePass == onePass;
    });
}

double parseSeconds(const std::string& text, const std::string& label) {
    const std::regex expression(
        "^" + label + R"(:\s+([0-9.eE+-]+)\s+s\s*$)",
        std::regex::multiline);
    std::smatch match;
    if (!std::regex_search(text, match, expression)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return std::stod(match[1].str());
}

std::uint64_t parseEvents(const std::string& text, const std::string& kind) {
    const std::regex expression(
        "Number of Processed Events\\(" + kind + R"(\):\s*(\d+))");
    std::smatch match;
    if (!std::regex_search(text, match, expression)) {
        throw std::runtime_error("Missing " + kind + " event count");
    }
    return static_cast<std::uint64_t>(std::stoull(match[1].str()));
}

Benchmark readBenchmark(const fs::path& path) {
    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error("Cannot read benchmark: " + path.string());
    }
    std::ostringstream buffer;
    buffer << input.rdbuf();
    const std::string text = buffer.str();

    Benchmark benchmark;
    benchmark.signalSeconds = parseSeconds(text, "Signal");
    benchmark.mixSeconds = parseSeconds(text, "Mix");
    if (!std::isfinite(benchmark.signalSeconds) ||
        !std::isfinite(benchmark.mixSeconds)) {
        throw std::runtime_error(
            "Benchmark is missing Signal or Mix: " + path.string());
    }
    const double measuredTotal = parseSeconds(text, "Total");
    benchmark.hasMeasuredTotal = std::isfinite(measuredTotal);
    benchmark.totalSeconds = benchmark.hasMeasuredTotal
        ? measuredTotal
        : benchmark.signalSeconds + benchmark.mixSeconds;
    benchmark.signalEvents = parseEvents(text, "Sig");
    benchmark.mixedEvents = parseEvents(text, "Mix");
    benchmark.source = path;
    return benchmark;
}

HistogramPair readHistogramPair(const fs::path& path, const std::string& suffix) {
    std::unique_ptr<TFile> input(TFile::Open(path.c_str(), "READ"));
    if (!input || input->IsZombie()) {
        throw std::runtime_error("Cannot open ROOT file: " + path.string());
    }
    TH1D* signalSource = dynamic_cast<TH1D*>(input->Get("hSigSS"));
    TH1D* mixSource = dynamic_cast<TH1D*>(input->Get("hMixSS"));
    if (!signalSource || !mixSource) {
        throw std::runtime_error(
            "Missing hSigSS or hMixSS in: " + path.string());
    }

    HistogramPair result;
    result.signal.reset(dynamic_cast<TH1D*>(
        signalSource->Clone(("hSigSS_" + suffix).c_str())));
    result.mix.reset(dynamic_cast<TH1D*>(
        mixSource->Clone(("hMixSS_" + suffix).c_str())));
    if (!result.signal || !result.mix) {
        throw std::runtime_error("Cannot clone histograms from: " + path.string());
    }
    result.signal->SetDirectory(nullptr);
    result.mix->SetDirectory(nullptr);
    return result;
}

void requireCompatible(const TH1D& regular, const TH1D& onePass) {
    if (regular.GetNbinsX() != onePass.GetNbinsX() ||
        regular.GetXaxis()->GetXmin() != onePass.GetXaxis()->GetXmin() ||
        regular.GetXaxis()->GetXmax() != onePass.GetXaxis()->GetXmax()) {
        throw std::runtime_error("Histogram binning differs between methods");
    }
}

double ratioError(double numerator, double numeratorError,
                  double denominator, double denominatorError) {
    if (denominator == 0.0) return 0.0;
    const double first = numeratorError / denominator;
    const double second =
        numerator * denominatorError / (denominator * denominator);
    return std::hypot(first, second);
}

std::unique_ptr<TH1D> makeRatioHistogram(
    const TH1D& regular,
    const TH1D& onePass,
    const std::string& name,
    double& maxRelativeDifference,
    std::uint64_t& mismatchedBins) {
    requireCompatible(regular, onePass);
    auto ratio = std::unique_ptr<TH1D>(
        dynamic_cast<TH1D*>(regular.Clone(name.c_str())));
    if (!ratio) throw std::runtime_error("Cannot clone ratio histogram");
    ratio->SetDirectory(nullptr);
    ratio->Reset("ICES");
    ratio->SetTitle(";q_{LCMS} [GeV];Regular / OnePass");

    maxRelativeDifference = 0.0;
    mismatchedBins = 0;
    constexpr double tolerance = 1e-10;
    for (int bin = 0; bin <= regular.GetNbinsX() + 1; ++bin) {
        const double regularValue = regular.GetBinContent(bin);
        const double onePassValue = onePass.GetBinContent(bin);
        const double absoluteDifference = std::abs(regularValue - onePassValue);
        const double scale = std::max(
            {std::abs(regularValue), std::abs(onePassValue), 1e-300});
        const double relativeDifference = absoluteDifference / scale;
        maxRelativeDifference = std::max(
            maxRelativeDifference, relativeDifference);
        if (absoluteDifference > tolerance * std::max(1.0, scale)) {
            ++mismatchedBins;
        }

        if (onePassValue != 0.0) {
            ratio->SetBinContent(bin, regularValue / onePassValue);
            // Both methods process the same events and weights, so their
            // statistical errors are fully correlated.  Propagating them as
            // independent samples would draw meaningless, oversized bars.
            ratio->SetBinError(bin, 0.0);
        } else if (regularValue == 0.0) {
            ratio->SetBinContent(bin, 1.0);
            ratio->SetBinError(bin, 0.0);
        } else {
            ratio->SetBinContent(bin, 0.0);
            ratio->SetBinError(bin, 0.0);
        }
    }
    return ratio;
}

std::pair<double, double> integralRatio(
    const TH1D& regular,
    const TH1D& onePass) {
    double regularError = 0.0;
    double onePassError = 0.0;
    const double regularIntegral = regular.IntegralAndError(
        1, regular.GetNbinsX(), regularError);
    const double onePassIntegral = onePass.IntegralAndError(
        1, onePass.GetNbinsX(), onePassError);
    if (onePassIntegral == 0.0) return {0.0, 0.0};
    return {
        regularIntegral / onePassIntegral,
        ratioError(
            regularIntegral,
            regularError,
            onePassIntegral,
            onePassError)
    };
}

void styleRatio(TH1D& ratio) {
    ratio.SetStats(0);
    ratio.SetMarkerStyle(20);
    ratio.SetMarkerSize(0.65);
    ratio.SetMarkerColor(kBlack);
    ratio.SetLineColor(kBlack);
    ratio.GetXaxis()->SetRangeUser(0.0, 0.5);

    double largestDeviation = 0.0;
    const int first = ratio.GetXaxis()->FindBin(0.0);
    const int last = ratio.GetXaxis()->FindBin(0.5);
    for (int bin = first; bin <= last; ++bin) {
        const double value = ratio.GetBinContent(bin);
        if (value > 0.0 && std::isfinite(value)) {
            largestDeviation = std::max(largestDeviation, std::abs(value - 1.0));
        }
    }
    const double halfRange = std::max(1e-6, largestDeviation * 1.25);
    ratio.GetYaxis()->SetRangeUser(1.0 - halfRange, 1.0 + halfRange);
}

void drawPerBinRatioPlot(
    TH1D& signalRatio,
    TH1D& mixRatio,
    int low,
    int high,
    const fs::path& outputDirectory) {
    TCanvas canvas(
        ("c_ratio_" + std::to_string(low)).c_str(),
        "Method validation",
        1400,
        650);
    canvas.Divide(2, 1, 0.002, 0.002);

    for (int padNumber = 1; padNumber <= 2; ++padNumber) {
        canvas.cd(padNumber);
        configurePad(*gPad);
        TH1D& histogram = padNumber == 1 ? signalRatio : mixRatio;
        styleRatio(histogram);
        histogram.Draw("P");
        TLine unity(0.0, 1.0, 0.5, 1.0);
        unity.SetLineColor(kGray + 2);
        unity.SetLineStyle(kDashed);
        unity.SetLineWidth(2);
        unity.Draw("SAME");

        TLegend legend(0.58, 0.78, 0.92, 0.87);
        legend.SetBorderSize(0);
        legend.SetFillStyle(0);
        legend.SetTextSize(0.035);
        legend.AddEntry(
            &histogram,
            padNumber == 1 ? "Signal: Regular / OnePass" : "Mix: Regular / OnePass",
            "lep");
        legend.Draw();
        drawHeaders(
            "PbPb 2.76 TeV | HF " + std::to_string(low) + "-" +
            std::to_string(high),
            0.83);
        gPad->RedrawAxis();
    }

    saveCanvas(
        canvas,
        outputDirectory / "per_bin" /
            ("qlcms_method_ratio_CENTHF_" + std::to_string(low) + "-" +
             std::to_string(high)));
}

TH1F* makeFrame(
    const char* name,
    const char* yTitle,
    double yMinimum,
    double yMaximum) {
    auto* frame = new TH1F(name, "", 60, kFirstEdge, kLastEdge);
    frame->SetDirectory(nullptr);
    frame->SetStats(0);
    frame->GetXaxis()->SetTitle("#Sigma E_{T}(HF) [GeV]");
    frame->GetYaxis()->SetTitle(yTitle);
    frame->GetYaxis()->SetRangeUser(yMinimum, yMaximum);
    return frame;
}

void styleMethodGraph(TGraph& graph, int color, int markerStyle) {
    graph.SetLineColor(color);
    graph.SetMarkerColor(color);
    graph.SetMarkerStyle(markerStyle);
    graph.SetMarkerSize(1.0);
    graph.SetLineWidth(2);
}

void drawMethodLegend(TGraph& regular, TGraph& onePass, double x1 = 0.62) {
    auto* legend = new TLegend(x1, 0.74, 0.92, 0.87);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextSize(0.035);
    legend->AddEntry(&regular, "Regular makeSignal", "lp");
    legend->AddEntry(&onePass, "OnePass parallel", "lp");
    legend->Draw();
}

void drawYieldRatioSummary(
    const std::vector<BinResult>& results,
    const fs::path& outputDirectory,
    TFile& outputFile) {
    std::vector<double> x, signal, mix;
    for (const BinResult& result : results) {
        x.push_back(0.5 * (result.low + result.high));
        signal.push_back(result.signalYieldRatio);
        mix.push_back(result.mixYieldRatio);
    }

    TGraph signalGraph(results.size(), x.data(), signal.data());
    TGraph mixGraph(results.size(), x.data(), mix.data());
    signalGraph.SetName("gSignalYieldRegularOverOnePass");
    mixGraph.SetName("gMixYieldRegularOverOnePass");
    styleMethodGraph(signalGraph, kBlue + 1, 20);
    styleMethodGraph(mixGraph, kRed + 1, 21);

    std::unique_ptr<TH1F> frame(makeFrame(
        "frame_yield_ratio",
        "Integrated yield: Regular / OnePass",
        0.98,
        1.02));
    TCanvas canvas("c_yield_ratio", "QLCMS output validation", 1200, 800);
    canvas.cd();
    configurePad(canvas);
    frame->Draw();
    signalGraph.Draw("LP SAME");
    mixGraph.Draw("LP SAME");
    TLine unity(kFirstEdge, 1.0, kLastEdge, 1.0);
    unity.SetLineColor(kGray + 2);
    unity.SetLineStyle(kDashed);
    unity.SetLineWidth(2);
    unity.Draw("SAME");

    TLegend legend(0.59, 0.72, 0.92, 0.87);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.SetTextSize(0.035);
    legend.AddEntry(&signalGraph, "Signal yield ratio", "lp");
    legend.AddEntry(&mixGraph, "Mix yield ratio", "lp");
    legend.AddEntry(&unity, "Exact agreement", "l");
    legend.Draw();
    drawHeaders("PbPb 2.76 TeV | QLCMS method validation");
    canvas.RedrawAxis();
    saveCanvas(canvas, outputDirectory / "qlcms_yield_ratio_by_hf");

    outputFile.cd();
    signalGraph.Write();
    mixGraph.Write();
}

std::pair<double, double> positiveRange(
    const std::vector<double>& first,
    const std::vector<double>& second) {
    double minimum = std::numeric_limits<double>::max();
    double maximum = 0.0;
    for (const std::vector<double>* values : {&first, &second}) {
        for (double value : *values) {
            if (value > 0.0 && std::isfinite(value)) {
                minimum = std::min(minimum, value);
                maximum = std::max(maximum, value);
            }
        }
    }
    if (!std::isfinite(minimum) || minimum == std::numeric_limits<double>::max()) {
        return {1e-3, 1.0};
    }
    return {minimum / 1.8, maximum * 1.8};
}

void drawTotalTimePerEvent(
    const std::vector<BinResult>& results,
    const fs::path& outputDirectory,
    TFile& outputFile) {
    std::vector<double> x, regular, onePass;
    for (const BinResult& result : results) {
        x.push_back(0.5 * (result.low + result.high));
        regular.push_back(
            result.regularTiming.signalEvents > 0
                ? result.regularTiming.totalSeconds /
                    result.regularTiming.signalEvents
                : 0.0);
        onePass.push_back(
            result.onePassTiming.signalEvents > 0
                ? result.onePassTiming.totalSeconds /
                    result.onePassTiming.signalEvents
                : 0.0);
    }

    TGraph regularGraph(results.size(), x.data(), regular.data());
    TGraph onePassGraph(results.size(), x.data(), onePass.data());
    regularGraph.SetName("gRegularTotalStagesPerSignalEvent");
    onePassGraph.SetName("gOnePassTotalStagesPerSignalEvent");
    styleMethodGraph(regularGraph, kBlue + 1, 20);
    styleMethodGraph(onePassGraph, kRed + 1, 21);
    const auto [minimum, maximum] = positiveRange(regular, onePass);
    std::unique_ptr<TH1F> frame(makeFrame(
        "frame_total_time_per_event",
        "(Signal + Mix) / signal event [s/event]",
        minimum,
        maximum));
    TCanvas canvas("c_total_time_per_event", "Total stage time per event", 1200, 800);
    canvas.cd();
    configurePad(canvas, true);
    frame->Draw();
    regularGraph.Draw("LP SAME");
    onePassGraph.Draw("LP SAME");
    drawMethodLegend(regularGraph, onePassGraph);
    drawHeaders("PbPb 2.76 TeV | QLCMS timed stages");
    canvas.RedrawAxis();
    saveCanvas(canvas, outputDirectory / "qlcms_total_stages_per_signal_event");

    outputFile.cd();
    regularGraph.Write();
    onePassGraph.Write();
}

void drawStageTimeComparison(
    const std::vector<BinResult>& results,
    const fs::path& outputDirectory,
    TFile& outputFile) {
    std::vector<double> x;
    std::vector<double> regularSignal, onePassSignal, regularMix, onePassMix;
    std::vector<double> signalRatio, mixRatio;
    for (const BinResult& result : results) {
        x.push_back(0.5 * (result.low + result.high));
        regularSignal.push_back(
            result.regularTiming.signalEvents > 0
                ? result.regularTiming.signalSeconds /
                    result.regularTiming.signalEvents
                : 0.0);
        onePassSignal.push_back(
            result.onePassTiming.signalEvents > 0
                ? result.onePassTiming.signalSeconds /
                    result.onePassTiming.signalEvents
                : 0.0);
        regularMix.push_back(
            result.regularTiming.mixedEvents > 0
                ? result.regularTiming.mixSeconds /
                    result.regularTiming.mixedEvents
                : 0.0);
        onePassMix.push_back(
            result.onePassTiming.mixedEvents > 0
                ? result.onePassTiming.mixSeconds /
                    result.onePassTiming.mixedEvents
                : 0.0);
        signalRatio.push_back(
            onePassSignal.back() > 0.0
                ? regularSignal.back() / onePassSignal.back()
                : 0.0);
        mixRatio.push_back(
            onePassMix.back() > 0.0
                ? regularMix.back() / onePassMix.back()
                : 0.0);
    }

    TGraph regularSignalGraph(results.size(), x.data(), regularSignal.data());
    TGraph onePassSignalGraph(results.size(), x.data(), onePassSignal.data());
    TGraph regularMixGraph(results.size(), x.data(), regularMix.data());
    TGraph onePassMixGraph(results.size(), x.data(), onePassMix.data());
    regularSignalGraph.SetName("gRegularSignalTimePerSignalEvent");
    onePassSignalGraph.SetName("gOnePassSignalTimePerSignalEvent");
    regularMixGraph.SetName("gRegularMixTimePerMixedEvent");
    onePassMixGraph.SetName("gOnePassMixTimePerMixedEvent");
    for (TGraph* graph : {&regularSignalGraph, &regularMixGraph}) {
        styleMethodGraph(*graph, kBlue + 1, 20);
    }
    for (TGraph* graph : {&onePassSignalGraph, &onePassMixGraph}) {
        styleMethodGraph(*graph, kRed + 1, 21);
    }

    TGraph signalRatioGraph(results.size(), x.data(), signalRatio.data());
    TGraph mixRatioGraph(results.size(), x.data(), mixRatio.data());
    signalRatioGraph.SetName("gSignalTimePerEventRegularOverOnePass");
    mixRatioGraph.SetName("gMixTimePerEventRegularOverOnePass");
    styleMethodGraph(signalRatioGraph, kBlue + 1, 20);
    styleMethodGraph(mixRatioGraph, kRed + 1, 21);

    TCanvas canvas("c_stage_time_comparison", "Signal and mix timing", 1500, 700);
    canvas.Divide(2, 1, 0.002, 0.002);

    canvas.cd(1);
    configurePad(*gPad);
    const auto signalRange = positiveRange(signalRatio, signalRatio);
    std::unique_ptr<TH1F> signalFrame(makeFrame(
        "frame_signal_time_ratio",
        "Regular / OnePass",
        std::min(0.0, signalRange.first),
        signalRange.second));
    signalFrame->Draw();
    signalRatioGraph.Draw("LP SAME");
    TLegend signalLegend(0.58, 0.78, 0.92, 0.87);
    signalLegend.SetBorderSize(0);
    signalLegend.SetFillStyle(0);
    signalLegend.SetTextSize(0.035);
    signalLegend.AddEntry(&signalRatioGraph, "Signal time / event", "lp");
    signalLegend.Draw();
    drawHeaders("PbPb 2.76 TeV | Signal stage", 0.78);
    gPad->RedrawAxis();

    canvas.cd(2);
    configurePad(*gPad);
    const auto mixRange = positiveRange(mixRatio, mixRatio);
    std::unique_ptr<TH1F> mixFrame(makeFrame(
        "frame_mix_time_ratio",
        "Regular / OnePass",
        std::min(0.0, mixRange.first),
        mixRange.second));
    mixFrame->Draw();
    mixRatioGraph.Draw("LP SAME");
    TLegend mixLegend(0.58, 0.78, 0.92, 0.87);
    mixLegend.SetBorderSize(0);
    mixLegend.SetFillStyle(0);
    mixLegend.SetTextSize(0.035);
    mixLegend.AddEntry(&mixRatioGraph, "Mix time / event", "lp");
    mixLegend.Draw();
    drawHeaders("PbPb 2.76 TeV | Mixing stage", 0.78);
    gPad->RedrawAxis();

    saveCanvas(canvas, outputDirectory / "qlcms_signal_mix_time_per_event");

    outputFile.cd();
    regularSignalGraph.Write();
    onePassSignalGraph.Write();
    regularMixGraph.Write();
    onePassMixGraph.Write();
    signalRatioGraph.Write();
    mixRatioGraph.Write();
}

void drawWorkerLoad(
    const std::vector<BinResult>& results,
    const fs::path& outputDirectory,
    TFile& outputFile) {
    std::vector<double> workerHours(kOnePassWorkers, 0.0);
    for (std::size_t index = 0; index < results.size(); ++index) {
        workerHours[index % kOnePassWorkers] +=
            results[index].onePassTiming.totalSeconds / 3600.0;
    }
    const double average =
        std::accumulate(workerHours.begin(), workerHours.end(), 0.0) /
        workerHours.size();
    const auto maximumIterator =
        std::max_element(workerHours.begin(), workerHours.end());
    const int maximumWorker = static_cast<int>(
        std::distance(workerHours.begin(), maximumIterator));
    const double maximum = *maximumIterator;

    TH1D workerLoad(
        "hOnePassWorkerLoad",
        ";Worker index;Accumulated (Signal + Mix) [h]",
        kOnePassWorkers,
        -0.5,
        kOnePassWorkers - 0.5);
    TH1D criticalLoad(
        "hOnePassCriticalWorker",
        ";Worker index;Accumulated (Signal + Mix) [h]",
        kOnePassWorkers,
        -0.5,
        kOnePassWorkers - 0.5);
    workerLoad.SetDirectory(nullptr);
    criticalLoad.SetDirectory(nullptr);
    for (int worker = 0; worker < kOnePassWorkers; ++worker) {
        workerLoad.SetBinContent(worker + 1, workerHours[worker]);
    }
    criticalLoad.SetBinContent(maximumWorker + 1, maximum);
    workerLoad.SetFillColor(kGreen + 1);
    workerLoad.SetLineColor(kGreen + 2);
    criticalLoad.SetFillColor(kRed - 7);
    criticalLoad.SetLineColor(kRed + 1);
    workerLoad.SetStats(0);
    workerLoad.SetMaximum(maximum * 1.25);
    workerLoad.SetMinimum(0.0);

    TCanvas canvas("c_worker_load", "OnePass worker load", 1200, 800);
    canvas.cd();
    configurePad(canvas);
    workerLoad.Draw("HIST BAR");
    criticalLoad.Draw("HIST BAR SAME");
    TLine averageLine(-0.5, average, kOnePassWorkers - 0.5, average);
    averageLine.SetLineColor(kOrange + 7);
    averageLine.SetLineWidth(3);
    averageLine.SetLineStyle(kDashed);
    averageLine.Draw("SAME");
    TLegend legend(0.57, 0.72, 0.92, 0.87);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.SetTextSize(0.033);
    legend.AddEntry(&workerLoad, "Assigned worker load", "f");
    legend.AddEntry(&criticalLoad, "Critical worker", "f");
    legend.AddEntry(&averageLine, "Average worker load", "l");
    legend.Draw();
    drawHeaders("PbPb 2.76 TeV | OnePass parallel");
    canvas.RedrawAxis();
    saveCanvas(canvas, outputDirectory / "qlcms_onepass_worker_load");

    outputFile.cd();
    workerLoad.Write();
    criticalLoad.Write();
}

void writeSummary(
    const std::vector<BinResult>& results,
    const fs::path& path) {
    fs::create_directories(path.parent_path());
    std::ofstream output(path);
    if (!output) {
        throw std::runtime_error("Cannot create summary: " + path.string());
    }
    output << std::setprecision(12);
    output
        << "low\thigh\tsignal_yield_ratio\tmix_yield_ratio"
        << "\tmax_signal_relative_difference\tmax_mix_relative_difference"
        << "\tmismatched_signal_bins\tmismatched_mix_bins"
        << "\tregular_total_stages_per_signal_event"
        << "\tonepass_total_stages_per_signal_event"
        << "\tregular_signal_per_signal_event"
        << "\tonepass_signal_per_signal_event"
        << "\tregular_mix_per_mixed_event"
        << "\tonepass_mix_per_mixed_event\n";
    for (const BinResult& result : results) {
        output
            << result.low << '\t' << result.high << '\t'
            << result.signalYieldRatio << '\t'
            << result.mixYieldRatio << '\t'
            << result.maxSignalRelativeDifference << '\t'
            << result.maxMixRelativeDifference << '\t'
            << result.mismatchedSignalBins << '\t'
            << result.mismatchedMixBins << '\t'
            << result.regularTiming.totalSeconds /
                result.regularTiming.signalEvents << '\t'
            << result.onePassTiming.totalSeconds /
                result.onePassTiming.signalEvents << '\t'
            << result.regularTiming.signalSeconds /
                result.regularTiming.signalEvents << '\t'
            << result.onePassTiming.signalSeconds /
                result.onePassTiming.signalEvents << '\t'
            << result.regularTiming.mixSeconds /
                result.regularTiming.mixedEvents << '\t'
            << result.onePassTiming.mixSeconds /
                result.onePassTiming.mixedEvents << '\n';
    }
}

}  // namespace

int main(int argc, char** argv) {
    try {
        const Config config = parseArguments(argc, argv);
        configureRootStyle();
        fs::create_directories(config.imageDirectory / "per_bin");
        fs::create_directories(config.outputRoot.parent_path());

        TFile outputFile(config.outputRoot.c_str(), "RECREATE");
        if (outputFile.IsZombie()) {
            throw std::runtime_error(
                "Cannot create output ROOT file: " + config.outputRoot.string());
        }

        std::vector<BinResult> results;
        results.reserve(kNumberOfBins);
        for (int low = kFirstEdge; low < kLastEdge; low += kBinWidth) {
            const int high = low + kBinWidth;
            const fs::path regularFile =
                findRootFile(config.regularDirectory, low, high);
            const fs::path onePassFile =
                findRootFile(config.onePassDirectory, low, high);
            HistogramPair regular = readHistogramPair(
                regularFile, "regular_" + std::to_string(low));
            HistogramPair onePass = readHistogramPair(
                onePassFile, "onepass_" + std::to_string(low));

            BinResult result;
            result.low = low;
            result.high = high;
            result.regularTiming = readBenchmark(
                findBenchmarkFile(config.benchmarkDirectory, low, high, false));
            result.onePassTiming = readBenchmark(
                findBenchmarkFile(config.benchmarkDirectory, low, high, true));

            auto signalRatio = makeRatioHistogram(
                *regular.signal,
                *onePass.signal,
                "hSignalRegularOverOnePass_" + std::to_string(low) + "_" +
                    std::to_string(high),
                result.maxSignalRelativeDifference,
                result.mismatchedSignalBins);
            auto mixRatio = makeRatioHistogram(
                *regular.mix,
                *onePass.mix,
                "hMixRegularOverOnePass_" + std::to_string(low) + "_" +
                    std::to_string(high),
                result.maxMixRelativeDifference,
                result.mismatchedMixBins);
            std::tie(
                result.signalYieldRatio,
                result.signalYieldRatioError) =
                integralRatio(*regular.signal, *onePass.signal);
            std::tie(
                result.mixYieldRatio,
                result.mixYieldRatioError) =
                integralRatio(*regular.mix, *onePass.mix);

            TDirectory* binDirectory = outputFile.mkdir(
                ("CENTHF_" + std::to_string(low) + "_" +
                 std::to_string(high)).c_str());
            binDirectory->cd();
            regular.signal->Write("hSignalRegular");
            onePass.signal->Write("hSignalOnePass");
            regular.mix->Write("hMixRegular");
            onePass.mix->Write("hMixOnePass");
            signalRatio->Write("hSignalRegularOverOnePass");
            mixRatio->Write("hMixRegularOverOnePass");

            drawPerBinRatioPlot(
                *signalRatio,
                *mixRatio,
                low,
                high,
                config.imageDirectory);
            results.push_back(result);

            std::cout
                << "[BIN] HF=" << low << '-' << high
                << " signal_yield_ratio=" << result.signalYieldRatio
                << " mix_yield_ratio=" << result.mixYieldRatio
                << " signal_mismatched_bins=" << result.mismatchedSignalBins
                << " mix_mismatched_bins=" << result.mismatchedMixBins
                << '\n';
        }

        drawYieldRatioSummary(results, config.imageDirectory, outputFile);
        drawTotalTimePerEvent(results, config.imageDirectory, outputFile);
        drawStageTimeComparison(results, config.imageDirectory, outputFile);
        drawWorkerLoad(results, config.imageDirectory, outputFile);
        writeSummary(results, config.summaryFile);
        outputFile.Close();

        const auto maxSignalDifference = std::max_element(
            results.begin(), results.end(), [](const BinResult& first,
                                                const BinResult& second) {
                return first.maxSignalRelativeDifference <
                       second.maxSignalRelativeDifference;
            });
        const auto maxMixDifference = std::max_element(
            results.begin(), results.end(), [](const BinResult& first,
                                                const BinResult& second) {
                return first.maxMixRelativeDifference <
                       second.maxMixRelativeDifference;
            });
        const std::uint64_t signalMismatches = std::accumulate(
            results.begin(), results.end(), std::uint64_t{0},
            [](std::uint64_t total, const BinResult& result) {
                return total + result.mismatchedSignalBins;
            });
        const std::uint64_t mixMismatches = std::accumulate(
            results.begin(), results.end(), std::uint64_t{0},
            [](std::uint64_t total, const BinResult& result) {
                return total + result.mismatchedMixBins;
            });

        std::cout
            << "[VALIDATION-END] bins=" << results.size()
            << " max_signal_relative_difference="
            << maxSignalDifference->maxSignalRelativeDifference
            << " max_mix_relative_difference="
            << maxMixDifference->maxMixRelativeDifference
            << " mismatched_signal_histogram_bins=" << signalMismatches
            << " mismatched_mix_histogram_bins=" << mixMismatches
            << " output_root=" << fs::absolute(config.outputRoot)
            << " summary=" << fs::absolute(config.summaryFile)
            << " status=success\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "[ERROR] step=validate_qlcms_methods reason="
                  << error.what() << "\n";
        return 1;
    }
}
