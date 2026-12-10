#include "../include/ratiosAndFits.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <string>
#include <vector>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TH1F.h>
#include <TLine.h>
#include <TLatex.h>

enum class RangeScanPlotParam {
    R,
    Lambda,
    Alpha
};

const char* rangeScanParamName(RangeScanPlotParam param)
{
    switch (param) {
        case RangeScanPlotParam::R: return "R";
        case RangeScanPlotParam::Lambda: return "Lambda";
        case RangeScanPlotParam::Alpha: return "Alpha";
    }

    return "";
}

const char* rangeScanParamAxisTitle(RangeScanPlotParam param)
{
    switch (param) {
        case RangeScanPlotParam::R: return "R [fm]";
        case RangeScanPlotParam::Lambda: return "#lambda";
        case RangeScanPlotParam::Alpha: return "#alpha";
    }

    return "";
}

double rangeScanParamValue(const FitRangeScanPoint& point,
                           RangeScanPlotParam param)
{
    switch (param) {
        case RangeScanPlotParam::R: return point.R;
        case RangeScanPlotParam::Lambda: return point.lambda;
        case RangeScanPlotParam::Alpha: return point.alpha;
    }

    return std::numeric_limits<double>::quiet_NaN();
}

double rangeScanParamError(const FitRangeScanPoint& point,
                           RangeScanPlotParam param)
{
    switch (param) {
        case RangeScanPlotParam::R: return point.RErr;
        case RangeScanPlotParam::Lambda: return point.lambdaErr;
        case RangeScanPlotParam::Alpha: return point.alphaErr;
    }

    return std::numeric_limits<double>::quiet_NaN();
}

TGraphErrors* buildRangeScanCloudGraph(
    const std::vector<FitRangeScanPoint>& points,
    const double bins[],
    size_t numBins,
    double minPValue,
    RangeScanPlotParam param,
    const char* graphName,
    double& yMin,
    double& yMax)
{
    std::vector<double> x;
    std::vector<double> xErr;
    std::vector<double> y;
    std::vector<double> yErr;

    yMin = std::numeric_limits<double>::infinity();
    yMax = -std::numeric_limits<double>::infinity();

    for (size_t i = 0; i + 1 < numBins; ++i) {
        std::vector<const FitRangeScanPoint*> selected;
        for (const auto& point : points) {
            const double value = rangeScanParamValue(point, param);
            const double error = rangeScanParamError(point, param);

            if (std::abs(point.binLow - bins[i]) > 1e-6 ||
                std::abs(point.binHigh - bins[i + 1]) > 1e-6 ||
                point.pValue <= minPValue ||
                !std::isfinite(value) ||
                !std::isfinite(error)) {
                continue;
            }

            selected.push_back(&point);
        }

        const double width = bins[i + 1] - bins[i];
        for (size_t j = 0; j < selected.size(); ++j) {
            const FitRangeScanPoint& point = *selected[j];
            const double value = rangeScanParamValue(point, param);
            const double error = rangeScanParamError(point, param);
            const double fraction = (j + 1.0) / (selected.size() + 1.0);

            x.push_back(bins[i] + fraction * width);
            xErr.push_back(0.0);
            y.push_back(value);
            yErr.push_back(error);

            yMin = std::min(yMin, value - error);
            yMax = std::max(yMax, value + error);
        }
    }

    TGraphErrors* graph = new TGraphErrors(
        static_cast<int>(x.size()),
        x.empty() ? nullptr : x.data(),
        y.empty() ? nullptr : y.data(),
        xErr.empty() ? nullptr : xErr.data(),
        yErr.empty() ? nullptr : yErr.data()
    );
    graph->SetName(graphName);
    return graph;
}

struct PValueCloudSummary {
    int total = 0;
    int belowOrEqual005 = 0;
    double min = std::numeric_limits<double>::infinity();
    double max = -std::numeric_limits<double>::infinity();
};

TGraphErrors* buildRangeScanPValueCloudGraph(
    const std::vector<FitRangeScanPoint>& points,
    const double bins[],
    size_t numBins,
    const char* graphName,
    PValueCloudSummary& summary)
{
    std::vector<double> x;
    std::vector<double> xErr;
    std::vector<double> y;
    std::vector<double> yErr;

    for (size_t i = 0; i + 1 < numBins; ++i) {
        std::vector<const FitRangeScanPoint*> selected;
        for (const auto& point : points) {
            if (std::abs(point.binLow - bins[i]) > 1e-6 ||
                std::abs(point.binHigh - bins[i + 1]) > 1e-6 ||
                !std::isfinite(point.pValue)) {
                continue;
            }

            selected.push_back(&point);
        }

        const double width = bins[i + 1] - bins[i];
        for (size_t j = 0; j < selected.size(); ++j) {
            const FitRangeScanPoint& point = *selected[j];
            const double fraction = (j + 1.0) / (selected.size() + 1.0);

            x.push_back(bins[i] + fraction * width);
            xErr.push_back(0.0);
            y.push_back(point.pValue);
            yErr.push_back(0.0);

            summary.total++;
            if (point.pValue <= 0.05) {
                summary.belowOrEqual005++;
            }
            summary.min = std::min(summary.min, point.pValue);
            summary.max = std::max(summary.max, point.pValue);
        }
    }

    TGraphErrors* graph = new TGraphErrors(
        static_cast<int>(x.size()),
        x.empty() ? nullptr : x.data(),
        y.empty() ? nullptr : y.data(),
        xErr.empty() ? nullptr : xErr.data(),
        yErr.empty() ? nullptr : yErr.data()
    );
    graph->SetName(graphName);
    return graph;
}

void drawRangeScanPValueCloudCanvas(TCanvas* canvas,
                                    TGraphErrors* graph,
                                    const double bins[],
                                    size_t numBins,
                                    const FitRangeScanConfig& scanCfg,
                                    const char* ratioLabel,
                                    const char* ratioKey,
                                    const PValueCloudSummary& summary)
{
    canvas->cd();
    canvas->SetTopMargin(0.10);
    canvas->SetBottomMargin(0.12);
    canvas->SetLeftMargin(0.12);

    const double xMin = bins[0];
    const double xMax = bins[numBins - 1];

    TH1F* frame = new TH1F(
        Form("frame_%s_pvalue_%s", ratioKey, getFitModelConfig(scanCfg.fitType).name),
        "",
        100,
        xMin,
        xMax
    );
    frame->SetStats(0);
    frame->GetXaxis()->SetTitle("HF#sum E_{T}");
    frame->GetYaxis()->SetTitle("p-value");
    frame->GetYaxis()->SetRangeUser(0.0, 1.05);
    frame->Draw();

    for (size_t i = 1; i + 1 < numBins; ++i) {
        TLine* line = new TLine(bins[i], 0.0, bins[i], 1.05);
        line->SetLineColor(kGray + 1);
        line->SetLineStyle(kDashed);
        line->Draw("SAME");
    }

    TLine* p005 = new TLine(xMin, 0.05, xMax, 0.05);
    p005->SetLineColor(kRed + 1);
    p005->SetLineStyle(kDashed);
    p005->SetLineWidth(2);
    p005->Draw("SAME");

    graph->SetMarkerStyle(20);
    graph->SetMarkerSize(0.32);
    graph->SetMarkerColor(kBlue + 1);
    graph->SetLineColor(kBlue + 1);
    graph->Draw("P SAME");

    const FitModelConfig fitCfg = getFitModelConfig(scanCfg.fitType);
    TLegend* legend = new TLegend(0.52, 0.68, 0.90, 0.88);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextSize(0.024);
    legend->AddEntry(graph, "All valid fit ranges", "p");
    legend->AddEntry(p005, "p-value = 0.05", "l");
    legend->AddEntry((TObject*)0, Form("Fit: %s", fitCfg.displayName), "");
    legend->AddEntry((TObject*)0, Form("Points <= 0.05: %d / %d", summary.belowOrEqual005, summary.total), "");
    if (summary.total > 0) {
        legend->AddEntry((TObject*)0, Form("min/max: %.3g / %.3g", summary.min, summary.max), "");
    }
    legend->Draw();

    if (graph->GetN() == 0) {
        TLatex text;
        text.SetNDC();
        text.SetTextFont(42);
        text.SetTextSize(0.035);
        text.DrawLatex(0.18, 0.50, "No valid fits in scan");
    }

    drawCMSHeaders(
        "#bf{CMS} #it{Work in Progress}",
        Form("PbPb 2.76 TeV | %s | %s p-value", ratioLabel, fitCfg.displayName),
        3.0
    );
}

void saveRangeScanPValueCloudPlots(const std::vector<FitRangeScanPoint>& srExpPoints,
                                   const std::vector<FitRangeScanPoint>& drExpPoints,
                                   const std::vector<FitRangeScanPoint>& srLevyPoints,
                                   const std::vector<FitRangeScanPoint>& drLevyPoints,
                                   const double bins[],
                                   size_t numBins,
                                   const FitRangeScanConfig& scanCfgExpSR,
                                   const FitRangeScanConfig& scanCfgExpDR,
                                   const FitRangeScanConfig& scanCfgLevySR,
                                   const FitRangeScanConfig& scanCfgLevyDR)
{
    std::vector<TCanvas*> canvases;

    auto make_canvas = [&](const std::vector<FitRangeScanPoint>& points,
                           const FitRangeScanConfig& scanCfg,
                           const char* ratioLabel,
                           const char* ratioKey) {
        PValueCloudSummary summary;
        const FitModelConfig fitCfg = getFitModelConfig(scanCfg.fitType);
        TGraphErrors* graph = buildRangeScanPValueCloudGraph(
            points,
            bins,
            numBins,
            Form("gr_%s_%s_pvalue", ratioKey, fitCfg.name),
            summary
        );

        TCanvas* canvas = new TCanvas(
            Form("c_%s_%s_pvalue", ratioKey, fitCfg.name),
            Form("%s %s p-value", ratioLabel, fitCfg.displayName),
            900,
            900
        );

        drawRangeScanPValueCloudCanvas(
            canvas,
            graph,
            bins,
            numBins,
            scanCfg,
            ratioLabel,
            ratioKey,
            summary
        );
        canvases.push_back(canvas);

        std::cout
            << "Fit-range p-value summary ["
            << ratioLabel << ", " << fitCfg.displayName << "]: total="
            << summary.total
            << ", <=0.05=" << summary.belowOrEqual005;
        if (summary.total > 0) {
            std::cout << ", min=" << summary.min << ", max=" << summary.max;
        }
        std::cout << std::endl;
    };

    make_canvas(srExpPoints, scanCfgExpSR, "Single Ratio", "sr_exp");
    make_canvas(drExpPoints, scanCfgExpDR, "Double Ratio", "dr_exp");
    make_canvas(srLevyPoints, scanCfgLevySR, "Single Ratio", "sr_levy");
    make_canvas(drLevyPoints, scanCfgLevyDR, "Double Ratio", "dr_levy");

    const char* outputPath = "./imgs/test/resultPlots/";
    const char* outputPrefix = "fitRangePValueClouds";

    save_canvas_images(canvases.data(), static_cast<int>(canvases.size()), outputPath, outputPrefix, "png");
    save_canvas_images(canvases.data(), static_cast<int>(canvases.size()), outputPath, outputPrefix, "pdf");

    std::cout << "Saved fit-range p-value cloud plots to: " << outputPath << std::endl;
}

void drawRangeScanCloudCanvas(TCanvas* canvas,
                              TGraphErrors* graph,
                              const double bins[],
                              size_t numBins,
                              const FitRangeScanConfig& scanCfg,
                              double minPValue,
                              RangeScanPlotParam param,
                              const char* ratioLabel,
                              const char* ratioKey,
                              double yMin,
                              double yMax)
{
    canvas->cd();
    canvas->SetTopMargin(0.10);
    canvas->SetBottomMargin(0.12);
    canvas->SetLeftMargin(0.12);

    const double xMin = bins[0];
    const double xMax = bins[numBins - 1];
    if (!std::isfinite(yMin) || !std::isfinite(yMax)) {
        yMin = 0.0;
        yMax = 1.0;
    }

    double padding = 0.12 * (yMax - yMin);
    if (padding <= 0.0) {
        padding = 0.1 * std::max(1.0, std::abs(yMax));
    }

    TH1F* frame = new TH1F(
        Form("frame_%s_%s_p%.0f", ratioKey, rangeScanParamName(param), minPValue * 1000.0),
        "",
        100,
        xMin,
        xMax
    );
    frame->SetStats(0);
    frame->GetXaxis()->SetTitle("HF#sum E_{T}");
    frame->GetYaxis()->SetTitle(rangeScanParamAxisTitle(param));
    frame->GetYaxis()->SetRangeUser(yMin - padding, yMax + padding);
    frame->Draw();

    for (size_t i = 1; i + 1 < numBins; ++i) {
        TLine* line = new TLine(bins[i], yMin - padding, bins[i], yMax + padding);
        line->SetLineColor(kGray + 1);
        line->SetLineStyle(kDashed);
        line->Draw("SAME");
    }

    graph->SetMarkerStyle(20);
    graph->SetMarkerSize(0.75);
    graph->SetMarkerColor(kBlue + 1);
    graph->SetLineColor(kBlue + 1);
    graph->SetLineWidth(1);
    graph->Draw("P SAME");

    const FitModelConfig fitCfg = getFitModelConfig(scanCfg.fitType);
    TLegend* legend = new TLegend(0.50, 0.68, 0.90, 0.88);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextSize(0.023);
    legend->AddEntry(
        graph,
        Form("Points: p-value > %.2f", minPValue),
        "p"
    );
    legend->AddEntry((TObject*)0, Form("Fit: %s", fitCfg.displayName), "");
    legend->AddEntry(
        (TObject*)0,
        Form("fit min: %.3f-%.3f, step %.4f",
             scanCfg.fitMinLow,
             scanCfg.fitMinHigh,
             scanCfg.fitMinStep),
        ""
    );
    legend->AddEntry(
        (TObject*)0,
        Form("fit max: %.3f-%.3f, step %.4f",
             scanCfg.fitMaxLow,
             scanCfg.fitMaxHigh,
             scanCfg.fitMaxStep),
        ""
    );
    legend->AddEntry((TObject*)0, Form("Observable: %s, %s", rangeScanParamAxisTitle(param), ratioLabel), "");
    legend->Draw();

    if (graph->GetN() == 0) {
        TLatex text;
        text.SetNDC();
        text.SetTextFont(42);
        text.SetTextSize(0.035);
        text.DrawLatex(0.18, 0.50, "No valid fits for this p-value cut");
    }

    drawCMSHeaders(
        "#bf{CMS} #it{Work in Progress}",
        Form("PbPb 2.76 TeV | %s | %s", ratioLabel, rangeScanParamAxisTitle(param)),
        3.0
    );
}

void saveRangeScanCloudPlots(const std::vector<FitRangeScanPoint>& srPoints,
                             const std::vector<FitRangeScanPoint>& drPoints,
                             const double bins[],
                             size_t numBins,
                             const FitRangeScanConfig& scanCfgSR,
                             const FitRangeScanConfig& scanCfgDR)
{
    const std::array<double, 3> pValueCuts = {0.01, 0.03, 0.05};
    const std::array<RangeScanPlotParam, 3> params = {
        RangeScanPlotParam::R,
        RangeScanPlotParam::Lambda,
        RangeScanPlotParam::Alpha
    };

    std::vector<TCanvas*> canvases;

    auto make_canvases = [&](const std::vector<FitRangeScanPoint>& points,
                             const FitRangeScanConfig& scanCfg,
                             const char* ratioLabel,
                             const char* ratioKey) {
        for (double minPValue : pValueCuts) {
            for (RangeScanPlotParam param : params) {
                double yMin;
                double yMax;
                TGraphErrors* graph = buildRangeScanCloudGraph(
                    points,
                    bins,
                    numBins,
                    minPValue,
                    param,
                    Form("gr_%s_%s_p%.0f", ratioKey, rangeScanParamName(param), minPValue * 1000.0),
                    yMin,
                    yMax
                );

                TCanvas* canvas = new TCanvas(
                    Form("c_%s_%s_p%.0f", ratioKey, rangeScanParamName(param), minPValue * 1000.0),
                    Form("%s %s p-value > %.2f", ratioLabel, rangeScanParamName(param), minPValue),
                    900,
                    900
                );

                drawRangeScanCloudCanvas(
                    canvas,
                    graph,
                    bins,
                    numBins,
                    scanCfg,
                    minPValue,
                    param,
                    ratioLabel,
                    ratioKey,
                    yMin,
                    yMax
                );
                canvases.push_back(canvas);
            }
        }
    };

    make_canvases(srPoints, scanCfgSR, "Single Ratio", "sr");
    make_canvases(drPoints, scanCfgDR, "Double Ratio", "dr");

    const char* outputPath = "./imgs/test/resultPlots/";
    const char* outputPrefix = "fitRangeClouds";

    save_canvas_images(canvases.data(), static_cast<int>(canvases.size()), outputPath, outputPrefix, "png");
    save_canvas_images(canvases.data(), static_cast<int>(canvases.size()), outputPath, outputPrefix, "pdf");

    std::cout << "Saved fit-range cloud plots to: " << outputPath << std::endl;
}


void resultPlots(double bins[], size_t numBins){
    ControlVar selectedControlVar = ControlVar::CENTHF;
    qMode modeLCMS = qMode::QLCMS;
    qMode modeQinv = qMode::QINV;
    
    Double_t etaMin = 0.95;
    Double_t etaMax = -0.95;
    Double_t ptMin  = 0.50;

    std::vector<std::pair<FitFunctionType, FitInit>> models = {
        {FitFunctionType::EXPONENTIAL, {{0.6, 4.0, 0.0, 0.0, 1.0}}},
        {FitFunctionType::GAUSSIAN, {{0.6, 4.0, 0.0, 0.0, 1.0}}},
        {FitFunctionType::DOUBLE_LEVY, {{0.6, 4.0, 1.5, 0.0, 1.0}}}
    };
    
    double plotXMin = 0.0;
    double plotXMax = 0.5;

    double plotYMin = 0.9;
    double plotYMax = 2.1;
    
    double fitMin = 0.02;
    double fitMax = 0.2;
    double fitMinBg = 0.2;

    // Normalization qinv range
    Double_t q1 = 6.82;
    Double_t q2 = 8.4;

    // ===== Fit-range scan configuration (Single Ratio) =====
    FitRangeScanConfig scanCfgSR;
    scanCfgSR.fitType = FitFunctionType::DOUBLE_LEVY;

    scanCfgSR.fitMinLow  = 0.02;
    scanCfgSR.fitMinHigh = 0.04;
    scanCfgSR.fitMinStep = 0.0005;

    scanCfgSR.fitMaxLow  = 0.15;
    scanCfgSR.fitMaxHigh = 0.3;
    scanCfgSR.fitMaxStep = 0.005;

    scanCfgSR.outDir = "./data/fit_range_scan/";

    // ===== Fit-range scan configuration (Double Ratio) =====
    FitRangeScanConfig scanCfgDR = scanCfgSR;

    FitRangeScanConfig scanCfgExpSR = scanCfgSR;
    scanCfgExpSR.fitType = FitFunctionType::EXPONENTIAL;
    FitRangeScanConfig scanCfgExpDR = scanCfgExpSR;

    std::vector<std::pair<FitFunctionType, FitInit>> expScanModel = {
        {FitFunctionType::EXPONENTIAL, {{0.6, 4.0, 0.0, 0.0, 1.0}}}
    };

    std::vector<std::pair<double, double>> sr_y_values_exp, sr_y_values_gaus, sr_y_values_levy;
    std::vector<std::pair<double, double>> dr_y_values_exp, dr_y_values_gaus, dr_y_values_levy;
    
    std::vector<std::pair<double, double>> sr_y_erros_exp, sr_y_erros_gaus, sr_y_erros_levy;
    std::vector<std::pair<double, double>> dr_y_erros_exp, dr_y_erros_gaus, dr_y_erros_levy;

    std::vector<double> sr_p_values_exp, sr_p_values_levy;
    std::vector<double> dr_p_values_exp, dr_p_values_levy;

    // Alpha (Levy only — Exponential and Gaussian have no alpha parameter)
    std::vector<double> sr_alpha_values_levy, sr_alpha_erros_levy;
    std::vector<double> dr_alpha_values_levy, dr_alpha_erros_levy;

    std::vector<std::string> bin_labels;
    std::vector<FitRangeScanPoint> srRangeScanPointsLevy;
    std::vector<FitRangeScanPoint> drRangeScanPointsLevy;
    std::vector<FitRangeScanPoint> srRangeScanPointsExp;
    std::vector<FitRangeScanPoint> drRangeScanPointsExp;

    for (size_t i = 0; i + 1 < numBins; i++) {
        double bin_low = bins[i];
        double bin_high = bins[i+1];

        std::string binLabel = std::to_string(static_cast<int>(bin_low)) + "-" + std::to_string(static_cast<int>(bin_high));
        
        MultipleFitResults fitResults;
        fitResults = doubleRatioMixFit(
            selectedControlVar,
            models,
            bin_low, bin_high,
            etaMin, etaMax, ptMin,
            q1, q2,
            modeLCMS,
            fitMin, fitMax, fitMinBg,
            plotXMin, plotXMax, plotYMin, plotYMax,
            nullptr,
            nullptr,
            nullptr,
            &srRangeScanPointsLevy,
            &drRangeScanPointsLevy,
            nullptr,
            nullptr,
            nullptr
        );

        int j = 0;
        for (const auto& res : fitResults.results) {
            double lambda = res->Parameter(0);
            double R = res->Parameter(1);

            double lambdaErr = res->ParError(0);
            double RErr = res->ParError(1);
            double pValue = res->Prob();

            if (fitResults.modelNames[j].find("sr") != std::string::npos) {
                if (fitResults.modelNames[j].find("Exponential") != std::string::npos) {
                    sr_y_values_exp.push_back({R, lambda});
                    sr_y_erros_exp.push_back({RErr, lambdaErr});
                    sr_p_values_exp.push_back(pValue);
                } else if (fitResults.modelNames[j].find("Gaussian") != std::string::npos) {
                    sr_y_values_gaus.push_back({R, lambda});
                    sr_y_erros_gaus.push_back({RErr, lambdaErr});
                } else if (fitResults.modelNames[j].find("Levy") != std::string::npos) {
                    sr_y_values_levy.push_back({R, lambda});
                    sr_y_erros_levy.push_back({RErr, lambdaErr});
                    sr_p_values_levy.push_back(pValue);
                    double alpha    = res->Parameter(2);
                    double alphaErr = res->ParError(2);
                    sr_alpha_values_levy.push_back(alpha);
                    sr_alpha_erros_levy.push_back(alphaErr);
                }
            } else if (fitResults.modelNames[j].find("dr") != std::string::npos) {
                if (fitResults.modelNames[j].find("Exponential") != std::string::npos) {
                    dr_y_values_exp.push_back({R, lambda});
                    dr_y_erros_exp.push_back({RErr, lambdaErr});
                    dr_p_values_exp.push_back(pValue);
                } else if (fitResults.modelNames[j].find("Gaussian") != std::string::npos) {
                    dr_y_values_gaus.push_back({R, lambda});
                    dr_y_erros_gaus.push_back({RErr, lambdaErr});
                } else if (fitResults.modelNames[j].find("Levy") != std::string::npos) {
                    dr_y_values_levy.push_back({R, lambda});
                    dr_y_erros_levy.push_back({RErr, lambdaErr});
                    dr_p_values_levy.push_back(pValue);
                    double alpha    = res->Parameter(2);
                    double alphaErr = res->ParError(2);
                    dr_alpha_values_levy.push_back(alpha);
                    dr_alpha_erros_levy.push_back(alphaErr);
                }
            }
            j++;
        }

        doubleRatioMixFit(
            selectedControlVar,
            expScanModel,
            bin_low, bin_high,
            etaMin, etaMax, ptMin,
            q1, q2,
            modeLCMS,
            fitMin, fitMax, fitMinBg,
            plotXMin, plotXMax, plotYMin, plotYMax,
            nullptr,
            nullptr,
            nullptr,
            &srRangeScanPointsExp,
            &drRangeScanPointsExp,
            nullptr,
            nullptr,
            nullptr
        );

        bin_labels.push_back(binLabel);
    }

    int n = static_cast<int>(bin_labels.size());
    std::vector<double> x(n), xErr(n, 0.0);
    for (int i = 0; i < n; i++) {
        x[i] = i + 1.0;
    }

    TCanvas* c1_R      = new TCanvas("c1_R",      "Single Ratio",   900, 900);
    TCanvas* c1_lambda = new TCanvas("c1_lambda",  "Single Lambda",  900, 900);
    TCanvas* c1_alpha  = new TCanvas("c1_alpha",   "Single Alpha",   900, 900);
    TCanvas* c2_R      = new TCanvas("c2_R",       "Double Ratio",   900, 900);
    TCanvas* c2_lambda = new TCanvas("c2_lambda",  "Double Lambda",  900, 900);
    TCanvas* c2_alpha  = new TCanvas("c2_alpha",   "Double Alpha",   900, 900);
    TCanvas* c1_pvalue = new TCanvas("c1_pvalue",  "Single p-value", 900, 900);
    TCanvas* c2_pvalue = new TCanvas("c2_pvalue",  "Double p-value", 900, 900);

    for (TCanvas* c : {c1_R, c1_lambda, c1_alpha, c2_R, c2_lambda, c2_alpha, c1_pvalue, c2_pvalue}) {
        c->SetTopMargin(0.10);
        c->SetBottomMargin(0.12);
    }

    std::vector<double> sr_R_exp, sr_R_gaus, sr_R_levy;
    std::vector<double> sr_lambda_exp, sr_lambda_gaus, sr_lambda_levy;
    std::vector<double> dr_R_exp, dr_R_gaus, dr_R_levy;
    std::vector<double> dr_lambda_exp, dr_lambda_gaus, dr_lambda_levy;

    std::vector<double> sr_R_err_exp, sr_R_err_gaus, sr_R_err_levy;
    std::vector<double> sr_lambda_err_exp, sr_lambda_err_gaus, sr_lambda_err_levy;
    std::vector<double> dr_R_err_exp, dr_R_err_gaus, dr_R_err_levy;
    std::vector<double> dr_lambda_err_exp, dr_lambda_err_gaus, dr_lambda_err_levy;

    for (int i = 0; i < n; i++) {
        sr_R_exp.push_back(sr_y_values_exp[i].first);
        sr_R_gaus.push_back(sr_y_values_gaus[i].first);
        sr_R_levy.push_back(sr_y_values_levy[i].first);
        sr_lambda_exp.push_back(sr_y_values_exp[i].second);
        sr_lambda_gaus.push_back(sr_y_values_gaus[i].second);
        sr_lambda_levy.push_back(sr_y_values_levy[i].second);

        dr_R_exp.push_back(dr_y_values_exp[i].first);
        dr_R_gaus.push_back(dr_y_values_gaus[i].first);
        dr_R_levy.push_back(dr_y_values_levy[i].first);
        dr_lambda_exp.push_back(dr_y_values_exp[i].second);
        dr_lambda_gaus.push_back(dr_y_values_gaus[i].second);
        dr_lambda_levy.push_back(dr_y_values_levy[i].second);

        sr_R_err_exp.push_back(sr_y_erros_exp[i].first);
        sr_R_err_gaus.push_back(sr_y_erros_gaus[i].first);
        sr_R_err_levy.push_back(sr_y_erros_levy[i].first);
        sr_lambda_err_exp.push_back(sr_y_erros_exp[i].second);
        sr_lambda_err_gaus.push_back(sr_y_erros_gaus[i].second);
        sr_lambda_err_levy.push_back(sr_y_erros_levy[i].second);

        dr_R_err_exp.push_back(dr_y_erros_exp[i].first);
        dr_R_err_gaus.push_back(dr_y_erros_gaus[i].first);
        dr_R_err_levy.push_back(dr_y_erros_levy[i].first);
        dr_lambda_err_exp.push_back(dr_y_erros_exp[i].second);
        dr_lambda_err_gaus.push_back(dr_y_erros_gaus[i].second);
        dr_lambda_err_levy.push_back(dr_y_erros_levy[i].second);
    }

    TGraphErrors* gr_sr_R_exp = new TGraphErrors(n, x.data(), sr_R_exp.data(), xErr.data(), sr_R_err_exp.data());
    TGraphErrors* gr_sr_R_gaus = new TGraphErrors(n, x.data(), sr_R_gaus.data(), xErr.data(), sr_R_err_gaus.data());
    TGraphErrors* gr_sr_R_levy = new TGraphErrors(n, x.data(), sr_R_levy.data(), xErr.data(), sr_R_err_levy.data());
    
    TGraphErrors* gr_sr_lambda_exp = new TGraphErrors(n, x.data(), sr_lambda_exp.data(), xErr.data(), sr_lambda_err_exp.data());
    TGraphErrors* gr_sr_lambda_gaus = new TGraphErrors(n, x.data(), sr_lambda_gaus.data(), xErr.data(), sr_lambda_err_gaus.data());
    TGraphErrors* gr_sr_lambda_levy = new TGraphErrors(n, x.data(), sr_lambda_levy.data(), xErr.data(), sr_lambda_err_levy.data());

    TGraphErrors* gr_sr_alpha_levy = new TGraphErrors(n, x.data(), sr_alpha_values_levy.data(), xErr.data(), sr_alpha_erros_levy.data());
    
    TGraphErrors* gr_dr_R_exp = new TGraphErrors(n, x.data(), dr_R_exp.data(), xErr.data(), dr_R_err_exp.data());
    TGraphErrors* gr_dr_R_gaus = new TGraphErrors(n, x.data(), dr_R_gaus.data(), xErr.data(), dr_R_err_gaus.data());
    TGraphErrors* gr_dr_R_levy = new TGraphErrors(n, x.data(), dr_R_levy.data(), xErr.data(), dr_R_err_levy.data());
    
    TGraphErrors* gr_dr_lambda_exp = new TGraphErrors(n, x.data(), dr_lambda_exp.data(), xErr.data(), dr_lambda_err_exp.data());
    TGraphErrors* gr_dr_lambda_gaus = new TGraphErrors(n, x.data(), dr_lambda_gaus.data(), xErr.data(), dr_lambda_err_gaus.data());
    TGraphErrors* gr_dr_lambda_levy = new TGraphErrors(n, x.data(), dr_lambda_levy.data(), xErr.data(), dr_lambda_err_levy.data());

    TGraphErrors* gr_dr_alpha_levy = new TGraphErrors(n, x.data(), dr_alpha_values_levy.data(), xErr.data(), dr_alpha_erros_levy.data());

    std::vector<double> pValueErr(n, 0.0);
    TGraphErrors* gr_sr_pvalue_exp = new TGraphErrors(n, x.data(), sr_p_values_exp.data(), xErr.data(), pValueErr.data());
    TGraphErrors* gr_sr_pvalue_levy = new TGraphErrors(n, x.data(), sr_p_values_levy.data(), xErr.data(), pValueErr.data());
    TGraphErrors* gr_dr_pvalue_exp = new TGraphErrors(n, x.data(), dr_p_values_exp.data(), xErr.data(), pValueErr.data());
    TGraphErrors* gr_dr_pvalue_levy = new TGraphErrors(n, x.data(), dr_p_values_levy.data(), xErr.data(), pValueErr.data());

    gr_sr_R_exp->SetTitle("R - Single Ratio");
    gr_sr_lambda_exp->SetTitle("Lambda - Single Ratio");
    gr_dr_R_exp->SetTitle("R - Double Ratio");
    gr_dr_lambda_exp->SetTitle("Lambda - Double Ratio");

    // Marker styles
    for (TGraphErrors* g : {gr_sr_R_exp, gr_sr_lambda_exp, gr_dr_R_exp, gr_dr_lambda_exp,
                             gr_sr_pvalue_exp, gr_dr_pvalue_exp}) {
        g->SetMarkerStyle(20);
    }
    for (TGraphErrors* g : {gr_sr_R_gaus, gr_sr_lambda_gaus, gr_dr_R_gaus, gr_dr_lambda_gaus}) {
        g->SetMarkerStyle(21);
    }
    for (TGraphErrors* g : {gr_sr_R_levy, gr_sr_lambda_levy, gr_sr_alpha_levy,
                             gr_dr_R_levy, gr_dr_lambda_levy, gr_dr_alpha_levy,
                             gr_sr_pvalue_levy, gr_dr_pvalue_levy}) {
        g->SetMarkerStyle(22);
    }

    // Colors
    for (TGraphErrors* g : {gr_sr_R_exp, gr_sr_lambda_exp, gr_dr_R_exp, gr_dr_lambda_exp,
                             gr_sr_pvalue_exp, gr_dr_pvalue_exp}) {
        g->SetMarkerColor(kRed + 1);
        g->SetLineColor(kRed + 1);
    }
    for (TGraphErrors* g : {gr_sr_R_gaus, gr_sr_lambda_gaus, gr_dr_R_gaus, gr_dr_lambda_gaus}) {
        g->SetMarkerColor(kBlue + 1);
        g->SetLineColor(kBlue + 1);
    }
    for (TGraphErrors* g : {gr_sr_R_levy, gr_sr_lambda_levy, gr_sr_alpha_levy,
                             gr_dr_R_levy, gr_dr_lambda_levy, gr_dr_alpha_levy,
                             gr_sr_pvalue_levy, gr_dr_pvalue_levy}) {
        g->SetMarkerColor(kGreen + 2);
        g->SetLineColor(kGreen + 2);
    }

    // Line widths
    for (TGraphErrors* g : {gr_sr_R_exp, gr_sr_R_gaus, gr_sr_R_levy,
                             gr_sr_lambda_exp, gr_sr_lambda_gaus, gr_sr_lambda_levy,
                             gr_sr_alpha_levy,
                             gr_dr_R_exp, gr_dr_R_gaus, gr_dr_R_levy,
                             gr_dr_lambda_exp, gr_dr_lambda_gaus, gr_dr_lambda_levy,
                             gr_dr_alpha_levy,
                             gr_sr_pvalue_exp, gr_sr_pvalue_levy,
                             gr_dr_pvalue_exp, gr_dr_pvalue_levy}) {
        g->SetLineWidth(2);
    }

    // ------------------------------------------------------------------
    // Frame and drawing helpers
    // ------------------------------------------------------------------
    auto setup_frame = [&](const char* name, const char* yTitle, double yMin, double yMax) {
        TH1F* frame = new TH1F(name, "", n, 0.5, n + 0.5);
        frame->SetStats(0);
        frame->GetXaxis()->SetTitle("HF#sum E_{T}");
        frame->GetYaxis()->SetTitle(yTitle);
        frame->GetYaxis()->SetRangeUser(yMin, yMax);
        for (int i = 0; i < n; i++) {
            frame->GetXaxis()->SetBinLabel(i + 1, bin_labels[i].c_str());
        }
        return frame;
    };

    auto draw_three_graphs = [&](TCanvas* canvas,
                                 TH1F* frame,
                                 const char* headerTitle,
                                 TGraphErrors* g1,
                                 TGraphErrors* g2,
                                 TGraphErrors* g3) {
        canvas->cd();
        frame->Draw();
        g1->Draw("LP SAME");
        g2->Draw("LP SAME");
        g3->Draw("LP SAME");

        TLegend* legend = new TLegend(0.70, 0.72, 0.90, 0.88);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->AddEntry(g1, "Exponential", "lp");
        legend->AddEntry(g2, "Gaussian", "lp");
        legend->AddEntry(g3, "Levy", "lp");
        legend->Draw();
        drawCMSHeaders("#bf{CMS} #it{Work in Progress}", headerTitle, 3.0);
    };

    auto draw_one_graph = [&](TCanvas* canvas,
                              TH1F* frame,
                              const char* headerTitle,
                              TGraphErrors* graph,
                              const char* legendLabel) {
        canvas->cd();
        frame->Draw();
        graph->Draw("LP SAME");

        TLegend* legend = new TLegend(0.70, 0.78, 0.90, 0.88);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->AddEntry(graph, legendLabel, "lp");
        legend->Draw();
        drawCMSHeaders("#bf{CMS} #it{Work in Progress}", headerTitle, 3.0);
    };

    auto draw_two_graphs_with_p005 = [&](TCanvas* canvas,
                                         TH1F* frame,
                                         const char* headerTitle,
                                         TGraphErrors* g1,
                                         TGraphErrors* g2) {
        canvas->cd();
        frame->Draw();

        TLine* p005 = new TLine(0.5, 0.05, n + 0.5, 0.05);
        p005->SetLineColor(kRed + 2);
        p005->SetLineStyle(kDashed);
        p005->SetLineWidth(2);
        p005->Draw("SAME");

        g1->Draw("LP SAME");
        g2->Draw("LP SAME");

        TLegend* legend = new TLegend(0.68, 0.70, 0.90, 0.88);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->AddEntry(g1, "Exponential", "lp");
        legend->AddEntry(g2, "Levy", "lp");
        legend->AddEntry(p005, "p-value = 0.05", "l");
        legend->Draw();
        drawCMSHeaders("#bf{CMS} #it{Work in Progress}", headerTitle, 3.0);
    };

    // ------------------------------------------------------------------
    // Frames
    // ------------------------------------------------------------------
    TH1F* frame_sr_R      = setup_frame("frame_sr_R",      "R [fm]",   3.0, 12.0);
    TH1F* frame_sr_lambda = setup_frame("frame_sr_lambda",  "#lambda",  0.0,  1.2);
    TH1F* frame_sr_alpha  = setup_frame("frame_sr_alpha",   "#alpha",   0.0,  3.0);
    TH1F* frame_dr_R      = setup_frame("frame_dr_R",       "R [fm]",   3.0, 12.0);
    TH1F* frame_dr_lambda = setup_frame("frame_dr_lambda",  "#lambda",  0.0,  1.2);
    TH1F* frame_dr_alpha  = setup_frame("frame_dr_alpha",   "#alpha",   0.0,  3.0);
    TH1F* frame_sr_pvalue = setup_frame("frame_sr_pvalue",  "p-value",  0.0,  1.05);
    TH1F* frame_dr_pvalue = setup_frame("frame_dr_pvalue",  "p-value",  0.0,  1.05);

    // ------------------------------------------------------------------
    // Draw
    // ------------------------------------------------------------------
    draw_three_graphs(c1_R,      frame_sr_R,      "PbPb 2.76 TeV | Single Ratio",          gr_sr_R_exp,      gr_sr_R_gaus,      gr_sr_R_levy);
    draw_three_graphs(c1_lambda, frame_sr_lambda,  "PbPb 2.76 TeV | Single Ratio",          gr_sr_lambda_exp, gr_sr_lambda_gaus, gr_sr_lambda_levy);
    draw_one_graph   (c1_alpha,  frame_sr_alpha,   "PbPb 2.76 TeV | Single Ratio | #alpha", gr_sr_alpha_levy, "Levy");
    draw_three_graphs(c2_R,      frame_dr_R,       "PbPb 2.76 TeV | Double Ratio",          gr_dr_R_exp,      gr_dr_R_gaus,      gr_dr_R_levy);
    draw_three_graphs(c2_lambda, frame_dr_lambda,  "PbPb 2.76 TeV | Double Ratio",          gr_dr_lambda_exp, gr_dr_lambda_gaus, gr_dr_lambda_levy);
    draw_one_graph   (c2_alpha,  frame_dr_alpha,   "PbPb 2.76 TeV | Double Ratio | #alpha", gr_dr_alpha_levy, "Levy");
    draw_two_graphs_with_p005(c1_pvalue, frame_sr_pvalue, "PbPb 2.76 TeV | Single Ratio | p-value", gr_sr_pvalue_exp, gr_sr_pvalue_levy);
    draw_two_graphs_with_p005(c2_pvalue, frame_dr_pvalue, "PbPb 2.76 TeV | Double Ratio | p-value", gr_dr_pvalue_exp, gr_dr_pvalue_levy);

    // ------------------------------------------------------------------
    // Save
    // ------------------------------------------------------------------
    TCanvas* canvases[]      = {c1_R, c1_lambda, c1_alpha, c2_R, c2_lambda, c2_alpha};
    TCanvas* pValueCanvases[] = {c1_pvalue, c2_pvalue};
    const char* outputPath   = "./imgs/test/resultPlots/";
    const char* outputPrefix = "resultPlots";

    save_canvas_images(canvases,      6, outputPath, outputPrefix,      "png");
    save_canvas_images(canvases,      6, outputPath, outputPrefix,      "pdf");
    save_canvas_images(pValueCanvases, 2, outputPath, "resultPlotsPValue", "png");
    save_canvas_images(pValueCanvases, 2, outputPath, "resultPlotsPValue", "pdf");
    saveRangeScanCloudPlots(
        srRangeScanPointsLevy,
        drRangeScanPointsLevy,
        bins,
        numBins,
        scanCfgSR,
        scanCfgDR
    );
    saveRangeScanPValueCloudPlots(
        srRangeScanPointsExp,
        drRangeScanPointsExp,
        srRangeScanPointsLevy,
        drRangeScanPointsLevy,
        bins,
        numBins,
        scanCfgExpSR,
        scanCfgExpDR,
        scanCfgSR,
        scanCfgDR
    );

    std::cout << "Saved result plots to: " << outputPath << std::endl;

    AnalysisLog::instance().save("./logs", "resultPlots");
    std::cout << "Saved resultPlots log to: ./logs" << std::endl;
}

void resultPlotsLevyAlpha1Seed(double bins[], size_t numBins){
    ControlVar selectedControlVar = ControlVar::CENTHF;
    qMode modeLCMS = qMode::QLCMS;

    Double_t etaMin = 0.95;
    Double_t etaMax = -0.95;
    Double_t ptMin  = 0.50;

    std::vector<std::pair<FitFunctionType, FitInit>> models = {
        {FitFunctionType::DOUBLE_LEVY, {{0.6, 4.0, 1.0, 0.0, 1.0}}}
    };

    double plotXMin = 0.0;
    double plotXMax = 0.5;

    double plotYMin = 0.9;
    double plotYMax = 2.1;

    double fitMin = 0.04;
    double fitMax = 0.2;
    double fitMinBg = 0.2;

    Double_t q1 = 6.82;
    Double_t q2 = 8.4;

    std::vector<double> sr_R_values, sr_R_errors;
    std::vector<double> sr_lambda_values, sr_lambda_errors;
    std::vector<double> sr_alpha_values, sr_alpha_errors;
    std::vector<double> dr_R_values, dr_R_errors;
    std::vector<double> dr_lambda_values, dr_lambda_errors;
    std::vector<double> dr_alpha_values, dr_alpha_errors;
    std::vector<std::string> bin_labels;

    for (size_t i = 0; i + 1 < numBins; i++) {
        double bin_low = bins[i];
        double bin_high = bins[i + 1];

        std::string binLabel =
            std::to_string(static_cast<int>(bin_low)) + "-" +
            std::to_string(static_cast<int>(bin_high));

        MultipleFitResults fitResults = doubleRatioMixFitLevyAlphaOneSeed(
            selectedControlVar,
            models,
            bin_low, bin_high,
            etaMin, etaMax, ptMin,
            q1, q2,
            modeLCMS,
            fitMin, fitMax, fitMinBg,
            plotXMin, plotXMax, plotYMin, plotYMax,
            nullptr,
            nullptr
        );

        for (size_t j = 0; j < fitResults.results.size(); ++j) {
            const auto& res = fitResults.results[j];
            const auto& modelName = fitResults.modelNames[j];

            double lambda    = res->Parameter(0);
            double R         = res->Parameter(1);
            double alpha     = res->Parameter(2);
            double lambdaErr = res->ParError(0);
            double RErr      = res->ParError(1);
            double alphaErr  = res->ParError(2);

            if (modelName.find("sr_") == 0) {
                sr_R_values.push_back(R);
                sr_R_errors.push_back(RErr);
                sr_lambda_values.push_back(lambda);
                sr_lambda_errors.push_back(lambdaErr);
                sr_alpha_values.push_back(alpha);
                sr_alpha_errors.push_back(alphaErr);
            } else if (modelName.find("dr_") == 0) {
                dr_R_values.push_back(R);
                dr_R_errors.push_back(RErr);
                dr_lambda_values.push_back(lambda);
                dr_lambda_errors.push_back(lambdaErr);
                dr_alpha_values.push_back(alpha);
                dr_alpha_errors.push_back(alphaErr);
            }
        }

        bin_labels.push_back(binLabel);
    }

    int n = static_cast<int>(bin_labels.size());
    std::vector<double> x(n), xErr(n, 0.0);
    for (int i = 0; i < n; i++) {
        x[i] = i + 1.0;
    }

    TCanvas* c1_R      = new TCanvas("c1_R_alpha1seed",      "Single Ratio Levy Seed",  900, 900);
    TCanvas* c1_lambda = new TCanvas("c1_lambda_alpha1seed",  "Single Lambda Levy Seed", 900, 900);
    TCanvas* c1_alpha  = new TCanvas("c1_alpha_alpha1seed",   "Single Alpha Levy Seed",  900, 900);
    TCanvas* c2_R      = new TCanvas("c2_R_alpha1seed",       "Double Ratio Levy Seed",  900, 900);
    TCanvas* c2_lambda = new TCanvas("c2_lambda_alpha1seed",  "Double Lambda Levy Seed", 900, 900);
    TCanvas* c2_alpha  = new TCanvas("c2_alpha_alpha1seed",   "Double Alpha Levy Seed",  900, 900);

    for (TCanvas* c : {c1_R, c1_lambda, c1_alpha, c2_R, c2_lambda, c2_alpha}) {
        c->SetTopMargin(0.10);
        c->SetBottomMargin(0.12);
    }

    TGraphErrors* gr_sr_R      = new TGraphErrors(n, x.data(), sr_R_values.data(),      xErr.data(), sr_R_errors.data());
    TGraphErrors* gr_sr_lambda = new TGraphErrors(n, x.data(), sr_lambda_values.data(),  xErr.data(), sr_lambda_errors.data());
    TGraphErrors* gr_sr_alpha  = new TGraphErrors(n, x.data(), sr_alpha_values.data(),   xErr.data(), sr_alpha_errors.data());
    TGraphErrors* gr_dr_R      = new TGraphErrors(n, x.data(), dr_R_values.data(),       xErr.data(), dr_R_errors.data());
    TGraphErrors* gr_dr_lambda = new TGraphErrors(n, x.data(), dr_lambda_values.data(),  xErr.data(), dr_lambda_errors.data());
    TGraphErrors* gr_dr_alpha  = new TGraphErrors(n, x.data(), dr_alpha_values.data(),   xErr.data(), dr_alpha_errors.data());

    auto style_graph = [](TGraphErrors* graph, int color, int markerStyle) {
        graph->SetMarkerStyle(markerStyle);
        graph->SetMarkerColor(color);
        graph->SetLineColor(color);
        graph->SetLineWidth(2);
    };

    for (TGraphErrors* g : {gr_sr_R, gr_sr_lambda, gr_sr_alpha,
                             gr_dr_R, gr_dr_lambda, gr_dr_alpha}) {
        style_graph(g, kGreen + 2, 22);
    }

    auto setup_frame = [&](const char* name, const char* yTitle, double yMin, double yMax) {
        TH1F* frame = new TH1F(name, "", n, 0.5, n + 0.5);
        frame->SetStats(0);
        frame->GetXaxis()->SetTitle("HF#sum E_{T}");
        frame->GetYaxis()->SetTitle(yTitle);
        frame->GetYaxis()->SetRangeUser(yMin, yMax);
        for (int i = 0; i < n; i++) {
            frame->GetXaxis()->SetBinLabel(i + 1, bin_labels[i].c_str());
        }
        return frame;
    };

    auto draw_graph = [&](TCanvas* canvas,
                          TH1F* frame,
                          const char* headerTitle,
                          TGraphErrors* graph) {
        canvas->cd();
        frame->Draw();
        graph->Draw("LP SAME");

        TLegend* legend = new TLegend(0.68, 0.78, 0.90, 0.88);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->AddEntry(graph, "Levy (#alpha=1 seed)", "lp");
        legend->Draw();
        drawCMSHeaders("#bf{CMS} #it{Work in Progress}", headerTitle, 3.0);
    };

    TH1F* frame_sr_R      = setup_frame("frame_sr_R_alpha1seed",     "R [fm]",  0.0, 10.0);
    TH1F* frame_sr_lambda = setup_frame("frame_sr_lambda_alpha1seed", "#lambda", 0.0,  1.2);
    TH1F* frame_sr_alpha  = setup_frame("frame_sr_alpha_alpha1seed",  "#alpha",  0.0,  3.0);
    TH1F* frame_dr_R      = setup_frame("frame_dr_R_alpha1seed",      "R [fm]",  0.0, 10.0);
    TH1F* frame_dr_lambda = setup_frame("frame_dr_lambda_alpha1seed", "#lambda", 0.0,  1.2);
    TH1F* frame_dr_alpha  = setup_frame("frame_dr_alpha_alpha1seed",  "#alpha",  0.0,  3.0);

    draw_graph(c1_R,      frame_sr_R,      "PbPb 2.76 TeV | Single Ratio | Levy (#alpha=1 seed)", gr_sr_R);
    draw_graph(c1_lambda, frame_sr_lambda, "PbPb 2.76 TeV | Single Ratio | Levy (#alpha=1 seed)", gr_sr_lambda);
    draw_graph(c1_alpha,  frame_sr_alpha,  "PbPb 2.76 TeV | Single Ratio | Levy (#alpha=1 seed)", gr_sr_alpha);
    draw_graph(c2_R,      frame_dr_R,      "PbPb 2.76 TeV | Double Ratio | Levy (#alpha=1 seed)", gr_dr_R);
    draw_graph(c2_lambda, frame_dr_lambda, "PbPb 2.76 TeV | Double Ratio | Levy (#alpha=1 seed)", gr_dr_lambda);
    draw_graph(c2_alpha,  frame_dr_alpha,  "PbPb 2.76 TeV | Double Ratio | Levy (#alpha=1 seed)", gr_dr_alpha);

    TCanvas* canvases[] = {c1_R, c1_lambda, c1_alpha, c2_R, c2_lambda, c2_alpha};
    const char* outputPath   = "./imgs/test/resultPlots/";
    const char* outputPrefix = "resultPlotsLevyAlpha1Seed";

    save_canvas_images(canvases, 6, outputPath, outputPrefix, "png");
    save_canvas_images(canvases, 6, outputPath, outputPrefix, "pdf");

    std::cout << "Saved result plots to: " << outputPath << std::endl;

    AnalysisLog::instance().save("./logs", "resultPlotsLevyAlpha1Seed");
    std::cout << "Saved resultPlotsLevyAlpha1Seed log to: ./logs" << std::endl;
}

bool bestFitMatchesBin(const BestFitRange& bestFit, double binLow, double binHigh)
{
    return std::abs(bestFit.binLow - binLow) < 1e-6 &&
           std::abs(bestFit.binHigh - binHigh) < 1e-6 &&
           hasValidBestFitRange(bestFit);
}

void findBestFits(bool scanBestFits = true){
        ControlVar selectedControlVar = ControlVar::CENTHF;
        qMode modeLCMS = qMode::QLCMS;

        Double_t etaMin = 0.95;
        Double_t etaMax = -0.95;
        Double_t ptMin  = 0.50;

        std::vector<std::pair<FitFunctionType, FitInit>> models = {
            {FitFunctionType::EXPONENTIAL, {{0.6, 4.0, 0.0, 0.0, 1.0}}},
            {FitFunctionType::GAUSSIAN, {{0.6, 4.0, 0.0, 0.0, 1.0}}},
            {FitFunctionType::DOUBLE_LEVY, {{0.6, 4.0, 1.5, 0.0, 1.0}}}
        };

        double plotXMin = 0.0;
        double plotXMax = 0.5;

        double plotYMin = 0.9;
        double plotYMax = 2.1;

        double fitMin = 0.02;
        double fitMax = 0.2;
        double fitMinBg = 0.2;

        Double_t q1 = 6.82;
        Double_t q2 = 8.4;

        FitRangeScanConfig scanCfgSR;
        scanCfgSR.fitType = FitFunctionType::DOUBLE_LEVY;

        scanCfgSR.fitMinLow  = 0.05;
        scanCfgSR.fitMinHigh = 0.10;
        scanCfgSR.fitMinStep = 0.005;

        scanCfgSR.fitMaxLow  = 0.10;
        scanCfgSR.fitMaxHigh = 0.30;
        scanCfgSR.fitMaxStep = 0.005;

        scanCfgSR.pValueMin = 0.05;
        scanCfgSR.chi2NDFTarget = 1.0;
        scanCfgSR.outDir = "./data/fit_range_scan/";

        // ===== Fit-range scan configuration (Double Ratio) =====
        FitRangeScanConfig scanCfgDR = scanCfgSR;

        // Configure HFsumET bin edges here. Adjacent values define each bin.
        std::vector<double> hfSumETBins = {
            3200.0, 3300.0, 3400.0, 3500.0, 3600.0, 3700.0, 3800.0
        };

        std::vector<BestFitRange> srBestFits;
        std::vector<BestFitRange> drBestFits;
        std::vector<FitRangeScanPoint> srScanPoints;
        std::vector<FitRangeScanPoint> drScanPoints;
        const FitModelConfig fitCfg = getFitModelConfig(scanCfgSR.fitType);
        TString srBestFitTag = TString::Format("sr_%s_HFsumET", fitCfg.name);
        TString drBestFitTag = TString::Format("dr_%s_HFsumET", fitCfg.name);

        if (!scanBestFits) {
            srBestFits = loadBestFitTable(scanCfgSR.outDir, srBestFitTag.Data());
            drBestFits = loadBestFitTable(scanCfgDR.outDir, drBestFitTag.Data());

            if (srBestFits.size() != hfSumETBins.size() - 1 ||
                drBestFits.size() != hfSumETBins.size() - 1) {
                std::cerr
                    << "ERROR: Previous best-fit tables do not match the configured HFsumET bins. "
                    << "Run './resultPlots bestFits scan' first or update hfSumETBins."
                    << std::endl;
                return;
            }
        }

        for(size_t i = 0; i + 1 < hfSumETBins.size(); i++) {
            double bin_low = hfSumETBins[i];
            double bin_high = hfSumETBins[i + 1];

            RatioBestFitRanges scannedRanges;
            if (scanBestFits) {
                std::cout
                    << "Scanning best fit ranges for HFsumET "
                    << bin_low << "-" << bin_high << std::endl;

                scannedRanges = findDoubleRatioMixBestFitRanges(
                    selectedControlVar,
                    models,
                    bin_low, bin_high,
                    etaMin, etaMax, ptMin,
                    q1, q2,
                    modeLCMS,
                    fitMinBg,
                    scanCfgSR,
                    scanCfgDR,
                    nullptr,
                    &srScanPoints,
                    &drScanPoints,
                    nullptr
                );

                srBestFits.push_back(scannedRanges.singleRatio);
                drBestFits.push_back(scannedRanges.doubleRatio);
            } else {
                std::cout
                    << "Using previous best fit ranges for HFsumET "
                    << bin_low << "-" << bin_high << std::endl;
            }

            const BestFitRange* srRange = nullptr;
            const BestFitRange* drRange = nullptr;

            if (scanBestFits) {
                srRange = scannedRanges.hasSingleRatio ? &scannedRanges.singleRatio : nullptr;
                drRange = scannedRanges.hasDoubleRatio ? &scannedRanges.doubleRatio : nullptr;
            } else {
                if (bestFitMatchesBin(srBestFits[i], bin_low, bin_high)) {
                    srRange = &srBestFits[i];
                }
                if (bestFitMatchesBin(drBestFits[i], bin_low, bin_high)) {
                    drRange = &drBestFits[i];
                }
            }

            if (!srRange) {
                std::cerr
                    << "WARNING: No usable Single Ratio best fit range for HFsumET "
                    << bin_low << "-" << bin_high
                    << ". Falling back to default fit range." << std::endl;
            }
            if (!drRange) {
                std::cerr
                    << "WARNING: No usable Double Ratio best fit range for HFsumET "
                    << bin_low << "-" << bin_high
                    << ". Falling back to default fit range." << std::endl;
            }

            std::cout
                << "Fitting HFsumET " << bin_low << "-" << bin_high
                << " with SR range "
                << (srRange ? srRange->fitMin : fitMin) << "-"
                << (srRange ? srRange->fitMax : fitMax)
                << " and DR range "
                << (drRange ? drRange->fitMin : fitMin) << "-"
                << (drRange ? drRange->fitMax : fitMax)
                << std::endl;

            doubleRatioMixFit(
                selectedControlVar,
                models,
                bin_low, bin_high,
                etaMin, etaMax, ptMin,
                q1, q2,
                modeLCMS,
                fitMin, fitMax, fitMinBg,
                plotXMin, plotXMax, plotYMin, plotYMax,
                nullptr,
                nullptr,
                nullptr,
                nullptr,
                nullptr,
                srRange,
                drRange,
                nullptr
            );
       }

       if (scanBestFits) {
           saveBestFitTable(
               srBestFits,
               scanCfgSR.outDir,
               srBestFitTag.Data(),
               "Single Ratio best fit ranges per HFsumET bin"
           );
           saveBestFitTable(
               drBestFits,
               scanCfgDR.outDir,
               drBestFitTag.Data(),
               "Double Ratio best fit ranges per HFsumET bin"
           );

           saveRangeScanCloudPlots(
               srScanPoints,
               drScanPoints,
               hfSumETBins.data(),
               hfSumETBins.size(),
               scanCfgSR,
               scanCfgDR
           );
       }

}

int main(int argc, char** argv){
    // to compile use:
    // g++ -std=c++17 -pthread resultPlots.cpp -o resultPlots `root-config --cflags --libs`
    // to run use:
    // ./resultPlots
    // ./resultPlots bestFits scan
    // ./resultPlots bestFits reuse
    ROOT::Math::MinimizerOptions::SetDefaultMinimizer("Minuit2");
    double bins[] = {3200.0, 3300.0, 3400.0, 3500.0, 3600.0, 3700.0, 3800.0};

    std::string runMode = (argc > 1) ? argv[1] : "plots";
    if (runMode == "bestFits") {
        std::string bestFitMode = (argc > 2) ? argv[2] : "scan";
        if (bestFitMode == "reuse" || bestFitMode == "previous") {
            findBestFits(false);
        } else {
            findBestFits(true);
        }
        return 0;
    }

    resultPlots(bins, sizeof(bins)/sizeof(bins[0]));
    //resultPlotsLevyAlpha1Seed(bins, sizeof(bins)/sizeof(bins[0]));
    return 0;
}