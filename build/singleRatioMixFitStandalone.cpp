#include <algorithm>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TFitResult.h"
#include "TFitResultPtr.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TString.h"
#include "Math/MinimizerOptions.h"

namespace {
constexpr double HBARC = 0.1973269788;
constexpr double PI_MASS = 0.13957018;
constexpr double ALPHAEM = 0.0072973525664;
constexpr double PREFACTOR = 0.016215165;

double reject_range_min = -100000.0;
double reject_range_max = 0.02;
bool reject_range_enabled = true;

bool shouldRejectFitPoint(double x)
{
    return reject_range_enabled && reject_range_min < x && x < reject_range_max;
}

struct StandaloneFitSummary {
    bool ok = false;
    double binLow = 0.0;
    double binHigh = 0.0;
    double srLambda = 0.0;
    double srLambdaErr = 0.0;
    double srR = 0.0;
    double srRErr = 0.0;
    double srAlpha = 0.0;
    double srAlphaErr = 0.0;
};

Double_t KGamow(Double_t* x, Double_t* par)
{
    (void)par;
    double eta = ALPHAEM * PI_MASS / x[0];
    return (M_PI * eta * 2.0 / (std::exp(2.0 * M_PI * eta) - 1.0));
}

Double_t KMod(Double_t* x, Double_t* par2)
{
    return 1.0 + (par2[2] * ((PREFACTOR * par2[1]) / par2[0])) /
        (1.0 + par2[3] * x[0] * par2[1] / (par2[0] * HBARC) +
         par2[4] * std::pow(x[0] * par2[1] / (par2[0] * HBARC), 2) +
         par2[5] * std::pow(x[0] * par2[1] / (par2[0] * HBARC), 4));
}

Double_t KCoulomb(Double_t* x, Double_t* par)
{
    Double_t aA = 0.26984, aB = -0.49123, aC = 0.03523, aD = -1.31628;
    Double_t aE = 0.00359, bA = 2.37267, bB = 0.58631, bC = 2.24867;
    Double_t bD = -1.43278, bE = -0.05216, bF = 0.72943;
    Double_t cA = -4.30347, cB = 0.00001, cC = 3.30346;
    Double_t cD = 0.000001, cE = 0.000003, cF = 1.68883;
    Double_t dA = 0.00057, dB = -0.80527, dC = -0.19261;
    Double_t dD = 2.77504, dE = 2.02951, dF = 1.07906;

    Double_t A = std::pow(aA * par[0] + aB, 2) +
                 std::pow(aC * par[1] + aD, 2) +
                 aE * std::pow(par[1] * par[0] + 1.0, 2);
    Double_t B = (1.0 + bA * std::pow(par[1], bB) - std::pow(par[0], bC)) /
                 (par[0] * par[0] * par[1] *
                  (std::pow(par[0], bD) + bE * std::pow(par[1], bF)));
    Double_t C = ((cA + std::pow(par[0], cB) + cC * std::pow(par[1], cD)) / cE) *
                 std::pow(par[0] / par[1], cF);
    Double_t D = dA + (std::pow(par[1], dB) + dC * std::pow(par[0], dF)) /
                       (std::pow(par[1], dD) * std::pow(par[0], dE));
    Double_t par2[6] = {par[0], par[1], A, B, C, D};

    Double_t Aa = 0.126253, Ab = 0.05385, Ac = -0.00913, Ad = -0.01846;
    Double_t Ae = 0.00085, Af = 0.00042, Ba = 19.31620, Bb = 5.58961;
    Double_t Bc = 2.26264, Bd = -1.28486, Be = -0.08216, Bf = 0.02384;

    Double_t A2 = Aa + Ab * par[0] + Ac * par[1] + Ad * par[1] * par[0] +
                  Ae * par[1] * par[1] + Af * par[1] * par[1] * par[0] * par[0];
    Double_t B2 = Ba + Bb * par[0] + Bc * par[1] + Bd * par[1] * par[0] +
                  Be * par[1] * par[1] + Bf * par[1] * par[1] * par[0] * par[0];

    Double_t q0 = 0.07;
    Double_t n = 20.0;
    Double_t E = 1.0 + A2 * std::exp(-B2 * x[0]);
    Double_t F = 1.0 / (1.0 + std::pow(x[0] / q0, n));

    Double_t gamow = KGamow(x, par);
    Double_t mod = KMod(x, par2);
    return 1.0 / (F * (1.0 / gamow) * (1.0 / mod) + (1.0 - F) * E);
}

Double_t FitExpKC(Double_t* x, Double_t* par)
{
    if (shouldRejectFitPoint(x[0])) {
        TF1::RejectPoint();
        return 0.0;
    }
    return par[4] * (1.0 - par[0] + par[0] *
        (1.0 + std::exp(-par[1] * x[0] / HBARC)) * KCoulomb(x, par)) *
        (1.0 + par[3] * x[0]);
}

Double_t FitGaussKC(Double_t* x, Double_t* par)
{
    if (shouldRejectFitPoint(x[0])) {
        TF1::RejectPoint();
        return 0.0;
    }
    Double_t parCor[2] = {2.0, par[1]};
    return par[4] * (1.0 - par[0] + par[0] *
        (1.0 + std::exp(-std::pow(par[1] * x[0] / HBARC, 2))) *
        KCoulomb(x, parCor)) * (1.0 + par[3] * x[0]);
}

Double_t FitLevyDR(Double_t* x, Double_t* par)
{
    if (shouldRejectFitPoint(x[0])) {
        TF1::RejectPoint();
        return 0.0;
    }
    return par[4] * (1.0 - par[0] + par[0] *
        (1.0 + std::exp(-std::pow(par[1] * x[0] / HBARC, par[2]))) *
        KCoulomb(x, par)) * (1.0 + par[3] * x[0]);
}

std::string findInputFileForBin(const char* inputDirName, double binLow, double binHigh)
{
    namespace fs = std::filesystem;

    fs::path inputDir(inputDirName);
    if (!fs::exists(inputDir) || !fs::is_directory(inputDir)) {
        std::cerr << "Error: input path is not a directory: " << inputDir << std::endl;
        return "";
    }

    const std::string expectedPrefix = TString::Format(
        "qlcms_eta-abs0.95_CENTHF_%.0f-%.0f_corrected_cent%.0fto%.0f-",
        binLow,
        binHigh,
        binLow,
        binHigh
    ).Data();

    std::vector<fs::path> matches;
    for (const auto& entry : fs::directory_iterator(inputDir)) {
        if (!entry.is_regular_file()) continue;
        if (entry.path().extension() != ".root") continue;

        const std::string fileName = entry.path().filename().string();
        if (fileName.rfind(expectedPrefix, 0) == 0) {
            matches.push_back(entry.path());
        }
    }

    if (matches.empty()) {
        std::cerr << "No ROOT file found for bin " << binLow << "-" << binHigh
                  << " with prefix " << expectedPrefix
                  << " in " << inputDir << std::endl;
        return "";
    }

    std::sort(matches.begin(), matches.end(), [](const fs::path& a, const fs::path& b) {
        return a.filename().string() > b.filename().string();
    });

    if (matches.size() > 1) {
        std::cout << "Multiple files matched bin " << binLow << "-" << binHigh
                  << "; using " << matches.front() << std::endl;
    }

    return matches.front().string();
}

std::string aggregateOnePassRange(
    const char* inputDirName,
    double binLow,
    double binHigh)
{
    namespace fs = std::filesystem;
    constexpr double sourceBinWidth = 10.0;

    if (binHigh <= binLow ||
        std::fmod(binHigh - binLow, sourceBinWidth) != 0.0) {
        std::cerr << "Cannot aggregate range " << binLow << "-" << binHigh
                  << ": it must contain complete 10 GeV source bins."
                  << std::endl;
        return "";
    }

    TH1D* signalSum = nullptr;
    TH1D* mixSum = nullptr;
    int filesAdded = 0;

    for (double sourceLow = binLow;
         sourceLow < binHigh;
         sourceLow += sourceBinWidth) {
        const double sourceHigh = sourceLow + sourceBinWidth;
        const std::string sourcePath = findInputFileForBin(
            inputDirName,
            sourceLow,
            sourceHigh);
        if (sourcePath.empty()) {
            delete signalSum;
            delete mixSum;
            return "";
        }

        TFile input(sourcePath.c_str(), "READ");
        TH1D* signal = dynamic_cast<TH1D*>(input.Get("hSigSS"));
        TH1D* mix = dynamic_cast<TH1D*>(input.Get("hMixSS"));
        if (!signal || !mix) {
            std::cerr << "Missing hSigSS or hMixSS in " << sourcePath
                      << std::endl;
            delete signalSum;
            delete mixSum;
            return "";
        }

        if (!signalSum) {
            signalSum = dynamic_cast<TH1D*>(signal->Clone("hSigSS"));
            mixSum = dynamic_cast<TH1D*>(mix->Clone("hMixSS"));
            signalSum->SetDirectory(nullptr);
            mixSum->SetDirectory(nullptr);
        } else {
            signalSum->Add(signal);
            mixSum->Add(mix);
        }
        ++filesAdded;
    }

    const int expectedFiles = static_cast<int>(
        std::lround((binHigh - binLow) / sourceBinWidth));
    if (!signalSum || !mixSum || filesAdded != expectedFiles) {
        std::cerr << "Expected " << expectedFiles << " source bins for "
                  << binLow << "-" << binHigh << ", but aggregated "
                  << filesAdded << std::endl;
        delete signalSum;
        delete mixSum;
        return "";
    }

    const fs::path outputDirectory =
        fs::path("./data/onepass_single_ratio/aggregated");
    fs::create_directories(outputDirectory);
    const fs::path outputPath = outputDirectory / TString::Format(
        "onepass_qlcms_CENTHF_%.0f-%.0f_corrected.root",
        binLow,
        binHigh).Data();

    TFile output(outputPath.string().c_str(), "RECREATE");
    signalSum->Write("hSigSS");
    mixSum->Write("hMixSS");
    output.Close();

    delete signalSum;
    delete mixSum;

    std::cout << "Aggregated " << filesAdded << " OnePass files into "
              << outputPath << std::endl;
    return outputPath.string();
}
}

StandaloneFitSummary singleRatioMixFitStandalone(const char* inputFileName, double bin_low, double bin_high)
{
    StandaloneFitSummary summary;
    summary.binLow = bin_low;
    summary.binHigh = bin_high;
    ROOT::Math::MinimizerOptions::SetDefaultMinimizer("Minuit2", "Migrad");
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    gStyle->SetPalette(kBlueRedYellow);

    const char* qmodename = "qlcms";
    const char* selectionVarName = "CENTHF";
    const double q1 = 6.82;
    const double q2 = 8.4;
    const double fitMin = 0.02;
    const double fitMax = 0.2;
    const double plotXMin = 0.0;
    const double plotXMax = 0.2;
    const double plotYMin = 0.8;
    const double plotYMax = 1.6;
    const int colors[4] = {kRed - 7, kYellow - 7, kGreen - 7, kBlue - 7};

    std::filesystem::create_directories("./data/correlation_ratios/");
    std::filesystem::create_directories("./data/fit_correlation/");
    std::filesystem::create_directories("./imgs/test/correlation_ratios/");
    std::filesystem::create_directories("./imgs/test/fit_correlation/");
    std::filesystem::create_directories("./imgs/test/norm_checks/");
    std::filesystem::create_directories("./imgs/onepass_single_ratio/ratios/");
    std::filesystem::create_directories("./imgs/onepass_single_ratio/fits/");

    time_t ttime = time(nullptr);
    tm date = *localtime(&ttime);
    char timestamp[64];
    std::snprintf(
        timestamp,
        sizeof(timestamp),
        "%04d-%02d-%02d-%02d-%02d-%02d",
        date.tm_year + 1900,
        date.tm_mon + 1,
        date.tm_mday,
        date.tm_hour,
        date.tm_min,
        date.tm_sec
    );

    TFile* inputFile = TFile::Open(inputFileName, "READ");
    if (!inputFile || inputFile->IsZombie()) {
        std::cerr << "Error: could not open input file: " << inputFileName << std::endl;
        delete inputFile;
        return summary;
    }

    TH1D* sigFromFile = dynamic_cast<TH1D*>(inputFile->Get("hSigSS"));
    TH1D* mixFromFile = dynamic_cast<TH1D*>(inputFile->Get("hMixSS"));
    if (!sigFromFile || !mixFromFile) {
        std::cerr << "Error: expected histograms hSigSS and hMixSS in " << inputFileName << std::endl;
        inputFile->Close();
        delete inputFile;
        return summary;
    }

    TH1D* q_sigHist_cor = dynamic_cast<TH1D*>(sigFromFile->Clone("hSigSS_clone"));
    TH1D* q_mixHist_cor = dynamic_cast<TH1D*>(mixFromFile->Clone("hMixSS_clone"));
    q_sigHist_cor->SetDirectory(nullptr);
    q_mixHist_cor->SetDirectory(nullptr);
    inputFile->Close();
    delete inputFile;

    if (q_sigHist_cor->GetNbinsX() != q_mixHist_cor->GetNbinsX()) {
        std::cerr << "Error: hSigSS and hMixSS have different binning." << std::endl;
        delete q_sigHist_cor;
        delete q_mixHist_cor;
        return summary;
    }

    TH1D* sigNorm = dynamic_cast<TH1D*>(q_sigHist_cor->Clone("hSigSS_normalized"));
    TH1D* mixNorm = dynamic_cast<TH1D*>(q_mixHist_cor->Clone("hMixSS_normalized"));
    sigNorm->SetDirectory(nullptr);
    mixNorm->SetDirectory(nullptr);

    int sigBin1 = std::max(sigNorm->GetXaxis()->FindBin(q1), 1);
    int sigBin2 = std::min(sigNorm->GetXaxis()->FindBin(q2), sigNorm->GetNbinsX());
    int mixBin1 = std::max(mixNorm->GetXaxis()->FindBin(q1), 1);
    int mixBin2 = std::min(mixNorm->GetXaxis()->FindBin(q2), mixNorm->GetNbinsX());
    double sigIntegral = sigNorm->Integral(sigBin1, sigBin2, "width");
    double mixIntegral = mixNorm->Integral(mixBin1, mixBin2, "width");
    std::cout << "hSigSS normalization integral: " << sigIntegral << std::endl;
    std::cout << "hMixSS normalization integral: " << mixIntegral << std::endl;
    if (sigIntegral > 0.0) sigNorm->Scale(1.0 / sigIntegral);
    if (mixIntegral > 0.0) mixNorm->Scale(1.0 / mixIntegral);

    TCanvas* cComp = new TCanvas("c_norm_check", "Normalization Comparison", 1200, 600);
    cComp->Divide(2, 1);
    cComp->cd(1);
    gPad->SetGrid();
    q_sigHist_cor->SetLineColor(kRed);
    q_mixHist_cor->SetLineColor(kBlue);
    q_sigHist_cor->SetTitle("Before Normalization (Raw)");
    q_sigHist_cor->Draw("HIST");
    q_mixHist_cor->Draw("HIST SAME");
    TLegend* legRaw = new TLegend(0.55, 0.75, 0.88, 0.88);
    legRaw->AddEntry(q_sigHist_cor, "Signal (Raw)", "l");
    legRaw->AddEntry(q_mixHist_cor, "Background (Raw)", "l");
    legRaw->Draw();
    cComp->cd(2);
    gPad->SetGrid();
    sigNorm->SetLineColor(kRed);
    mixNorm->SetLineColor(kBlue);
    sigNorm->SetTitle("After Normalization");
    sigNorm->Draw("HIST");
    mixNorm->Draw("HIST SAME");
    TLine* normLine1 = new TLine(q1, 0, q1, sigNorm->GetMaximum());
    TLine* normLine2 = new TLine(q2, 0, q2, sigNorm->GetMaximum());
    normLine1->SetLineStyle(2);
    normLine2->SetLineStyle(2);
    normLine1->Draw();
    normLine2->Draw();
    TLegend* legNorm = new TLegend(0.55, 0.75, 0.88, 0.88);
    legNorm->AddEntry(sigNorm, "Signal (Norm)", "l");
    legNorm->AddEntry(mixNorm, "Background (Norm)", "l");
    legNorm->Draw();
    cComp->Print(Form("./imgs/test/norm_checks/testMix-%s.png", timestamp));
    delete legRaw;
    delete legNorm;
    delete normLine1;
    delete normLine2;
    delete cComp;

    TH1D* singleRatio = dynamic_cast<TH1D*>(sigNorm->Clone("sr_cor"));
    singleRatio->SetDirectory(nullptr);
    singleRatio->Divide(mixNorm);
    delete sigNorm;
    delete mixNorm;

    TH1D* srPlot = dynamic_cast<TH1D*>(singleRatio->Clone("sr_cor"));
    srPlot->SetDirectory(nullptr);
    srPlot->SetTitle("; q_{LCMS} [GeV]; C_{2}(q_{LCMS}) = Sig/Mix");
    srPlot->SetMarkerStyle(20);
    srPlot->SetMarkerSize(0.8);
    srPlot->SetMarkerColor(kBlack);
    srPlot->SetLineColor(kBlack);
    srPlot->GetXaxis()->SetTitleOffset(1.25);
    srPlot->GetYaxis()->SetTitleOffset(1.45);
    srPlot->GetXaxis()->SetRangeUser(plotXMin, plotXMax);
    srPlot->GetYaxis()->SetRangeUser(plotYMin, plotYMax);

    TCanvas* cRatio = new TCanvas("c_single_ratio", "Single Ratio", 900, 900);
    cRatio->cd();
    srPlot->Draw("E1 PLC");
    TLegend* srLegend = new TLegend(0.6, 0.8, 0.88, 0.88);
    srLegend->AddEntry(srPlot, "Single Ratio (Sig/Mix)", "lep");
    srLegend->SetFillStyle(0);
    srLegend->SetBorderSize(0);
    srLegend->Draw();
    TLatex srLeft;
    srLeft.SetNDC();
    srLeft.SetTextFont(42);
    srLeft.SetTextSize(0.022);
    srLeft.DrawLatex(gPad->GetLeftMargin(), 1.0 - gPad->GetTopMargin() + 0.01,
                     "#bf{CMS} #it{Work in Progress}");
    TLatex srRight;
    srRight.SetNDC();
    srRight.SetTextFont(42);
    srRight.SetTextAlign(31);
    srRight.SetTextSize(0.018);
    srRight.DrawLatex(1.0 - gPad->GetRightMargin(), 1.0 - gPad->GetTopMargin() + 0.01,
                      "PbPb 2.76 TeV | Single Ratio");
    cRatio->Print(Form("./imgs/test/correlation_ratios/sr_cor_%s_%s_%.0f-%.0f-%s.png",
                       qmodename, selectionVarName, bin_low, bin_high, timestamp));
    cRatio->Print(Form("./imgs/test/correlation_ratios/sr_cor_%s_%s_%.0f-%.0f-%s.pdf",
                       qmodename, selectionVarName, bin_low, bin_high, timestamp));
    cRatio->Print(Form(
        "./imgs/onepass_single_ratio/ratios/onepass_single_ratio_CENTHF_%.0f-%.0f.png",
        bin_low,
        bin_high));
    cRatio->Print(Form(
        "./imgs/onepass_single_ratio/ratios/onepass_single_ratio_CENTHF_%.0f-%.0f.pdf",
        bin_low,
        bin_high));
    TFile srOut(
        Form("./data/correlation_ratios/sr_cor_%s_%s_%.0f-%.0f-%s.root",
             qmodename, selectionVarName, bin_low, bin_high, timestamp),
        "RECREATE"
    );
    srPlot->Write();
    srOut.Close();
    delete srLegend;
    delete cRatio;
    delete srPlot;

    std::vector<TF1*> srFits;
    std::vector<TFitResultPtr> srResults;
    std::vector<const char*> srNames = {
        "Exponential Fit",
        "Gaussian Fit",
        "Levy Fit"
    };
    TF1* fitExpKC = new TF1("fitExpKC_sr", FitExpKC, fitMin, fitMax, 5);
    fitExpKC->SetParNames("#lambda", "R (fm)", "dummy", "#epsilon", "Norm");
    fitExpKC->SetParameters(0.6, 4.0, 0.0, 0.0, 1.0);
    srResults.push_back(singleRatio->Fit(fitExpKC, "S Q R E M"));
    srFits.push_back(fitExpKC);
    TF1* fitGaussKC = new TF1("fitGaussKC_sr", FitGaussKC, fitMin, fitMax, 5);
    fitGaussKC->SetParNames("#lambda", "R (fm)", "dummy", "#epsilon", "Norm");
    fitGaussKC->SetParameters(0.6, 4.0, 0.0, 0.0, 1.0);
    srResults.push_back(singleRatio->Fit(fitGaussKC, "S Q R E M"));
    srFits.push_back(fitGaussKC);
    TF1* fitLevyDR = new TF1("fitLevyDR_sr", FitLevyDR, fitMin, fitMax, 5);
    fitLevyDR->SetParNames("#lambda", "R", "#alpha", "#epsilon", "Norm");
    fitLevyDR->SetParameters(0.6, 4.0, 1.5, 0.0, 1.0);
    srResults.push_back(singleRatio->Fit(fitLevyDR, "S Q R E M"));
    srFits.push_back(fitLevyDR);

    TH1D* srFitPlot = dynamic_cast<TH1D*>(singleRatio->Clone("sr_fit_hist"));
    srFitPlot->SetTitle("; q_{LCMS} [GeV]; C_{2}(q_{LCMS}) = Sig/Mix");
    srFitPlot->SetMarkerStyle(4);
    srFitPlot->SetMarkerSize(0.8);
    srFitPlot->SetMarkerColor(kBlack);
    srFitPlot->SetLineColor(kBlack);
    srFitPlot->GetXaxis()->SetRangeUser(plotXMin, plotXMax);
    srFitPlot->GetYaxis()->SetRangeUser(plotYMin, plotYMax);
    srFitPlot->GetXaxis()->SetLabelSize(0.040);
    srFitPlot->GetYaxis()->SetLabelSize(0.040);
    srFitPlot->GetXaxis()->SetTitleSize(0.050);
    srFitPlot->GetYaxis()->SetTitleSize(0.050);
    srFitPlot->GetXaxis()->SetTitleOffset(1.05);
    srFitPlot->GetYaxis()->SetTitleOffset(1.25);
    TCanvas* cSrFits = new TCanvas(
        "c_single_ratio_fits",
        "Single Ratio Fits",
        900,
        900);
    cSrFits->SetTopMargin(0.10);
    cSrFits->SetBottomMargin(0.13);
    cSrFits->SetLeftMargin(0.13);
    cSrFits->SetRightMargin(0.04);
    cSrFits->SetTicks(1, 1);
    srFitPlot->Draw("E1 P");
    TLine* srUnity = new TLine(plotXMin, 1.0, plotXMax, 1.0);
    srUnity->SetLineColor(kGray + 2);
    srUnity->SetLineStyle(kDashed);
    srUnity->SetLineWidth(2);
    srUnity->Draw("SAME");
    TLine* srResolution = new TLine(reject_range_max, plotYMin, reject_range_max, plotYMax);
    srResolution->SetLineColor(kRed + 1);
    srResolution->SetLineStyle(kDotted);
    srResolution->SetLineWidth(3);
    srResolution->Draw("SAME");
    TLegend* srFitLegend = new TLegend(0.43, 0.50, 0.91, 0.88);
    srFitLegend->SetTextFont(42);
    srFitLegend->SetTextSize(0.018);
    srFitLegend->SetBorderSize(0);
    srFitLegend->SetFillStyle(0);
    srFitLegend->SetMargin(0.16);
    srFitLegend->SetEntrySeparation(0.01);
    srFitLegend->AddEntry(srFitPlot, "Data", "lep");
    srFitLegend->AddEntry(srResolution, Form("q < %.2f GeV: poor resolution", reject_range_max), "l");
    for (size_t i = 0; i < srFits.size(); ++i) {
        srFits[i]->SetLineColor(colors[i]);
        srFits[i]->SetLineWidth(2);
        srFits[i]->Draw("SAME");
        srFitLegend->AddEntry(srFits[i], srNames[i], "l");
        if (i == 2) {
            srFitLegend->AddEntry((TObject*)nullptr,
                                  Form("#lambda=%.2f#pm%.2f, R=%.2f#pm%.2f fm, #alpha=%.2f#pm%.2f",
                                       srFits[i]->GetParameter(0),
                                       srFits[i]->GetParError(0),
                                       srFits[i]->GetParameter(1),
                                       srFits[i]->GetParError(1),
                                       srFits[i]->GetParameter(2),
                                       srFits[i]->GetParError(2)),
                                  "");
        } else {
            srFitLegend->AddEntry((TObject*)nullptr,
                                  Form("#lambda=%.2f#pm%.2f, R=%.2f#pm%.2f fm",
                                       srFits[i]->GetParameter(0),
                                       srFits[i]->GetParError(0),
                                       srFits[i]->GetParameter(1),
                                       srFits[i]->GetParError(1)),
                                  "");
        }
        srFitLegend->AddEntry((TObject*)nullptr,
                              Form("#chi^{2}/NDF=%.1f/%d, p=%.5f",
                                   srResults[i]->Chi2(),
                                   srResults[i]->Ndf(),
                                   srResults[i]->Prob()),
                              "");
    }
    srFitLegend->Draw();
    TLatex srFitHeader;
    srFitHeader.SetNDC();
    srFitHeader.SetTextFont(42);
    srFitHeader.SetTextSize(0.032);
    srFitHeader.DrawLatex(gPad->GetLeftMargin(), 1.0 - gPad->GetTopMargin() + 0.01,
                          "#bf{CMS} #it{Work in Progress}");
    TLatex srFitHeaderRight;
    srFitHeaderRight.SetNDC();
    srFitHeaderRight.SetTextFont(42);
    srFitHeaderRight.SetTextAlign(31);
    srFitHeaderRight.SetTextSize(0.023);
    srFitHeaderRight.DrawLatex(1.0 - gPad->GetRightMargin(), 1.0 - gPad->GetTopMargin() + 0.01,
                               Form("PbPb 2.76 TeV | %s: %.0f-%.0f",
                                    selectionVarName, bin_low, bin_high));
    cSrFits->Print(Form("./imgs/test/fit_correlation/fit_%s_%s_%.0f-%.0f-%s.png",
                        qmodename, selectionVarName, bin_low, bin_high, timestamp));
    cSrFits->Print(Form("./imgs/test/fit_correlation/fit_%s_%s_%.0f-%.0f-%s.pdf",
                        qmodename, selectionVarName, bin_low, bin_high, timestamp));
    cSrFits->Print(Form(
        "./imgs/onepass_single_ratio/fits/onepass_single_ratio_fits_CENTHF_%.0f-%.0f.png",
        bin_low,
        bin_high));
    cSrFits->Print(Form(
        "./imgs/onepass_single_ratio/fits/onepass_single_ratio_fits_CENTHF_%.0f-%.0f.pdf",
        bin_low,
        bin_high));
    TFile srFitOut(
        Form("./data/fit_correlation/fit_%s_%s_%.0f-%.0f-%s.root",
             qmodename, selectionVarName, bin_low, bin_high, timestamp),
        "RECREATE"
    );
    srFitPlot->Write("histClone");
    srFitOut.Close();
    delete srFitLegend;
    delete srResolution;
    delete srUnity;
    delete cSrFits;
    delete srFitPlot;

    TF1* srLevySummaryFit = srFits[2];
    summary.ok = true;
    summary.srLambda = srLevySummaryFit->GetParameter(0);
    summary.srLambdaErr = srLevySummaryFit->GetParError(0);
    summary.srR = srLevySummaryFit->GetParameter(1);
    summary.srRErr = srLevySummaryFit->GetParError(1);
    summary.srAlpha = srLevySummaryFit->GetParameter(2);
    summary.srAlphaErr = srLevySummaryFit->GetParError(2);

    std::cout << "[FIT] " << selectionVarName << " " << bin_low << "-" << bin_high
              << " | status(exp,gauss,levy)="
              << static_cast<int>(srResults[0]) << ","
              << static_cast<int>(srResults[1]) << ","
              << static_cast<int>(srResults[2])
              << " | Levy: R=" << summary.srR
              << " lambda=" << summary.srLambda
              << " alpha=" << summary.srAlpha
              << " p=" << srResults[2]->Prob()
              << std::endl;

    for (TF1* fit : srFits) delete fit;
    delete q_sigHist_cor;
    delete q_mixHist_cor;
    delete singleRatio;
    return summary;
}

void saveStandaloneParameterSummaryPlots(const std::vector<StandaloneFitSummary>& summaries,
                                         const char* timestamp)
{
    if (summaries.empty()) {
        std::cout << "No successful bins; skipping parameter summary plots." << std::endl;
        return;
    }

    std::filesystem::create_directories("./imgs/test/resultPlots/");
    std::filesystem::create_directories("./data/resultPlots/");
    std::filesystem::create_directories("./imgs/onepass_single_ratio/parameters/");
    std::filesystem::create_directories("./data/onepass_single_ratio/");

    const int n = static_cast<int>(summaries.size());
    std::vector<double> x(n), xErr(n, 0.0);
    std::vector<double> srR(n), srRErr(n), srLambda(n), srLambdaErr(n), srAlpha(n), srAlphaErr(n);

    for (int i = 0; i < n; ++i) {
        const StandaloneFitSummary& s = summaries[i];
        x[i] = 0.5 * (s.binLow + s.binHigh);
        srR[i] = s.srR;
        srRErr[i] = s.srRErr;
        srLambda[i] = s.srLambda;
        srLambdaErr[i] = s.srLambdaErr;
        srAlpha[i] = s.srAlpha;
        srAlphaErr[i] = s.srAlphaErr;
    }

    TGraphErrors* grSrR = new TGraphErrors(n, x.data(), srR.data(), xErr.data(), srRErr.data());
    TGraphErrors* grSrLambda = new TGraphErrors(n, x.data(), srLambda.data(), xErr.data(), srLambdaErr.data());
    TGraphErrors* grSrAlpha = new TGraphErrors(n, x.data(), srAlpha.data(), xErr.data(), srAlphaErr.data());

    grSrR->SetName("gr_sr_R");
    grSrLambda->SetName("gr_sr_lambda");
    grSrAlpha->SetName("gr_sr_alpha");

    auto styleGraph = [](TGraphErrors* graph, int color, int markerStyle) {
        graph->SetMarkerStyle(markerStyle);
        graph->SetMarkerSize(1.1);
        graph->SetMarkerColor(color);
        graph->SetLineColor(color);
        graph->SetLineWidth(2);
    };

    styleGraph(grSrR, kGreen + 2, 22);
    styleGraph(grSrLambda, kGreen + 2, 22);
    styleGraph(grSrAlpha, kGreen + 2, 22);

    auto setupFrame = [&](const char* name, const char* yTitle, double yMin, double yMax) {
        TH1F* frame = new TH1F(
            name,
            "",
            100,
            summaries.front().binLow,
            summaries.back().binHigh);
        frame->SetStats(0);
        frame->GetXaxis()->SetTitle("#Sigma E_{T}(HF) [GeV]");
        frame->GetYaxis()->SetTitle(yTitle);
        frame->GetYaxis()->SetRangeUser(yMin, yMax);
        frame->GetXaxis()->SetLabelSize(0.040);
        frame->GetYaxis()->SetLabelSize(0.040);
        frame->GetXaxis()->SetTitleSize(0.050);
        frame->GetYaxis()->SetTitleSize(0.050);
        frame->GetXaxis()->SetTitleOffset(1.05);
        frame->GetYaxis()->SetTitleOffset(1.25);
        return frame;
    };

    auto drawHeaders = [](const char* rightText) {
        TLatex left;
        left.SetNDC();
        left.SetTextFont(42);
        left.SetTextSize(0.032);
        left.DrawLatex(gPad->GetLeftMargin(), 1.0 - gPad->GetTopMargin() + 0.01,
                       "#bf{CMS} #it{Work in Progress}");
        TLatex right;
        right.SetNDC();
        right.SetTextFont(42);
        right.SetTextAlign(31);
        right.SetTextSize(0.023);
        right.DrawLatex(1.0 - gPad->GetRightMargin(), 1.0 - gPad->GetTopMargin() + 0.01,
                        rightText);
    };

    auto drawGraph = [&](TCanvas* canvas,
                         TH1F* frame,
                         TGraphErrors* graph,
                         const char* headerTitle,
                         const char* legendTitle) {
        canvas->cd();
        canvas->SetTopMargin(0.10);
        canvas->SetBottomMargin(0.13);
        canvas->SetLeftMargin(0.13);
        frame->Draw();
        graph->Draw("LP SAME");

        TLegend* legend = new TLegend(0.64, 0.78, 0.90, 0.88);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextFont(42);
        legend->SetTextSize(0.026);
        legend->AddEntry(graph, legendTitle, "lp");
        legend->Draw();
        drawHeaders(headerTitle);
    };

    TH1F* frameSrR = setupFrame("frame_sr_R", "R [fm]", 0.0, 10.0);
    TH1F* frameSrLambda = setupFrame("frame_sr_lambda", "#lambda", 0.0, 1.2);
    TH1F* frameSrAlpha = setupFrame("frame_sr_alpha", "#alpha", 0.0, 3.0);

    TCanvas* cSrR = new TCanvas("c_summary_sr_R", "Single Ratio R", 900, 900);
    TCanvas* cSrLambda = new TCanvas("c_summary_sr_lambda", "Single Ratio Lambda", 900, 900);
    TCanvas* cSrAlpha = new TCanvas("c_summary_sr_alpha", "Single Ratio Alpha", 900, 900);

    drawGraph(cSrR, frameSrR, grSrR, "PbPb 2.76 TeV | Single Ratio | Levy Fit", "SR Levy");
    drawGraph(cSrLambda, frameSrLambda, grSrLambda, "PbPb 2.76 TeV | Single Ratio | Levy Fit", "SR Levy");
    drawGraph(cSrAlpha, frameSrAlpha, grSrAlpha, "PbPb 2.76 TeV | Single Ratio | Levy Fit", "SR Levy");

    cSrR->Print(Form("./imgs/test/resultPlots/standalone_sr_R_%s.png", timestamp));
    cSrLambda->Print(Form("./imgs/test/resultPlots/standalone_sr_lambda_%s.png", timestamp));
    cSrAlpha->Print(Form("./imgs/test/resultPlots/standalone_sr_alpha_%s.png", timestamp));
    cSrR->Print(Form("./imgs/test/resultPlots/standalone_sr_R_%s.pdf", timestamp));
    cSrLambda->Print(Form("./imgs/test/resultPlots/standalone_sr_lambda_%s.pdf", timestamp));
    cSrAlpha->Print(Form("./imgs/test/resultPlots/standalone_sr_alpha_%s.pdf", timestamp));
    cSrR->Print("./imgs/onepass_single_ratio/parameters/onepass_single_ratio_R.png");
    cSrLambda->Print("./imgs/onepass_single_ratio/parameters/onepass_single_ratio_lambda.png");
    cSrAlpha->Print("./imgs/onepass_single_ratio/parameters/onepass_single_ratio_alpha.png");
    cSrR->Print("./imgs/onepass_single_ratio/parameters/onepass_single_ratio_R.pdf");
    cSrLambda->Print("./imgs/onepass_single_ratio/parameters/onepass_single_ratio_lambda.pdf");
    cSrAlpha->Print("./imgs/onepass_single_ratio/parameters/onepass_single_ratio_alpha.pdf");

    TCanvas* cCombined = new TCanvas(
        "c_summary_sr_parameters",
        "OnePass single-ratio Levy parameters",
        1800,
        650);
    cCombined->Divide(3, 1, 0.002, 0.002);
    TH1F* combinedFrames[3] = {frameSrR, frameSrLambda, frameSrAlpha};
    TGraphErrors* combinedGraphs[3] = {grSrR, grSrLambda, grSrAlpha};
    const char* combinedHeaders[3] = {
        "PbPb 2.76 TeV | OnePass SR | R",
        "PbPb 2.76 TeV | OnePass SR | #lambda",
        "PbPb 2.76 TeV | OnePass SR | #alpha"
    };
    for (int pad = 0; pad < 3; ++pad) {
        cCombined->cd(pad + 1);
        gPad->SetTopMargin(0.11);
        gPad->SetBottomMargin(0.14);
        gPad->SetLeftMargin(0.15);
        gPad->SetRightMargin(0.04);
        gPad->SetTicks(1, 1);
        combinedFrames[pad]->Draw();
        combinedGraphs[pad]->Draw("LP SAME");
        drawHeaders(combinedHeaders[pad]);
        gPad->RedrawAxis();
    }
    cCombined->Print(Form(
        "./imgs/test/resultPlots/standalone_sr_parameters_%s.png",
        timestamp));
    cCombined->Print(Form(
        "./imgs/test/resultPlots/standalone_sr_parameters_%s.pdf",
        timestamp));
    cCombined->Print(
        "./imgs/onepass_single_ratio/parameters/onepass_single_ratio_parameters.png");
    cCombined->Print(
        "./imgs/onepass_single_ratio/parameters/onepass_single_ratio_parameters.pdf");

    TFile outFile(Form("./data/resultPlots/standalone_single_ratio_parameter_summary_%s.root", timestamp), "RECREATE");
    for (TH1F* frame : {frameSrR, frameSrLambda, frameSrAlpha}) {
        frame->Write();
    }
    for (TGraphErrors* graph : {grSrR, grSrLambda, grSrAlpha}) {
        graph->Write();
    }
    outFile.Close();

    TFile stableOutFile(
        "./data/onepass_single_ratio/onepass_single_ratio_parameter_summary.root",
        "RECREATE");
    for (TH1F* frame : {frameSrR, frameSrLambda, frameSrAlpha}) {
        frame->Write();
    }
    for (TGraphErrors* graph : {grSrR, grSrLambda, grSrAlpha}) {
        graph->Write();
    }
    stableOutFile.Close();

    std::cout << "Saved standalone parameter summary plots to ./imgs/test/resultPlots/" << std::endl;
    std::cout << "Saved standalone parameter summary ROOT file to ./data/resultPlots/" << std::endl;

    delete cSrR;
    delete cSrLambda;
    delete cSrAlpha;
    delete cCombined;
    delete frameSrR;
    delete frameSrLambda;
    delete frameSrAlpha;
    delete grSrR;
    delete grSrLambda;
    delete grSrAlpha;
}

// to compile:
// g++ -std=c++17 -pthread singleRatioMixFitStandalone.cpp   -o singleRatioMixFitStandalone   $(root-config --cflags --libs)
// to run:
// ./singleRatioMixFitStandalone <input_dir> <hfsum_start> <hfsum_stop> <hfsum_step>
// example:
// ./singleRatioMixFitStandalone ./data/signal_mix_one_pass_parallel/<run> 3200 3800 10
int main(int argc, char** argv)
{
    if (argc != 5) {
        std::cerr << "Usage: " << argv[0] << " <input_dir> <hfsum_start> <hfsum_stop> <hfsum_step>\n";
        std::cerr << "Example: " << argv[0]
                  << " ./data/signal_mix_one_pass_parallel/<run> 3200 3800 10\n";
        return 1;
    }

    const char* inputDirName = argv[1];
    const double hfsumStart = std::stod(argv[2]);
    const double hfsumStop = std::stod(argv[3]);
    const double hfsumStep = std::stod(argv[4]);

    if (hfsumStep <= 0.0) {
        std::cerr << "Error: <hfsum_step> must be greater than zero.\n";
        return 1;
    }

    if (hfsumStart >= hfsumStop) {
        std::cerr << "Error: <hfsum_start> must be smaller than <hfsum_stop>.\n";
        return 1;
    }

    std::vector<StandaloneFitSummary> summaries;

    for (double binLow = hfsumStart; binLow < hfsumStop; binLow += hfsumStep) {
        const double binHigh = binLow + hfsumStep;
        if (binHigh > hfsumStop) {
            std::cerr << "Skipping partial bin " << binLow << "-" << binHigh
                      << " because it exceeds the requested stop value "
                      << hfsumStop << ".\n";
            break;
        }

        std::cout << "\n=== Processing HFSUM bin "
                  << binLow << "-" << binHigh << " ===\n";

        const std::string inputFileName = aggregateOnePassRange(
            inputDirName,
            binLow,
            binHigh);
        if (inputFileName.empty()) {
            continue;
        }

        std::cout << "Using input file: " << inputFileName << std::endl;
        StandaloneFitSummary summary = singleRatioMixFitStandalone(inputFileName.c_str(), binLow, binHigh);
        if (summary.ok) {
            summaries.push_back(summary);
        }
    }

    time_t summaryTime = time(nullptr);
    tm summaryDate = *localtime(&summaryTime);
    char summaryTimestamp[64];
    std::snprintf(
        summaryTimestamp,
        sizeof(summaryTimestamp),
        "%04d-%02d-%02d-%02d-%02d-%02d",
        summaryDate.tm_year + 1900,
        summaryDate.tm_mon + 1,
        summaryDate.tm_mday,
        summaryDate.tm_hour,
        summaryDate.tm_min,
        summaryDate.tm_sec
    );
    saveStandaloneParameterSummaryPlots(summaries, summaryTimestamp);

    return 0;
}
