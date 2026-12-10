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
bool background_reject_range_enabled = true;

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
    double drLambda = 0.0;
    double drLambdaErr = 0.0;
    double drR = 0.0;
    double drRErr = 0.0;
    double drAlpha = 0.0;
    double drAlphaErr = 0.0;
};

Double_t KGamow(Double_t* x, Double_t* par)
{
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

Double_t FitBG(Double_t* x, Double_t* par)
{
    if (background_reject_range_enabled && shouldRejectFitPoint(x[0])) {
        TF1::RejectPoint();
        return 0.0;
    }
    return par[0] *
        (1.0 + par[1] * std::exp(-std::pow(par[2] * x[0] / HBARC, 2))) *
        (1.0 - par[3] * std::exp(-std::pow(par[4] * x[0] / HBARC, 2)));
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
        "qlcms_eta-abs0.95_CENTHF_%.0f-%.0f_cent%.0fto%.0f-",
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
}

StandaloneFitSummary doubleRatioMixFitStandalone(const char* inputFileName, double bin_low, double bin_high)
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
    const double fitMinBG = 0.16;
    const double plotXMin = 0.0;
    const double plotXMax = 0.5;
    const double plotYMin = 0.9;
    const double plotYMax = 2.1;
    const int colors[4] = {kRed - 7, kYellow - 7, kGreen - 7, kBlue - 7};

    std::filesystem::create_directories("./data/correlation_ratios/");
    std::filesystem::create_directories("./data/fit_correlation/");
    std::filesystem::create_directories("./imgs/test/correlation_ratios/");
    std::filesystem::create_directories("./imgs/test/fit_correlation/");
    std::filesystem::create_directories("./imgs/test/norm_checks/");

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
        "Double Ratio Levy Fit"
    };
    TF1* fitExpKC = new TF1("fitExpKC_sr", FitExpKC, fitMin, fitMax, 5);
    fitExpKC->SetParNames("#lambda", "R (fm)", "dummy", "#epsilon", "Norm");
    fitExpKC->SetParameters(0.6, 4.0, 0.0, 0.0, 1.0);
    srResults.push_back(singleRatio->Fit(fitExpKC, "S R E M"));
    srFits.push_back(fitExpKC);
    TF1* fitGaussKC = new TF1("fitGaussKC_sr", FitGaussKC, fitMin, fitMax, 5);
    fitGaussKC->SetParNames("#lambda", "R (fm)", "dummy", "#epsilon", "Norm");
    fitGaussKC->SetParameters(0.6, 4.0, 0.0, 0.0, 1.0);
    srResults.push_back(singleRatio->Fit(fitGaussKC, "S R E M"));
    srFits.push_back(fitGaussKC);
    TF1* fitLevyDR = new TF1("fitLevyDR_sr", FitLevyDR, fitMin, fitMax, 5);
    fitLevyDR->SetParNames("#lambda", "R", "#alpha", "#epsilon", "Norm");
    fitLevyDR->SetParameters(0.6, 4.0, 1.5, 0.0, 1.0);
    srResults.push_back(singleRatio->Fit(fitLevyDR, "S R E M"));
    srFits.push_back(fitLevyDR);

    const double bgEvalMin = plotXMin;
    const double bgEvalMax = singleRatio->GetXaxis()->GetXmax();
    TF1* bgFit = new TF1("fitBG", FitBG, fitMinBG, bgEvalMax, 5);
    bgFit->SetParNames("Norm", "#alpha_{1}", "R_{1}", "#alpha_{2}", "R_{2}");
    bgFit->SetParameters(1.0, 0.1, 2.0, 0.1, 2.0);
    background_reject_range_enabled = true;
    TFitResultPtr bgResult = singleRatio->Fit(bgFit, "S R M");
    background_reject_range_enabled = false;
    TF1* bgFitInRange = dynamic_cast<TF1*>(bgFit->Clone("fitBG_in_range"));
    bgFitInRange->SetRange(fitMinBG, bgEvalMax);
    bgFitInRange->SetNpx(1000);
    bgFit->SetRange(bgEvalMin, bgEvalMax);
    bgFit->SetNpx(1000);

    TH1D* srFitPlot = dynamic_cast<TH1D*>(singleRatio->Clone("sr_fit_hist"));
    srFitPlot->SetTitle("; q_{LCMS} [GeV]; C_{2}(q_{LCMS}) = Sig/Mix");
    srFitPlot->SetMarkerStyle(4);
    srFitPlot->SetMarkerColor(kBlack);
    srFitPlot->GetXaxis()->SetRangeUser(plotXMin, plotXMax);
    srFitPlot->GetYaxis()->SetRangeUser(plotYMin, plotYMax);
    TCanvas* cSrFits = new TCanvas("c_single_ratio_fits", "Single Ratio Fits", 900, 900);
    cSrFits->SetLeftMargin(0.12);
    cSrFits->SetBottomMargin(0.12);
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
    TLegend* srFitLegend = new TLegend(0.55, 0.40, 0.88, 0.88);
    srFitLegend->SetTextFont(42);
    srFitLegend->SetTextSize(0.022);
    srFitLegend->SetBorderSize(0);
    srFitLegend->SetFillStyle(0);
    srFitLegend->AddEntry(srFitPlot, "Data", "lep");
    srFitLegend->AddEntry(srResolution, Form("q < %.2f GeV: poor resolution", reject_range_max), "l");
    for (size_t i = 0; i < srFits.size(); ++i) {
        srFits[i]->SetLineColor(colors[i]);
        srFits[i]->SetLineWidth(2);
        srFits[i]->Draw("SAME");
        srFitLegend->AddEntry(srFits[i], srNames[i], "l");
        srFitLegend->AddEntry((TObject*)nullptr,
                              Form(" #lambda = %.2f #pm %.2f", srFits[i]->GetParameter(0), srFits[i]->GetParError(0)),
                              "");
        srFitLegend->AddEntry((TObject*)nullptr,
                              Form(" R = %.2f #pm %.2f fm", srFits[i]->GetParameter(1), srFits[i]->GetParError(1)),
                              "");
        if (i == 2) {
            srFitLegend->AddEntry((TObject*)nullptr,
                                  Form(" #alpha = %.2f #pm %.2f", srFits[i]->GetParameter(2), srFits[i]->GetParError(2)),
                                  "");
        }
        srFitLegend->AddEntry((TObject*)nullptr,
                              Form("#chi^{2}/NDF = %.1f / %d", srResults[i]->Chi2(), srResults[i]->Ndf()),
                              "");
        srFitLegend->AddEntry((TObject*)nullptr,
                              Form("p-value = %.5f", srResults[i]->Prob()),
                              "");
        srFitLegend->AddEntry((TObject*)nullptr, " ", "");
    }
    bgFit->SetLineColor(kMagenta + 2);
    bgFit->SetLineStyle(kDashed);
    bgFit->SetLineWidth(3);
    bgFit->Draw("SAME");
    srFitLegend->AddEntry(bgFit, "Background Fit", "l");
    srFitLegend->AddEntry((TObject*)nullptr,
                          Form("#chi^{2}/NDF = %.1f / %d", bgResult->Chi2(), bgResult->Ndf()),
                          "");
    srFitLegend->AddEntry((TObject*)nullptr, Form("p-value = %.5f", bgResult->Prob()), "");
    srFitLegend->Draw();
    TLatex srFitHeader;
    srFitHeader.SetNDC();
    srFitHeader.SetTextFont(42);
    srFitHeader.SetTextSize(0.022);
    srFitHeader.DrawLatex(gPad->GetLeftMargin(), 1.0 - gPad->GetTopMargin() + 0.01,
                          "#bf{CMS} #it{Work in Progress}");
    TLatex srFitHeaderRight;
    srFitHeaderRight.SetNDC();
    srFitHeaderRight.SetTextFont(42);
    srFitHeaderRight.SetTextAlign(31);
    srFitHeaderRight.SetTextSize(0.018);
    srFitHeaderRight.DrawLatex(1.0 - gPad->GetRightMargin(), 1.0 - gPad->GetTopMargin() + 0.01,
                               Form("PbPb 2.76 TeV | Single Ratio | %s: %.0f-%.0f",
                                    selectionVarName, bin_low, bin_high));
    cSrFits->Print(Form("./imgs/test/fit_correlation/fit_%s_%s_%.0f-%.0f-%s.png",
                        qmodename, selectionVarName, bin_low, bin_high, timestamp));
    cSrFits->Print(Form("./imgs/test/fit_correlation/fit_%s_%s_%.0f-%.0f-%s.pdf",
                        qmodename, selectionVarName, bin_low, bin_high, timestamp));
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

    TH1D* bgFitPlot = dynamic_cast<TH1D*>(singleRatio->Clone("sr_bg_fit_hist"));
    bgFitPlot->SetTitle("; q_{LCMS} [GeV]; C_{2}(q_{LCMS}) = Sig/Mix");
    bgFitPlot->SetMarkerStyle(4);
    bgFitPlot->SetMarkerColor(kRed + 1);
    bgFitPlot->SetLineColor(kRed + 1);
    bgFitPlot->GetXaxis()->SetRangeUser(plotXMin, plotXMax);
    bgFitPlot->GetYaxis()->SetRangeUser(plotYMin, plotYMax);
    TCanvas* cBgFit = new TCanvas("c_single_ratio_bg_fit", "Single Ratio Background Fit", 900, 900);
    cBgFit->SetLeftMargin(0.12);
    cBgFit->SetBottomMargin(0.12);
    bgFitPlot->Draw("E1 P");
    TLine* bgUnity = new TLine(plotXMin, 1.0, plotXMax, 1.0);
    bgUnity->SetLineColor(kGray + 2);
    bgUnity->SetLineStyle(kDashed);
    bgUnity->SetLineWidth(2);
    bgUnity->Draw("SAME");
    bgFitInRange->SetLineColor(kBlue + 1);
    bgFitInRange->SetLineStyle(kSolid);
    bgFitInRange->SetLineWidth(3);
    bgFitInRange->Draw("SAME");
    bgFit->SetLineColor(kMagenta + 2);
    bgFit->SetLineStyle(kDashed);
    bgFit->SetLineWidth(3);
    bgFit->Draw("SAME");
    TLegend* bgLegend = new TLegend(0.55, 0.40, 0.88, 0.88);
    bgLegend->SetTextFont(42);
    bgLegend->SetTextSize(0.022);
    bgLegend->SetBorderSize(0);
    bgLegend->SetFillStyle(0);
    bgLegend->AddEntry(bgFitPlot, "Data", "lep");
    bgLegend->AddEntry(bgFitInRange, "Background Fit (fit range)", "l");
    bgLegend->AddEntry(bgFit, "Background Fit (extrapolated)", "l");
    bgLegend->AddEntry((TObject*)nullptr,
                       Form(" Norm = %.3f #pm %.3f", bgFit->GetParameter(0), bgFit->GetParError(0)),
                       "");
    bgLegend->AddEntry((TObject*)nullptr,
                       Form(" #alpha_{1} = %.3f #pm %.3f", bgFit->GetParameter(1), bgFit->GetParError(1)),
                       "");
    bgLegend->AddEntry((TObject*)nullptr,
                       Form(" R_{1} = %.3f #pm %.3f", bgFit->GetParameter(2), bgFit->GetParError(2)),
                       "");
    bgLegend->AddEntry((TObject*)nullptr,
                       Form(" #alpha_{2} = %.3f #pm %.3f", bgFit->GetParameter(3), bgFit->GetParError(3)),
                       "");
    bgLegend->AddEntry((TObject*)nullptr,
                       Form(" R_{2} = %.3f #pm %.3f", bgFit->GetParameter(4), bgFit->GetParError(4)),
                       "");
    bgLegend->AddEntry((TObject*)nullptr,
                       Form("#chi^{2}/NDF = %.1f / %d", bgResult->Chi2(), bgResult->Ndf()),
                       "");
    bgLegend->AddEntry((TObject*)nullptr, Form("p-value = %.5f", bgResult->Prob()), "");
    bgLegend->Draw();
    TLatex bgHeader;
    bgHeader.SetNDC();
    bgHeader.SetTextFont(42);
    bgHeader.SetTextSize(0.022);
    bgHeader.DrawLatex(gPad->GetLeftMargin(), 1.0 - gPad->GetTopMargin() + 0.01,
                       "#bf{CMS} #it{Work in Progress}");
    TLatex bgHeaderRight;
    bgHeaderRight.SetNDC();
    bgHeaderRight.SetTextFont(42);
    bgHeaderRight.SetTextAlign(31);
    bgHeaderRight.SetTextSize(0.018);
    bgHeaderRight.DrawLatex(1.0 - gPad->GetRightMargin(), 1.0 - gPad->GetTopMargin() + 0.01,
                            Form("PbPb 2.76 TeV | Single Ratio | %s: %.0f-%.0f",
                                 selectionVarName, bin_low, bin_high));
    cBgFit->Print(Form("./imgs/test/fit_correlation/fit_bg_%s_%s_%.0f-%.0f-%s.png",
                       qmodename, selectionVarName, bin_low, bin_high, timestamp));
    cBgFit->Print(Form("./imgs/test/fit_correlation/fit_bg_%s_%s_%.0f-%.0f-%s.pdf",
                       qmodename, selectionVarName, bin_low, bin_high, timestamp));
    delete bgLegend;
    delete bgUnity;
    delete cBgFit;
    delete bgFitPlot;

    TH1D* doubleRatio = dynamic_cast<TH1D*>(singleRatio->Clone("dr_cor"));
    doubleRatio->SetDirectory(nullptr);
    doubleRatio->Divide(bgFit);

    TH1D* drPlot = dynamic_cast<TH1D*>(doubleRatio->Clone("dr_cor"));
    drPlot->SetDirectory(nullptr);
    drPlot->SetTitle("; q_{LCMS} [GeV]; C_{2}(q_{LCMS}) = Data/Fit");
    drPlot->SetMarkerStyle(20);
    drPlot->SetMarkerSize(0.8);
    drPlot->SetMarkerColor(kBlack);
    drPlot->SetLineColor(kBlack);
    drPlot->GetXaxis()->SetTitleOffset(1.25);
    drPlot->GetYaxis()->SetTitleOffset(1.45);
    drPlot->GetXaxis()->SetRangeUser(plotXMin, plotXMax);
    drPlot->GetYaxis()->SetRangeUser(plotYMin, plotYMax);
    TCanvas* cDoubleRatio = new TCanvas("c_double_ratio", "Double Ratio", 900, 900);
    cDoubleRatio->cd();
    drPlot->Draw("E1 PLC");
    TLegend* drLegend = new TLegend(0.6, 0.8, 0.88, 0.88);
    drLegend->AddEntry(drPlot, "Double Ratio (Data/Fit)", "lep");
    drLegend->SetFillStyle(0);
    drLegend->SetBorderSize(0);
    drLegend->Draw();
    TLatex drLeft;
    drLeft.SetNDC();
    drLeft.SetTextFont(42);
    drLeft.SetTextSize(0.022);
    drLeft.DrawLatex(gPad->GetLeftMargin(), 1.0 - gPad->GetTopMargin() + 0.01,
                     "#bf{CMS} #it{Work in Progress}");
    TLatex drRight;
    drRight.SetNDC();
    drRight.SetTextFont(42);
    drRight.SetTextAlign(31);
    drRight.SetTextSize(0.018);
    drRight.DrawLatex(1.0 - gPad->GetRightMargin(), 1.0 - gPad->GetTopMargin() + 0.01,
                      "PbPb 2.76 TeV | Double Ratio");
    cDoubleRatio->Print(Form("./imgs/test/correlation_ratios/dr_cor_%s_%s_%.0f-%.0f-%s.png",
                             qmodename, selectionVarName, bin_low, bin_high, timestamp));
    cDoubleRatio->Print(Form("./imgs/test/correlation_ratios/dr_cor_%s_%s_%.0f-%.0f-%s.pdf",
                             qmodename, selectionVarName, bin_low, bin_high, timestamp));
    TFile drOut(
        Form("./data/correlation_ratios/dr_cor_%s_%s_%.0f-%.0f-%s.root",
             qmodename, selectionVarName, bin_low, bin_high, timestamp),
        "RECREATE"
    );
    drPlot->Write();
    drOut.Close();
    delete drLegend;
    delete cDoubleRatio;
    delete drPlot;

    std::vector<TF1*> drFits;
    std::vector<TFitResultPtr> drResults;
    TF1* drFitExpKC = new TF1("fitExpKC_dr", FitExpKC, fitMin, fitMax, 5);
    drFitExpKC->SetParNames("#lambda", "R (fm)", "dummy", "#epsilon", "Norm");
    drFitExpKC->SetParameters(0.6, 4.0, 0.0, 0.0, 1.0);
    drResults.push_back(doubleRatio->Fit(drFitExpKC, "S R E M"));
    drFits.push_back(drFitExpKC);
    TF1* drFitGaussKC = new TF1("fitGaussKC_dr", FitGaussKC, fitMin, fitMax, 5);
    drFitGaussKC->SetParNames("#lambda", "R (fm)", "dummy", "#epsilon", "Norm");
    drFitGaussKC->SetParameters(0.6, 4.0, 0.0, 0.0, 1.0);
    drResults.push_back(doubleRatio->Fit(drFitGaussKC, "S R E M"));
    drFits.push_back(drFitGaussKC);
    TF1* drFitLevyDR = new TF1("fitLevyDR_dr", FitLevyDR, fitMin, fitMax, 5);
    drFitLevyDR->SetParNames("#lambda", "R", "#alpha", "#epsilon", "Norm");
    drFitLevyDR->SetParameters(0.6, 4.0, 1.5, 0.0, 1.0);
    drResults.push_back(doubleRatio->Fit(drFitLevyDR, "S R E M"));
    drFits.push_back(drFitLevyDR);

    TH1D* drFitPlot = dynamic_cast<TH1D*>(doubleRatio->Clone("dr_fit_hist"));
    drFitPlot->SetTitle("; q_{LCMS} [GeV]; C_{2}(q_{LCMS}) = Data/Fit");
    drFitPlot->SetMarkerStyle(4);
    drFitPlot->SetMarkerColor(kBlack);
    drFitPlot->GetXaxis()->SetRangeUser(plotXMin, plotXMax);
    drFitPlot->GetYaxis()->SetRangeUser(plotYMin, plotYMax);
    TCanvas* cDrFits = new TCanvas("c_double_ratio_fits", "Double Ratio Fits", 900, 900);
    cDrFits->SetLeftMargin(0.12);
    cDrFits->SetBottomMargin(0.12);
    drFitPlot->Draw("E1 P");
    TLine* drUnity = new TLine(plotXMin, 1.0, plotXMax, 1.0);
    drUnity->SetLineColor(kGray + 2);
    drUnity->SetLineStyle(kDashed);
    drUnity->SetLineWidth(2);
    drUnity->Draw("SAME");
    TLine* drResolution = new TLine(reject_range_max, plotYMin, reject_range_max, plotYMax);
    drResolution->SetLineColor(kRed + 1);
    drResolution->SetLineStyle(kDotted);
    drResolution->SetLineWidth(3);
    drResolution->Draw("SAME");
    TLegend* drFitLegend = new TLegend(0.55, 0.40, 0.88, 0.88);
    drFitLegend->SetTextFont(42);
    drFitLegend->SetTextSize(0.022);
    drFitLegend->SetBorderSize(0);
    drFitLegend->SetFillStyle(0);
    drFitLegend->AddEntry(drFitPlot, "Data", "lep");
    drFitLegend->AddEntry(drResolution, Form("q < %.2f GeV: poor resolution", reject_range_max), "l");
    for (size_t i = 0; i < drFits.size(); ++i) {
        drFits[i]->SetLineColor(colors[i]);
        drFits[i]->SetLineWidth(2);
        drFits[i]->Draw("SAME");
        drFitLegend->AddEntry(drFits[i], srNames[i], "l");
        drFitLegend->AddEntry((TObject*)nullptr,
                              Form(" #lambda = %.2f #pm %.2f", drFits[i]->GetParameter(0), drFits[i]->GetParError(0)),
                              "");
        drFitLegend->AddEntry((TObject*)nullptr,
                              Form(" R = %.2f #pm %.2f fm", drFits[i]->GetParameter(1), drFits[i]->GetParError(1)),
                              "");
        if (i == 2) {
            drFitLegend->AddEntry((TObject*)nullptr,
                                  Form(" #alpha = %.2f #pm %.2f", drFits[i]->GetParameter(2), drFits[i]->GetParError(2)),
                                  "");
        }
        drFitLegend->AddEntry((TObject*)nullptr,
                              Form("#chi^{2}/NDF = %.1f / %d", drResults[i]->Chi2(), drResults[i]->Ndf()),
                              "");
        drFitLegend->AddEntry((TObject*)nullptr,
                              Form("p-value = %.5f", drResults[i]->Prob()),
                              "");
        drFitLegend->AddEntry((TObject*)nullptr, " ", "");
    }
    bgFit->SetLineColor(kMagenta + 2);
    bgFit->SetLineStyle(kDashed);
    bgFit->SetLineWidth(3);
    bgFit->Draw("SAME");
    drFitLegend->AddEntry(bgFit, "Background Fit", "l");
    drFitLegend->AddEntry((TObject*)nullptr,
                          Form(" Norm = %.3f #pm %.3f", bgFit->GetParameter(0), bgFit->GetParError(0)),
                          "");
    drFitLegend->AddEntry((TObject*)nullptr,
                          Form(" #alpha_{1} = %.3f #pm %.3f", bgFit->GetParameter(1), bgFit->GetParError(1)),
                          "");
    drFitLegend->AddEntry((TObject*)nullptr,
                          Form(" R_{1} = %.3f #pm %.3f", bgFit->GetParameter(2), bgFit->GetParError(2)),
                          "");
    drFitLegend->AddEntry((TObject*)nullptr,
                          Form(" #alpha_{2} = %.3f #pm %.3f", bgFit->GetParameter(3), bgFit->GetParError(3)),
                          "");
    drFitLegend->AddEntry((TObject*)nullptr,
                          Form(" R_{2} = %.3f #pm %.3f", bgFit->GetParameter(4), bgFit->GetParError(4)),
                          "");
    drFitLegend->AddEntry((TObject*)nullptr,
                          Form("#chi^{2}/NDF = %.1f / %d", bgResult->Chi2(), bgResult->Ndf()),
                          "");
    drFitLegend->AddEntry((TObject*)nullptr, Form("p-value = %.5f", bgResult->Prob()), "");
    drFitLegend->Draw();
    TLatex drFitHeader;
    drFitHeader.SetNDC();
    drFitHeader.SetTextFont(42);
    drFitHeader.SetTextSize(0.022);
    drFitHeader.DrawLatex(gPad->GetLeftMargin(), 1.0 - gPad->GetTopMargin() + 0.01,
                          "#bf{CMS} #it{Work in Progress}");
    TLatex drFitHeaderRight;
    drFitHeaderRight.SetNDC();
    drFitHeaderRight.SetTextFont(42);
    drFitHeaderRight.SetTextAlign(31);
    drFitHeaderRight.SetTextSize(0.018);
    drFitHeaderRight.DrawLatex(1.0 - gPad->GetRightMargin(), 1.0 - gPad->GetTopMargin() + 0.01,
                               Form("PbPb 2.76 TeV | Double Ratio | %s: %.0f-%.0f",
                                    selectionVarName, bin_low, bin_high));
    cDrFits->Print(Form("./imgs/test/fit_correlation/fit_dr_%s_%s_%.0f-%.0f-%s.png",
                        qmodename, selectionVarName, bin_low, bin_high, timestamp));
    cDrFits->Print(Form("./imgs/test/fit_correlation/fit_dr_%s_%s_%.0f-%.0f-%s.pdf",
                        qmodename, selectionVarName, bin_low, bin_high, timestamp));
    TFile drFitOut(
        Form("./data/fit_correlation/fit_dr_%s_%s_%.0f-%.0f-%s.root",
             qmodename, selectionVarName, bin_low, bin_high, timestamp),
        "RECREATE"
    );
    drFitPlot->Write("histClone");
    drFitOut.Close();

    TF1* srLevySummaryFit = srFits[2];
    TF1* drLevySummaryFit = drFits[2];
    summary.ok = true;
    summary.srLambda = srLevySummaryFit->GetParameter(0);
    summary.srLambdaErr = srLevySummaryFit->GetParError(0);
    summary.srR = srLevySummaryFit->GetParameter(1);
    summary.srRErr = srLevySummaryFit->GetParError(1);
    summary.srAlpha = srLevySummaryFit->GetParameter(2);
    summary.srAlphaErr = srLevySummaryFit->GetParError(2);
    summary.drLambda = drLevySummaryFit->GetParameter(0);
    summary.drLambdaErr = drLevySummaryFit->GetParError(0);
    summary.drR = drLevySummaryFit->GetParameter(1);
    summary.drRErr = drLevySummaryFit->GetParError(1);
    summary.drAlpha = drLevySummaryFit->GetParameter(2);
    summary.drAlphaErr = drLevySummaryFit->GetParError(2);

    std::cout << "Finished standalone doubleRatioMixFit for " << inputFileName
              << " | " << selectionVarName << " " << bin_low << "-" << bin_high
              << std::endl;
    std::cout << "Background fit p-value: " << bgResult->Prob() << std::endl;

    delete drFitLegend;
    delete drResolution;
    delete drUnity;
    delete cDrFits;
    delete drFitPlot;
    for (TF1* fit : srFits) delete fit;
    for (TF1* fit : drFits) delete fit;
    delete bgFitInRange;
    delete bgFit;
    delete q_sigHist_cor;
    delete q_mixHist_cor;
    delete singleRatio;
    delete doubleRatio;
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

    const int n = static_cast<int>(summaries.size());
    std::vector<double> x(n), xErr(n, 0.0);
    std::vector<double> srR(n), srRErr(n), srLambda(n), srLambdaErr(n), srAlpha(n), srAlphaErr(n);
    std::vector<double> drR(n), drRErr(n), drLambda(n), drLambdaErr(n), drAlpha(n), drAlphaErr(n);
    std::vector<std::string> binLabels(n);

    for (int i = 0; i < n; ++i) {
        const StandaloneFitSummary& s = summaries[i];
        x[i] = i + 1.0;
        binLabels[i] = TString::Format("%.0f-%.0f", s.binLow, s.binHigh).Data();
        srR[i] = s.srR;
        srRErr[i] = s.srRErr;
        srLambda[i] = s.srLambda;
        srLambdaErr[i] = s.srLambdaErr;
        srAlpha[i] = s.srAlpha;
        srAlphaErr[i] = s.srAlphaErr;
        drR[i] = s.drR;
        drRErr[i] = s.drRErr;
        drLambda[i] = s.drLambda;
        drLambdaErr[i] = s.drLambdaErr;
        drAlpha[i] = s.drAlpha;
        drAlphaErr[i] = s.drAlphaErr;
    }

    TGraphErrors* grSrR = new TGraphErrors(n, x.data(), srR.data(), xErr.data(), srRErr.data());
    TGraphErrors* grSrLambda = new TGraphErrors(n, x.data(), srLambda.data(), xErr.data(), srLambdaErr.data());
    TGraphErrors* grSrAlpha = new TGraphErrors(n, x.data(), srAlpha.data(), xErr.data(), srAlphaErr.data());
    TGraphErrors* grDrR = new TGraphErrors(n, x.data(), drR.data(), xErr.data(), drRErr.data());
    TGraphErrors* grDrLambda = new TGraphErrors(n, x.data(), drLambda.data(), xErr.data(), drLambdaErr.data());
    TGraphErrors* grDrAlpha = new TGraphErrors(n, x.data(), drAlpha.data(), xErr.data(), drAlphaErr.data());

    grSrR->SetName("gr_sr_R");
    grSrLambda->SetName("gr_sr_lambda");
    grSrAlpha->SetName("gr_sr_alpha");
    grDrR->SetName("gr_dr_R");
    grDrLambda->SetName("gr_dr_lambda");
    grDrAlpha->SetName("gr_dr_alpha");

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
    styleGraph(grDrR, kBlue + 1, 21);
    styleGraph(grDrLambda, kBlue + 1, 21);
    styleGraph(grDrAlpha, kBlue + 1, 21);

    auto setupFrame = [&](const char* name, const char* yTitle, double yMin, double yMax) {
        TH1F* frame = new TH1F(name, "", n, 0.5, n + 0.5);
        frame->SetStats(0);
        frame->GetXaxis()->SetTitle("HF#sum E_{T}");
        frame->GetYaxis()->SetTitle(yTitle);
        frame->GetYaxis()->SetRangeUser(yMin, yMax);
        frame->GetXaxis()->LabelsOption("v");
        frame->GetXaxis()->SetLabelSize(0.032);
        frame->GetYaxis()->SetTitleOffset(1.25);
        for (int i = 0; i < n; ++i) {
            frame->GetXaxis()->SetBinLabel(i + 1, binLabels[i].c_str());
        }
        return frame;
    };

    auto drawHeaders = [](const char* rightText) {
        TLatex left;
        left.SetNDC();
        left.SetTextFont(42);
        left.SetTextSize(0.022);
        left.DrawLatex(gPad->GetLeftMargin(), 1.0 - gPad->GetTopMargin() + 0.01,
                       "#bf{CMS} #it{Work in Progress}");
        TLatex right;
        right.SetNDC();
        right.SetTextFont(42);
        right.SetTextAlign(31);
        right.SetTextSize(0.018);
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
        canvas->SetBottomMargin(0.18);
        canvas->SetLeftMargin(0.12);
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
    TH1F* frameDrR = setupFrame("frame_dr_R", "R [fm]", 0.0, 10.0);
    TH1F* frameDrLambda = setupFrame("frame_dr_lambda", "#lambda", 0.0, 1.2);
    TH1F* frameDrAlpha = setupFrame("frame_dr_alpha", "#alpha", 0.0, 3.0);

    TCanvas* cSrR = new TCanvas("c_summary_sr_R", "Single Ratio R", 900, 900);
    TCanvas* cSrLambda = new TCanvas("c_summary_sr_lambda", "Single Ratio Lambda", 900, 900);
    TCanvas* cSrAlpha = new TCanvas("c_summary_sr_alpha", "Single Ratio Alpha", 900, 900);
    TCanvas* cDrR = new TCanvas("c_summary_dr_R", "Double Ratio R", 900, 900);
    TCanvas* cDrLambda = new TCanvas("c_summary_dr_lambda", "Double Ratio Lambda", 900, 900);
    TCanvas* cDrAlpha = new TCanvas("c_summary_dr_alpha", "Double Ratio Alpha", 900, 900);

    drawGraph(cSrR, frameSrR, grSrR, "PbPb 2.76 TeV | Single Ratio | Double Ratio Levy Fit", "SR Levy");
    drawGraph(cSrLambda, frameSrLambda, grSrLambda, "PbPb 2.76 TeV | Single Ratio | Double Ratio Levy Fit", "SR Levy");
    drawGraph(cSrAlpha, frameSrAlpha, grSrAlpha, "PbPb 2.76 TeV | Single Ratio | Double Ratio Levy Fit", "SR Levy");
    drawGraph(cDrR, frameDrR, grDrR, "PbPb 2.76 TeV | Double Ratio | Double Ratio Levy Fit", "DR Levy");
    drawGraph(cDrLambda, frameDrLambda, grDrLambda, "PbPb 2.76 TeV | Double Ratio | Double Ratio Levy Fit", "DR Levy");
    drawGraph(cDrAlpha, frameDrAlpha, grDrAlpha, "PbPb 2.76 TeV | Double Ratio | Double Ratio Levy Fit", "DR Levy");

    cSrR->Print(Form("./imgs/test/resultPlots/standalone_sr_R_%s.png", timestamp));
    cSrLambda->Print(Form("./imgs/test/resultPlots/standalone_sr_lambda_%s.png", timestamp));
    cSrAlpha->Print(Form("./imgs/test/resultPlots/standalone_sr_alpha_%s.png", timestamp));
    cDrR->Print(Form("./imgs/test/resultPlots/standalone_dr_R_%s.png", timestamp));
    cDrLambda->Print(Form("./imgs/test/resultPlots/standalone_dr_lambda_%s.png", timestamp));
    cDrAlpha->Print(Form("./imgs/test/resultPlots/standalone_dr_alpha_%s.png", timestamp));
    cSrR->Print(Form("./imgs/test/resultPlots/standalone_sr_R_%s.pdf", timestamp));
    cSrLambda->Print(Form("./imgs/test/resultPlots/standalone_sr_lambda_%s.pdf", timestamp));
    cSrAlpha->Print(Form("./imgs/test/resultPlots/standalone_sr_alpha_%s.pdf", timestamp));
    cDrR->Print(Form("./imgs/test/resultPlots/standalone_dr_R_%s.pdf", timestamp));
    cDrLambda->Print(Form("./imgs/test/resultPlots/standalone_dr_lambda_%s.pdf", timestamp));
    cDrAlpha->Print(Form("./imgs/test/resultPlots/standalone_dr_alpha_%s.pdf", timestamp));

    TFile outFile(Form("./data/resultPlots/standalone_parameter_summary_%s.root", timestamp), "RECREATE");
    for (TH1F* frame : {frameSrR, frameSrLambda, frameSrAlpha, frameDrR, frameDrLambda, frameDrAlpha}) {
        frame->Write();
    }
    for (TGraphErrors* graph : {grSrR, grSrLambda, grSrAlpha, grDrR, grDrLambda, grDrAlpha}) {
        graph->Write();
    }
    outFile.Close();

    std::cout << "Saved standalone parameter summary plots to ./imgs/test/resultPlots/" << std::endl;
    std::cout << "Saved standalone parameter summary ROOT file to ./data/resultPlots/" << std::endl;

    delete cSrR;
    delete cSrLambda;
    delete cSrAlpha;
    delete cDrR;
    delete cDrLambda;
    delete cDrAlpha;
    delete frameSrR;
    delete frameSrLambda;
    delete frameSrAlpha;
    delete frameDrR;
    delete frameDrLambda;
    delete frameDrAlpha;
    delete grSrR;
    delete grSrLambda;
    delete grSrAlpha;
    delete grDrR;
    delete grDrLambda;
    delete grDrAlpha;
}

// to compile:
// g++ -std=c++17 -pthread doubleRatioMixFitStandalone.cpp   -o doubleRatioMixFitStandalone   $(root-config --cflags --libs)
// to run:
// ./doubleRatioMixFitStandalone <input_dir> <hfsum_start> <hfsum_stop> <hfsum_step>
// example:
// ./doubleRatioMixFitStandalone ./data/signal_mix/set_1 3200 3800 100
int main(int argc, char** argv)
{
    if (argc != 5) {
        std::cerr << "Usage: " << argv[0] << " <input_dir> <hfsum_start> <hfsum_stop> <hfsum_step>\n";
        std::cerr << "Example: " << argv[0] << " ./build/data/signal_mix/set_1 3200 3800 100\n";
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

        const std::string inputFileName = findInputFileForBin(inputDirName, binLow, binHigh);
        if (inputFileName.empty()) {
            continue;
        }

        std::cout << "Using input file: " << inputFileName << std::endl;
        StandaloneFitSummary summary = doubleRatioMixFitStandalone(inputFileName.c_str(), binLow, binHigh);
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
