#ifndef FITRANGESCAN_H
#define FITRANGESCAN_H

#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>

#include "TH1D.h"
#include "TH2D.h"
#include "TFile.h"
#include "TCanvas.h"
#include "TFitResultPtr.h"
#include "TStyle.h"
#include "../include/fits.h"
#include "../include/my_func.h"

struct FitRangeScanConfig {
    FitFunctionType fitType;

    double fitMinLow;
    double fitMinHigh;
    double fitMinStep;

    double fitMaxLow;
    double fitMaxHigh;
    double fitMaxStep;

    double pValueMin;
    double chi2NDFTarget;

    const char* outDir;
};

struct BestFitRange {
    double binLow;
    double binHigh;
    double fitMin;
    double fitMax;
    double pValue;
    double chi2NDF;
};

struct FitRangeScanPoint {
    double binLow;
    double binHigh;
    double fitMin;
    double fitMax;
    double pValue;
    double chi2NDF;
    double lambda;
    double lambdaErr;
    double R;
    double RErr;
    double alpha;
    double alphaErr;
};

inline int findFitRangeParamIndex(const FitModelConfig& fitCfg,
                                  const std::string& label)
{
    for (const auto& param : fitCfg.legendParams) {
        if (param.label == label) {
            return param.index;
        }
    }

    return -1;
}

inline double getFitRangeParamValue(TF1* f, int index)
{
    if (!f || index < 0) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    return f->GetParameter(index);
}

inline double getFitRangeParamError(TF1* f, int index)
{
    if (!f || index < 0) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    return f->GetParError(index);
}

inline void fitRangeScanHistogram(
    TH1D* hist,
    const FitRangeScanConfig& cfg,
    const FitInit& fitInit,
    const char* subtitle,
    std::vector<FitRangeScanPoint>* scanPoints = nullptr,
    double binLow = std::numeric_limits<double>::quiet_NaN(),
    double binHigh = std::numeric_limits<double>::quiet_NaN()
) {
    if (!hist) {
        std::cerr << "ERROR: Null histogram passed to fitRangeScanHistogram\n";
        return;
    }

    const FitModelConfig fitCfg = getFitModelConfig(cfg.fitType);
    const int lambdaIndex = findFitRangeParamIndex(fitCfg, "#lambda");
    const int rIndex = findFitRangeParamIndex(fitCfg, "R");
    const int alphaIndex = findFitRangeParamIndex(fitCfg, "#alpha");

    int nBinsMin =
        std::ceil((cfg.fitMinHigh - cfg.fitMinLow) / cfg.fitMinStep);

    int nBinsMax =
        std::ceil((cfg.fitMaxHigh - cfg.fitMaxLow) / cfg.fitMaxStep);

    TH2D* hCL = new TH2D(
        "hFitRangeCL",
        ";Fit min [GeV];Fit max [GeV];p-value",
        nBinsMin, cfg.fitMinLow, cfg.fitMinHigh,
        nBinsMax, cfg.fitMaxLow, cfg.fitMaxHigh
    );

    TH2D* hChi2NDF = new TH2D(
        "hFitRangeChi2NDF",
        ";Fit min [GeV];Fit max [GeV];#chi^{2}/NDF",
        nBinsMin, cfg.fitMinLow, cfg.fitMinHigh,
        nBinsMax, cfg.fitMaxLow, cfg.fitMaxHigh
    );

    TH2D* hR = new TH2D(
        "hFitRangeR",
        ";Fit min [GeV];Fit max [GeV];R [fm]",
        nBinsMin, cfg.fitMinLow, cfg.fitMinHigh,
        nBinsMax, cfg.fitMaxLow, cfg.fitMaxHigh
    );

    TH2D* hLambda = new TH2D(
        "hFitRangeLambda",
        ";Fit min [GeV];Fit max [GeV];#lambda",
        nBinsMin, cfg.fitMinLow, cfg.fitMinHigh,
        nBinsMax, cfg.fitMaxLow, cfg.fitMaxHigh
    );

    TH2D* hAlpha = new TH2D(
        "hFitRangeAlpha",
        ";Fit min [GeV];Fit max [GeV];#alpha",
        nBinsMin, cfg.fitMinLow, cfg.fitMinHigh,
        nBinsMax, cfg.fitMaxLow, cfg.fitMaxHigh
    );

    for (double fitMin = cfg.fitMinLow;
         fitMin <= cfg.fitMinHigh;
         fitMin += cfg.fitMinStep) {

        for (double fitMax = cfg.fitMaxLow;
             fitMax <= cfg.fitMaxHigh;
             fitMax += cfg.fitMaxStep) {

            if (fitMax <= fitMin) continue;

            TFitResultPtr res;
            TF1* f = nullptr;

            try {
                f = fitHistogram(
                    hist,
                    &res,
                    cfg.fitType,
                    fitInit,
                    fitMin,
                    fitMax
                );
            } catch (...) {
                continue;
            }

            if (res.Get() && res->IsValid() && res->Ndf() > 0) {
                hCL->Fill(fitMin, fitMax, res->Prob());
                hChi2NDF->Fill(
                    fitMin,
                    fitMax,
                    res->Chi2() / res->Ndf()
                );

                double lambda = getFitRangeParamValue(f, lambdaIndex);
                double lambdaErr = getFitRangeParamError(f, lambdaIndex);
                double R = getFitRangeParamValue(f, rIndex);
                double RErr = getFitRangeParamError(f, rIndex);
                double alpha = getFitRangeParamValue(f, alphaIndex);
                double alphaErr = getFitRangeParamError(f, alphaIndex);

                if (rIndex >= 0) {
                    hR->Fill(fitMin, fitMax, R);
                }
                if (lambdaIndex >= 0) {
                    hLambda->Fill(fitMin, fitMax, lambda);
                }
                if (alphaIndex >= 0) {
                    hAlpha->Fill(fitMin, fitMax, alpha);
                }

                if (scanPoints) {
                    scanPoints->push_back({
                        binLow,
                        binHigh,
                        fitMin,
                        fitMax,
                        res->Prob(),
                        res->Chi2() / res->Ndf(),
                        lambda,
                        lambdaErr,
                        R,
                        RErr,
                        alpha,
                        alphaErr
                    });
                }
            }

            delete f;
        }
    }

    // ===== Save ROOT =====
    TFile outFile(
        Form("%s/fitRangeScan_%s.root",
             cfg.outDir,
             fitCfg.name),
        "RECREATE"
    );
    hCL->Write();
    hChi2NDF->Write();
    hR->Write();
    hLambda->Write();
    hAlpha->Write();
    outFile.Close();

    // ===== Plotting =====
    gStyle->SetOptStat(0);

    TCanvas* cCL =
        new TCanvas("cFitRangeCL", "Fit range scan (p-value)", 1100, 900);
    cCL->SetRightMargin(0.15);
    hCL->Draw("COLZ");

    drawCMSHeaders(
        "#bf{CMS} #it{Work in Progress}",
        Form("%s | %s", fitCfg.displayName, subtitle)
    );

    TCanvas* cChi2 =
        new TCanvas("cFitRangeChi2NDF", "Fit range scan (#chi^{2}/NDF)", 1100, 900);
    cChi2->SetRightMargin(0.15);
    hChi2NDF->Draw("COLZ");

    drawCMSHeaders(
        "#bf{CMS} #it{Work in Progress}",
        Form("%s | %s", fitCfg.displayName, subtitle)
    );

    TCanvas* cR =
        new TCanvas("cFitRangeR", "Fit range scan (R)", 1100, 900);
    cR->SetRightMargin(0.15);
    hR->Draw("COLZ");

    drawCMSHeaders(
        "#bf{CMS} #it{Work in Progress}",
        Form("%s | %s", fitCfg.displayName, subtitle)
    );

    TCanvas* cLambda =
        new TCanvas("cFitRangeLambda", "Fit range scan (#Lambda)", 1100, 900);
    cLambda->SetRightMargin(0.15);
    hLambda->Draw("COLZ");

    drawCMSHeaders(
        "#bf{CMS} #it{Work in Progress}",
        Form("%s | %s", fitCfg.displayName, subtitle)
    );

    TCanvas* cAlpha =
        new TCanvas("cFitRangeAlpha", "Fit range scan (#alpha)", 1100, 900);
    cAlpha->SetRightMargin(0.15);
    hAlpha->Draw("COLZ");

    drawCMSHeaders(
        "#bf{CMS} #it{Work in Progress}",
        Form("%s | %s", fitCfg.displayName, subtitle)
    );

    TCanvas* canvCL[]   = { cCL };
    TCanvas* canvChi2[] = { cChi2 };
    TCanvas* canvR[]    = { cR };
    TCanvas* canvLambda[] = { cLambda };
    TCanvas* canvAlpha[] = { cAlpha };

    save_canvas_images(
        canvCL, 1,
        "./imgs/test/fit_range_scan/",
        Form("%s_CL", fitCfg.name),
        "png"
    );
    save_canvas_images(
        canvCL, 1,
        "./imgs/test/fit_range_scan/",
        Form("%s_CL", fitCfg.name),
        "pdf"
    );

    save_canvas_images(
        canvChi2, 1,
        "./imgs/test/fit_range_scan/",
        Form("%s_Chi2NDF", fitCfg.name),
        "png"
    );
    save_canvas_images(
        canvChi2, 1,
        "./imgs/test/fit_range_scan/",
        Form("%s_Chi2NDF", fitCfg.name),
        "pdf"
    );

    save_canvas_images(
        canvR, 1,
        "./imgs/test/fit_range_scan/",
        Form("%s_R", fitCfg.name),
        "png"
    );

    save_canvas_images(
        canvR, 1,
        "./imgs/test/fit_range_scan/",
        Form("%s_R", fitCfg.name),
        "pdf"
    );

    save_canvas_images(
        canvLambda, 1,
        "./imgs/test/fit_range_scan/",
        Form("%s_Lambda", fitCfg.name),
        "png"
    );

    save_canvas_images(
        canvLambda, 1,
        "./imgs/test/fit_range_scan/",
        Form("%s_Lambda", fitCfg.name),
        "pdf"
    );

    save_canvas_images(
        canvAlpha, 1,
        "./imgs/test/fit_range_scan/",
        Form("%s_Alpha", fitCfg.name),
        "png"
    );

    save_canvas_images(
        canvAlpha, 1,
        "./imgs/test/fit_range_scan/",
        Form("%s_Alpha", fitCfg.name),
        "pdf"
    );

    delete cCL;
    delete cChi2;
    delete cR;
    delete cLambda;
    delete cAlpha;
    delete hCL;
    delete hChi2NDF;
    delete hR;
    delete hLambda;
    delete hAlpha;
}

inline BestFitRange findBestFitBin(
    TH1D* hist,
    const FitRangeScanConfig& cfg,
    const FitInit& fitInit,
    const char* subtitle,
    std::vector<FitRangeScanPoint>* scanPoints = nullptr,
    double binLow = std::numeric_limits<double>::quiet_NaN(),
    double binHigh = std::numeric_limits<double>::quiet_NaN()
) {
    if (!hist) {
        std::cerr << "ERROR: Null histogram passed to fitRangeScanHistogram\n";
        return BestFitRange{};
    }

    const FitModelConfig fitCfg = getFitModelConfig(cfg.fitType);

    const Double_t pValueMin = cfg.pValueMin;
    const Double_t chi2NDFTarget = cfg.chi2NDFTarget;

    Double_t currentChi2 = std::numeric_limits<double>::quiet_NaN();
    Double_t currentpValue = std::numeric_limits<double>::quiet_NaN();
    Double_t bestChi2 = std::numeric_limits<double>::quiet_NaN();
    Double_t bestpValue = std::numeric_limits<double>::quiet_NaN();
    Int_t currentNDF = 0;
    Int_t bestNDF = 0;

    double currentFitMin, currentFitMax, bestFitMin, bestFitMax;

    int nBinsMin =
        std::ceil((cfg.fitMinHigh - cfg.fitMinLow) / cfg.fitMinStep);

    int nBinsMax =
        std::ceil((cfg.fitMaxHigh - cfg.fitMaxLow) / cfg.fitMaxStep);


    for (double fitMin = cfg.fitMinLow;
         fitMin <= cfg.fitMinHigh;
         fitMin += cfg.fitMinStep) {

        for (double fitMax = cfg.fitMaxLow;
             fitMax <= cfg.fitMaxHigh;
             fitMax += cfg.fitMaxStep) {

            if (fitMax <= fitMin) continue;

            TFitResultPtr res;
            TF1* f = nullptr;

            try {
                f = fitHistogram(
                    hist,
                    &res,
                    cfg.fitType,
                    fitInit,
                    fitMin,
                    fitMax
                );
            } catch (...) {
                continue;
            }

            Double_t chi2 = res->Chi2();
            Int_t ndf = res->Ndf();
            Double_t p_value = TMath::Prob(chi2, ndf);

            if (p_value < pValueMin) {
                continue;
            }

            if (std::abs(chi2 / ndf - chi2NDFTarget) < std::abs(bestChi2 / bestNDF - chi2NDFTarget)) {
                bestChi2 = chi2;
                bestNDF = ndf;
                bestpValue = p_value;
                bestFitMin = fitMin;
                bestFitMax = fitMax;
            }

            delete f;
        }
    }

    return BestFitRange{
        bestFitMin,
        bestFitMax,
        bestpValue,
        bestChi2 / bestNDF,
        binLow,
        binHigh
    };
} 

void saveBestFit(
    const BestFitRange& bestFit,
    const char* outDir,
    const char* fitTypeName,
    const char* subtitle
){
    std::ofstream outFile(Form("%s/best_fit_range_%s.txt", outDir, fitTypeName));
    outFile << "Best fit range for " << fitTypeName << ":\n";
    outFile << "Bin: " << bestFit.binLow << " GeV" << " - " << bestFit.binHigh << " GeV\n";
    outFile << "Fit min: " << bestFit.fitMin << " GeV\n";
    outFile << "Fit max: " << bestFit.fitMax << " GeV\n";
    outFile << "p-value: " << bestFit.pValue << "\n";
    outFile << "Chi2/NDF: " << bestFit.chi2NDF << "\n";
    outFile.close();
}
#endif
