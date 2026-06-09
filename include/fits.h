#ifndef FITS_H
#define FITS_H
#include <iostream>
#include <string>
#include <vector>
#include <filesystem> 
#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLegend.h"
#include "TFitResult.h"
#include "TFitResultPtr.h"
#include "TMath.h"
#include "TLine.h"
#include "TROOT.h"
#include "TString.h" 
#include "TSystem.h" 
#include "Math/MinimizerOptions.h"
#include "../include/my_func.h" 
#include "../include/data_func.h"


struct FitOutput {
    FitFunctionType type;
    TF1* function;
    TFitResultPtr result;
    std::vector<FitParamInfo> params;
    std::string displayName;
};


FitModelConfig getFitModelConfig(FitFunctionType type)
{
    switch (type) {

    case FitFunctionType::EXPONENTIAL:
        return {
            "fitExpKC","Exponential Fit",FitExpKC,5,
            {"#lambda","R (fm)","dummy","#epsilon","Norm"},
            {{0.,0.},{0.,0.},{0.,0.},{0.,0.},{0.,0.}},
            //{{0.,2.},{2.,12.},{0.,0.},{0.,0.},{0.,0.}},
            {{0,"#lambda",""},{1,"R"," fm"}}
        };

    case FitFunctionType::GAUSSIAN:
        return {
            "fitGaussKC","Gaussian Fit",FitGaussKC,5,
            {"#lambda","R (fm)","dummy","#epsilon","Norm"},
            {{0.,0.},{0.,0.},{0.,0.},{0.,0.},{0.,0.}},
            //{{0.,2.},{2.,12.},{0.,0.},{0.,0.},{0.,0.}},
            {{0,"#lambda",""},{1,"R"," fm"}}
        };

    case FitFunctionType::LEVY:
        return {
            "fitLevy","Levy Fit",FitLevy,5,
            {"Const","#lambda","R (fm)","#epsilon","#alpha"},
            {{0.,0.},{0.,0.},{0.,0.},{0.,0.},{0.,0.}},
            //{{0.,0.},{0.,1.},{0.,0.},{0.,0.},{1.,2.}},
            {{1,"#lambda",""},{2,"R"," fm"},{4,"#alpha",""}}
        };

    case FitFunctionType::LEVY2:
        return {
            "fitLevy2","Levy2 Fit",FitLevy2,3,
            {"#lambda","R (fm)","#alpha"},
            {{0.,0.},{0.,0.},{0.,0.}},
            //{{0.,1.},{0.,0.},{1.,2.}},
            {{0,"#lambda",""},{1,"R"," fm"},{2,"#alpha",""}}
        };

    case FitFunctionType::DOUBLE_LEVY:
        return {
            "fitLevyDR","Double Ratio Levy Fit",FitLevyDR,5,
            {"#lambda","R","#alpha","#epsilon","Norm"},
            {{0.,0.},{0.,0.},{0.,0.},{0.,0.},{0.,0.}},
            //{{0.,2.},{2.,12.},{0.8,2.},{0.,0.},{0.,0.}},
            {{0,"#lambda",""},{1,"R"," fm"},{2,"#alpha",""}}
        };

    case FitFunctionType::BACKGROUND:
        return {
            "fitBG","Background Fit",FitBG,5,
            {"Norm","#alpha_{1}","R_{1}","#alpha_{2}","R_{2}"},
            //{{0.,0.},{0.,0.},{0.,0.},{0.,0.},{0.,0.}},
            {{0.,0.},{0.,0.},{0.,0.},{0.,0.},{0.,0.}},
            {}
        };
    }

    throw std::runtime_error("Unknown FitFunctionType");
}


TF1* fitHistogram(
    TH1D* hist,
    TFitResultPtr* fitResult,
    FitFunctionType type,
    const FitInit& init,
    double fitMin = 0.0,
    double fitMax = 10.0) {
    auto cfg = getFitModelConfig(type);
    
    if ((int)init.values.size() != cfg.nPar)
        throw std::runtime_error("Wrong number of initial parameters");
    
    TF1* f = new TF1(cfg.name, cfg.func, fitMin, fitMax, cfg.nPar);

    for (int i = 0; i < cfg.nPar; ++i) {
        f->SetParameter(i, init.values[i]);
        f->SetParName(i, cfg.parNames[i].c_str());

        if (i < (int)cfg.parLimits.size() &&
            cfg.parLimits[i].first != cfg.parLimits[i].second){
                f->SetParLimits(i,
                    cfg.parLimits[i].first,
                    cfg.parLimits[i].second);
                std::cout << "Set limits for parameter " << i << ": "
                          << cfg.parLimits[i].first << " to "
                          << cfg.parLimits[i].second << std::endl;
            }
    }

    TFitResultPtr res = hist->Fit(f, "S R E M");
    if (fitResult) *fitResult = res;

    return f;
}

FitOutput fitHistogramCustom(
    TH1D* hist,
    TFitResultPtr* fitResult,
    const FitInit& init, FitModelConfig cfg,
    double fitMin, double fitMax ) {
    if ((int)init.values.size() != cfg.nPar)
        throw std::runtime_error("Wrong number of initial parameters");
    
    TF1* f = new TF1(cfg.name, cfg.func, fitMin, fitMax, cfg.nPar);

    for (int i = 0; i < cfg.nPar; ++i) {
        f->SetParameter(i, init.values[i]);
        f->SetParName(i, cfg.parNames[i].c_str());

        if (i < (int)cfg.parLimits.size() &&
            cfg.parLimits[i].first != cfg.parLimits[i].second){
                f->SetParLimits(i,
                    cfg.parLimits[i].first,
                    cfg.parLimits[i].second);
                std::cout << "Set limits for parameter " << i << ": "
                          << cfg.parLimits[i].first << " to "
                          << cfg.parLimits[i].second << std::endl;
            }
    }

    TFitResultPtr res = hist->Fit(f, "S R E M");
    if (fitResult) *fitResult = res;

    FitFunctionType type = FitFunctionType::UNKNOWN;
    return {type, f, res, cfg.legendParams, cfg.displayName};
}

std::vector<FitOutput> fitHistogramMultiple(
    TH1D* hist,
    const std::vector<std::pair<FitFunctionType, FitInit>>& models,
    double fitMin = 0.0,
    double fitMax = 10.0
) {
    std::vector<FitOutput> outputs;

    for (const auto& [type, init] : models) {
        TFitResultPtr res;
        TF1* f = fitHistogram(hist, &res, type, init, fitMin, fitMax);
        auto cfg = getFitModelConfig(type);
        outputs.push_back({type, f, res, cfg.legendParams, cfg.displayName});
    }

    return outputs;
}

void saveFits(
    TH1D* hist,
    const std::vector<FitOutput>& fits,
    const char* canvasName,
    TString headerLabel,
    const char* outputPrefix,
    const char* histTittle = "; q_{inv} [GeV]; C(q_{inv}) = SS/OS",
    qMode mode = qMode::QINV,
    double plotXMin = 0.0, double plotXMax = 10.0,
    double plotYMin = 0.9, double plotYMax = 2.1,
    bool showResolutionLimit = false) {
    TH1D* histClone = (TH1D*)(hist->Clone("histClone"));
    gStyle->SetOptStat(0);     
    gStyle->SetPalette(kBlueRedYellow);
    TCanvas* c = new TCanvas(canvasName, "Correlation Fits", 900, 980);
    c->SetLeftMargin(0.12);
    c->SetBottomMargin(0.12);

    histClone->SetMarkerStyle(4);
    histClone->SetMarkerColor(kBlack);
    histClone->GetXaxis()->SetRangeUser(plotXMin, plotXMax);
    histClone->GetYaxis()->SetRangeUser(plotYMin, plotYMax);
    histClone->SetTitle(histTittle);
    histClone->Draw("E1 P");
    
    TLine *line = new TLine(plotXMin, 1.0, plotXMax, 1.0); 

    line->SetLineColor(kGray + 2);
    line->SetLineStyle(kDashed);
    line->SetLineWidth(2);
    line->Draw("SAME");

    TLine* resolutionLine = nullptr;
    if (showResolutionLimit &&
        plotXMin <= reject_range_max &&
        reject_range_max <= plotXMax) {
        resolutionLine = new TLine(reject_range_max, plotYMin, reject_range_max, plotYMax);
        resolutionLine->SetLineColor(kRed + 1);
        resolutionLine->SetLineStyle(kDotted);
        resolutionLine->SetLineWidth(3);
        resolutionLine->Draw("SAME");
    }

    TLegend* leg = new TLegend(0.55, 0.40, 0.88, 0.88);
    leg->SetTextFont(42);
    leg->SetTextSize(0.022);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);

    leg->SetEntrySeparation(0.12);
    leg->SetMargin(0.18);
    
    leg->AddEntry(histClone, "Data", "lep");
    if (resolutionLine) {
        leg->AddEntry(
            resolutionLine,
            Form("q < %.2f GeV: poor resolution", reject_range_max),
            "l"
        );
    }
    leg->AddEntry((TObject*)nullptr, " ", "");
    
    Int_t fitIndex = 0;
    for (const auto& fit : fits) {
        fit.function->Draw("SAME");
        fit.function->SetLineColor(colors[fitIndex]);
        fit.function->SetLineStyle(lineStyles[0]);
        fit.function->SetLineWidth(2);

        leg->AddEntry(fit.function, fit.displayName.c_str(), "l");
        
        for (const auto& p : fit.params) {
        leg->AddEntry(
                (TObject*)nullptr,
                Form(" %s = %.2f #pm %.2f%s",
                     p.label.c_str(),
                     fit.function->GetParameter(p.index),
                     fit.function->GetParError(p.index),
                     p.unit.c_str()),
                ""
            );
        }
        
        leg->AddEntry(
            (TObject*)nullptr,
            Form("#chi^{2}/NDF = %.1f / %d",
                 fit.result->Chi2(),
                 fit.result->Ndf()),
            ""
        );

        leg->AddEntry(
            (TObject*)nullptr,
            Form("p-value = %.5f", fit.result->Prob()),
            ""
        );

        leg->AddEntry((TObject*)nullptr, " ", "");
        fitIndex++;
    }
    
    leg->Draw();
    double sizeFactor = 1.0;
    if (headerLabel.Length() > 40) sizeFactor = 0.8;
    if (headerLabel.Length() > 60) sizeFactor = 0.7;
    drawCMSHeaders("#bf{CMS} #it{Work in Progress}", headerLabel, sizeFactor);

    TCanvas* canvases[] = {c};
    
    save_histograms(&histClone, 1, "./data/fit_correlation/", outputPrefix);
    save_canvas_images(canvases, 1, "./imgs/test/fit_correlation/", outputPrefix, "png");
    save_canvas_images(canvases, 1, "./imgs/test/fit_correlation/", outputPrefix, "pdf");

    delete leg;
    delete c;
}

void saveFitsComp(
    TH1D* hist1,
    TH1D* hist2,
    const std::vector<FitOutput>& fits1,
    const std::vector<FitOutput>& fits2,
    const char* canvasName,
    TString headerLabel,
    const char* outputPrefix,
    const char* histTittle = "; q_{inv} [GeV]; C(q_{inv}) = SS/OS",
    qMode mode = qMode::QINV,
    double plotXMin = 0.0, double plotXMax = 10.0,
    double plotYMin = 0.9, double plotYMax = 2.1,
    bool showResolutionLimit = false) {
    TH1D* histClone1 = (TH1D*)(hist1->Clone("histClone"));
    TH1D* histClone2 = (TH1D*)(hist2->Clone("histClone"));

    gStyle->SetOptStat(0);     
    gStyle->SetPalette(kBlueRedYellow);
    TCanvas* c = new TCanvas(canvasName, "Correlation Fits", 900, 980);
    c->SetLeftMargin(0.12);
    c->SetBottomMargin(0.12);

    histClone1->SetMarkerStyle(4);
    histClone1->SetMarkerColor(kBlack);
    histClone1->GetXaxis()->SetRangeUser(plotXMin, plotXMax);
    histClone1->GetYaxis()->SetRangeUser(plotYMin, plotYMax);
    histClone1->SetTitle(histTittle);
    histClone1->Draw("E1 P");

    histClone2->SetMarkerStyle(4);
    histClone2->SetMarkerColor(kBlack);
    histClone2->GetXaxis()->SetRangeUser(plotXMin, plotXMax);
    histClone2->GetYaxis()->SetRangeUser(plotYMin, plotYMax);
    histClone2->SetTitle(histTittle);
    histClone2->Draw("E1 P SAME");
    
    TLine *line = new TLine(plotXMin, 1.0, plotXMax, 1.0); 

    line->SetLineColor(kGray + 2);
    line->SetLineStyle(kDashed);
    line->SetLineWidth(2);
    line->Draw("SAME");

    TLine* resolutionLine = nullptr;
    if (showResolutionLimit &&
        plotXMin <= reject_range_max &&
        reject_range_max <= plotXMax) {
        resolutionLine = new TLine(reject_range_max, plotYMin, reject_range_max, plotYMax);
        resolutionLine->SetLineColor(kRed + 1);
        resolutionLine->SetLineStyle(kDotted);
        resolutionLine->SetLineWidth(3);
        resolutionLine->Draw("SAME");
    }

    TLegend* leg = new TLegend(0.55, 0.40, 0.88, 0.88);
    leg->SetTextFont(42);
    leg->SetTextSize(0.022);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);

    leg->SetEntrySeparation(0.12);
    leg->SetMargin(0.18);
    
    leg->AddEntry(histClone1, "Data", "lep");
    leg->AddEntry(histClone2, "Data", "lep");
    if (resolutionLine) {
        leg->AddEntry(
            resolutionLine,
            Form("q < %.2f GeV: poor resolution", reject_range_max),
            "l"
        );
    }
    leg->AddEntry((TObject*)nullptr, " ", "");
    
    Int_t fitIndex = 0;
    for (const auto& fit : fits1) {
        fit.function->Draw("SAME");
        fit.function->SetLineColor(colors[fitIndex]);
        fit.function->SetLineStyle(lineStyles[0]);
        fit.function->SetLineWidth(2);

        leg->AddEntry(fit.function, fit.displayName.c_str(), "l");
        
        for (const auto& p : fit.params) {
        leg->AddEntry(
                (TObject*)nullptr,
                Form(" %s = %.2f #pm %.2f%s",
                     p.label.c_str(),
                     fit.function->GetParameter(p.index),
                     fit.function->GetParError(p.index),
                     p.unit.c_str()),
                ""
            );
        }
        
        leg->AddEntry(
            (TObject*)nullptr,
            Form("#chi^{2}/NDF = %.1f / %d",
                 fit.result->Chi2(),
                 fit.result->Ndf()),
            ""
        );

        leg->AddEntry(
            (TObject*)nullptr,
            Form("p-value = %.5f", fit.result->Prob()),
            ""
        );

        leg->AddEntry((TObject*)nullptr, " ", "");
        fitIndex++;
    }

    for (const auto& fit : fits2) {
        fit.function->Draw("SAME");
        fit.function->SetLineColor(colors[fitIndex]);
        fit.function->SetLineStyle(lineStyles[0]);
        fit.function->SetLineWidth(2);

        leg->AddEntry(fit.function, fit.displayName.c_str(), "l");
        
        for (const auto& p : fit.params) {
        leg->AddEntry(
                (TObject*)nullptr,
                Form(" %s = %.2f #pm %.2f%s",
                     p.label.c_str(),
                     fit.function->GetParameter(p.index),
                     fit.function->GetParError(p.index),
                     p.unit.c_str()),
                ""
            );
        }
        
        leg->AddEntry(
            (TObject*)nullptr,
            Form("#chi^{2}/NDF = %.1f / %d",
                 fit.result->Chi2(),
                 fit.result->Ndf()),
            ""
        );

        leg->AddEntry(
            (TObject*)nullptr,
            Form("p-value = %.5f", fit.result->Prob()),
            ""
        );

        leg->AddEntry((TObject*)nullptr, " ", "");
        fitIndex++;
    }
    
    leg->Draw();
    double sizeFactor = 1.0;
    if (headerLabel.Length() > 40) sizeFactor = 0.8;
    if (headerLabel.Length() > 60) sizeFactor = 0.7;
    drawCMSHeaders("#bf{CMS} #it{Work in Progress}", headerLabel, sizeFactor);

    TCanvas* canvases[] = {c};
    
    save_histograms(&histClone1, 1, "./data/fit_correlation/", outputPrefix);
    save_histograms(&histClone2, 1, "./data/fit_correlation/", outputPrefix);
    save_canvas_images(canvases, 1, "./imgs/test/fit_correlation/", outputPrefix, "png");
    save_canvas_images(canvases, 1, "./imgs/test/fit_correlation/", outputPrefix, "pdf");

    delete leg;
    delete c;
}


#endif
