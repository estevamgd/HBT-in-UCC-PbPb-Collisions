#include <iostream>
#include <string>
#include <filesystem>
#include <cmath>
#include "TFile.h"
#include "TH1D.h"
#include "TROOT.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLegend.h"
#include "TLatex.h"  
#include "TLine.h"  
#include "TString.h" 
#include "TSystem.h" 
#include "../include/ratiosAndFits.h"


void makeSBD(double bin_low, double bin_high,
    double fitMin = 0.0, double fitMax = 10.0,
    double fitRangeMin = 0.0, double fitRangeMax = 10.0) {
    std::vector<std::pair<FitFunctionType, FitInit>> models1;
    
    TString searchPattern = resolveSignalMixSearchPatternWhere(
        "qlcms", "CENTHF", 0.95, bin_low, bin_high,
        "./data/signal_mix/set_1"
    );

    const char* nameSignalHist = "hSigSS";
    const char* nameMixHist = "hMixSS";

    TH1D* q_sigHist = getHistogram(searchPattern.Data(), nameSignalHist);
    TH1D* q_mixHist = getHistogram(searchPattern.Data(), nameMixHist);

    if (!q_sigHist || !q_mixHist) {
        std::cerr << "Error: Could not retrieve histograms for SBD." << std::endl;
        delete q_sigHist;
        delete q_mixHist;
        return;
    }

    TH1D* hSR = (TH1D*)q_sigHist->Clone("hSBD");
    hSR->Divide(q_mixHist);

    TF1* fitBG = new TF1("fitFunc", "gaus", fitRangeMin, fitRangeMax);
    fitBG->SetLineColor(kRed);
    fitBG->SetLineStyle(kDashed);
    TFitResultPtr res = hSR->Fit(fitBG, "S R E M", nullptr, fitRangeMin, fitRangeMax);
    //fitBG->SetRange(fitMin, fitMax);

    TH1D* hDR = (TH1D*)hSR->Clone("hDR");
    hDR->Divide(fitBG);

    TCanvas* c = new TCanvas("c", "Ratio Test", 800, 600);
    gStyle->SetOptStat(0);

    hSR->Draw("E1 PLC");
    fitBG->Draw("SAME");
    hDR->Draw("E1 PLC SAME");

    c->SaveAs("sbd_dr_test.png");

    delete q_sigHist;
    delete q_mixHist;
    delete hSR;
    delete hDR;
    delete c;
}