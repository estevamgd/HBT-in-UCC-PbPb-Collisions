#include "TH1F.h"
#include "TCanvas.h"
#include "TF1.h"
#include "TRandom.h"
#include "../include/data_func.h"


TF1* tryFit(TH1D* hist,
    double fitMin = 0.0,
    double fitMax = 10.0,
    double fitRangeMin = 0.0,
    double fitRangeMax = 10.0) {

    TF1* fitFunc = new TF1("fitFunc", "gaus", fitRangeMin, fitRangeMax);
    fitFunc->SetLineColor(kRed);
    fitFunc->SetLineStyle(kDashed);
    TFitResultPtr res = hist->Fit(fitFunc, "S R E M", nullptr, fitRangeMin, fitRangeMax);
    fitFunc->SetRange(fitMin, fitMax);
    return fitFunc;
}

TH1D* tryRatio(TH1D* histogram, TF1* function){
    TH1D* ratioHist = (TH1D*)(histogram->Clone("ratioHist"));
    ratioHist->Divide(function);
    return ratioHist;
}

void fit_tests(){
    // Create two histograms with the same binning
    TH1D* h1 = new TH1D("h1", "Histogram 1", 100, -10, 10);
    TCanvas* c = new TCanvas("c", "Ratio Test", 800, 600);
    //TF1* fitFunc = new TF1("fitFunc", "gaus", -4, 3);
    TF1* fitFunc2 = new TF1("fitFunc2", "2", -10, 10);
    
    double fitMin = -5;
    double fitMax = 5;
    double fitRangeMin = -2;
    double fitRangeMax = 2;


    gRandom->SetSeed(42);

    // Fill the histograms with random data
    for (int i = 0; i < 10000; ++i) {
        h1->Fill(gRandom->Gaus(0, 2));
    }

    TH1D* h1Clone = (TH1D*)(h1->Clone("h1Clone"));
    TH1D* h1Clone2 = (TH1D*)(h1->Clone("h1Clone2"));

    // Fit the histogram
    h1Clone->Divide(fitFunc2);
    TF1 *testFit = tryFit(h1Clone, fitMin, fitMax, 
        fitRangeMin, fitRangeMax);
    
    TH1D *ratioTest = tryRatio(h1Clone, testFit);
    
    testFit->SetLineColor(kGreen);

    testFit->Draw("SAME");
    ratioTest->Draw("SAME");

    /*
    h1Clone->Fit(testFit, "Q", "", -3, 3);
    
    fitFunc->SetLineStyle(kDashed);
    fitFunc->SetLineColor(kGreen);
    
    h1Clone2->Divide(fitFunc);
    fitFunc->SetRange(-5, 4);
    
    //h1->Draw();
    h1Clone->Draw("SAME");
    h1Clone2->Draw("SAME");
    fitFunc->Draw("SAME");
    */

    c->SaveAs("test_fit.png");

    // Clean up
    delete h1;
    delete h1Clone;
    //delete fitFunc;
    delete fitFunc2;
    delete c;
}