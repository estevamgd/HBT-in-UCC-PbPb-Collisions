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
#include "TGaxis.h"


void histComparison(double bin_low, double bin_high){
    TString searchPatternOld = resolveSignalMixSearchPatternWhere(
        "qlcms", "CENTHF", 0.95, bin_low, bin_high,
        "./data/signal_mix/set_1"
    );

    TString searchPatternNew = resolveSignalMixSearchPatternWhere(
        "qlcms", "CENTHF", 0.95, bin_low, bin_high,
        "./data/signal_mix/set_2"
    );
    const char* name_oldHist = "hSigSS";
    const char* name_newHist = "hSigSS";

    TH1D* q_sigHist_old = getHistogram(searchPatternOld.Data(), name_oldHist);
    TH1D* q_sigHist_new = getHistogram(searchPatternNew.Data(), name_newHist);

    if (!q_sigHist_old || !q_sigHist_new) {
        std::cerr << "Error: Could not retrieve histograms for comparison." << std::endl;
        delete q_sigHist_old;
        delete q_sigHist_new;
        return;
    }

    TCanvas* canvas = new TCanvas("canvas", "Histogram Comparison", 900, 900);
    gStyle->SetOptStat(0);     
    TGaxis::SetExponentOffset(-0.07, 0.00, "y");
    
// --- Setup Old Histogram (Red) ---
    q_sigHist_old->SetFillColorAlpha(kRed, 0.2);
    q_sigHist_old->SetFillStyle(1001); // <--- Add this line! 1001 = Solid Fill
    q_sigHist_old->SetLineColor(kRed);
    q_sigHist_old->SetBarWidth(0.4);   
    q_sigHist_old->SetBarOffset(0.1);  
    q_sigHist_old->Draw("BF");

    // --- Setup New Histogram (Blue) ---
    q_sigHist_new->SetFillColorAlpha(kBlue, 0.2);
    q_sigHist_new->SetFillStyle(1001); // <--- Add this line!
    q_sigHist_new->SetLineColor(kBlue);
    q_sigHist_new->SetBarWidth(0.4);   
    q_sigHist_new->SetBarOffset(0.5);  
    q_sigHist_new->Draw("BF SAME");

    TLegend* legend = new TLegend(0.68, 0.78, 0.90, 0.88);
    legend->SetBorderSize(0);
    legend->AddEntry(q_sigHist_old, "Old Correction Signal", "lep");   
    legend->AddEntry(q_sigHist_new, "New Correction Signal", "lep");
    legend->Draw();

    drawCMSHeaders("#bf{CMS} #it{Work in Progress}", Form("PbPb 2.76 TeV | Comparison Bin: %.2f - %.2f", bin_low, bin_high));

    canvas->SaveAs(Form("./imgs/test/Comparison/%.2f_vs_%.2f_histogram_comparison.png", bin_low, bin_high));

    delete legend;
    delete canvas;
    delete q_sigHist_old;
    delete q_sigHist_new;

}

int main(){
    // to compile use:
    // g++ -std=c++17 -pthread histComparison.cpp -o histComparison `root-config --cflags --libs` -lGenVector
    // to run use:
    // ./histComparison
    double bins[] = {3200, 3300, 3400, 3500, 3600, 3700, 3800};

    for (size_t i = 0; i + 1 < sizeof(bins) / sizeof(bins[0]); ++i) {
        std::cout << "Bin " << i << ": [" << bins[i] << ", " << bins[i + 1] << "]" << std::endl;
        double bin_low = bins[i];
        double bin_high = bins[i + 1];

        histComparison(bin_low, bin_high);
    }
   
    return 0;
}