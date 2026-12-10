#include "../include/ratiosAndFits.h"
#include <string>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLine.h>
#include <TBox.h>
#include <TArrow.h>
#include <TLatex.h>
#include "TGaxis.h"

// Signal vs mixed beta_T distributions per CENTHF bin, same style as histComparison.
// Both histograms are normalized to unit area (shape comparison).
void betaPlot(double bin_low, double bin_high, const char* qmode, const char* charge,
              const char* location) {
    TString searchPattern = resolveSignalMixSearchPatternWhere(
        qmode, "CENTHF", 0.95, bin_low, bin_high, location
    );

    TString sigName = Form("hSigBetaT%s", charge);
    TString mixName = Form("hMixBetaT%s", charge);
    TH1D* hSig = getHistogram(searchPattern.Data(), sigName.Data());
    TH1D* hMix = getHistogram(searchPattern.Data(), mixName.Data());

    if (!hSig || !hMix) {
        std::cerr << "Error: Could not retrieve beta_T histograms for "
                  << charge << " " << bin_low << "-" << bin_high << std::endl;
        delete hSig;
        delete hMix;
        return;
    }

    const double meanSig = hSig->GetMean();
    const double meanMix = hMix->GetMean();
    const double rmsSig = hSig->GetRMS();

    // Fraction (%) of pairs with lo <= beta_T < hi, from the fine (unrebinned) histogram.
    // Regions are defined by the signal mean and RMS for both signal and mixed.
    auto percentIn = [](const TH1D* h, double lo, double hi) {
        const double total = h->Integral(1, h->GetNbinsX());
        if (total <= 0) return 0.0;
        const int b1 = std::max(1, h->GetXaxis()->FindBin(lo));
        const int b2 = std::min(h->GetNbinsX(), h->GetXaxis()->FindBin(hi) - 1);
        return b2 < b1 ? 0.0 : 100.0 * h->Integral(b1, b2) / total;
    };
    const double bandLo = std::max(0.0, meanSig - rmsSig);
    const double bandHi = std::min(1.0, meanSig + rmsSig);
    const double belowSig = percentIn(hSig, 0.0, meanSig);
    const double belowMix = percentIn(hMix, 0.0, meanSig);
    const double bandSig  = percentIn(hSig, bandLo, bandHi);
    const double bandMix  = percentIn(hMix, bandLo, bandHi);

    hSig->Rebin(10);
    hMix->Rebin(10);
    if (hSig->Integral() > 0) hSig->Scale(1.0 / hSig->Integral());
    if (hMix->Integral() > 0) hMix->Scale(1.0 / hMix->Integral());

    TCanvas* canvas = new TCanvas("canvas", "Beta_T", 900, 900);
    gStyle->SetOptStat(0);
    TGaxis::SetExponentOffset(-0.07, 0.00, "y");
    canvas->SetLeftMargin(0.18);

    hSig->SetTitle("");
    hSig->GetXaxis()->SetTitle("#beta_{T}");
    hSig->GetYaxis()->SetTitle("Fraction of pairs / 0.01");
    hSig->GetYaxis()->SetTitleOffset(2.0);
    hSig->SetMaximum(1.15 * std::max(hSig->GetMaximum(), hMix->GetMaximum()));

    // --- Signal (Red) ---
    hSig->SetFillColorAlpha(kRed, 0.2);
    hSig->SetFillStyle(1001);
    hSig->SetLineColor(kRed);
    hSig->SetBarWidth(0.4);
    hSig->SetBarOffset(0.1);
    hSig->Draw("BAR");

    // --- Mixed (Blue) ---
    hMix->SetFillColorAlpha(kBlue, 0.2);
    hMix->SetFillStyle(1001);
    hMix->SetLineColor(kBlue);
    hMix->SetBarWidth(0.4);
    hMix->SetBarOffset(0.5);
    hMix->Draw("BAR SAME");

    TLegend* legend = new TLegend(0.60, 0.78, 0.90, 0.88);
    legend->SetBorderSize(0);
    legend->AddEntry(hSig, Form("Signal %s (#LT#beta_{T}#GT = %.4f)", charge, meanSig), "f");
    legend->AddEntry(hMix, Form("Mixed %s (#LT#beta_{T}#GT = %.4f)", charge, meanMix), "f");
    legend->Draw();

    drawCMSHeaders("#bf{CMS} #it{Work in Progress}",
                   Form("PbPb 2.76 TeV | HF bin: %.0f - %.0f", bin_low, bin_high));

    gSystem->mkdir("./imgs/test/BetaT", kTRUE);
    canvas->SaveAs(Form("./imgs/test/BetaT/betaT_%s_%.0f-%.0f.png", charge, bin_low, bin_high));

    // --- Same plot + vertical lines at the mean beta_T of signal and mixed ---
    canvas->Update();
    const double yMax = gPad->GetUymax();
    TLine* lineSig = new TLine(meanSig, 0.0, meanSig, yMax);
    lineSig->SetLineColor(kRed);
    lineSig->SetLineWidth(2);
    lineSig->SetLineStyle(1);
    lineSig->Draw();

    TLine* lineMix = new TLine(meanMix, 0.0, meanMix, yMax);
    lineMix->SetLineColor(kBlue);
    lineMix->SetLineWidth(2);
    lineMix->SetLineStyle(2);
    lineMix->Draw();

    legend->SetX1NDC(0.22); legend->SetX2NDC(0.55);
    legend->SetY1NDC(0.68); legend->SetY2NDC(0.88);
    legend->SetFillStyle(0);
    legend->AddEntry(lineSig, "#LT#beta_{T}#GT signal", "l");
    legend->AddEntry(lineMix, "#LT#beta_{T}#GT mixed", "l");
    legend->Draw();

    canvas->SaveAs(Form("./imgs/test/BetaT/betaT_mean_%s_%.0f-%.0f.png", charge, bin_low, bin_high));

    // --- Third version: regions around the mean with % of total pairs ---
    TCanvas* canvasDiv = new TCanvas("canvasDiv", "Beta_T regions", 900, 900);
    canvasDiv->SetLeftMargin(0.18);
    const double peak = std::max(hSig->GetBinContent(hSig->GetMaximumBin()),
                                 hMix->GetBinContent(hMix->GetMaximumBin()));
    const double top = 1.6 * peak;
    hSig->SetMaximum(top);
    hSig->Draw("BAR");
    hMix->Draw("BAR SAME");

    TBox* band = new TBox(bandLo, 0.0, bandHi, 0.76 * top);
    band->SetFillColorAlpha(kGray + 1, 0.18);
    band->Draw();
    hSig->Draw("BAR SAME");
    hMix->Draw("BAR SAME");

    TLine* divMean = new TLine(meanSig, 0.0, meanSig, top);
    divMean->SetLineColor(kBlack);
    divMean->SetLineWidth(2);
    divMean->Draw();
    TLine* divLo = new TLine(bandLo, 0.0, bandLo, 0.76 * top);
    TLine* divHi = new TLine(bandHi, 0.0, bandHi, 0.76 * top);
    for (TLine* l : {divLo, divHi}) {
        l->SetLineColor(kGray + 2);
        l->SetLineStyle(2);
        l->SetLineWidth(2);
        l->Draw();
    }

    TArrow* bandArrow = new TArrow(bandLo, 0.70 * top, bandHi, 0.70 * top, 0.015, "<|>");
    bandArrow->SetLineColor(kGray + 2);
    bandArrow->SetFillColor(kGray + 2);
    bandArrow->Draw();

    TLatex text;
    text.SetTextAlign(21);
    text.SetTextSize(0.026);
    text.DrawLatex(0.5 * (bandLo + bandHi), 0.72 * top,
        Form("#LT#beta_{T}#GT #pm 1 RMS:  #color[2]{S %.1f%%}  #color[4]{M %.1f%%}", bandSig, bandMix));
    text.DrawLatex(0.5 * meanSig, 0.88 * top,
        Form("#splitline{#beta_{T} < #LT#beta_{T}#GT}{#color[2]{S %.1f%%}  #color[4]{M %.1f%%}}", belowSig, belowMix));
    text.DrawLatex(0.5 * (meanSig + 1.0), 0.88 * top,
        Form("#splitline{#beta_{T} > #LT#beta_{T}#GT}{#color[2]{S %.1f%%}  #color[4]{M %.1f%%}}", 100.0 - belowSig, 100.0 - belowMix));

    TLegend* legendDiv = new TLegend(0.20, 0.43, 0.50, 0.60);
    legendDiv->SetBorderSize(0);
    legendDiv->SetFillStyle(0);
    legendDiv->SetTextSize(0.024);
    legendDiv->AddEntry(hSig, Form("Signal %s", charge), "f");
    legendDiv->AddEntry(hMix, Form("Mixed %s", charge), "f");
    legendDiv->AddEntry(divMean, Form("#LT#beta_{T}#GT = %.4f", meanSig), "l");
    legendDiv->AddEntry(band, Form("#pm 1 RMS (%.3f)", rmsSig), "f");
    legendDiv->Draw();

    drawCMSHeaders("#bf{CMS} #it{Work in Progress}",
                   Form("PbPb 2.76 TeV | HF bin: %.0f - %.0f", bin_low, bin_high));

    canvasDiv->SaveAs(Form("./imgs/test/BetaT/betaT_div_%s_%.0f-%.0f.png", charge, bin_low, bin_high));

    delete legendDiv;
    delete bandArrow;
    delete divLo;
    delete divHi;
    delete divMean;
    delete band;
    delete canvasDiv;

    delete lineSig;
    delete lineMix;
    delete legend;
    delete canvas;
    delete hSig;
    delete hMix;
}

int main() {
    // to compile use:
    // g++ -std=c++17 -pthread betaPlots.cpp -o betaPlots `root-config --cflags --libs` -lGenVector
    // to run use:
    // ./betaPlots
    double bins[] = {3200, 3250, 3300, 3350, 3400, 3450, 3500, 3550, 3600, 3800};

    for (size_t i = 0; i + 1 < sizeof(bins) / sizeof(bins[0]); ++i) {
        betaPlot(bins[i], bins[i + 1], "qlcms", "SS", "./data/signal_mix/set_12");
        betaPlot(bins[i], bins[i + 1], "qlcms_OS", "OS", "./data/signal_mix/set_13");
    }

    return 0;
}
