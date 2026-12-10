// OS staged fits with the novel method (slide 9, SPRACE Opposite Sign Coulomb presentation).
//   C_OS(q) = N (1 + eps q) [ 1 - lambda + lambda K_OS(Q; R, alpha) ],  Q = q sqrt(1 - beta_T^2/3)
// K_OS: CoulCorrCalc in OS mode (negative eta, no exchange term; Aug 2026 emails), beta_T = <beta_T>_OS.
// N and eps are free in every stage (same treatment as osFromSS "osbase").
//   stage 0 : lambda, R, alpha fixed to SS (prediction)
//   stage 1 : lambda free;                 R, alpha fixed to SS
//   stage 2 : lambda, R free;              alpha fixed to SS
//   stage 3 : lambda, R, alpha free        (several starting points, best chi2 kept)
// SS parameters: ./data/betaScanFit/betaScan_SS_CENTHF_<lo>-<hi>_meanonly.csv (betaScanFit --mean).
// Fit range 0.02-0.2 GeV, normalization 6.82-8.4 GeV, as in betaScanFit. Single thread.
//
// compile (from build/):
//   g++ -O2 -std=c++17 osStagedFit.cpp ../external/CoulCorrLevyIntegral/CoulCorrCalc.cpp \
//     ../external/CoulCorrLevyIntegral/HypCalculator.cpp ../external/CoulCorrLevyIntegral/functions.cpp \
//     -I../external/CoulCorrLevyIntegral -isystem /opt/apps/anaconda3/include \
//     -o osStagedFit `root-config --cflags --libs` -lMinuit2
// run: nice -n 19 ./osStagedFit 3200 3250 [--kconly]
//   --kconly : lambda fixed to 1 (C_OS = N (1 + eps q) K_OS, no core-halo); stages 0, 2, 3 only.

#include "../include/ratiosAndFits.h"
#include "CoulCorrCalc.h"

#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>

#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {
constexpr double kFitMin = 0.02, kFitMax = 0.2;
constexpr double kNormMin = 6.82, kNormMax = 8.4;
const double kLow[5] = {0.5, -1e9, 0.0, 0.5, 0.3};   // N, eps, lambda, R, alpha limits
const double kHigh[5] = {1.5, 1e9, 1.5, 30.0, 2.0};
const char* kName[5] = {"N", "eps", "lambda", "R", "alpha"};
bool gKCOnly = false;
std::string sfx() { return gKCOnly ? "_kconly" : ""; }

struct Pt { double q, c, e; };

struct Fit {
    int stage = 0;
    std::array<double, 5> x{}, e{};
    std::array<bool, 5> fixed{};
    double cov[5][5] = {};
    double chi2 = 0;
    int ndf = 0, status = -1, covStatus = -1;
    double edm = 0;
};

struct Model {
    CoulCorrCalc os{true};
    double qs;
    explicit Model(double beta) : qs(std::sqrt(1.0 - beta * beta / 3.0)) { os.SetBetaT(beta); }
    double operator()(double q, const double* p) {
        return p[0] * (1 + p[1] * q) * (1 - p[2] + p[2] * os.CoulCorrValue(p[4], p[3], q * qs));
    }
};

Fit runFit(Model& m, const std::vector<Pt>& pts, std::array<double, 5> start, std::array<bool, 5> fixed, int stage) {
    auto chi2 = [&](const double* p) {
        double s = 0;
        for (const auto& pt : pts) { const double d = (pt.c - m(pt.q, p)) / pt.e; s += d * d; }
        return s;
    };
    std::unique_ptr<ROOT::Math::Minimizer> min(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
    min->SetMaxFunctionCalls(20000);
    min->SetTolerance(0.01);
    min->SetPrintLevel(0);
    ROOT::Math::Functor f(chi2, 5);
    min->SetFunction(f);
    const double step[5] = {0.01, 0.01, 0.05, 0.5, 0.05};
    for (int i = 0; i < 5; ++i) {
        if (i == 1) min->SetVariable(i, kName[i], start[i], step[i]);
        else min->SetLimitedVariable(i, kName[i], start[i], step[i], kLow[i], kHigh[i]);
        if (fixed[i]) min->FixVariable(i);
    }
    min->Minimize();
    min->Hesse();
    Fit r;
    r.stage = stage;
    r.fixed = fixed;
    int nfree = 0;
    for (int i = 0; i < 5; ++i) {
        r.x[i] = min->X()[i];
        r.e[i] = fixed[i] ? 0 : min->Errors()[i];
        nfree += !fixed[i];
        for (int j = 0; j < 5; ++j) r.cov[i][j] = (fixed[i] || fixed[j]) ? 0 : min->CovMatrix(i, j);
    }
    r.chi2 = min->MinValue();
    r.ndf = static_cast<int>(pts.size()) - nfree;
    r.status = min->Status();
    r.covStatus = min->CovMatrixStatus();
    r.edm = min->Edm();
    return r;
}

std::string atLimit(const Fit& f) {
    std::string s;
    for (int i : {2, 3, 4}) {
        if (f.fixed[i]) continue;
        const double tol = 1e-3 * (kHigh[i] - kLow[i]);
        if (f.x[i] - kLow[i] < tol) s += std::string(kName[i]) + "@low ";
        if (kHigh[i] - f.x[i] < tol) s += std::string(kName[i]) + "@high ";
    }
    return s.empty() ? "none" : s;
}

void plotStage(const Fit& f, Model& m, const TGraphErrors* gAll, const std::array<double, 3>& ssPar,
               double lo, double hi) {
    const char* stageTxt[4] = {"stage 0: #lambda, R, #alpha fixed to SS",
                               "stage 1: #lambda free; R, #alpha from SS",
                               "stage 2: #lambda, R free; #alpha from SS",
                               "stage 3: #lambda, R, #alpha free"};
    const char* stageKC[4] = {"K_{C} only (#lambda = 1): R, #alpha from SS", "",
                              "K_{C} only (#lambda = 1): R free; #alpha from SS",
                              "K_{C} only (#lambda = 1): R, #alpha free"};
    gStyle->SetOptStat(0);
    const double fUp = 0.70, fDn = 0.30, yMin = 0.98, yMax = 1.20;
    const int cCurve = TColor::GetColor("#175E54");
    auto* cv = new TCanvas(Form("c%d", f.stage), "", 1000, 1000);
    auto* up = new TPad("up", "", 0, fDn, 1, 1);
    auto* dn = new TPad("dn", "", 0, 0, 1, fDn);
    up->SetLeftMargin(.18); up->SetRightMargin(.13); up->SetTopMargin(.08); up->SetBottomMargin(.015);
    dn->SetLeftMargin(.18); dn->SetRightMargin(.13); dn->SetTopMargin(.02); dn->SetBottomMargin(.13 / fDn);
    up->SetTicks(1, 1); dn->SetTicks(1, 1);
    up->Draw(); dn->Draw();

    up->cd();
    auto* fr = up->DrawFrame(0.0, yMin, 0.3, yMax);
    fr->SetTitle("");
    fr->GetYaxis()->SetTitle("C_{OS} = S_{OS}/M_{OS}");
    fr->GetXaxis()->SetLabelSize(0);
    fr->GetYaxis()->SetTitleSize(.038 / fUp); fr->GetYaxis()->SetLabelSize(.033 / fUp);
    fr->GetYaxis()->SetTitleOffset(1.9 * fUp);
    fr->GetXaxis()->SetNdivisions(505);
    auto* unity = new TLine(0, 1, 0.3, 1); unity->SetLineStyle(2); unity->SetLineColor(kGray + 2); unity->Draw();
    for (double x : {kFitMin, kFitMax}) {
        auto* l = new TLine(x, yMin, x, yMax); l->SetLineStyle(3); l->SetLineWidth(2); l->SetLineColor(kGray + 2); l->Draw();
    }
    auto* gD = (TGraphErrors*)gAll->Clone();
    gD->SetMarkerStyle(24); gD->SetMarkerSize(.65); gD->SetMarkerColor(kBlack); gD->SetLineColor(kBlack);
    gD->Draw("P E SAME");
    auto* gM = new TGraph();
    for (double q = 0.001; q <= 0.3001; q += 0.001) gM->SetPoint(gM->GetN(), q, m(q, f.x.data()));
    gM->SetLineColor(cCurve); gM->SetLineWidth(3); gM->Draw("L SAME");
    TLatex tx; tx.SetTextFont(42); tx.SetTextSize(.024 / fUp); tx.SetTextColor(kGray + 2); tx.SetTextAlign(21);
    tx.DrawLatex(0.5 * (kFitMin + kFitMax), yMin + 0.006, "OS fit range");
    tx.DrawLatex(0.25, yMin + 0.006, "extension");
    tx.SetTextAngle(90); tx.SetTextAlign(12);
    tx.DrawLatex(0.5 * kFitMin + 0.003, yMin + 0.006, "extension");
    auto* lg = new TLegend(.40, .56, .85, .70);
    lg->SetFillStyle(0); lg->SetBorderSize(0); lg->SetTextFont(42); lg->SetTextSize(.027 / fUp);
    lg->AddEntry(gD, "OS: signal / mixing", "lep");
    lg->AddEntry(gM, "OS: novel method fit", "l");
    lg->Draw();
    TLatex par; par.SetNDC(); par.SetTextFont(42); par.SetTextSize(.022 / fUp);
    par.DrawLatex(.41, .50, gKCOnly ? stageKC[f.stage] : stageTxt[f.stage]);
    auto val = [&](int i) {
        return f.fixed[i] ? TString(Form("%.3g", f.x[i])) : TString(Form("%.3g#pm%.2g", f.x[i], f.e[i]));
    };
    par.DrawLatex(.41, .45, Form("#lambda = %s, R = %s fm, #alpha = %s", val(2).Data(), val(3).Data(), val(4).Data()));
    par.DrawLatex(.41, .40, Form("N = %.4f, #varepsilon = %.4f   #chi^{2}/ndf = %.0f/%d", f.x[0], f.x[1], f.chi2, f.ndf));
    par.DrawLatex(.41, .35, Form("SS: #lambda = %.2f, R = %.2f fm, #alpha = %.2f", ssPar[0], ssPar[1], ssPar[2]));
    up->RedrawAxis();
    drawCMSHeaders("#bf{CMS} #it{Work in Progress}", Form("PbPb 2.76 TeV | OS | HF bin: %.0f - %.0f", lo, hi));

    dn->cd();
    const double pMin = -6, pMax = 10;
    auto* fr2 = dn->DrawFrame(0.0, pMin, 0.3, pMax);
    fr2->SetTitle("");
    fr2->GetXaxis()->SetTitle("q_{LCMS} [GeV/c]");
    fr2->GetYaxis()->SetTitle("(data-fit)/#sigma");
    fr2->GetXaxis()->SetTitleSize(.038 / fDn); fr2->GetXaxis()->SetLabelSize(.033 / fDn);
    fr2->GetYaxis()->SetTitleSize(.030 / fDn); fr2->GetYaxis()->SetLabelSize(.033 / fDn);
    fr2->GetXaxis()->SetTitleOffset(1.05); fr2->GetYaxis()->SetTitleOffset(2.3 * fDn);
    fr2->GetXaxis()->SetNdivisions(505); fr2->GetYaxis()->SetNdivisions(504);
    auto* l0 = new TLine(0, 0, 0.3, 0); l0->SetLineColor(cCurve); l0->SetLineWidth(2); l0->Draw();
    for (double x : {kFitMin, kFitMax}) {
        auto* l = new TLine(x, pMin, x, pMax); l->SetLineStyle(3); l->SetLineWidth(2); l->SetLineColor(kGray + 2); l->Draw();
    }
    auto* gP = new TGraph();
    for (int i = 0; i < gAll->GetN(); ++i) {
        const double q = gAll->GetPointX(i);
        gP->SetPoint(gP->GetN(), q, (gAll->GetPointY(i) - m(q, f.x.data())) / gAll->GetErrorY(i));
    }
    gP->SetMarkerStyle(24); gP->SetMarkerSize(.55); gP->SetMarkerColor(kBlack); gP->Draw("P SAME");
    dn->RedrawAxis();

    gSystem->mkdir("./imgs/test/OSCoulomb/", kTRUE);
    for (const char* ext : {"png", "pdf"})
        cv->SaveAs(Form("./imgs/test/OSCoulomb/osStaged%s_stage%d_CENTHF_%.0f-%.0f.%s", sfx().c_str(), f.stage, lo, hi, ext));
}
} // namespace

int main(int argc, char** argv) {
    if (argc == 4 && std::string(argv[3]) == "--kconly") { gKCOnly = true; --argc; }
    if (argc != 3) { std::cerr << "usage: osStagedFit <hf_low> <hf_high> [--kconly]\n"; return 1; }
    const double lo = std::stod(argv[1]), hi = std::stod(argv[2]);
    gROOT->SetBatch(kTRUE);

    double ss[10];
    {
        std::ifstream in(Form("./data/betaScanFit/betaScan_SS_CENTHF_%.0f-%.0f_meanonly.csv", lo, hi));
        std::string line;
        bool ok = false;
        while (std::getline(in, line)) {
            if (line.rfind("mean,", 0) != 0) continue;
            std::stringstream s(line.substr(5)); std::string t; int k = 0;
            while (std::getline(s, t, ',') && k < 10) ss[k++] = std::stod(t);
            ok = true;
        }
        if (!ok) { std::cerr << "run ./betaScanFit --mean " << lo << " " << hi << " first\n"; return 1; }
    }
    // ss: betaT, N, eN, eps, eEps, lambda, eLambda, R, eR, alpha
    const double lamSS = ss[5], eLamSS = ss[6], RSS = ss[7], eRSS = ss[8], aSS = ss[9];

    TString pat = resolveSignalMixSearchPatternWhere("qlcms_OS", "CENTHF", 0.95, lo, hi, "./data/signal_mix/set_13");
    TH1D* sig = getHistogram(pat.Data(), "hSigOS");
    TH1D* mix = getHistogram(pat.Data(), "hMixOS");
    TH1D* bet = getHistogram(pat.Data(), "hSigBetaTOS");
    if (!sig || !mix || !bet) return 1;
    const double beta = bet->GetMean();
    const int n1 = sig->FindBin(kNormMin), n2 = sig->FindBin(kNormMax) - 1;
    const double A = mix->Integral(n1, n2) / sig->Integral(n1, n2);
    std::vector<Pt> pts;
    auto* gAll = new TGraphErrors();
    for (int b = 1; b <= sig->GetNbinsX(); ++b) {
        const double q = sig->GetBinCenter(b);
        if (q > 0.3) break;
        const double s = sig->GetBinContent(b), mm = mix->GetBinContent(b);
        if (s <= 0 || mm <= 0) continue;
        const double c = A * s / mm, e = c * std::hypot(sig->GetBinError(b) / s, mix->GetBinError(b) / mm);
        gAll->SetPoint(gAll->GetN(), q, c); gAll->SetPointError(gAll->GetN() - 1, 0, e);
        if (q >= kFitMin && q <= kFitMax) pts.push_back({q, c, e});
    }

    Model m(beta);
    std::vector<Fit> fits;
    if (gKCOnly) {
        // literal C = K_OS (N = 1, eps = 0, lambda = 1) with the SS source, no fit
        double c2 = 0;
        const double p[5] = {1, 0, 1, RSS, aSS};
        for (const auto& pt : pts) { const double d = (pt.c - m(pt.q, p)) / pt.e; c2 += d * d; }
        std::cout << Form("pure K_OS (N=1, eps=0, lambda=1, SS R/alpha): chi2/ndf = %.1f/%zu\n", c2, pts.size());
        fits.push_back(runFit(m, pts, {1, 0, 1, RSS, aSS}, {false, false, true, true, true}, 0));
        fits.push_back(runFit(m, pts, {fits[0].x[0], fits[0].x[1], 1, RSS, aSS}, {false, false, true, false, true}, 2));
    } else {
    fits.push_back(runFit(m, pts, {1, 0, lamSS, RSS, aSS}, {false, false, true, true, true}, 0));
    fits.push_back(runFit(m, pts, {fits[0].x[0], fits[0].x[1], lamSS, RSS, aSS}, {false, false, false, true, true}, 1));
    fits.push_back(runFit(m, pts, {fits[1].x[0], fits[1].x[1], fits[1].x[2], RSS, aSS}, {false, false, false, false, true}, 2));
    }
    const Fit& prev = fits.back();
    // stage 3: several starting points; keep the lowest chi2 among converged fits (any if none converged)
    std::vector<Fit> s3;
    for (double a0 : {aSS, 1.0, 1.6, 2.0})
        for (double r0 : {RSS, prev.x[3]}) {
            Fit f = runFit(m, pts, {prev.x[0], prev.x[1], prev.x[2], r0, a0}, {false, false, gKCOnly, false, false}, 3);
            std::cout << Form("  stage3 start alpha0=%.2f R0=%.2f -> lambda=%.3f R=%.2f alpha=%.3f chi2=%.2f status=%d cov=%d\n",
                              a0, r0, f.x[2], f.x[3], f.x[4], f.chi2, f.status, f.covStatus);
            s3.push_back(f);
        }
    Fit best = s3[0];
    bool bestOk = best.status == 0;
    for (const auto& f : s3) {
        const bool ok = f.status == 0;
        if ((ok && !bestOk) || (ok == bestOk && f.chi2 < best.chi2)) { best = f; bestOk = ok; }
    }
    fits.push_back(best);

    std::cout << Form("\nHF %.0f-%.0f  <betaT>_OS=%.5f  points=%zu  SS: lambda=%.4f+-%.4f R=%.3f+-%.3f alpha=%.4f\n",
                      lo, hi, beta, pts.size(), lamSS, eLamSS, RSS, eRSS, aSS);
    std::ofstream csv(Form("./data/osCoulombPrediction/osStaged%s_CENTHF_%.0f-%.0f.csv", sfx().c_str(), lo, hi));
    csv << "stage,N,eN,eps,eEps,lambda,eLambda,R_fm,eR_fm,alpha,eAlpha,chi2,ndf,status,covStatus,edm,corr_lambda_R,corr_lambda_alpha,corr_R_alpha,atLimit\n";
    csv << std::setprecision(8);
    for (const auto& f : fits) {
        auto corr = [&](int i, int j) { return (f.e[i] > 0 && f.e[j] > 0) ? f.cov[i][j] / (f.e[i] * f.e[j]) : 0.0; };
        std::cout << Form("stage %d: N=%.5f+-%.5f eps=%+.4f+-%.4f lambda=%.4f+-%.4f R=%.3f+-%.3f alpha=%.4f+-%.4f "
                          "chi2/ndf=%.1f/%d status=%d cov=%d edm=%.1e corr(l,R)=%+.2f corr(l,a)=%+.2f corr(R,a)=%+.2f limits=%s\n",
                          f.stage, f.x[0], f.e[0], f.x[1], f.e[1], f.x[2], f.e[2], f.x[3], f.e[3], f.x[4], f.e[4],
                          f.chi2, f.ndf, f.status, f.covStatus, f.edm, corr(2, 3), corr(2, 4), corr(3, 4), atLimit(f).c_str());
        csv << f.stage;
        for (int i = 0; i < 5; ++i) csv << ',' << f.x[i] << ',' << f.e[i];
        csv << ',' << f.chi2 << ',' << f.ndf << ',' << f.status << ',' << f.covStatus << ',' << f.edm << ','
            << corr(2, 3) << ',' << corr(2, 4) << ',' << corr(3, 4) << ',' << atLimit(f) << '\n';
    }
    for (const auto& f : fits) plotStage(f, m, gAll, {lamSS, RSS, aSS}, lo, hi);
    return 0;
}
