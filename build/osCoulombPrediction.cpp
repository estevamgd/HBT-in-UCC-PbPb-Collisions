// Opposite-sign (OS) Coulomb test with the novel method (CoulCorrLevyIntegral, Nagy et al.).
//
// Hypothesis: the low-q OS enhancement is the attractive Coulomb interaction of pi+pi-
// pairs emitted by the SAME Levy source that produces the same-sign (SS) Bose-Einstein peak.
//
// For each HF bin, in q_LCMS, with beta_T fixed to the measured mean of the signal pairs
// (R was verified not to depend on beta_T, see betaScanFit.cpp):
//   Q   = q sqrt(1 - beta_T^2/3)  and  CoulCorrCalc::SetBetaT(beta_T)   (as in betaScanFit)
//   SS: C = N (1 + eps q) { 1 - lambda + lambda K_SS(Q; R, alpha) [1 + exp(-(qR/hbar c)^alpha)] }
//   OS: C = N (1 + eps q) { 1 - lambda + lambda K_OS(Q; R, alpha) }
// K_OS: OS mode of CoulCorrCalc (negative eta, no exchange term; Aug 2026 emails).
//
// Steps per HF bin (fit range 0.02-0.2 GeV, normalization 6.82-8.4 GeV, as in betaScanFit):
//   ss     : SS fit (alpha=1 fixed, then free) -> lambda, R, alpha and their covariance
//   P0     : OS prediction, lambda, R, alpha from SS, N=1, eps=0 (no free parameter)
//   P1     : OS prediction, lambda, R, alpha from SS, N and eps free   <- main test
//   null   : OS with lambda=0 (baseline only), N and eps free
//   S1     : lambda free (R, alpha from SS)
//   S2     : lambda, R free (alpha from SS)
//   S3     : lambda, R, alpha free (seeded from SS)
// The P1 band propagates the SS (lambda, R, alpha) covariance linearly.
//
// compile (from build/):
//   g++ -O2 -std=c++17 -pthread osCoulombPrediction.cpp \
//     ../external/CoulCorrLevyIntegral/CoulCorrCalc.cpp \
//     ../external/CoulCorrLevyIntegral/HypCalculator.cpp \
//     ../external/CoulCorrLevyIntegral/functions.cpp \
//     -I../external/CoulCorrLevyIntegral -isystem /opt/apps/anaconda3/include \
//     -o osCoulombPrediction `root-config --cflags --libs` -lMinuit2 -lGenVector
// run:
//   nice -n 19 ./osCoulombPrediction             (all nine HF bins, sequential, ONE core)
//   nice -n 19 ./osCoulombPrediction 3200 3250   (one bin)
//   add --staged to also run S2/S3 (R and alpha free in OS; slow, poorly constrained)
//   ./osCoulombPrediction --kcheck               (K_OS at beta_T = 0 vs <beta_T>)

#include "../include/ratiosAndFits.h"
#include "CoulCorrCalc.h"

#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TGraphAsymmErrors.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>

#include <algorithm>
#include <array>
#include <sstream>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

namespace {

constexpr double kHbarC = 0.1973269804; // GeV fm
constexpr double kFitMin = 0.02, kFitMax = 0.2;
constexpr double kNormMin = 6.82, kNormMax = 8.4;
const char* kSSDir = "./data/signal_mix/set_12";
const char* kOSDir = "./data/signal_mix/set_13";
const char* kOutData = "./data/osCoulombPrediction/";
const char* kOutImg = "./imgs/test/OSCoulomb/";
constexpr int kNMaxIter = 3;       // CoulCorrCalc defaults, as in the betaScanFit CSVs
constexpr double kEpsTol = 1e-2;
bool gStaged = false;

struct Point { double q, c, err; };

std::vector<Point> buildRatio(TH1D* sig, TH1D* mix, double qmin, double qmax) {
    const int n1 = sig->FindBin(kNormMin), n2 = sig->FindBin(kNormMax) - 1;
    const double A = mix->Integral(n1, n2) / sig->Integral(n1, n2);
    std::vector<Point> pts;
    for (int b = 1; b <= sig->GetNbinsX(); ++b) {
        const double q = sig->GetBinCenter(b);
        if (q < qmin || q > qmax) continue;
        const double s = sig->GetBinContent(b), m = mix->GetBinContent(b);
        if (s <= 0 || m <= 0) continue;
        const double c = A * s / m;
        const double rs = sig->GetBinError(b) / s, rm = mix->GetBinError(b) / m;
        pts.push_back({q, c, c * std::sqrt(rs * rs + rm * rm)});
    }
    return pts;
}

// Coulomb factor at q_LCMS for fixed beta_T. One instance per thread.
struct Coulomb {
    std::unique_ptr<CoulCorrCalc> calc;
    double qScale;
    Coulomb(bool os, double beta) : calc(new CoulCorrCalc(os)),
        qScale(std::sqrt(1.0 - beta * beta / 3.0)) {
        calc->SetIntegrationProperties(kNMaxIter, kEpsTol);
        calc->SetBetaT(beta);
    }
    double K(double alpha, double R, double q) { return calc->CoulCorrValue(alpha, R, q * qScale); }
};

double model(Coulomb& cc, bool os, double q, const double* p) {
    const double N = p[0], eps = p[1], lam = p[2], R = p[3], alpha = p[4];
    double core = cc.K(alpha, R, q);
    if (!os) core *= 1.0 + std::exp(-std::pow(q * R / kHbarC, alpha));
    return N * (1.0 + eps * q) * (1.0 - lam + lam * core);
}

const char* kParNames[5] = {"N", "eps", "lambda", "R", "alpha"};

struct Fit {
    std::string label;
    std::array<double, 5> x{}, e{};
    std::array<std::array<double, 5>, 5> cov{};
    std::array<bool, 5> fixed{};
    double chi2 = 0;
    int ndf = 0, status = -1, covStatus = -1;
};

// Generic fit. init: starting values; fixed[i]: parameter kept at init.
// stagedAlpha: alpha fixed at 1 first, then released (SS procedure).
// When lambda, R and alpha are all fixed, K is evaluated once per point.
Fit doFit(const std::vector<Point>& pts, bool os, double beta, const std::string& label,
          std::array<double, 5> init, std::array<bool, 5> fixed, bool stagedAlpha = false) {
    Coulomb cc(os, beta);
    const bool coulFixed = fixed[3] && fixed[4];
    std::vector<double> Kc;
    if (coulFixed)
        for (const auto& pt : pts) Kc.push_back(cc.K(init[4], init[3], pt.q));

    auto chi2 = [&](const double* p) {
        double sum = 0;
        for (size_t i = 0; i < pts.size(); ++i) {
            const auto& pt = pts[i];
            double f;
            if (coulFixed) {
                double core = Kc[i];
                if (!os) core *= 1.0 + std::exp(-std::pow(pt.q * p[3] / kHbarC, p[4]));
                f = p[0] * (1.0 + p[1] * pt.q) * (1.0 - p[2] + p[2] * core);
            } else {
                f = model(cc, os, pt.q, p);
            }
            const double d = (pt.c - f) / pt.err;
            sum += d * d;
        }
        return sum;
    };

    std::unique_ptr<ROOT::Math::Minimizer> min(
        ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
    min->SetMaxFunctionCalls(20000);
    min->SetTolerance(0.01);
    min->SetPrintLevel(0);
    ROOT::Math::Functor fn(chi2, 5);
    min->SetFunction(fn);
    min->SetLimitedVariable(0, "N", init[0], 0.01, 0.5, 1.5);
    min->SetVariable(1, "eps", init[1], 0.01);
    min->SetLimitedVariable(2, "lambda", init[2], 0.05, 0.0, 1.5);
    min->SetLimitedVariable(3, "R", init[3], 0.5, 0.5, 30.0);
    min->SetLimitedVariable(4, "alpha", init[4], 0.05, 0.3, 2.0);
    for (int i = 0; i < 5; ++i) if (fixed[i]) min->FixVariable(i);

    if (stagedAlpha && !fixed[4]) {
        min->SetVariableValue(4, 1.0);
        min->FixVariable(4);
        min->Minimize();
        min->ReleaseVariable(4);
    }
    min->Minimize();
    min->Hesse();

    Fit r;
    r.label = label;
    r.fixed = fixed;
    int nfree = 0;
    for (int i = 0; i < 5; ++i) {
        r.x[i] = min->X()[i];
        r.e[i] = fixed[i] ? 0.0 : min->Errors()[i];
        if (!fixed[i]) ++nfree;
        for (int j = 0; j < 5; ++j) r.cov[i][j] = (fixed[i] || fixed[j]) ? 0.0 : min->CovMatrix(i, j);
    }
    r.chi2 = min->MinValue();
    r.ndf = static_cast<int>(pts.size()) - nfree;
    r.status = min->Status();
    r.covStatus = min->CovMatrixStatus();
    return r;
}

// chi2 of a fully fixed parameter set (P0).
Fit evalFixed(const std::vector<Point>& pts, double beta, const std::string& label,
              const std::array<double, 5>& p) {
    Coulomb cc(true, beta);
    Fit r;
    r.label = label;
    r.x = p;
    r.fixed = {true, true, true, true, true};
    for (const auto& pt : pts) {
        const double d = (pt.c - model(cc, true, pt.q, p.data())) / pt.err;
        r.chi2 += d * d;
    }
    r.ndf = static_cast<int>(pts.size());
    r.status = 0;
    r.covStatus = 3;
    return r;
}

struct BinResult {
    double lo = 0, hi = 0, betaSS = 0, betaOS = 0;
    int nOS = 0;
    double chi2P1Band = 0;            // P1 chi2 with the SS band added in quadrature
    double chi2Low = 0, chi2LowBand = 0; int nLow = 0; // q < 0.02 (not fitted)
    std::vector<std::array<double, 5>> low; // q, data, err, P1, band
    Fit ss, p0, p1, null_, s1, s2, s3;
    // P1 curve and 1-sigma band (SS covariance of lambda, R, alpha) on a display grid
    std::vector<double> gq, gP1, gBand, gP0, gS3;
};

TString patternFor(const char* mode, double lo, double hi, const char* dir) {
    return resolveSignalMixSearchPatternWhere(mode, "CENTHF", 0.95, lo, hi, dir);
}

void writeCsv(const BinResult& b) {
    gSystem->mkdir(kOutData, kTRUE);
    std::ofstream out(Form("%sosCoulomb_CENTHF_%.0f-%.0f.csv", kOutData, b.lo, b.hi));
    out << "label,betaT,N,eN,eps,eEps,lambda,eLambda,R_fm,eR_fm,alpha,eAlpha,chi2,ndf,status,covStatus,corrLambdaR,corrRAlpha,corrLambdaAlpha\n";
    out << std::setprecision(8);
    for (const Fit* f : {&b.ss, &b.p0, &b.p1, &b.null_, &b.s1, &b.s2, &b.s3}) {
        auto corr = [&](int i, int j) {
            return (f->e[i] > 0 && f->e[j] > 0) ? f->cov[i][j] / (f->e[i] * f->e[j]) : 0.0;
        };
        out << f->label << ',' << (f == &b.ss ? b.betaSS : b.betaOS);
        for (int i = 0; i < 5; ++i) out << ',' << f->x[i] << ',' << f->e[i];
        out << ',' << f->chi2 << ',' << f->ndf << ',' << f->status << ',' << f->covStatus << ','
            << corr(2, 3) << ',' << corr(3, 4) << ',' << corr(2, 4) << '\n';
    }
}

BinResult runBin(double lo, double hi) {
    BinResult b;
    b.lo = lo; b.hi = hi;
    TString pSS = patternFor("qlcms", lo, hi, kSSDir);
    TString pOS = patternFor("qlcms_OS", lo, hi, kOSDir);
    TH1D* sigSS = getHistogram(pSS.Data(), "hSigSS");
    TH1D* mixSS = getHistogram(pSS.Data(), "hMixSS");
    TH1D* betSS = getHistogram(pSS.Data(), "hSigBetaTSS");
    TH1D* sigOS = getHistogram(pOS.Data(), "hSigOS");
    TH1D* mixOS = getHistogram(pOS.Data(), "hMixOS");
    TH1D* betOS = getHistogram(pOS.Data(), "hSigBetaTOS");
    if (!sigSS || !mixSS || !betSS || !sigOS || !mixOS || !betOS) {
        std::cerr << "Missing histograms for bin " << lo << "-" << hi << std::endl;
        return b;
    }
    b.betaSS = betSS->GetMean();
    b.betaOS = betOS->GetMean();
    const auto ptsSS = buildRatio(sigSS, mixSS, kFitMin, kFitMax);
    const auto ptsOS = buildRatio(sigOS, mixOS, kFitMin, kFitMax);
    b.nOS = static_cast<int>(ptsOS.size());

    using A5 = std::array<double, 5>;
    using B5 = std::array<bool, 5>;
    // 1) SS fit, same procedure as betaScanFit (mean beta_T)
    b.ss = doFit(ptsSS, false, b.betaSS, "ss", {1.0, 0.0, 0.5, 6.0, 1.0},
                 {false, false, false, false, false}, true);
    const double lam = b.ss.x[2], R = b.ss.x[3], al = b.ss.x[4];

    // 2) OS prediction and staged fits
    b.p0 = evalFixed(ptsOS, b.betaOS, "P0_pred_N1", {1.0, 0.0, lam, R, al});
    b.p1 = doFit(ptsOS, true, b.betaOS, "P1_pred_baseline", {1.0, 0.0, lam, R, al},
                 {false, false, true, true, true});
    b.null_ = doFit(ptsOS, true, b.betaOS, "null_lambda0", {1.0, 0.0, 0.0, R, al},
                    {false, false, true, true, true});
    b.s1 = doFit(ptsOS, true, b.betaOS, "S1_lambda", {b.p1.x[0], b.p1.x[1], lam, R, al},
                 {false, false, false, true, true});
    b.s2.label = "S2_lambda_R(skipped)"; b.s3.label = "S3_lambda_R_alpha(skipped)";
    b.s2.fixed = b.s3.fixed = {true, true, true, true, true};
    if (gStaged) {
    b.s2 = doFit(ptsOS, true, b.betaOS, "S2_lambda_R", {b.s1.x[0], b.s1.x[1], b.s1.x[2], R, al},
                 {false, false, false, false, true});
    b.s3 = doFit(ptsOS, true, b.betaOS, "S3_lambda_R_alpha",
                 {b.s2.x[0], b.s2.x[1], b.s2.x[2], b.s2.x[3], al},
                 {false, false, false, false, false});
    }

    // P1 value and 1-sigma band (linear propagation of the SS lambda, R, alpha covariance)
    Coulomb cb(true, b.betaOS);
    auto p1AndBand = [&](double q, double& f, double& sig) {
        A5 p = {b.p1.x[0], b.p1.x[1], lam, R, al};
        f = model(cb, true, q, p.data());
        double grad[3];
        for (int k = 0; k < 3; ++k) {
            const int i = 2 + k;
            const double h = 0.5 * b.ss.e[i];
            A5 pu = p, pd = p;
            pu[i] += h; pd[i] -= h;
            grad[k] = (model(cb, true, q, pu.data()) - model(cb, true, q, pd.data())) / (2 * h);
        }
        double var = 0;
        for (int k = 0; k < 3; ++k)
            for (int l = 0; l < 3; ++l) var += grad[k] * grad[l] * b.ss.cov[2 + k][2 + l];
        sig = std::sqrt(std::max(var, 0.0));
    };
    for (const auto& pt : ptsOS) {
        double f, sg; p1AndBand(pt.q, f, sg);
        b.chi2P1Band += (pt.c - f) * (pt.c - f) / (pt.err * pt.err + sg * sg);
    }
    for (const auto& pt : buildRatio(sigOS, mixOS, 0.0, kFitMin)) {
        if (pt.q >= kFitMin) continue;
        double f, sg; p1AndBand(pt.q, f, sg);
        b.chi2Low += (pt.c - f) * (pt.c - f) / (pt.err * pt.err);
        b.chi2LowBand += (pt.c - f) * (pt.c - f) / (pt.err * pt.err + sg * sg);
        ++b.nLow;
        b.low.push_back({pt.q, pt.c, pt.err, f, sg});
    }

    // 3) display curves and the P1 band from the SS (lambda, R, alpha) covariance
    Coulomb cc(true, b.betaOS);
    for (double q = 0.004; q <= 0.3001; q += 0.002) {
        A5 p = {b.p1.x[0], b.p1.x[1], lam, R, al};
        const double f = model(cc, true, q, p.data());
        double grad[3];
        for (int k = 0; k < 3; ++k) {
            const int i = 2 + k;
            const double h = 0.5 * b.ss.e[i];
            A5 pu = p, pd = p;
            pu[i] += h; pd[i] -= h;
            grad[k] = (model(cc, true, q, pu.data()) - model(cc, true, q, pd.data())) / (2 * h);
        }
        double var = 0;
        for (int k = 0; k < 3; ++k)
            for (int l = 0; l < 3; ++l) var += grad[k] * grad[l] * b.ss.cov[2 + k][2 + l];
        A5 p0 = {1.0, 0.0, lam, R, al};
        b.gq.push_back(q);
        b.gP1.push_back(f);
        b.gBand.push_back(std::sqrt(std::max(var, 0.0)));
        b.gP0.push_back(model(cc, true, q, p0.data()));
        if (gStaged) b.gS3.push_back(model(cc, true, q, b.s3.x.data()));
    }
    writeCsv(b);
    return b;
}

void plotBin(const BinResult& b) {
    TString pOS = patternFor("qlcms_OS", b.lo, b.hi, kOSDir);
    TH1D* sigOS = getHistogram(pOS.Data(), "hSigOS");
    TH1D* mixOS = getHistogram(pOS.Data(), "hMixOS");
    const auto all = buildRatio(sigOS, mixOS, 0.002, 0.3);

    gStyle->SetOptStat(0);
    auto* c = new TCanvas(Form("cOS_%.0f", b.lo), "", 1000, 1000);
    auto* up = new TPad("up", "", 0, 0.3, 1, 1);
    auto* dn = new TPad("dn", "", 0, 0, 1, 0.3);
    up->SetBottomMargin(0.02); up->SetLeftMargin(0.14); up->SetRightMargin(0.04);
    dn->SetTopMargin(0.02); dn->SetBottomMargin(0.32); dn->SetLeftMargin(0.14); dn->SetRightMargin(0.04);
    up->Draw(); dn->Draw();

    up->cd();
    auto* fr = new TH1F(Form("fr_%.0f", b.lo), ";q_{LCMS} (GeV);C_{OS}(q)", 10, 0, 0.3);
    fr->SetMinimum(0.985); fr->SetMaximum(1.14);
    fr->GetYaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetLabelSize(0.045);
    fr->GetYaxis()->SetTitleOffset(1.3); fr->GetXaxis()->SetLabelSize(0);
    fr->Draw();

    auto* band = new TGraphAsymmErrors();
    auto* gP1 = new TGraph(); auto* gP0 = new TGraph(); auto* gS3 = new TGraph();
    for (size_t i = 0; i < b.gq.size(); ++i) {
        band->SetPoint(i, b.gq[i], b.gP1[i]);
        band->SetPointError(i, 0, 0, b.gBand[i], b.gBand[i]);
        gP1->SetPoint(i, b.gq[i], b.gP1[i]);
        gP0->SetPoint(i, b.gq[i], b.gP0[i]);
        if (gStaged) gS3->SetPoint(i, b.gq[i], b.gS3[i]);
    }
    band->SetFillColorAlpha(kRed, 0.3);
    band->Draw("3 same");
    auto* gd = new TGraphErrors();
    auto* gdOut = new TGraphErrors();
    for (const auto& p : all) {
        TGraphErrors* g = (p.q >= kFitMin && p.q <= kFitMax) ? gd : gdOut;
        const int i = g->GetN();
        g->SetPoint(i, p.q, p.c);
        g->SetPointError(i, 0, p.err);
    }
    gd->SetMarkerStyle(20); gd->SetMarkerSize(0.5);
    gdOut->SetMarkerStyle(24); gdOut->SetMarkerSize(0.5); gdOut->SetMarkerColor(kGray + 2); gdOut->SetLineColor(kGray + 2);
    gdOut->Draw("P same");
    gd->Draw("P same");
    gP1->SetLineColor(kRed); gP1->SetLineWidth(3); gP1->Draw("L same");
    gP0->SetLineColor(kOrange + 1); gP0->SetLineWidth(2); gP0->SetLineStyle(2); gP0->Draw("L same");
    gS3->SetLineColor(kBlue); gS3->SetLineWidth(2); gS3->SetLineStyle(7); if (gStaged) gS3->Draw("L same");
    auto* l1 = new TLine(kFitMin, 0.985, kFitMin, 1.14); l1->SetLineStyle(3); l1->Draw();

    auto* leg = new TLegend(0.42, 0.50, 0.95, 0.88);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.034);
    leg->AddEntry(gd, Form("OS data, HF %.0f-%.0f GeV (fit range)", b.lo, b.hi), "pe");
    leg->AddEntry(gdOut, "OS data, outside fit range", "pe");
    leg->AddEntry(band, Form("SS source #rightarrow OS Coulomb (N, #varepsilon free) #chi^{2}/ndf=%.0f/%d", b.p1.chi2, b.p1.ndf), "lf");
    leg->AddEntry(gP0, Form("same, N=1, #varepsilon=0  #chi^{2}/ndf=%.0f/%d", b.p0.chi2, b.p0.ndf), "l");
    if (gStaged) leg->AddEntry(gS3, Form("OS free fit (#lambda,R,#alpha)  #chi^{2}/ndf=%.0f/%d", b.s3.chi2, b.s3.ndf), "l");
    leg->Draw();
    TLatex tx; tx.SetNDC(); tx.SetTextSize(0.034);
    tx.DrawLatex(0.17, 0.84, Form("SS: #lambda=%.3f#pm%.3f, R=%.2f#pm%.2f fm, #alpha=%.3f#pm%.3f",
                                   b.ss.x[2], b.ss.e[2], b.ss.x[3], b.ss.e[3], b.ss.x[4], b.ss.e[4]));
    tx.DrawLatex(0.17, 0.79, Form("#LT#beta_{T}#GT_{OS} = %.4f", b.betaOS));
    tx.DrawLatex(0.17, 0.74, Form("null (#lambda=0): #chi^{2}/ndf=%.0f/%d", b.null_.chi2, b.null_.ndf));

    dn->cd();
    auto* fr2 = new TH1F(Form("fr2_%.0f", b.lo), ";q_{LCMS} (GeV);(data-pred)/#sigma", 10, 0, 0.3);
    fr2->SetMinimum(-5); fr2->SetMaximum(5);
    fr2->GetXaxis()->SetTitleSize(0.11); fr2->GetXaxis()->SetLabelSize(0.1);
    fr2->GetYaxis()->SetTitleSize(0.09); fr2->GetYaxis()->SetLabelSize(0.09); fr2->GetYaxis()->SetTitleOffset(0.65);
    fr2->GetYaxis()->SetNdivisions(505);
    fr2->Draw();
    Coulomb cc(true, b.betaOS);
    std::array<double, 5> p = {b.p1.x[0], b.p1.x[1], b.ss.x[2], b.ss.x[3], b.ss.x[4]};
    auto* gpull = new TGraph();
    for (const auto& pt : all) {
        if (pt.q < kFitMin || pt.q > kFitMax) continue;
        gpull->SetPoint(gpull->GetN(), pt.q, (pt.c - model(cc, true, pt.q, p.data())) / pt.err);
    }
    gpull->SetMarkerStyle(20); gpull->SetMarkerSize(0.5); gpull->Draw("P same");
    auto* l0 = new TLine(0, 0, 0.3, 0); l0->SetLineColor(kRed); l0->Draw();

    gSystem->mkdir(kOutImg, kTRUE);
    c->SaveAs(Form("%sosCoulomb_CENTHF_%.0f-%.0f.png", kOutImg, b.lo, b.hi));
    c->SaveAs(Form("%sosCoulomb_CENTHF_%.0f-%.0f.pdf", kOutImg, b.lo, b.hi));
}

void plotSummary(const std::vector<BinResult>& rs) {
    gStyle->SetOptStat(0);
    auto* c = new TCanvas("cSum", "", 1800, 600);
    c->Divide(3, 1);
    struct S { const char* title; int idx; double ymin, ymax; };
    const S s[3] = {{";HF bin centre (GeV);#lambda", 2, 0.0, 1.2},
                    {";HF bin centre (GeV);R (fm)", 3, 0.0, 16.0},
                    {";HF bin centre (GeV);#alpha", 4, 0.3, 2.1}};
    for (int k = 0; k < 3; ++k) {
        c->cd(k + 1);
        gPad->SetLeftMargin(0.15);
        auto* fr = new TH1F(Form("frs%d", k), s[k].title, 10, 3150, 3750);
        fr->SetMinimum(s[k].ymin); fr->SetMaximum(s[k].ymax);
        fr->Draw();
        auto* gSS = new TGraphErrors(); auto* gS1 = new TGraphErrors();
        auto* gS2 = new TGraphErrors(); auto* gS3 = new TGraphErrors();
        for (const auto& b : rs) {
            const double x = 0.5 * (b.lo + b.hi);
            auto add = [&](TGraphErrors* g, const Fit& f, double dx) {
                if (f.fixed[s[k].idx]) return;
                const int i = g->GetN();
                g->SetPoint(i, x + dx, f.x[s[k].idx]);
                g->SetPointError(i, 0, f.e[s[k].idx]);
            };
            add(gSS, b.ss, -9); add(gS1, b.s1, -3); add(gS2, b.s2, 3); add(gS3, b.s3, 9);
        }
        auto style = [](TGraphErrors* g, int m, int col) {
            g->SetMarkerStyle(m); g->SetMarkerColor(col); g->SetLineColor(col); g->Draw("P same");
        };
        style(gSS, 20, kBlack); style(gS1, 24, kOrange + 1); style(gS2, 25, kGreen + 2); style(gS3, 21, kBlue);
        if (k == 0) {
            auto* leg = new TLegend(0.18, 0.70, 0.88, 0.89);
            leg->SetBorderSize(0); leg->SetFillStyle(0);
            leg->AddEntry(gSS, "SS fit", "pe");
            leg->AddEntry(gS1, "OS: #lambda free", "pe");
            leg->AddEntry(gS2, "OS: #lambda, R free", "pe");
            leg->AddEntry(gS3, "OS: #lambda, R, #alpha free", "pe");
            leg->Draw();
        }
    }
    c->SaveAs(Form("%sosCoulomb_summary_vsHF.png", kOutImg));
    c->SaveAs(Form("%sosCoulomb_summary_vsHF.pdf", kOutImg));
}

void printBin(const BinResult& b) {
    auto line = [](const Fit& f) {
        std::cout << Form("  %-18s N=%.5f eps=%+.4f lambda=%.3f+-%.3f R=%.2f+-%.2f alpha=%.3f+-%.3f chi2/ndf=%.1f/%d st=%d cov=%d",
                          f.label.c_str(), f.x[0], f.x[1], f.x[2], f.e[2], f.x[3], f.e[3], f.x[4], f.e[4],
                          f.chi2, f.ndf, f.status, f.covStatus) << std::endl;
    };
    std::cout << Form("HF %.0f-%.0f  <betaT> SS=%.5f OS=%.5f", b.lo, b.hi, b.betaSS, b.betaOS) << std::endl;
    for (const Fit* f : {&b.ss, &b.p0, &b.p1, &b.null_, &b.s1, &b.s2, &b.s3}) line(*f);
}

// Saved mean-beta_T row of the betaScanFit (Codex) study, for the reproduction check.
bool savedMean(double lo, double hi, std::array<double, 5>& v) { // lambda, R, alpha, chi2, status
    std::ifstream in(Form("./data/betaScanFit/betaScan_SS_CENTHF_%.0f-%.0f.csv", lo, hi));
    std::string line;
    while (std::getline(in, line)) {
        if (line.rfind("mean,", 0) != 0) continue;
        std::vector<std::string> t; std::stringstream ss(line); std::string tok;
        while (std::getline(ss, tok, ',')) t.push_back(tok);
        v = {std::stod(t[6]), std::stod(t[8]), std::stod(t[10]), std::stod(t[12]), std::stod(t[14])};
        return true;
    }
    return false;
}

void printSummary(const std::vector<BinResult>& rs) {
    std::cout << "\n=== SS reproduction vs data/betaScanFit (mean beta_T row) ===\n";
    std::cout << "HF         lambda(new)  lambda(saved)  R(new)   R(saved)  alpha(new) alpha(saved) chi2(new) chi2(saved)\n";
    for (const auto& b : rs) {
        std::array<double, 5> v{};
        if (!savedMean(b.lo, b.hi, v)) { std::cout << b.lo << " no saved CSV\n"; continue; }
        std::cout << Form("%.0f-%.0f  %.6f   %.6f     %.5f  %.5f   %.6f   %.6f    %.3f   %.3f\n", b.lo, b.hi,
                          b.ss.x[2], v[0], b.ss.x[3], v[1], b.ss.x[4], v[2], b.ss.chi2, v[3]);
    }
    std::cout << "\n=== OS test ===\n";
    std::cout << "HF         chi2/ndf P0   P1(data err)  P1(+SS band)  null(l=0)   lambda_S1      lambda_SS     pull  | q<0.02: chi2/n  (+band)\n";
    for (const auto& b : rs) {
        const double pull = (b.s1.x[2] - b.ss.x[2]) / std::sqrt(b.s1.e[2] * b.s1.e[2] + b.ss.e[2] * b.ss.e[2]);
        std::cout << Form("%.0f-%.0f  %6.0f/%d  %6.1f/%d  %6.1f/%d  %6.0f/%d  %.3f+-%.3f  %.3f+-%.3f  %+5.1f | %6.1f/%d  %6.1f/%d\n",
                          b.lo, b.hi, b.p0.chi2, b.p0.ndf, b.p1.chi2, b.p1.ndf, b.chi2P1Band, b.p1.ndf,
                          b.null_.chi2, b.null_.ndf, b.s1.x[2], b.s1.e[2], b.ss.x[2], b.ss.e[2], pull,
                          b.chi2Low, b.nLow, b.chi2LowBand, b.nLow);
    }
    std::cout << "\nLow-q points (not fitted), first bin of each HF: q, data+-err, P1+-band\n";
    for (const auto& b : rs)
        for (const auto& l : b.low)
            std::cout << Form("%.0f-%.0f  q=%.4f  C=%.4f+-%.4f  P1=%.4f+-%.4f\n", b.lo, b.hi, l[0], l[1], l[2], l[3], l[4]);
}

int kCheck() {
    const double R = 6.28, alpha = 1.291, beta = 0.6333;
    Coulomb k0(true, 0.0), kb(true, beta), s0(false, 0.0), sb(false, beta);
    std::cout << "q_LCMS   K_OS(bT=0)  K_OS(bT=" << beta << ")  K_SS(bT=0)  K_SS(bT=" << beta << ")\n";
    for (double q : {0.005, 0.01, 0.02, 0.04, 0.08, 0.12, 0.2})
        std::cout << Form("%.3f   %.5f    %.5f        %.5f    %.5f\n", q, k0.K(alpha, R, q), kb.K(alpha, R, q),
                          s0.K(alpha, R, q), sb.K(alpha, R, q));
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    std::vector<std::string> args(argv + 1, argv + argc);
    if (!args.empty() && args[0] == "--kcheck") return kCheck();
    auto it = std::find(args.begin(), args.end(), "--staged");
    if (it != args.end()) { gStaged = true; args.erase(it); }
    std::vector<std::pair<double, double>> bins;
    if (args.size() == 2) {
        bins.push_back({std::stod(args[0]), std::stod(args[1])});
    } else {
        const std::vector<double> e = {3200, 3250, 3300, 3350, 3400, 3450, 3500, 3550, 3600, 3800};
        for (size_t i = 0; i + 1 < e.size(); ++i) bins.push_back({e[i], e[i + 1]});
    }
    std::vector<BinResult> rs;
    for (const auto& b : bins) { rs.push_back(runBin(b.first, b.second)); printBin(rs.back()); }
    printSummary(rs);
    gROOT->SetBatch(kTRUE);
    for (const auto& b : rs) if (b.nOS > 0) plotBin(b);
    if (rs.size() > 1) plotSummary(rs);
    return 0;
}
