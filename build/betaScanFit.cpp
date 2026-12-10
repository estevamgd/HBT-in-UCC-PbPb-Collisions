// R(beta_T) study with the novel method (CoulCorrLevyIntegral, Nagy et al.).
//
// For one HF bin, the SS correlation in q_LCMS is fitted with a FIXED beta_T that
// enters only the Coulomb part (spherical source in LCMS, angular average, as in
// the authors' betattest.cc):
//     Q_i  = q_i * sqrt(1 - beta_T^2/3)                (effective q_PCMS)
//     F_i  = N (1 + eps q_i) { 1 - lambda + lambda K_C(Q_i; R, alpha, beta_T) [1 + exp(-(q_i R / hbar c)^alpha)] }
// The fit is repeated on a grid of beta_T values plus the measured mean/median/mode.
// Reference: the same model fitted to the SS q_inv correlation with beta_T = 0
// (Q = q_inv, spherical source in PCMS).
// alpha follows the usual procedure: first fit with alpha fixed to 1, then alpha
// free, seeded from the fixed fit.
//
// compile (from build/):
//   g++ -O2 -std=c++17 -pthread betaScanFit.cpp \
//     ../external/CoulCorrLevyIntegral/CoulCorrCalc.cpp \
//     ../external/CoulCorrLevyIntegral/HypCalculator.cpp \
//     ../external/CoulCorrLevyIntegral/functions.cpp \
//     -I../external/CoulCorrLevyIntegral -isystem /opt/apps/anaconda3/include \
//     -o betaScanFit `root-config --cflags --libs` -lMinuit2 -lGenVector
// run:
//   ./betaScanFit 3600 3800          (one HF bin; run several in parallel)
//   ./betaScanFit --plot             (summary plots from all saved CSVs)

#include "../include/ratiosAndFits.h"
#include "CoulCorrCalc.h"

#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include <ROOT/TThreadExecutor.hxx>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TMath.h>
#include <TH2F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TBox.h>
#include <TROOT.h>
#include "TGaxis.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double kHbarC = 0.1973269804; // GeV fm
constexpr double kFitMin = 0.02, kFitMax = 0.2;   // GeV, as in ratiosAndFits
constexpr double kNormMin = 6.82, kNormMax = 8.4; // GeV, as in ratiosAndFits
const char* kSetDir = "./data/signal_mix/set_12"; // SS qinv + qlcms with beta_T
const char* kOutData = "./data/betaScanFit/";
const char* kOutImg = "./imgs/test/BetaScan/";

struct Point { double q, c, err; };

int gNMaxIter = 3;          // CoulCorrCalc defaults; --precise uses (8, 1e-7)
double gEpsTolerance = 1e-2;
std::string gCsvSuffix;     // "_precise" when run with --precise

struct FitResult {
    std::string label;
    double beta = 0;
    double N = 0, eps = 0, lambda = 0, R = 0, alpha = 0;
    double eN = 0, eEps = 0, eLambda = 0, eR = 0, eAlpha = 0;
    double chi2 = 0;
    int ndf = 0;
    int status = -1;
    int covStatus = -1;
    double edm = 0, corrRAlpha = 0;
};

// Normalized Sig/Mix ratio points inside the fit range.
std::vector<Point> buildRatio(TH1D* sig, TH1D* mix) {
    const int n1 = sig->FindBin(kNormMin), n2 = sig->FindBin(kNormMax) - 1;
    const double A = mix->Integral(n1, n2) / sig->Integral(n1, n2);
    std::vector<Point> pts;
    for (int b = 1; b <= sig->GetNbinsX(); ++b) {
        const double q = sig->GetBinCenter(b);
        if (q < kFitMin || q > kFitMax) continue;
        const double s = sig->GetBinContent(b), m = mix->GetBinContent(b);
        if (s <= 0 || m <= 0) continue;
        const double c = A * s / m;
        const double rs = sig->GetBinError(b) / s, rm = mix->GetBinError(b) / m;
        pts.push_back({q, c, c * std::sqrt(rs * rs + rm * rm)});
    }
    return pts;
}

// One full fit (alpha=1 fixed, then free) for a fixed beta_T.
// translate=true : data in q_LCMS, Coulomb at Q = q sqrt(1-beta^2/3) with SetBetaT(beta).
// translate=false: data in q_inv, beta=0, Q = q.
// Coulomb factor used in the model:
//   Novel    : CoulCorrLevyIntegral (this study), optional beta_T translation
//   KCParam  : old parameterization KCoulomb(q; {alpha, R}) at the data q, no beta_T
//   KCLegacy : KCoulomb called as in FitLevyDR today, with {lambda, R} (lambda in alpha's slot)
enum class CoulModel { Novel, KCParam, KCLegacy };

FitResult fitOne(const std::vector<Point>& pts, double beta, bool translate,
                 const std::string& label, CoulModel model = CoulModel::Novel) {
    CoulCorrCalc coul; // one instance per fit: the class is not thread safe
    coul.SetIntegrationProperties(gNMaxIter, gEpsTolerance);
    coul.SetBetaT(translate ? beta : 0.0);
    const double qScale = translate ? std::sqrt(1.0 - beta * beta / 3.0) : 1.0;

    auto chi2 = [&](const double* p) {
        const double N = p[0], eps = p[1], lam = p[2], R = p[3], alpha = p[4];
        double sum = 0;
        for (const auto& pt : pts) {
            double K;
            if (model == CoulModel::Novel) {
                K = coul.CoulCorrValue(alpha, R, pt.q * qScale);
            } else {
                Double_t qx[1] = {pt.q};
                Double_t kp[2] = {model == CoulModel::KCParam ? alpha : lam, R};
                K = KCoulomb(qx, kp);
            }
            const double be = 1.0 + std::exp(-std::pow(pt.q * R / kHbarC, alpha));
            const double f = N * (1.0 + eps * pt.q) * (1.0 - lam + lam * K * be);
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
    ROOT::Math::Functor f(chi2, 5);
    min->SetFunction(f);
    min->SetLimitedVariable(0, "N", 1.0, 0.01, 0.5, 1.5);
    min->SetVariable(1, "eps", 0.0, 0.01);
    min->SetLimitedVariable(2, "lambda", 0.5, 0.05, 0.0, 1.5);
    min->SetLimitedVariable(3, "R", 6.0, 0.5, 0.5, 30.0);
    min->SetLimitedVariable(4, "alpha", 1.0, 0.05, 0.3, 2.0);

    // Stage 1: alpha fixed to 1
    min->FixVariable(4);
    min->Minimize();
    // Stage 2: alpha free, seeded from stage 1
    min->ReleaseVariable(4);
    min->Minimize();
    min->Hesse();

    FitResult r;
    r.label = label;
    r.beta = translate ? beta : 0.0;
    const double* x = min->X();
    const double* e = min->Errors();
    r.N = x[0]; r.eps = x[1]; r.lambda = x[2]; r.R = x[3]; r.alpha = x[4];
    r.eN = e[0]; r.eEps = e[1]; r.eLambda = e[2]; r.eR = e[3]; r.eAlpha = e[4];
    r.chi2 = min->MinValue();
    r.ndf = static_cast<int>(pts.size()) - 5;
    r.status = min->Status();
    r.covStatus = min->CovMatrixStatus();
    r.edm = min->Edm();
    r.corrRAlpha = min->Correlation(3, 4);
    return r;
}

void writeCsv(const TString& path, const std::vector<FitResult>& results);

TString csvPath(double lo, double hi) {
    return Form("%sbetaScan_SS_CENTHF_%.0f-%.0f%s.csv", kOutData, lo, hi, gCsvSuffix.c_str());
}

int runBin(double lo, double hi, bool onlyMean = false) {
    TString patQlcms = resolveSignalMixSearchPatternWhere("qlcms", "CENTHF", 0.95, lo, hi, kSetDir);
    TString patQinv = resolveSignalMixSearchPatternWhere("qinv", "CENTHF", 0.95, lo, hi, kSetDir);
    TH1D* sigL = getHistogram(patQlcms.Data(), "hSigSS");
    TH1D* mixL = getHistogram(patQlcms.Data(), "hMixSS");
    TH1D* betaH = getHistogram(patQlcms.Data(), "hSigBetaTSS");
    TH1D* sigI = getHistogram(patQinv.Data(), "hSigSS");
    TH1D* mixI = getHistogram(patQinv.Data(), "hMixSS");
    if (!sigL || !mixL || !betaH || !sigI || !mixI) {
        std::cerr << "Missing histograms for bin " << lo << "-" << hi << std::endl;
        return 1;
    }

    // Representative beta_T candidates from the signal beta_T distribution
    double quant[1], prob[1] = {0.5};
    betaH->GetQuantiles(1, quant, prob);
    const double bMean = betaH->GetMean();
    const double bMedian = quant[0];
    const double bMode = betaH->GetBinCenter(betaH->GetMaximumBin());

    const auto ptsL = buildRatio(sigL, mixL);
    const auto ptsI = buildRatio(sigI, mixI);

    if (onlyMean) { // single fit, single thread
        const FitResult r = fitOne(ptsL, bMean, true, "mean");
        writeCsv(csvPath(lo, hi), {r});
        return 0;
    }

    struct Job { double beta; bool translate; std::string label; };
    std::vector<Job> jobs;
    for (double b : {0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95})
        jobs.push_back({b, true, "grid"});
    jobs.push_back({bMean, true, "mean"});
    jobs.push_back({bMedian, true, "median"});
    jobs.push_back({bMode, true, "mode"});
    jobs.push_back({0.0, false, "qinv"});

    ROOT::EnableThreadSafety();
    ROOT::TThreadExecutor pool(static_cast<unsigned>(jobs.size()));
    auto results = pool.Map([&](const Job& j) {
        return fitOne(j.translate ? ptsL : ptsI, j.beta, j.translate, j.label);
    }, jobs);

    gSystem->mkdir(kOutData, kTRUE);
    std::ofstream out(csvPath(lo, hi).Data());
    out << "label,betaT,N,eN,eps,eEps,lambda,eLambda,R_fm,eR_fm,alpha,eAlpha,chi2,ndf,status,covStatus,edm,corrRAlpha\n";
    out << std::setprecision(8);
    for (const auto& r : results) {
        out << r.label << ',' << r.beta << ',' << r.N << ',' << r.eN << ',' << r.eps << ','
            << r.eEps << ',' << r.lambda << ',' << r.eLambda << ',' << r.R << ',' << r.eR << ','
            << r.alpha << ',' << r.eAlpha << ',' << r.chi2 << ',' << r.ndf << ',' << r.status << ',' << r.covStatus << ',' << r.edm << ','
            << r.corrRAlpha << '\n';
        std::cout << Form("[%s] beta=%.4f R=%.3f+-%.3f alpha=%.3f+-%.3f lambda=%.3f+-%.3f chi2/ndf=%.1f/%d status=%d cov=%d edm=%.1e corrRa=%.2f",
                          r.label.c_str(), r.beta, r.R, r.eR, r.alpha, r.eAlpha, r.lambda, r.eLambda,
                          r.chi2, r.ndf, r.status, r.covStatus, r.edm, r.corrRAlpha) << std::endl;
    }
    std::cout << "Saved " << csvPath(lo, hi) << std::endl;
    return 0;
}

void writeCsv(const TString& path, const std::vector<FitResult>& results) {
    gSystem->mkdir(kOutData, kTRUE);
    std::ofstream out(path.Data());
    out << "label,betaT,N,eN,eps,eEps,lambda,eLambda,R_fm,eR_fm,alpha,eAlpha,chi2,ndf,status,covStatus,edm,corrRAlpha\n";
    out << std::setprecision(8);
    for (const auto& r : results) {
        out << r.label << ',' << r.beta << ',' << r.N << ',' << r.eN << ',' << r.eps << ','
            << r.eEps << ',' << r.lambda << ',' << r.eLambda << ',' << r.R << ',' << r.eR << ','
            << r.alpha << ',' << r.eAlpha << ',' << r.chi2 << ',' << r.ndf << ',' << r.status << ','
            << r.covStatus << ',' << r.edm << ',' << r.corrRAlpha << '\n';
        std::cout << Form("[%s] R=%.3f+-%.3f alpha=%.3f+-%.3f lambda=%.3f+-%.3f chi2/ndf=%.1f/%d status=%d cov=%d corrRa=%.2f",
                          r.label.c_str(), r.R, r.eR, r.alpha, r.eAlpha, r.lambda, r.eLambda,
                          r.chi2, r.ndf, r.status, r.covStatus, r.corrRAlpha) << std::endl;
    }
}

TString kcCsvPath(double lo, double hi) {
    return Form("%sbetaScan_SS_CENTHF_%.0f-%.0f_kc.csv", kOutData, lo, hi);
}

// Old model (KCoulomb parameterization, no beta_T) on q_LCMS and q_inv data.
int runKC(double lo, double hi) {
    TString patQlcms = resolveSignalMixSearchPatternWhere("qlcms", "CENTHF", 0.95, lo, hi, kSetDir);
    TString patQinv = resolveSignalMixSearchPatternWhere("qinv", "CENTHF", 0.95, lo, hi, kSetDir);
    TH1D* sigL = getHistogram(patQlcms.Data(), "hSigSS");
    TH1D* mixL = getHistogram(patQlcms.Data(), "hMixSS");
    TH1D* sigI = getHistogram(patQinv.Data(), "hSigSS");
    TH1D* mixI = getHistogram(patQinv.Data(), "hMixSS");
    if (!sigL || !mixL || !sigI || !mixI) return 1;
    const auto ptsL = buildRatio(sigL, mixL);
    const auto ptsI = buildRatio(sigI, mixI);
    std::vector<FitResult> rs = {
        fitOne(ptsL, 0.0, false, "kc_qlcms", CoulModel::KCParam),
        fitOne(ptsI, 0.0, false, "kc_qinv", CoulModel::KCParam),
        fitOne(ptsL, 0.0, false, "kclegacy_qlcms", CoulModel::KCLegacy),
        fitOne(ptsI, 0.0, false, "kclegacy_qinv", CoulModel::KCLegacy)};
    writeCsv(kcCsvPath(lo, hi), rs);
    return 0;
}

std::vector<FitResult> readCsv(const TString& path) {
    std::vector<FitResult> rs;
    std::ifstream in(path.Data());
    std::string line;
    std::getline(in, line);
    while (std::getline(in, line)) {
        std::stringstream ss(line);
        std::string tok;
        std::vector<std::string> v;
        while (std::getline(ss, tok, ',')) v.push_back(tok);
        if (v.size() < 15) continue;
        FitResult r;
        r.label = v[0]; r.beta = std::stod(v[1]);
        r.lambda = std::stod(v[6]); r.eLambda = std::stod(v[7]);
        r.R = std::stod(v[8]); r.eR = std::stod(v[9]);
        r.alpha = std::stod(v[10]); r.eAlpha = std::stod(v[11]);
        r.chi2 = std::stod(v[12]); r.ndf = std::stoi(v[13]); r.status = std::stoi(v[14]);
        rs.push_back(r);
    }
    return rs;
}

// PCMS-equivalent radius of an LCMS-spherical source (betattest.cc, case 1).
// Derived from the fitted R after the fit, not a fit itself.
double pcmsFactor(double beta) {
    const double b2 = beta * beta;
    return std::sqrt((1.0 - 2.0 * b2 / 3.0) / (1.0 - b2));
}

struct BinFits {
    std::vector<FitResult> grid; // all q_LCMS fits, sorted by beta
    FitResult ref, mean, median, mode;
};

bool loadBin(double lo, double hi, BinFits& b) {
    auto rs = readCsv(csvPath(lo, hi));
    if (rs.empty()) return false;
    for (const auto& r : rs) {
        if (r.label == "qinv") { b.ref = r; continue; }
        b.grid.push_back(r);
        if (r.label == "mean") b.mean = r;
        if (r.label == "median") b.median = r;
        if (r.label == "mode") b.mode = r;
    }
    std::sort(b.grid.begin(), b.grid.end(), [](auto& x, auto& y) { return x.beta < y.beta; });
    return true;
}

// Plot 1: fitted R (q_LCMS fit) versus the fixed beta_T used in the fit.
void plotRvsBeta(double lo, double hi, const BinFits& b) {
    auto* g = new TGraphErrors();
    for (const auto& r : b.grid) {
        const int i = g->GetN();
        g->SetPoint(i, r.beta, r.R);
        g->SetPointError(i, 0, r.eR);
    }
    double yMin = 1e9, yMax = -1e9;
    for (int i = 0; i < g->GetN(); ++i) {
        yMin = std::min(yMin, g->GetPointY(i) - g->GetErrorY(i));
        yMax = std::max(yMax, g->GetPointY(i) + g->GetErrorY(i));
    }
    const double pad = 0.5 * (yMax - yMin);
    const double yBot = yMin - 0.2 * pad, yTop = yMax + pad;

    TCanvas* c = new TCanvas("cRb", "R vs betaT", 900, 900);
    gStyle->SetOptStat(0);
    c->SetLeftMargin(0.15);
    TH1F* frame = c->DrawFrame(-0.02, yBot, 1.0, yTop);
    frame->GetXaxis()->SetTitle("#beta_{T} used in the fit");
    frame->GetYaxis()->SetTitle("Fitted R [fm]");
    frame->GetYaxis()->SetTitleOffset(1.6);

    TLine* lMean = new TLine(b.mean.beta, yBot, b.mean.beta, yTop);
    TLine* lMed = new TLine(b.median.beta, yBot, b.median.beta, yTop);
    TLine* lMode = new TLine(b.mode.beta, yBot, b.mode.beta, yTop);
    int style = 1;
    for (TLine* l : {lMean, lMed, lMode}) {
        l->SetLineColor(kGray + 2);
        l->SetLineStyle(style++);
        l->SetLineWidth(2);
        l->Draw();
    }

    g->SetMarkerStyle(20);
    g->SetMarkerColor(kRed);
    g->SetLineColor(kRed);
    g->Draw("PL SAME");

    TLegend* leg = new TLegend(0.18, 0.70, 0.60, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.026);
    leg->AddEntry(g, "q_{LCMS} fit, fixed #beta_{T} (SS)", "pl");
    leg->AddEntry(lMean, Form("#LT#beta_{T}#GT = %.3f", b.mean.beta), "l");
    leg->AddEntry(lMed, Form("median #beta_{T} = %.3f", b.median.beta), "l");
    leg->AddEntry(lMode, Form("mode #beta_{T} = %.3f", b.mode.beta), "l");
    leg->Draw();

    drawCMSHeaders("#bf{CMS} #it{Work in Progress}",
                   Form("PbPb 2.76 TeV | SS | HF bin: %.0f - %.0f", lo, hi));
    c->SaveAs(Form("%sR_vs_betaT_SS_%.0f-%.0f.png", kOutImg, lo, hi));
    delete c;
}

// Plot 2: R from the different methods, for each representative beta_T.
//   1) q_LCMS fit (R in LCMS)
//   2) the same R translated to PCMS (derived, not fitted)
//   3) q_inv fit (beta_T = 0, spherical in PCMS)
void plotMethods(double lo, double hi, const BinFits& b) {
    const char* methodLabel[5] = {"#splitline{novel}{q_{LCMS}}", "#splitline{novel q_{LCMS}}{#rightarrow PCMS}",
                                  "#splitline{novel}{q_{inv}}", "#splitline{old K_{C}}{q_{LCMS}}",
                                  "#splitline{old K_{C}}{q_{inv}}"};
    struct Rep { const FitResult* r; const char* name; int marker; int color; double dx; };
    const Rep reps[3] = {{&b.mean, "#LT#beta_{T}#GT", 20, kRed, -0.15},
                         {&b.median, "median #beta_{T}", 21, kBlue, 0.0},
                         {&b.mode, "mode #beta_{T}", 22, kGreen + 2, 0.15}};

    TGraphErrors* g[3];
    double yMax = 0;
    for (int k = 0; k < 3; ++k) {
        const FitResult& r = *reps[k].r;
        const double f = pcmsFactor(r.beta);
        g[k] = new TGraphErrors();
        g[k]->SetPoint(0, 1 + reps[k].dx, r.R);
        g[k]->SetPointError(0, 0, r.eR);
        g[k]->SetPoint(1, 2 + reps[k].dx, r.R * f);
        g[k]->SetPointError(1, 0, r.eR * f);
        g[k]->SetMarkerStyle(reps[k].marker);
        g[k]->SetMarkerSize(1.6);
        g[k]->SetMarkerColor(reps[k].color);
        g[k]->SetLineColor(reps[k].color);
        g[k]->SetLineWidth(2);
        yMax = std::max(yMax, r.R * f + r.eR * f);
    }
    auto* gRef = new TGraphErrors();
    gRef->SetPoint(0, 3, b.ref.R);
    gRef->SetPointError(0, 0, b.ref.eR);
    gRef->SetMarkerStyle(29);
    gRef->SetMarkerSize(2.2);
    gRef->SetMarkerColor(kBlack);
    gRef->SetLineWidth(2);
    // Frame: keep the q_inv central value visible; a very large error bar is clipped.
    yMax = std::max(yMax, b.ref.R + std::min(b.ref.eR, 0.5 * b.ref.R));
    const double yTop = 1.6 * yMax;

    TCanvas* c = new TCanvas("cM", "R by method", 900, 900);
    gStyle->SetOptStat(0);
    c->SetLeftMargin(0.15);
    c->SetBottomMargin(0.12);
    // Old model (KCoulomb parameterization) fits, if available
    auto kc = readCsv(kcCsvPath(lo, hi));
    auto* gKC = new TGraphErrors();
    auto* gKCLeg = new TGraphErrors();
    FitResult kcL, kcI, kcLegL, kcLegI;
    for (const auto& r : kc) {
        if (r.label == "kc_qlcms") kcL = r;
        if (r.label == "kc_qinv") kcI = r;
        if (r.label == "kclegacy_qlcms") kcLegL = r;
        if (r.label == "kclegacy_qinv") kcLegI = r;
    }
    const bool haveKC = !kc.empty();
    if (haveKC) {
        gKC->SetPoint(0, 4 - 0.1, kcL.R);   gKC->SetPointError(0, 0, kcL.eR);
        gKC->SetPoint(1, 5 - 0.1, kcI.R);   gKC->SetPointError(1, 0, kcI.eR);
        gKCLeg->SetPoint(0, 4 + 0.1, kcLegL.R); gKCLeg->SetPointError(0, 0, kcLegL.eR);
        gKCLeg->SetPoint(1, 5 + 0.1, kcLegI.R); gKCLeg->SetPointError(1, 0, kcLegI.eR);
        for (const auto* r : {&kcL, &kcI, &kcLegL, &kcLegI}) yMax = std::max(yMax, r->R + r->eR);
    }
    gKC->SetMarkerStyle(33); gKC->SetMarkerSize(2.2); gKC->SetMarkerColor(kMagenta + 2);
    gKC->SetLineColor(kMagenta + 2); gKC->SetLineWidth(2);
    gKCLeg->SetMarkerStyle(27); gKCLeg->SetMarkerSize(2.2); gKCLeg->SetMarkerColor(kMagenta + 2);
    gKCLeg->SetLineColor(kMagenta + 2); gKCLeg->SetLineWidth(2);

    TH1F* frame = new TH1F(Form("frameM_%.0f", lo), "", 5, 0.5, 5.5);
    frame->SetDirectory(nullptr);
    frame->SetMinimum(0.0);
    frame->SetMaximum(yTop);
    for (int i = 0; i < 5; ++i) frame->GetXaxis()->SetBinLabel(i + 1, methodLabel[i]);
    frame->GetXaxis()->SetLabelSize(0.035);
    frame->GetXaxis()->SetLabelOffset(0.02);
    frame->GetYaxis()->SetTitle("R [fm]");
    frame->GetYaxis()->SetTitleOffset(1.6);
    frame->Draw("AXIS");

    for (auto* gk : g) gk->Draw("P SAME");
    gRef->Draw("P SAME");
    if (haveKC) { gKC->Draw("P SAME"); gKCLeg->Draw("P SAME"); }

    TLegend* leg = new TLegend(0.18, 0.62, 0.62, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.026);
    for (int k = 0; k < 3; ++k)
        leg->AddEntry(g[k], Form("%s = %.3f: R = %.2f #pm %.2f fm", reps[k].name, reps[k].r->beta,
                                 reps[k].r->R, reps[k].r->eR), "pe");
    leg->AddEntry(gRef, Form("novel q_{inv} fit (#beta_{T} = 0): R = %.2f #pm %.2f fm", b.ref.R, b.ref.eR), "pe");
    if (haveKC) {
        leg->AddEntry(gKC, "old K_{C} param. {#alpha, R} (no #beta_{T})", "pe");
        leg->AddEntry(gKCLeg, "old K_{C} as in FitLevyDR today ({#lambda, R})", "pe");
    }
    leg->Draw();

    TLatex note;
    note.SetNDC();
    note.SetTextSize(0.022);
    note.SetTextColor(kGray + 2);
    note.DrawLatex(0.18, 0.145, "#rightarrow PCMS: derived after the fit, R #times #sqrt{(1-2#beta_{T}^{2}/3)/(1-#beta_{T}^{2})}");

    drawCMSHeaders("#bf{CMS} #it{Work in Progress}",
                   Form("PbPb 2.76 TeV | SS | HF bin: %.0f - %.0f", lo, hi));
    c->SaveAs(Form("%sR_methods_SS_%.0f-%.0f.png", kOutImg, lo, hi));
    delete c;
    delete frame;
}

void plotBin(double lo, double hi) {
    BinFits b;
    if (!loadBin(lo, hi, b)) return;
    gSystem->mkdir(kOutImg, kTRUE);
    plotRvsBeta(lo, hi, b);
    plotMethods(lo, hi, b);
}

// Data points with the fitted model curve, for one fit (label) of one HF bin.
void overlayFit(double lo, double hi, const std::string& label) {
    FitResult r;
    bool found = false;
    {
        std::ifstream in(csvPath(lo, hi).Data());
        std::string line;
        std::getline(in, line);
        while (std::getline(in, line)) {
            std::stringstream ss(line);
            std::string tok;
            std::vector<std::string> v;
            while (std::getline(ss, tok, ',')) v.push_back(tok);
            if (v.size() < 15 || v[0] != label) continue;
            r.label = v[0]; r.beta = std::stod(v[1]); r.N = std::stod(v[2]); r.eps = std::stod(v[4]);
            r.lambda = std::stod(v[6]); r.R = std::stod(v[8]); r.alpha = std::stod(v[10]);
            r.chi2 = std::stod(v[12]); r.ndf = std::stoi(v[13]);
            found = true;
        }
    }
    if (!found) return;
    const bool isQinv = (label == "qinv");
    TString pat = resolveSignalMixSearchPatternWhere(isQinv ? "qinv" : "qlcms", "CENTHF", 0.95, lo, hi, kSetDir);
    TH1D* sig = getHistogram(pat.Data(), "hSigSS");
    TH1D* mix = getHistogram(pat.Data(), "hMixSS");
    if (!sig || !mix) return;
    const auto pts = buildRatio(sig, mix);

    CoulCorrCalc coul;
    coul.SetIntegrationProperties(gNMaxIter, gEpsTolerance);
    coul.SetBetaT(isQinv ? 0.0 : r.beta);
    const double qScale = isQinv ? 1.0 : std::sqrt(1.0 - r.beta * r.beta / 3.0);

    auto* gData = new TGraphErrors();
    auto* gModel = new TGraph();
    for (const auto& pt : pts) {
        const int i = gData->GetN();
        gData->SetPoint(i, pt.q, pt.c);
        gData->SetPointError(i, 0, pt.err);
    }
    for (double q = 0.005; q <= kFitMax + 1e-9; q += 0.0025) {
        const double K = coul.CoulCorrValue(r.alpha, r.R, q * qScale);
        const double be = 1.0 + std::exp(-std::pow(q * r.R / kHbarC, r.alpha));
        gModel->SetPoint(gModel->GetN(), q, r.N * (1.0 + r.eps * q) * (1.0 - r.lambda + r.lambda * K * be));
    }

    TCanvas* c = new TCanvas("cOv", "fit overlay", 900, 900);
    c->SetLeftMargin(0.15);
    TH1F* frame = c->DrawFrame(0.0, 0.9, kFitMax, 1.6);
    frame->GetXaxis()->SetTitle(isQinv ? "q_{inv} [GeV]" : "q_{LCMS} [GeV]");
    frame->GetYaxis()->SetTitle("C(q) = Sig/Mix (normalized)");
    frame->GetYaxis()->SetTitleOffset(1.6);
    gData->SetMarkerStyle(20);
    gData->SetMarkerSize(0.6);
    gData->Draw("P SAME");
    gModel->SetLineColor(kRed);
    gModel->SetLineWidth(3);
    gModel->Draw("L SAME");
    TLine* cut = new TLine(kFitMin, 0.9, kFitMin, 1.6);
    cut->SetLineStyle(2);
    cut->Draw();

    TLegend* leg = new TLegend(0.45, 0.65, 0.88, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.026);
    leg->AddEntry(gData, "SS data", "pe");
    leg->AddEntry(gModel, Form("fit, #beta_{T} = %.3f (%s)", isQinv ? 0.0 : r.beta, label.c_str()), "l");
    leg->AddEntry((TObject*)nullptr, Form("R = %.2f fm, #alpha = %.2f, #lambda = %.2f", r.R, r.alpha, r.lambda), "");
    leg->AddEntry((TObject*)nullptr, Form("#chi^{2}/ndf = %.1f/%d", r.chi2, r.ndf), "");
    leg->Draw();
    drawCMSHeaders("#bf{CMS} #it{Work in Progress}",
                   Form("PbPb 2.76 TeV | SS | HF bin: %.0f - %.0f", lo, hi));
    gSystem->mkdir(kOutImg, kTRUE);
    c->SaveAs(Form("%sfit_overlay_%s_SS_%.0f-%.0f%s.png", kOutImg, label.c_str(), lo, hi, gCsvSuffix.c_str()));
    delete c;
}

// R versus HF bin for every method. Two plots: all methods, and only the q_LCMS fits (zoomed).
void plotVsHF(const std::vector<double>& bins) {
    struct Series { std::string name; int marker; int color; double dx; TGraphErrors* g; bool qlcmsOnly; };
    std::vector<Series> ser = {
        {"novel q_{LCMS}, #LT#beta_{T}#GT", 20, kRed, -12, new TGraphErrors(), true},
        {"novel q_{LCMS}, median #beta_{T}", 21, kBlue, -6, new TGraphErrors(), true},
        {"novel q_{LCMS}, mode #beta_{T}", 22, kGreen + 2, 0, new TGraphErrors(), true},
        {"old K_{C} {#alpha, R}, q_{LCMS}", 33, kMagenta + 2, 6, new TGraphErrors(), true},
        {"old K_{C} FitLevyDR {#lambda, R}, q_{LCMS}", 27, kMagenta + 2, 12, new TGraphErrors(), true},
        {"novel q_{LCMS} #rightarrow PCMS (#LT#beta_{T}#GT, derived)", 24, kRed, -9, new TGraphErrors(), false},
        {"novel q_{inv} (#beta_{T}=0)", 29, kBlack, -3, new TGraphErrors(), false},
        {"old K_{C} {#alpha, R}, q_{inv}", 34, kOrange + 7, 3, new TGraphErrors(), false},
        {"old K_{C} FitLevyDR {#lambda, R}, q_{inv}", 28, kOrange + 7, 9, new TGraphErrors(), false}};

    for (size_t i = 0; i + 1 < bins.size(); ++i) {
        const double lo = bins[i], hi = bins[i + 1], xc = 0.5 * (lo + hi);
        BinFits b;
        if (!loadBin(lo, hi, b)) continue;
        std::map<std::string, FitResult> kc;
        for (const auto& r : readCsv(kcCsvPath(lo, hi))) kc[r.label] = r;
        const double f = pcmsFactor(b.mean.beta);
        const FitResult vals[9] = {b.mean, b.median, b.mode, kc["kc_qlcms"], kc["kclegacy_qlcms"],
                                   b.mean, b.ref, kc["kc_qinv"], kc["kclegacy_qinv"]};
        for (int k = 0; k < 9; ++k) {
            const double scale = (k == 5) ? f : 1.0;
            const int n = ser[k].g->GetN();
            ser[k].g->SetPoint(n, xc + ser[k].dx, vals[k].R * scale);
            ser[k].g->SetPointError(n, 0, vals[k].eR * scale);
        }
    }

    for (int zoom = 0; zoom < 2; ++zoom) {
        double yMin = 1e9, yMax = -1e9;
        for (auto& sr : ser) {
            if (zoom && !sr.qlcmsOnly) continue;
            for (int i = 0; i < sr.g->GetN(); ++i) {
                yMin = std::min(yMin, sr.g->GetPointY(i) - std::min(sr.g->GetErrorY(i), 0.5 * sr.g->GetPointY(i)));
                yMax = std::max(yMax, sr.g->GetPointY(i) + std::min(sr.g->GetErrorY(i), 0.5 * sr.g->GetPointY(i)));
            }
        }
        const double span = yMax - yMin;
        const double yBot = zoom ? yMin - 0.1 * span : 0.0;
        const double yTop = yMax + (zoom ? 0.7 : 0.6) * span;

        TCanvas* c = new TCanvas(Form("cHF%d", zoom), "R vs HF", 1000, 900);
        gStyle->SetOptStat(0);
        c->SetLeftMargin(0.13);
        TH1F* frame = c->DrawFrame(bins.front() - 30, yBot, bins.back() + 30, yTop);
        frame->GetXaxis()->SetTitle("HF #Sigma E_{T} [GeV]");
        frame->GetYaxis()->SetTitle("R [fm]");
        frame->GetYaxis()->SetTitleOffset(1.4);
        for (size_t i = 1; i + 1 < bins.size(); ++i) {
            TLine* l = new TLine(bins[i], yBot, bins[i], yTop);
            l->SetLineColor(kGray);
            l->SetLineStyle(3);
            l->Draw();
        }

        TLegend* leg = new TLegend(0.16, zoom ? 0.68 : 0.62, 0.62, 0.88);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetTextSize(0.022);
        if (!zoom) leg->SetNColumns(1);
        for (auto& sr : ser) {
            if (zoom && !sr.qlcmsOnly) continue;
            sr.g->SetMarkerStyle(sr.marker);
            sr.g->SetMarkerSize(1.4);
            sr.g->SetMarkerColor(sr.color);
            sr.g->SetLineColor(sr.color);
            sr.g->Draw("P SAME");
            leg->AddEntry(sr.g, sr.name.c_str(), "pe");
        }
        leg->Draw();
        drawCMSHeaders("#bf{CMS} #it{Work in Progress}",
                       zoom ? "PbPb 2.76 TeV | SS | q_{LCMS} fits" : "PbPb 2.76 TeV | SS | all methods");
        c->SaveAs(Form("%sR_vs_HF_SS_%s.png", kOutImg, zoom ? "qlcms" : "all"));
        delete c;
    }
}

// Linear fit R = a + b * (HF - 3500) for every method; slope reported in fm per 100 GeV.
void plotSlopes(const std::vector<double>& bins) {
    struct M { std::string name; int marker; int color; std::vector<double> x, ex, y, ey; };
    std::vector<M> ms = {
        {"novel q_{LCMS}, #LT#beta_{T}#GT", 20, kRed},
        {"novel q_{LCMS}, median #beta_{T}", 21, kBlue},
        {"novel q_{LCMS}, mode #beta_{T}", 22, kGreen + 2},
        {"old K_{C} (#alpha,R), q_{LCMS}", 33, kMagenta + 2},
        {"old K_{C} FitLevyDR (#lambda,R), q_{LCMS}", 27, kMagenta + 2},
        {"novel q_{LCMS} #rightarrow PCMS (derived)", 24, kRed},
        {"novel q_{inv} (#beta_{T}=0)", 29, kBlack},
        {"old K_{C} (#alpha,R), q_{inv}", 34, kOrange + 7},
        {"old K_{C} FitLevyDR (#lambda,R), q_{inv}", 28, kOrange + 7}};
    for (size_t i = 0; i + 1 < bins.size(); ++i) {
        const double lo = bins[i], hi = bins[i + 1];
        BinFits b;
        if (!loadBin(lo, hi, b)) continue;
        std::map<std::string, FitResult> kc;
        for (const auto& r : readCsv(kcCsvPath(lo, hi))) kc[r.label] = r;
        const double f = pcmsFactor(b.mean.beta);
        const FitResult vals[9] = {b.mean, b.median, b.mode, kc["kc_qlcms"], kc["kclegacy_qlcms"],
                                   b.mean, b.ref, kc["kc_qinv"], kc["kclegacy_qinv"]};
        for (int k = 0; k < 9; ++k) {
            const double sc = (k == 5) ? f : 1.0;
            ms[k].x.push_back(0.5 * (lo + hi));
            ms[k].ex.push_back(0.5 * (hi - lo));
            ms[k].y.push_back(vals[k].R * sc);
            ms[k].ey.push_back(vals[k].eR * sc);
        }
    }

    const double x0 = 3500.0; // pivot, so the intercept is R at HF = 3500 GeV
    std::vector<double> slope(9), eSlope(9), icpt(9), eIcpt(9), chi2(9);
    std::vector<int> ndf(9);
    std::vector<TGraphErrors*> gs(9);
    std::vector<TF1*> fs(9);
    std::vector<TF1*> fc(9);
    std::vector<double> cVal(9), eCVal(9), cChi2(9), cProb(9), dChi2(9), dProb(9);
    std::vector<int> cNdf(9);

    std::ofstream out(Form("%sR_vs_HF_linear_fits_SS.csv", kOutData));
    out << "method,R_at_3500_fm,eR_at_3500_fm,slope_fm_per_100GeV,eSlope_fm_per_100GeV,significance_sigma,chi2,ndf,"
           "R_const_fm,eR_const_fm,chi2_const,ndf_const,p_const,dchi2_const_minus_linear,p_slope\n";

    TCanvas* cg = new TCanvas("cLin", "linear fits", 1500, 1500);
    gStyle->SetOptStat(0);
    cg->Divide(3, 3, 0.002, 0.002);
    for (int k = 0; k < 9; ++k) {
        auto& m = ms[k];
        gs[k] = new TGraphErrors(m.x.size(), m.x.data(), m.y.data(), m.ex.data(), m.ey.data());
        fs[k] = new TF1(Form("lin%d", k), Form("[0] + [1]*(x-%g)/100.", x0), bins.front(), bins.back());
        fs[k]->SetParameters(m.y.front(), 0.0);
        gs[k]->Fit(fs[k], "Q R N");
        icpt[k] = fs[k]->GetParameter(0); eIcpt[k] = fs[k]->GetParError(0);
        slope[k] = fs[k]->GetParameter(1); eSlope[k] = fs[k]->GetParError(1);
        chi2[k] = fs[k]->GetChisquare(); ndf[k] = fs[k]->GetNDF();
        // Constant hypothesis: R(HF) = const
        fc[k] = new TF1(Form("const%d", k), "[0]", bins.front(), bins.back());
        fc[k]->SetParameter(0, m.y.front());
        gs[k]->Fit(fc[k], "Q R N");
        cVal[k] = fc[k]->GetParameter(0); eCVal[k] = fc[k]->GetParError(0);
        cChi2[k] = fc[k]->GetChisquare(); cNdf[k] = fc[k]->GetNDF();
        cProb[k] = TMath::Prob(cChi2[k], cNdf[k]);
        dChi2[k] = cChi2[k] - chi2[k];
        dProb[k] = TMath::Prob(dChi2[k], 1);
        out << m.name << ',' << icpt[k] << ',' << eIcpt[k] << ',' << slope[k] << ',' << eSlope[k] << ','
            << slope[k] / eSlope[k] << ',' << chi2[k] << ',' << ndf[k] << ',' << cVal[k] << ',' << eCVal[k] << ','
            << cChi2[k] << ',' << cNdf[k] << ',' << cProb[k] << ',' << dChi2[k] << ',' << dProb[k] << '\n';
        std::cout << Form("%-45s const R=%6.2f+-%.2f chi2/ndf=%.1f/%d p=%.2f | slope dchi2=%.2f p=%.2f",
                          m.name.c_str(), cVal[k], eCVal[k], cChi2[k], cNdf[k], cProb[k], dChi2[k], dProb[k]) << std::endl;
        std::cout << Form("%-45s R(3500)=%6.2f+-%.2f  slope=%+.3f+-%.3f fm/100GeV (%.1f sigma) chi2/ndf=%.1f/%d",
                          m.name.c_str(), icpt[k], eIcpt[k], slope[k], eSlope[k], slope[k] / eSlope[k],
                          chi2[k], ndf[k]) << std::endl;

        cg->cd(k + 1);
        gPad->SetLeftMargin(0.16);
        gPad->SetBottomMargin(0.14);
        gPad->SetTopMargin(0.12);
        double yMin = 1e9, yMax = -1e9;
        for (size_t i = 0; i < m.y.size(); ++i) {
            const double e = std::min(m.ey[i], 0.6 * m.y[i]);
            yMin = std::min(yMin, m.y[i] - e);
            yMax = std::max(yMax, m.y[i] + e);
        }
        const double span = yMax - yMin;
        TH1F* fr = gPad->DrawFrame(bins.front() - 20, yMin - 0.15 * span, bins.back() + 20, yMax + 0.85 * span);
        fr->GetXaxis()->SetTitle("HF #Sigma E_{T} [GeV]");
        fr->GetYaxis()->SetTitle("R [fm]");
        fr->GetXaxis()->SetNdivisions(505);
        fr->GetXaxis()->SetLabelSize(0.05);
        fr->GetYaxis()->SetLabelSize(0.05);
        fr->GetXaxis()->SetTitleSize(0.055);
        fr->GetYaxis()->SetTitleSize(0.055);
        fr->GetYaxis()->SetTitleOffset(1.3);
        gs[k]->SetMarkerStyle(m.marker);
        gs[k]->SetMarkerColor(m.color);
        gs[k]->SetLineColor(m.color);
        gs[k]->SetMarkerSize(1.3);
        gs[k]->Draw("P SAME");
        fs[k]->SetLineColor(m.color);
        fs[k]->SetLineWidth(2);
        fs[k]->Draw("SAME");
        fc[k]->SetLineColor(kGray + 2);
        fc[k]->SetLineStyle(2);
        fc[k]->SetLineWidth(2);
        fc[k]->Draw("SAME");
        TLatex t;
        t.SetNDC();
        t.SetTextSize(0.055);
        t.DrawLatex(0.19, 0.93, m.name.c_str());
        t.SetTextSize(0.048);
        t.DrawLatex(0.20, 0.80, Form("slope = %+.3f #pm %.3f fm/100 GeV", slope[k], eSlope[k]));
        t.DrawLatex(0.20, 0.73, Form("(%.1f#sigma),  #chi^{2}/ndf = %.1f/%d", slope[k] / eSlope[k], chi2[k], ndf[k]));
        t.SetTextColor(kGray + 2);
        t.DrawLatex(0.20, 0.66, Form("const: %.2f #pm %.2f fm", cVal[k], eCVal[k]));
        t.DrawLatex(0.20, 0.59, Form("#chi^{2}/ndf = %.1f/%d, p = %.2f", cChi2[k], cNdf[k], cProb[k]));
        t.SetTextColor(kBlack);
    }
    cg->SaveAs(Form("%sR_vs_HF_linear_fits_SS.png", kOutImg));

    // Summary: slope of each method with its error
    TCanvas* cs = new TCanvas("cSlopes", "slopes", 1100, 900);
    cs->SetLeftMargin(0.40);
    cs->SetRightMargin(0.05);
    double xMin = 0, xMax = 0;
    for (int k = 0; k < 9; ++k) {
        xMin = std::min(xMin, slope[k] - eSlope[k]);
        xMax = std::max(xMax, slope[k] + eSlope[k]);
    }
    const double xs = xMax - xMin;
    TH2F* fr2 = new TH2F("frSlopes", "", 10, xMin - 0.1 * xs, xMax + 0.1 * xs, 9, 0.5, 9.5);
    fr2->SetDirectory(nullptr);
    for (int k = 0; k < 9; ++k) fr2->GetYaxis()->SetBinLabel(9 - k, ms[k].name.c_str());
    fr2->GetYaxis()->SetLabelSize(0.032);
    fr2->GetXaxis()->SetTitle("slope of R vs HF #Sigma E_{T} [fm / 100 GeV]");
    fr2->GetXaxis()->SetTitleOffset(1.2);
    fr2->Draw("AXIS");
    TLine* zero = new TLine(0, 0.5, 0, 9.5);
    zero->SetLineStyle(2);
    zero->Draw();
    TLatex tv;
    tv.SetTextSize(0.026);
    for (int k = 0; k < 9; ++k) {
        auto* g = new TGraphErrors(1);
        g->SetPoint(0, slope[k], 9 - k);
        g->SetPointError(0, eSlope[k], 0);
        g->SetMarkerStyle(ms[k].marker);
        g->SetMarkerSize(1.8);
        g->SetMarkerColor(ms[k].color);
        g->SetLineColor(ms[k].color);
        g->SetLineWidth(2);
        g->Draw("P SAME");
        tv.SetTextAlign(21);
        tv.DrawLatex(slope[k], 9 - k + 0.2, Form("%+.3f #pm %.3f (%.1f#sigma)", slope[k], eSlope[k], slope[k] / eSlope[k]));
    }
    drawCMSHeaders("#bf{CMS} #it{Work in Progress}", "PbPb 2.76 TeV | SS | linear fit R vs HF");
    cs->SaveAs(Form("%sR_vs_HF_slopes_SS.png", kOutImg));

    // Relative slope: (dR/dHF) / R(3500), in % per 100 GeV, comparable across methods
    TCanvas* cr = new TCanvas("cRel", "relative slopes", 1100, 900);
    cr->SetLeftMargin(0.40);
    cr->SetRightMargin(0.05);
    std::vector<double> rel(9), eRel(9);
    double rMin = 0, rMax = 0;
    for (int k = 0; k < 9; ++k) {
        rel[k] = 100.0 * slope[k] / icpt[k];
        eRel[k] = 100.0 * eSlope[k] / icpt[k];
        rMin = std::min(rMin, rel[k] - eRel[k]);
        rMax = std::max(rMax, rel[k] + eRel[k]);
    }
    const double rs = rMax - rMin;
    TH2F* fr3 = new TH2F("frRel", "", 10, rMin - 0.1 * rs, rMax + 0.1 * rs, 9, 0.5, 9.5);
    fr3->SetDirectory(nullptr);
    for (int k = 0; k < 9; ++k)
        fr3->GetYaxis()->SetBinLabel(9 - k, Form("#splitline{%s}{R(3500) = %.2f #pm %.2f fm}", ms[k].name.c_str(), icpt[k], eIcpt[k]));
    fr3->GetYaxis()->SetLabelSize(0.028);
    fr3->GetXaxis()->SetTitle("relative slope [% of R per 100 GeV]");
    fr3->GetXaxis()->SetTitleOffset(1.2);
    fr3->Draw("AXIS");
    TLine* zero2 = new TLine(0, 0.5, 0, 9.5);
    zero2->SetLineStyle(2);
    zero2->Draw();
    for (int k = 0; k < 9; ++k) {
        auto* g = new TGraphErrors(1);
        g->SetPoint(0, rel[k], 9 - k);
        g->SetPointError(0, eRel[k], 0);
        g->SetMarkerStyle(ms[k].marker);
        g->SetMarkerSize(1.8);
        g->SetMarkerColor(ms[k].color);
        g->SetLineColor(ms[k].color);
        g->SetLineWidth(2);
        g->Draw("P SAME");
        tv.DrawLatex(rel[k], 9 - k + 0.2, Form("%+.2f #pm %.2f %%", rel[k], eRel[k]));
    }
    drawCMSHeaders("#bf{CMS} #it{Work in Progress}", "PbPb 2.76 TeV | SS | linear fit R vs HF");
    cr->SaveAs(Form("%sR_vs_HF_slopes_relative_SS.png", kOutImg));
    delete cr;

    // Constant-R test: p-value of the constant fit for each method
    TCanvas* cp = new TCanvas("cConst", "constant test", 1100, 900);
    cp->SetLeftMargin(0.40);
    cp->SetRightMargin(0.05);
    TH2F* fr4 = new TH2F("frConst", "", 10, 0.0, 1.15, 9, 0.5, 9.5);
    fr4->SetDirectory(nullptr);
    for (int k = 0; k < 9; ++k)
        fr4->GetYaxis()->SetBinLabel(9 - k, Form("#splitline{%s}{R_{const} = %.2f #pm %.2f fm}", ms[k].name.c_str(), cVal[k], eCVal[k]));
    fr4->GetYaxis()->SetLabelSize(0.028);
    fr4->GetXaxis()->SetTitle("p-value of constant R hypothesis (#chi^{2} of R = const)");
    fr4->GetXaxis()->SetTitleOffset(1.2);
    fr4->Draw("AXIS");
    TBox* reject = new TBox(0.0, 0.5, 0.05, 9.5);
    reject->SetFillColorAlpha(kRed, 0.15);
    reject->Draw();
    TLatex tp;
    tp.SetTextSize(0.026);
    for (int k = 0; k < 9; ++k) {
        TBox* bar = new TBox(0.0, 9 - k - 0.3, cProb[k], 9 - k + 0.3);
        bar->SetFillColorAlpha(ms[k].color, 0.5);
        bar->SetLineColor(ms[k].color);
        bar->Draw("l");
        tp.SetTextAlign(12);
        tp.DrawLatex(std::min(cProb[k] + 0.01, 0.80), 9 - k,
                     Form("p = %.2f  (#chi^{2}/ndf = %.1f/%d)", cProb[k], cChi2[k], cNdf[k]));
    }
    tp.SetTextColor(kRed + 1);
    tp.SetTextAlign(11);
    tp.DrawLatex(0.005, 0.25, "p < 0.05");
    drawCMSHeaders("#bf{CMS} #it{Work in Progress}", "PbPb 2.76 TeV | SS | R constant with HF?");
    cp->SaveAs(Form("%sR_vs_HF_constant_test_SS.png", kOutImg));
    delete cp;
    delete cg;
    delete cs;
}

} // namespace

int main(int argc, char** argv) {
    const std::vector<double> bins = {3200, 3250, 3300, 3350, 3400, 3450, 3500, 3550, 3600, 3800};
    if (argc == 2 && std::string(argv[1]) == "--plot") {
        for (size_t i = 0; i + 1 < bins.size(); ++i) plotBin(bins[i], bins[i + 1]);
        plotVsHF(bins);
        plotSlopes(bins);
        return 0;
    }
    if (argc == 4 && std::string(argv[3]) == "--precise") {
        gNMaxIter = 8; gEpsTolerance = 1e-7; gCsvSuffix = "_precise";
        return runBin(std::stod(argv[1]), std::stod(argv[2]));
    }
    if (argc == 4 && std::string(argv[1]) == "--overlay") {
        const double lo = std::stod(argv[2]), hi = std::stod(argv[3]);
        for (const char* l : {"mean", "qinv"}) overlayFit(lo, hi, l);
        return 0;
    }
    if (argc == 4 && std::string(argv[1]) == "--mean") { // one bin, mean beta_T only, 1 thread
        const double lo = std::stod(argv[2]), hi = std::stod(argv[3]);
        gCsvSuffix = "_meanonly";
        if (runBin(lo, hi, true)) return 1;
        overlayFit(lo, hi, "mean");
        return 0;
    }
    if (argc == 4 && std::string(argv[1]) == "--kc")
        return runKC(std::stod(argv[2]), std::stod(argv[3]));
    if (argc == 3) return runBin(std::stod(argv[1]), std::stod(argv[2]));
    std::cerr << "usage: " << argv[0] << " <hf_low> <hf_high> [--precise] | --plot | --overlay <lo> <hi>" << std::endl;
    return 1;
}
