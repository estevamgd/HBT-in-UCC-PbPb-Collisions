#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2D.h>
#include <TROOT.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include "../include/hf_bins.h"

// Same method as the reference Python code:
//   1. read the five HYDJET rTotalEff3D efficiency histograms;
//   2. fit epsilon = efficiency/(1 - fake rate) vs Ntrk with pol2 in each
//      (eta,pT) bin;
//   3. evaluate those fits at the target multiplicities;
//   4. convert epsilon to the correction weight 1/epsilon.
//
// Adaptation for this analysis:
//   - source Ntrk values are read from resultados_ntrk_hibin.dat;
//   - target Ntrk values are read from resultados_ntrk_hfsumet.dat;
//   - those Ntrk tables are produced by NCH_RAW with the analysis pT/eta cuts
//     and pile-up rejection;
//   - correction lookup uses the same pT/eta acceptance as makeSignal.

// to run: g++ -std=c++17 -pthread efficiency_table.cpp -o efficiency_table `root-config --cflags --libs`

struct FileInfo {
    std::string filename;
    std::string centrality;
};

struct HistStructure {
    int nBinsEta = 0;
    int nBinsPt = 0;
    std::vector<double> etaBins;
    std::vector<double> ptBins;
    std::string etaTitle;
    std::string ptTitle;
    std::string zTitle;
};

struct NtrkPoint {
    std::string label;
    double low = 0.0;
    double high = 0.0;
    double ntrk = 0.0;
    double ntrkErr = 0.0;
};

const std::vector<FileInfo> kFilesInfo = {
    {"TrackCorrections_HYDJET_5320_hiGenPixelTrk_cent05.root", "0-5%"},
    {"TrackCorrections_HYDJET_5320_hiGenPixelTrk_cent510.root", "5-10%"},
    {"TrackCorrections_HYDJET_5320_hiGenPixelTrk_cent1030.root", "10-30%"},
    {"TrackCorrections_HYDJET_5320_hiGenPixelTrk_cent3050.root", "30-50%"},
    {"TrackCorrections_HYDJET_5320_hiGenPixelTrk_cent50100.root", "50-100%"}
};

const std::string kHistName = "rTotalEff3D";
const std::string kNtrkHiBinFile = "data/weight/resultados_ntrk_hibin.dat";
const std::string kNtrkHFFile = "data/weight/resultados_ntrk_hfsumet.dat";
const std::string kOutputDataDir = "data/efficiency_table";
const std::string kOutputImgDir = "imgs/efficiency_table";

constexpr double kPtMin = 0.5;
constexpr bool kUsePtMax = false;
constexpr double kPtMax = 5.0;
constexpr double kEtaAbsMax = 0.95;

const double kFixedPt = 0.6;
const double kFixedEta = 0.4;

std::string sanitize(std::string s) {
    for (char& c : s) {
        if (c == '-' || c == '%' || c == '.' || c == '/') c = '_';
    }
    while (s.find("__") != std::string::npos) s.replace(s.find("__"), 2, "_");
    if (!s.empty() && s.back() == '_') s.pop_back();
    return s;
}

std::string centrality_name(std::string s) {
    for (char& c : s) {
        if (c == '-') c = '_';
    }
    s.erase(std::remove(s.begin(), s.end(), '%'), s.end());
    return s;
}

std::string fmt(double value, int precision = 2) {
    std::ostringstream os;
    os << std::fixed << std::setprecision(precision) << value;
    return os.str();
}

std::string resolve_input_file(const std::string& filename) {
    if (!gSystem->AccessPathName(filename.c_str())) return filename;

    const std::string dataPath = "data/" + filename;
    if (!gSystem->AccessPathName(dataPath.c_str())) return dataPath;

    throw std::runtime_error("Nao consegui abrir " + filename);
}

void ensure_output_dirs() {
    gSystem->mkdir(kOutputDataDir.c_str(), true);
    gSystem->mkdir(kOutputImgDir.c_str(), true);
}

std::string data_output(const std::string& filename) {
    return kOutputDataDir + "/" + filename;
}

std::string img_output(const std::string& filename) {
    return kOutputImgDir + "/" + filename;
}

std::unique_ptr<TFile> open_root_file(const std::string& filename) {
    const std::string path = resolve_input_file(filename);
    std::unique_ptr<TFile> f(TFile::Open(path.c_str(), "READ"));
    if (!f || f->IsZombie()) throw std::runtime_error("Nao consegui abrir " + filename);
    return f;
}

TH2D* get_hist_or_throw(TFile* file, const std::string& filename) {
    TH2D* h = dynamic_cast<TH2D*>(file->Get(kHistName.c_str()));
    if (!h) throw std::runtime_error("Histograma " + kHistName + " nao encontrado em " + filename);
    return h;
}

std::vector<NtrkPoint> read_ntrk_file(const std::string& filename, const std::string& selector) {
    std::ifstream in(filename);
    if (!in.is_open()) {
        throw std::runtime_error("Nao consegui abrir " + filename + ". Rode NCH_RAW primeiro.");
    }

    std::vector<NtrkPoint> rows;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;

        std::istringstream iss(line);
        std::string sel;
        NtrkPoint row;
        double meanPt = 0.0;
        double meanPtErr = 0.0;
        double nEvents = 0.0;
        double totalTracks = 0.0;

        if (!(iss >> sel >> row.label >> row.low >> row.high >> meanPt >> meanPtErr
                  >> row.ntrk >> row.ntrkErr >> nEvents >> totalTracks)) {
            continue;
        }
        if (sel == selector) rows.push_back(row);
    }

    if (rows.empty()) {
        throw std::runtime_error("Nenhuma linha selector=" + selector + " encontrada em " + filename);
    }
    return rows;
}

void validate_and_fill_hf_targets(std::vector<NtrkPoint>& targets) {
    constexpr double tolerance = 1e-9;
    const size_t expectedCount = kAnalysisHFEdges.size() - 1;

    if (targets.size() != expectedCount) {
        throw std::runtime_error(
            "Esperava " + std::to_string(expectedCount) +
            " bins HFSUMET de 3200 a 3800, mas encontrei " +
            std::to_string(targets.size()) + ". Rode novamente o NCH_RAW atualizado."
        );
    }

    for (size_t i = 0; i < targets.size(); ++i) {
        const double expectedLow = kAnalysisHFEdges[i];
        const double expectedHigh = kAnalysisHFEdges[i + 1];
        if (std::abs(targets[i].low - expectedLow) > tolerance ||
            std::abs(targets[i].high - expectedHigh) > tolerance) {
            throw std::runtime_error(
                "Bin HFSUMET inesperado na linha " + std::to_string(i + 1) +
                ": esperado [" + fmt(expectedLow, 0) + ", " + fmt(expectedHigh, 0) +
                "), encontrado [" + fmt(targets[i].low, 0) + ", " +
                fmt(targets[i].high, 0) + ")."
            );
        }
        if (targets[i].ntrk < 0.0) {
            throw std::runtime_error("Ntrk negativo para o bin " + targets[i].label + ".");
        }
    }

    for (size_t i = 0; i < targets.size(); ++i) {
        if (targets[i].ntrk > 0.0) continue;

        size_t left = i;
        while (left > 0 && targets[left].ntrk <= 0.0) --left;

        size_t right = i + 1;
        while (right < targets.size() && targets[right].ntrk <= 0.0) ++right;

        const bool hasLeft = left < i && targets[left].ntrk > 0.0;
        const bool hasRight = right < targets.size() && targets[right].ntrk > 0.0;
        if (!hasLeft || !hasRight) {
            throw std::runtime_error(
                "Nao ha bins povoados dos dois lados de " + targets[i].label +
                " para interpolar Ntrk."
            );
        }

        const double fraction =
            (targets[i].low - targets[left].low) /
            (targets[right].low - targets[left].low);
        targets[i].ntrk =
            targets[left].ntrk + fraction * (targets[right].ntrk - targets[left].ntrk);
        targets[i].ntrkErr =
            targets[left].ntrkErr +
            fraction * (targets[right].ntrkErr - targets[left].ntrkErr);

        std::cerr << "[WARN] " << targets[i].label
                  << " nao tem eventos; Ntrk interpolado entre "
                  << targets[left].label << " e " << targets[right].label
                  << ": " << targets[i].ntrk << " +/- " << targets[i].ntrkErr
                  << "\n";
    }
}

std::map<std::string, NtrkPoint> to_map(const std::vector<NtrkPoint>& rows) {
    std::map<std::string, NtrkPoint> out;
    for (const auto& row : rows) out[row.label] = row;
    return out;
}

HistStructure get_histogram_structure(const std::string& referenceFilename) {
    auto f = open_root_file(referenceFilename);
    TH2D* h2Ref = get_hist_or_throw(f.get(), referenceFilename);

    HistStructure hs;
    hs.nBinsEta = h2Ref->GetNbinsX();
    hs.nBinsPt = h2Ref->GetNbinsY();
    for (int i = 1; i <= hs.nBinsEta + 1; ++i) hs.etaBins.push_back(h2Ref->GetXaxis()->GetBinLowEdge(i));
    for (int i = 1; i <= hs.nBinsPt + 1; ++i) hs.ptBins.push_back(h2Ref->GetYaxis()->GetBinLowEdge(i));
    hs.etaTitle = h2Ref->GetXaxis()->GetTitle();
    hs.ptTitle = h2Ref->GetYaxis()->GetTitle();
    hs.zTitle = h2Ref->GetZaxis()->GetTitle();
    return hs;
}

std::vector<std::unique_ptr<TH2D>> load_efficiency_histograms() {
    std::vector<std::unique_ptr<TH2D>> hists;
    hists.reserve(kFilesInfo.size());

    for (const auto& info : kFilesInfo) {
        auto f = open_root_file(info.filename);
        TH2D* h = get_hist_or_throw(f.get(), info.filename);
        auto clone = std::unique_ptr<TH2D>(dynamic_cast<TH2D*>(
            h->Clone(("eff_src_" + sanitize(info.centrality)).c_str())));
        clone->SetDirectory(nullptr);
        hists.push_back(std::move(clone));
        std::cout << "[READ] " << info.centrality << "  " << info.filename << "  hist=" << kHistName << "\n";
    }
    return hists;
}

std::vector<double> build_source_ntrk(const std::map<std::string, NtrkPoint>& ntrkByCent) {
    std::vector<double> x;
    x.reserve(kFilesInfo.size());

    for (const auto& info : kFilesInfo) {
        auto it = ntrkByCent.find(info.centrality);
        if (it == ntrkByCent.end()) {
            throw std::runtime_error("Nao achei Ntrk para " + info.centrality + " em " + kNtrkHiBinFile);
        }
        x.push_back(it->second.ntrk);
        std::cout << "[NTRK MB] " << info.centrality << " = "
                  << it->second.ntrk << " +/- " << it->second.ntrkErr << "\n";
    }
    return x;
}

void save_original_histograms_pdf() {
    std::cout << "=== Salvando histogramas originais em PDF ===\n";

    for (const auto& info : kFilesInfo) {
        std::cout << "Processando " << info.filename << " (" << info.centrality << ")...\n";
        auto f = open_root_file(info.filename);
        TH2D* h2 = get_hist_or_throw(f.get(), info.filename);

        TCanvas c(("c_orig_" + centrality_name(info.centrality)).c_str(),
                  ("Original Efficiency " + info.centrality).c_str(), 800, 600);
        c.SetTickx();
        c.SetTicky();
        c.SetLogy();
        c.SetLogz();
        h2->SetStats(0);
        h2->Draw("COLZ");
        h2->GetZaxis()->SetRangeUser(0.0, 1.0);
        h2->GetYaxis()->SetRangeUser(kPtMin, 6.0);
        h2->GetXaxis()->SetRangeUser(-kEtaAbsMax, kEtaAbsMax);

        const std::string outputName = img_output("original_rTotalEff3D_" + centrality_name(info.centrality) + ".pdf");
        c.SaveAs(outputName.c_str());
        std::cout << "  Salvo: " << outputName << "\n";
    }
}

std::unique_ptr<TF1> fit_bin_pol2(const std::vector<double>& x,
                                  const std::vector<double>& y,
                                  const std::string& name) {
    const double fitMin = *std::min_element(x.begin(), x.end()) - 100.0;
    const double fitMax = *std::max_element(x.begin(), x.end()) + 100.0;

    TGraph graph(static_cast<int>(x.size()));
    double avg = 0.0;
    for (int i = 0; i < static_cast<int>(x.size()); ++i) {
        graph.SetPoint(i, x[i], y[i]);
        avg += y[i];
    }
    avg /= static_cast<double>(x.size());

    auto f = std::make_unique<TF1>(name.c_str(), "pol2", fitMin, fitMax);
    const int status = graph.Fit(f.get(), "QN");
    if (status != 0) {
        f = std::make_unique<TF1>(name.c_str(), "[0]", 0.0, 2500.0);
        f->SetParameter(0, avg);
    }
    return f;
}

std::vector<std::vector<std::unique_ptr<TF1>>> create_fit_functions_per_bin(
    const std::vector<std::unique_ptr<TH2D>>& hists,
    const std::vector<double>& sourceNtrk,
    const HistStructure& hs) {

    std::cout << "\n=== Criando funcoes de fit para cada bin ("
              << hs.nBinsEta << "x" << hs.nBinsPt << ") ===\n";

    std::vector<std::vector<std::unique_ptr<TF1>>> fits;
    fits.resize(hs.nBinsEta);

    for (int ix = 1; ix <= hs.nBinsEta; ++ix) {
        fits[ix - 1].reserve(hs.nBinsPt);
        for (int iy = 1; iy <= hs.nBinsPt; ++iy) {
            std::vector<double> eps;
            eps.reserve(hists.size());
            for (const auto& h : hists) eps.push_back(h->GetBinContent(ix, iy));

            fits[ix - 1].push_back(
                fit_bin_pol2(sourceNtrk, eps, "fit_eta" + std::to_string(ix - 1) + "_pT" + std::to_string(iy - 1))
            );
        }
        if (ix % 5 == 0) std::cout << "  Concluido eta bin " << ix << "/" << hs.nBinsEta << "\n";
    }

    std::cout << "  Concluido todos os " << hs.nBinsEta << " bins de eta\n";
    return fits;
}

std::unique_ptr<TH2D> generate_efficiency_histogram(
    const NtrkPoint& target,
    const std::vector<std::vector<std::unique_ptr<TF1>>>& fits,
    const HistStructure& hs) {

    const std::string name = "efficiency_" + sanitize(target.label) + "_Ntrk_" + sanitize(fmt(target.ntrk, 2));
    auto h = std::make_unique<TH2D>(name.c_str(), "", hs.nBinsEta, hs.etaBins.data(), hs.nBinsPt, hs.ptBins.data());
    h->SetDirectory(nullptr);
    h->GetXaxis()->SetTitle(hs.etaTitle.c_str());
    h->GetYaxis()->SetTitle(hs.ptTitle.c_str());
    h->GetZaxis()->SetTitle("");

    for (int ix = 1; ix <= hs.nBinsEta; ++ix) {
        for (int iy = 1; iy <= hs.nBinsPt; ++iy) {
            h->SetBinContent(ix, iy, fits[ix - 1][iy - 1]->Eval(target.ntrk));
        }
    }
    return h;
}

double getTrkCorrWeight(const TH2D* histEfficiency, double pT, double eta) {
    if (std::abs(eta) > kEtaAbsMax) return 0.0;
    if (pT < kPtMin) return 0.0;
    if (kUsePtMax && pT > kPtMax) return 0.0;

    const int binX = histEfficiency->GetXaxis()->FindBin(eta);
    const int binY = histEfficiency->GetYaxis()->FindBin(pT);
    const double effValue = histEfficiency->GetBinContent(binX, binY);

    double correction = 1.0;
    if (effValue > 0.001) correction = 1.0 / effValue;
    else correction = 1.0;

    if (correction == 0.0) correction = 1.0;
    return correction;
}

std::unique_ptr<TH2D> convert_efficiency_to_correction(const TH2D* histEfficiency) {
    std::string name = histEfficiency->GetName();
    const std::string from = "efficiency";
    const size_t pos = name.find(from);
    if (pos != std::string::npos) name.replace(pos, from.size(), "correction");
    else name += "_correction";

    auto h = std::unique_ptr<TH2D>(dynamic_cast<TH2D*>(histEfficiency->Clone(name.c_str())));
    h->SetDirectory(nullptr);
    h->SetTitle("");
    h->GetZaxis()->SetTitle("");

    for (int ix = 1; ix <= histEfficiency->GetNbinsX(); ++ix) {
        for (int iy = 1; iy <= histEfficiency->GetNbinsY(); ++iy) {
            const double eta = histEfficiency->GetXaxis()->GetBinCenter(ix);
            const double pT = histEfficiency->GetYaxis()->GetBinCenter(iy);
            h->SetBinContent(ix, iy, getTrkCorrWeight(histEfficiency, pT, eta));
        }
    }
    return h;
}

void draw_histogram(TH2D* h, const std::string& filename, double zmin, double zmax) {
    TCanvas c(("c_" + std::string(h->GetName())).c_str(), "", 800, 600);
    c.SetTickx();
    c.SetTicky();
    c.SetLogy();
    c.SetLogz();
    h->SetStats(0);
    h->Draw("COLZ");
    h->GetXaxis()->SetRangeUser(-kEtaAbsMax, kEtaAbsMax);
    h->GetYaxis()->SetRangeUser(kPtMin, 6.0);
    h->GetZaxis()->SetRangeUser(zmin, zmax);
    c.SaveAs(filename.c_str());
    std::cout << "  Salvo: " << filename << "\n";
}

void convert_original_histograms_to_correction(const std::map<std::string, NtrkPoint>& ntrkByCent) {
    std::cout << "=== Convertendo histogramas originais para fatores de correcao ===\n";

    const std::string outputRoot = data_output("original_correction_factors_makeSignalValues.root");
    TFile outputFile(outputRoot.c_str(), "RECREATE");
    if (outputFile.IsZombie()) {
        throw std::runtime_error("Nao consegui criar " + outputRoot);
    }

    for (const auto& info : kFilesInfo) {
        std::cout << "Convertendo " << info.filename << " (" << info.centrality << ")...\n";
        auto f = open_root_file(info.filename);
        TH2D* h2Eff = get_hist_or_throw(f.get(), info.filename);

        auto it = ntrkByCent.find(info.centrality);
        if (it == ntrkByCent.end()) throw std::runtime_error("Nao achei Ntrk para " + info.centrality);

        auto h2Corr = convert_efficiency_to_correction(h2Eff);
        const std::string newName = "correction_" + centrality_name(info.centrality) + "_Ntrk_" + sanitize(fmt(it->second.ntrk, 2));
        h2Corr->SetName(newName.c_str());

        outputFile.cd();
        h2Corr->Write();
        draw_histogram(h2Corr.get(), img_output("original_correction_" + centrality_name(info.centrality) + ".pdf"), 0.0, 6.0);
    }

    outputFile.Close();
    std::cout << "Arquivo ROOT salvo: " << outputRoot << "\n";
}

void create_1d_plot_with_fit(const std::vector<std::unique_ptr<TH2D>>& sourceHists,
                             const std::vector<double>& sourceNtrk,
                             const std::vector<NtrkPoint>& targets,
                             const std::vector<std::vector<std::unique_ptr<TF1>>>& fits) {
    std::cout << "\n=== Criando plot 1D com fit para pT = " << kFixedPt
              << " GeV, eta = " << kFixedEta << " ===\n";

    const int bx = sourceHists.front()->GetXaxis()->FindBin(kFixedEta);
    const int by = sourceHists.front()->GetYaxis()->FindBin(kFixedPt);

    TGraphErrors graph(static_cast<int>(sourceHists.size()));
    for (int i = 0; i < static_cast<int>(sourceHists.size()); ++i) {
        graph.SetPoint(i, sourceNtrk[i], sourceHists[i]->GetBinContent(bx, by));
        graph.SetPointError(i, 0.0, sourceHists[i]->GetBinError(bx, by));
        std::cout << "  " << kFilesInfo[i].centrality << ": Mult=" << sourceNtrk[i]
                  << ", Eff=" << sourceHists[i]->GetBinContent(bx, by) << "\n";
    }

    TCanvas c("c_1d_fit", "Efficiency vs Multiplicity with Fit", 800, 600);
    c.SetLeftMargin(0.12);
    c.SetRightMargin(0.08);
    c.SetTopMargin(0.08);
    c.SetBottomMargin(0.12);
    c.SetTickx();
    c.SetTicky();

    graph.SetTitle("");
    graph.GetXaxis()->SetTitle("Track multiplicity");
    graph.GetYaxis()->SetTitle(("Efficiency/(1 - fake rate) (p_{T} = " + fmt(kFixedPt, 1) + " GeV/c, #eta = " + fmt(kFixedEta, 1) + ")").c_str());
    graph.GetXaxis()->CenterTitle();
    graph.GetYaxis()->CenterTitle();
    graph.GetXaxis()->SetTitleOffset(1.27);
    graph.SetMarkerStyle(20);
    graph.SetMarkerSize(1.5);
    graph.SetMarkerColor(kBlack);
    graph.SetLineColor(kBlack);
    graph.Draw("AP");
    graph.GetHistogram()->SetMinimum(0.5);
    graph.GetHistogram()->SetMaximum(0.7);
    graph.GetXaxis()->SetLimits(0.0, 1800.0);

    TF1* fit = fits[bx - 1][by - 1].get();
    fit->SetLineColor(kRed);
    fit->SetLineWidth(2);
    fit->Draw("SAME");

    std::cout << "\n[CHECK] pT=" << kFixedPt << " eta=" << kFixedEta << "\n";
    for (const auto& target : targets) {
        const double eps = fit->Eval(target.ntrk);
        const double weight = eps > 0.001 ? 1.0 / eps : 1.0;
        std::cout << "  " << target.label << "  Ntrk=" << target.ntrk
                  << "  epsilon_fit=" << eps << "  weight=" << weight << "\n";
    }

    const std::string outputPdf = img_output("efficiency_1d_fit_pT0.6_eta0.4.pdf");
    const std::string outputPng = img_output("efficiency_1d_fit_pT0.6_eta0.4.png");
    c.SaveAs(outputPdf.c_str());
    c.SaveAs(outputPng.c_str());
    std::cout << "Plot 1D com fit salvo como: " << outputPdf << " / " << outputPng << "\n";
}

void save_final_histograms(const std::vector<NtrkPoint>& targets,
                           const std::vector<std::vector<std::unique_ptr<TF1>>>& fits,
                           const HistStructure& hs) {
    std::cout << "\n=== Convertendo e salvando histogramas finais ===\n";

    const std::string outputRoot = data_output("final_correction_factors_makeSignalValues.root");
    TFile outputFile(outputRoot.c_str(), "RECREATE");
    if (outputFile.IsZombie()) {
        throw std::runtime_error("Nao consegui criar " + outputRoot);
    }

    for (const auto& target : targets) {
        std::cout << "Processando " << target.label << "  Ntrk=" << target.ntrk
                  << " +/- " << target.ntrkErr << "...\n";

        auto hEff = generate_efficiency_histogram(target, fits, hs);
        auto hCorr = convert_efficiency_to_correction(hEff.get());

        outputFile.cd();
        hEff->Write();
        hCorr->Write();

        draw_histogram(hCorr.get(), img_output("correction_" + sanitize(target.label) + ".pdf"), 0.0, 6.0);
        draw_histogram(hEff.get(), img_output("efficiency_" + sanitize(target.label) + ".pdf"), 0.0, 1.0);
    }

    outputFile.Close();
    std::cout << "Arquivo ROOT salvo: " << outputRoot << "\n";
}

int main() {
    gROOT->SetBatch(kTRUE);
    TH1::AddDirectory(kFALSE);
    ensure_output_dirs();

    std::cout << "============================================================\n";
    std::cout << "Efficiency table: metodo original adaptado aos cortes da analise\n";
    std::cout << "Acceptance em getTrkCorrWeight/plots: pT >= " << kPtMin
              << ", |eta| <= " << kEtaAbsMax
              << ", pTmax ativo = " << (kUsePtMax ? "true" : "false") << "\n";
    std::cout << "Ntrk vem dos arquivos do NCH_RAW, que incluem o corte de pile-up.\n";
    std::cout << "============================================================\n";

    const auto hiRows = read_ntrk_file(kNtrkHiBinFile, "HIBIN");
    auto hfTargets = read_ntrk_file(kNtrkHFFile, "HFSUMET");
    validate_and_fill_hf_targets(hfTargets);
    const auto ntrkByCent = to_map(hiRows);

    std::cout << "=== Obtendo estrutura do histograma original ===\n";
    const HistStructure hs = get_histogram_structure(kFilesInfo.front().filename);
    std::cout << "Estrutura: " << hs.nBinsEta << "x" << hs.nBinsPt << " bins\n";

    save_original_histograms_pdf();
    convert_original_histograms_to_correction(ntrkByCent);

    auto sourceHists = load_efficiency_histograms();
    auto sourceNtrk = build_source_ntrk(ntrkByCent);
    auto fits = create_fit_functions_per_bin(sourceHists, sourceNtrk, hs);

    create_1d_plot_with_fit(sourceHists, sourceNtrk, hfTargets, fits);
    save_final_histograms(hfTargets, fits, hs);

    std::cout << "\n=== Processamento concluido ===\n";
    std::cout << "[OK] Histogramas originais de eficiencia salvos em PDF\n";
    std::cout << "[OK] Histogramas originais convertidos para fatores de correcao\n";
    std::cout << "[OK] Plot 1D com fit salvo\n";
    std::cout << "[OK] " << hfTargets.size() << " novos TH2 gerados (eficiencia)\n";
    std::cout << "[OK] " << hfTargets.size() << " novos TH2 convertidos (fatores de correcao)\n";
    std::cout << "[OK] Arquivo ROOT original: " << data_output("original_correction_factors_makeSignalValues.root") << "\n";
    std::cout << "[OK] Arquivo ROOT final: " << data_output("final_correction_factors_makeSignalValues.root") << "\n";

    return 0;
}
