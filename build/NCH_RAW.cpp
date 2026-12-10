#include <ROOT/RDataFrame.hxx>
#include <ROOT/RVec.hxx>
#include <TH1.h>
#include <TH1D.h>
#include <TMath.h>
#include <TROOT.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include "../include/hf_bins.h"

using ROOT::VecOps::RVec;

// =============================================================
// NCH_RAW.cpp
//
// Regra usada aqui:
//   - nao adicionar filtros novos que nao estavam no NCH_RAW original;
//   - quando um filtro ja existe no NCH_RAW original, usar o valor do
//     corte usado no makeSignal.
//
// Mantidos do NCH_RAW original:
//   - trigger HLT_HIMinBiasHfOrBSC_v1 == 1;
//   - selecao por hiBin para as centralidades MB;
//   - selecao/corte de pile-up;
//   - filtro de track por pT e eta;
//   - calculo Ntrk = numero de tracks selecionadas / numero de eventos.
//
// Nao foram adicionados aqui, mesmo existindo no makeSignal:
//   - corte em pvZ;
//   - corte em trkNpixLayers;
//   - corte em trkNvalidHits;
//   - rejeicao de trkWeight infinito.
//
// Saidas:
//   resultados_ntrk_hibin.dat
//   resultados_ntrk_hfsumet.dat
//   resultados_ntrk_all.dat
//
// Compile:
//   g++ -std=c++17 -O2 NCH_RAW.cpp -o NCH_RAW `root-config --cflags --libs`
// =============================================================

struct RangeDef {
    std::string label;
    double low = 0.0;
    double high = 0.0;
};

struct ResultRow {
    std::string selector;
    std::string label;
    double low = 0.0;
    double high = 0.0;
    double mean_pt = 0.0;
    double mean_pt_error = 0.0;
    double ntrk = 0.0;
    double ntrk_error = 0.0;
    double n_events = 0.0;
    double total_tracks = 0.0;
};

std::string sanitize_label(std::string s) {
    for (char& c : s) {
        if (c == '-' || c == '%' || c == '.' || c == '/') c = '_';
    }
    return s;
}

std::vector<RangeDef> make_uniform_ranges(double first, double last, double width) {
    if (!(first < last) || width <= 0.0) {
        throw std::invalid_argument("intervalo uniforme invalido");
    }

    std::vector<RangeDef> ranges;
    for (double low = first; low < last; low += width) {
        const double high = std::min(low + width, last);
        std::ostringstream label;
        label << std::fixed << std::setprecision(0) << low << "-" << high;
        ranges.push_back({label.str(), low, high});
    }
    return ranges;
}

// Mesmo input do makeSignal.
const std::vector<std::string> kInputFiles = {
    "data/HiForestAOD_part1_1.root"
};
const std::string kTreeName = "demo/TreeMBUCC";

// Valores do makeSignal para filtros que JA EXISTIAM no NCH_RAW original.
constexpr float kPtMin = 0.5f;        // original tinha pt > 0.0; makeSignal usa ptMin = 0.5
constexpr float kEtaAbsMax = 0.95f;   // original tinha |eta| < 0.5; makeSignal usa etaCut = 0.95

// Pile-up do makeSignal. O NCH_RAW original ja tinha filtro de pile-up,
// entao aqui so trocamos a expressao antiga pela expressao do makeSignal.
constexpr double kPileUpXStart = 675.0;
constexpr double kPileUpYStart = 600000.0;
constexpr double kPileUpXEnd   = 3900.0;
constexpr double kPileUpYEnd   = 0.0;
constexpr double kPileUpSlope = (kPileUpYEnd - kPileUpYStart) / (kPileUpXEnd - kPileUpXStart);
constexpr double kPileUpIntercept = kPileUpYEnd - kPileUpSlope * kPileUpXEnd;

//constexpr double kPileUpSlope = 135.0; Thierre config
//constexpr double kPileUpIntercept = 600000.0;



std::string pileup_expression() {
    std::ostringstream os;
    os << std::setprecision(17)
       << "zdcSum < (" << kPileUpSlope << " * HFsumET + " << kPileUpIntercept << ")";
    return os.str();
}

RVec<float> good_pt_filter(const RVec<float>& pt, const RVec<float>& eta) {
    RVec<float> out;
    out.reserve(pt.size());
    for (size_t i = 0; i < pt.size(); ++i) {
        if (pt[i] >= kPtMin && std::abs(eta[i]) <= kEtaAbsMax) {
            out.push_back(pt[i]);
        }
    }
    return out;
}

RVec<float> good_hf_filter(const RVec<float>& pt, const RVec<float>& eta, const float hf) {
    RVec<float> out;
    out.reserve(pt.size());
    for (size_t i = 0; i < pt.size(); ++i) {
        if (pt[i] >= kPtMin && std::abs(eta[i]) <= kEtaAbsMax) {
            out.push_back(hf);
        }
    }
    return out;
}

ResultRow process_range(const RangeDef& range, const std::string& selector) {
    ROOT::RDataFrame df(kTreeName, kInputFiles);

    std::ostringstream rangeCut;
    if (selector == "HIBIN") {
        // Intervalo fechado-aberto, igual ao uso do makeSignal para bins.
        rangeCut << range.low << " <= hiBin && hiBin < " << range.high;
    } else if (selector == "HFSUMET") {
        rangeCut << std::setprecision(17)
                 << range.low << " <= HFsumET && HFsumET < " << range.high;
    } else {
        throw std::runtime_error("selector invalido: " + selector);
    }

    auto d = df
        .Filter("HFsumET > 0", "cut hfsumet")
        .Filter(rangeCut.str(), selector + " " + range.label)
        .Filter(pileup_expression(), "PU rejection using makeSignal value")
        .Define("good_pt", good_pt_filter, {"trkPt", "trkEta"});

    auto nEvents = d.Count();
    const std::string histName = "hist_pt_" + sanitize_label(selector + "_" + range.label);
    auto hPt = d.Histo1D(
        {histName.c_str(), ";p_{T} (GeV);Counts", 200, 0.0, 20.0},
        "good_pt"
    );

    const double nEventsValue = static_cast<double>(*nEvents);
    const double totalTracks = hPt->Integral();

    ResultRow r;
    r.selector = selector;
    r.label = range.label;
    r.low = range.low;
    r.high = range.high;
    r.n_events = nEventsValue;
    r.total_tracks = totalTracks;

    if (nEventsValue > 0.0 && totalTracks > 0.0) {
        r.mean_pt = hPt->GetMean();
        r.mean_pt_error = hPt->GetMeanError();
        r.ntrk = totalTracks / nEventsValue;

        const double totalTracksError = TMath::Sqrt(totalTracks);
        r.ntrk_error = r.ntrk * TMath::Sqrt(
            std::pow(totalTracksError / totalTracks, 2) +
            std::pow(1.0 / TMath::Sqrt(nEventsValue), 2)
        );
    }

    std::cout << std::fixed << std::setprecision(6)
              << selector << " " << range.label
              << " [" << range.low << ", " << range.high << ")"
              << "  <pT>=" << r.mean_pt << " +/- " << r.mean_pt_error
              << "  Ntrk=" << r.ntrk << " +/- " << r.ntrk_error
              << "  events=" << r.n_events
              << "  tracks=" << r.total_tracks << "\n";

    return r;
}

void write_results(const std::string& filename, const std::vector<ResultRow>& rows) {
    std::ofstream out(filename);
    out << "# selector label low high mean_pt mean_pt_error Ntrk Ntrk_error N_events total_tracks\n";
    out << std::fixed << std::setprecision(6);
    for (const auto& r : rows) {
        out << r.selector << " "
            << r.label << " "
            << r.low << " "
            << r.high << " "
            << r.mean_pt << " "
            << r.mean_pt_error << " "
            << r.ntrk << " "
            << r.ntrk_error << " "
            << std::setprecision(0) << r.n_events << " " << r.total_tracks
            << std::setprecision(6) << "\n";
    }
    std::cout << "[WRITE] " << filename << "\n";
}

int main() {
    gROOT->SetBatch(kTRUE);
    ROOT::EnableImplicitMT();
    TH1::AddDirectory(kFALSE);

    std::cout << "============================================================\n";
    std::cout << "NCH_RAW com filtros originais e valores do makeSignal\n";
    std::cout << "Input: " << kInputFiles.front() << "\n";
    std::cout << "Tree : " << kTreeName << "\n";
    std::cout << "Track cuts usados: pT >= " << kPtMin
              << ", |eta| <= " << kEtaAbsMax << "\n";
    std::cout << "Pile-up usado: " << pileup_expression() << "\n";
    std::cout << "Nao foram adicionados pvZ, pixel-layer, nValidHits ou inf-weight.\n";
    std::cout << "============================================================\n";

    const std::vector<RangeDef> hiBinRanges = {
        {"0-5%",     0,  10},
        {"5-10%",   10,  20},
        {"10-30%",  20,  60},
        {"30-50%",  60, 100},
        {"50-100%",100, 200}
    };

    // Eight 50 GeV bins up to 3600, then one [3600,3800) bin.
    std::vector<RangeDef> hfRanges;
    for (size_t i = 0; i + 1 < kAnalysisHFEdges.size(); ++i) {
        const double low = kAnalysisHFEdges[i];
        const double high = kAnalysisHFEdges[i + 1];
        auto range = make_uniform_ranges(low, high, high - low);
        hfRanges.push_back(range.front());
    }

    std::vector<ResultRow> hiBinRows;
    std::vector<ResultRow> hfRows;
    std::vector<ResultRow> allRows;

    std::cout << "\n--- Ntrk por hiBin ---\n";
    for (const auto& r : hiBinRanges) {
        auto row = process_range(r, "HIBIN");
        hiBinRows.push_back(row);
        allRows.push_back(row);
    }

    std::cout << "\n--- Ntrk por HFsumET ---\n";
    for (const auto& r : hfRanges) {
        auto row = process_range(r, "HFSUMET");
        hfRows.push_back(row);
        allRows.push_back(row);
    }

    write_results("data/weight/resultados_ntrk_hibin.dat", hiBinRows);
    write_results("data/weight/resultados_ntrk_hfsumet.dat", hfRows);
    write_results("data/weight/resultados_ntrk_all.dat", allRows);

    std::cout << "\n[DONE]\n";
    return 0;
}
