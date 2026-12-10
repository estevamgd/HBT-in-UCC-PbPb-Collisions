// Standalone experimental one-pass corrected QLCMS SS signal/mixing generator.
//
// This file intentionally does not modify or include another makeSignal
// implementation. It reuses the shared project IO/data helpers and preserves the
// active cuts, correction-weight convention, z-pool behavior, and pair ordering
// from build/makeSignal.cpp.
//
// Compile from build/:
//   g++ -O2 -std=c++17 -pthread makeSignalOnePassParallel.cpp -o makeSignalOnePassParallel `root-config --cflags --libs` -lGenVector
//
// Run from build/:
//   ./makeSignalOnePassParallel
//
// Useful smoke test:
//   ./makeSignalOnePassParallel --threads 4 --max-entries 1000 --no-save

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "TFile.h"
#include "TH1.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TKey.h"
#include "TLegend.h"
#include "TROOT.h"
#include "TTree.h"
#include "Math/Boost.h"
#include "Math/Vector4D.h"

#include "../include/my_func.h"
#include "../include/hf_bins.h"

namespace {

using Clock = std::chrono::steady_clock;
using FourVector =
    ROOT::Math::LorentzVector<ROOT::Math::PtEtaPhiM4D<double>>;

constexpr std::size_t kMaxTracks = 50000;
constexpr double kPionMass = 0.13957039;

struct RunConfig {
    std::string inputFile =
        "data/merged_2760PbPbMB_pixeltracks_UCC_skim.root";
    std::string treeName = "demo/TreeMBUCC";
    std::string correctionFile =
        "data/efficiency_table/final_correction_factors_makeSignalValues.root";
    std::string outputBase = "./data/signal_mix_one_pass_parallel";
    std::string benchmarkDir = "./benchmarks";
    std::string logDir = "./logs";

    std::vector<double> binEdges =
        std::vector<double>(kAnalysisHFEdges.begin(), kAnalysisHFEdges.end());
    ControlVar selectionVarType = ControlVar::CENTHF;

    bool usePileUpCut = true;
    double pileUpXStart = 675.0;
    double pileUpYStart = 600000.0;
    double pileUpXEnd = 3900.0;
    double pileUpYEnd = 0.0;

    bool usePtMin = true;
    float ptMin = 0.5f;
    bool usePtMax = false;
    float ptMax = 5.0f;
    bool useEtaCut = true;
    float etaCut = 0.95f;
    bool usePixHit = true;
    float pixHit = 1.0f;
    bool useNvalidHits = false;
    float nvalidHits = 6.0f;

    bool useSplitCut = true;
    double splitCosCut = 0.99996;
    double splitDeltaPtCut = 0.04;

    float vertexDistance = 15.0f;
    float zBinWidth = 2.0f;
    std::size_t poolSize = 10;

    unsigned int threadCount = 31;  // 0 means automatic total thread budget.
    unsigned int workerCount = 30;  // Legacy direct worker-count option.
    std::size_t queueCapacity = 16;
    Long64_t maxEntries = -1;
    bool saveOutputs = true;
};

struct TrackRecord {
    FourVector momentum;
    Int_t charge = 0;
    Float_t correctionWeight = 1.0f;
};

struct EventTask {
    int zBin = 0;
    std::vector<TrackRecord> tracks;
};

using SharedEvent = std::shared_ptr<const EventTask>;

struct Counters {
    std::uint64_t signalEvents = 0;
    std::uint64_t mixedEvents = 0;
    std::uint64_t signalPairsSS = 0;
    std::uint64_t mixedPairsSS = 0;
    std::uint64_t signalPairsOS = 0;
    std::uint64_t mixedPairsOS = 0;
};

struct Histograms {
    std::unique_ptr<TH1D> signalSS;
    std::unique_ptr<TH1D> mixedSS;
    std::unique_ptr<TH1D> signalBetaTSS;
    std::unique_ptr<TH1D> mixedBetaTSS;
    std::unique_ptr<TH1D> signalOS;
    std::unique_ptr<TH1D> mixedOS;
    std::unique_ptr<TH1D> signalBetaTOS;
    std::unique_ptr<TH1D> mixedBetaTOS;
    std::unique_ptr<TH1D> signalQinvSS;
    std::unique_ptr<TH1D> mixedQinvSS;
    std::unique_ptr<TH1D> signalQinvOS;
    std::unique_ptr<TH1D> mixedQinvOS;

    Histograms(const std::string& suffix) {
        signalSS = makeHistogram("hSigSS_" + suffix);
        mixedSS = makeHistogram("hMixSS_" + suffix);
        signalBetaTSS = makeBetaHistogram("hSigBetaTSS_" + suffix);
        mixedBetaTSS = makeBetaHistogram("hMixBetaTSS_" + suffix);
        signalOS = makeHistogram("hSigOS_" + suffix);
        mixedOS = makeHistogram("hMixOS_" + suffix);
        signalBetaTOS = makeBetaHistogram("hSigBetaTOS_" + suffix);
        mixedBetaTOS = makeBetaHistogram("hMixBetaTOS_" + suffix);
        signalQinvSS = makeHistogram("hSigQinvSS_" + suffix, ";q_{inv} [GeV];#Pairs");
        mixedQinvSS = makeHistogram("hMixQinvSS_" + suffix, ";q_{inv} [GeV];#Pairs");
        signalQinvOS = makeHistogram("hSigQinvOS_" + suffix, ";q_{inv} [GeV];#Pairs");
        mixedQinvOS = makeHistogram("hMixQinvOS_" + suffix, ";q_{inv} [GeV];#Pairs");
    }

private:
    static std::unique_ptr<TH1D> makeBetaHistogram(const std::string& name) {
        auto histogram = std::make_unique<TH1D>(
            name.c_str(), ";#beta_{T};#Pairs (weighted)", 1000, 0.0, 1.0);
        histogram->SetDirectory(nullptr);
        histogram->Sumw2();
        return histogram;
    }

    static std::unique_ptr<TH1D> makeHistogram(const std::string& name,
                                                const char* title = ";q_{LCMS} [GeV];#Pairs") {
        auto histogram = std::make_unique<TH1D>(
            name.c_str(), title, 10000, 0.0, 10.0);
        histogram->SetDirectory(nullptr);
        histogram->Sumw2();
        return histogram;
    }
};

struct BinState {
    double low;
    double high;
    Histograms histograms;
    Counters counters;
    std::vector<std::deque<SharedEvent>> pools;
    std::uint64_t routedEvents = 0;
    double signalSeconds = 0.0;
    double mixSeconds = 0.0;

    BinState(double lowEdge, double highEdge, std::size_t index, int nZBins)
        : low(lowEdge),
          high(highEdge),
          histograms("corrected_bin" + std::to_string(index)),
          pools(static_cast<std::size_t>(nZBins)) {}
};

struct WorkItem {
    std::size_t binIndex = 0;
    SharedEvent event;
};

class BoundedWorkerQueue {
public:
    explicit BoundedWorkerQueue(std::size_t capacity)
        : capacity_(std::max<std::size_t>(1, capacity)) {}

    void push(WorkItem item) {
        std::unique_lock<std::mutex> lock(mutex_);
        notFull_.wait(lock, [&] { return closed_ || items_.size() < capacity_; });
        if (closed_) {
            throw std::runtime_error("Attempted to push work to a closed queue.");
        }

        items_.push_back(std::move(item));
        notEmpty_.notify_one();
    }

    bool pop(WorkItem& item) {
        std::unique_lock<std::mutex> lock(mutex_);
        notEmpty_.wait(lock, [&] { return closed_ || !items_.empty(); });
        if (items_.empty()) return false;

        item = std::move(items_.front());
        items_.pop_front();
        notFull_.notify_one();
        return true;
    }

    void close() {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            closed_ = true;
        }
        notEmpty_.notify_all();
        notFull_.notify_all();
    }

private:
    std::size_t capacity_;
    std::deque<WorkItem> items_;
    std::mutex mutex_;
    std::condition_variable notEmpty_;
    std::condition_variable notFull_;
    bool closed_ = false;
};

class WorkerShutdownGuard {
public:
    WorkerShutdownGuard(
        std::vector<std::unique_ptr<BoundedWorkerQueue>>& queues,
        std::vector<std::thread>& workers)
        : queues_(queues), workers_(workers) {}

    ~WorkerShutdownGuard() { closeAndJoin(); }

    void closeAndJoin() noexcept {
        if (joined_) return;
        for (auto& queue : queues_) queue->close();
        for (auto& worker : workers_) {
            if (worker.joinable()) worker.join();
        }
        joined_ = true;
    }

private:
    std::vector<std::unique_ptr<BoundedWorkerQueue>>& queues_;
    std::vector<std::thread>& workers_;
    bool joined_ = false;
};

struct ReaderCounters {
    std::uint64_t treeEntriesRead = 0;
    std::uint64_t outsideAnalysisBins = 0;
    std::uint64_t failedVertexCut = 0;
    std::uint64_t failedPileUpCut = 0;
    std::uint64_t fewerThanTwoCorrectedTracks = 0;
    std::uint64_t routedEvents = 0;
};

std::string formatEdge(double value) {
    const double rounded = std::round(value);
    if (std::abs(value - rounded) < 1e-6) {
        return std::to_string(static_cast<long long>(rounded));
    }

    std::ostringstream output;
    output << std::fixed << std::setprecision(2) << value;
    std::string formatted = output.str();
    for (char& character : formatted) {
        if (character == '.' || character == '-' || character == '/') {
            character = '_';
        }
    }
    while (!formatted.empty() && formatted.back() == '_') {
        formatted.pop_back();
    }
    return formatted;
}

std::string absolutePath(const std::string& path) {
    return std::filesystem::absolute(std::filesystem::path(path))
        .lexically_normal()
        .string();
}

std::string makeUniqueRunDirectory(const std::string& outputBase) {
    namespace fs = std::filesystem;
    fs::create_directories(outputBase);

    const std::string timestamp = getTimestamp();
    for (std::size_t suffix = 0; ; ++suffix) {
        std::string directoryName = "run_" + timestamp;
        if (suffix != 0) directoryName += "_" + std::to_string(suffix);
        const fs::path candidate = fs::path(outputBase) / directoryName;
        if (!fs::exists(candidate)) {
            fs::create_directories(candidate);
            return candidate.string();
        }
    }
}

std::size_t findAnalysisBin(
    double selectionValue,
    const std::vector<double>& edges) {
    if (!std::isfinite(selectionValue) ||
        selectionValue < edges.front() ||
        selectionValue >= edges.back()) {
        return edges.size();
    }

    const auto upper =
        std::upper_bound(edges.begin(), edges.end(), selectionValue);
    return static_cast<std::size_t>(
        std::distance(edges.begin(), upper) - 1);
}

double selectionValue(
    ControlVar selectionType,
    Int_t hiBin,
    Int_t nTracks,
    Float_t hfSumEt) {
    switch (selectionType) {
        case ControlVar::CENT:
            // hiBin is stored in half-percent units.
            return static_cast<double>(hiBin) / 2.0;
        case ControlVar::MULT:
            return static_cast<double>(nTracks);
        case ControlVar::CENTHF:
            return static_cast<double>(hfSumEt);
    }
    return std::numeric_limits<double>::quiet_NaN();
}

bool passesPileUpCut(
    Float_t zdcSum,
    Float_t hfSumEt,
    const RunConfig& config) {
    if (!config.usePileUpCut) return true;
    const double slope =
        (config.pileUpYEnd - config.pileUpYStart) /
        (config.pileUpXEnd - config.pileUpXStart);
    const double intercept = config.pileUpYEnd - slope * config.pileUpXEnd;
    return zdcSum < slope * hfSumEt + intercept;
}

bool passesBaseTrackCuts(
    Float_t pt,
    Float_t eta,
    Float_t nPixelLayers,
    Float_t nValidHits,
    const RunConfig& config) {
    if (config.usePtMin && pt < config.ptMin) return false;
    if (config.usePtMax && pt > config.ptMax) return false;
    if (config.useEtaCut && std::abs(eta) > config.etaCut) return false;
    if (config.usePixHit && nPixelLayers < config.pixHit) return false;
    if (config.useNvalidHits && nValidHits <= config.nvalidHits) return false;
    return true;
}

bool isGoodPairSplit(
    const FourVector& first,
    const FourVector& second,
    const RunConfig& config) {
    if (!config.useSplitCut) return true;

    const double cosine = TMath::Abs(
        first.Px() * second.Px() +
        first.Py() * second.Py() +
        first.Pz() * second.Pz()) /
        (first.P() * second.P());
    const double deltaPt = TMath::Abs(first.Pt() - second.Pt());
    return !(cosine > config.splitCosCut &&
             deltaPt < config.splitDeltaPtCut);
}

double getQLCMS(const FourVector& first, const FourVector& second) {
    const auto averageMomentum = 0.5 * (first + second);
    ROOT::Math::BoostZ boost(-averageMomentum.Pz() / averageMomentum.E());
    const auto firstLCMS = boost(first);
    const auto secondLCMS = boost(second);
    const auto difference = firstLCMS - secondLCMS;
    return std::sqrt(
        difference.Px() * difference.Px() +
        difference.Py() * difference.Py() +
        difference.Pz() * difference.Pz());
}

// Transverse pair velocity in LCMS, calculated from the original momenta.
double getQinv(const FourVector& first, const FourVector& second) {
    return std::sqrt(std::abs((first - second).M2()));
}

double getBetaT(const FourVector& first, const FourVector& second) {
    const auto P = first + second;
    return std::hypot(P.Px(), P.Py()) /
           std::sqrt((P.E() - P.Pz()) * (P.E() + P.Pz()));
}

std::vector<std::unique_ptr<TH2D>> loadCorrectionHistograms(
    const RunConfig& config) {
    std::unique_ptr<TFile> correctionFile(
        TFile::Open(config.correctionFile.c_str(), "READ"));
    if (!correctionFile || correctionFile->IsZombie()) {
        throw std::runtime_error(
            "Could not open correction file: " + config.correctionFile);
    }

    AnalysisLog::instance().addInputFile(config.correctionFile);
    std::cout << "[READ] file=" << absolutePath(config.correctionFile)
              << " type=ROOT object=bin-specific correction TH2D count="
              << config.binEdges.size() - 1 << '\n';

    std::vector<std::string> keyNames;
    TIter nextKey(correctionFile->GetListOfKeys());
    while (TKey* key = dynamic_cast<TKey*>(nextKey())) {
        keyNames.emplace_back(key->GetName());
    }

    std::vector<std::unique_ptr<TH2D>> histograms;
    histograms.reserve(config.binEdges.size() - 1);

    for (std::size_t bin = 0; bin + 1 < config.binEdges.size(); ++bin) {
        const std::string prefix =
            "correction_" + formatEdge(config.binEdges[bin]) + "_" +
            formatEdge(config.binEdges[bin + 1]) + "_";

        const auto keyName = std::find_if(
            keyNames.begin(), keyNames.end(),
            [&](const std::string& name) { return name.rfind(prefix, 0) == 0; });
        if (keyName == keyNames.end()) {
            throw std::runtime_error(
                "No correction histogram found with prefix '" + prefix +
                "' in " + config.correctionFile);
        }

        TH2D* source =
            dynamic_cast<TH2D*>(correctionFile->Get(keyName->c_str()));
        if (!source) {
            throw std::runtime_error(
                "Correction object is not a TH2D: " + *keyName);
        }

        auto clone = std::unique_ptr<TH2D>(
            dynamic_cast<TH2D*>(source->Clone(
                ("runtime_" + prefix + std::to_string(bin)).c_str())));
        if (!clone) {
            throw std::runtime_error(
                "Could not clone correction histogram: " + *keyName);
        }
        clone->SetDirectory(nullptr);
        histograms.push_back(std::move(clone));

        std::cout << "[WEIGHTS] bin=" << config.binEdges[bin] << "-"
                  << config.binEdges[bin + 1]
                  << " histogram=" << *keyName << '\n';
    }

    return histograms;
}

Float_t getCorrectionWeight(const TH2D& histogram, Float_t pt, Float_t eta) {
    const int etaBin = histogram.GetXaxis()->FindBin(eta);
    const int ptBin = histogram.GetYaxis()->FindBin(pt);
    return static_cast<Float_t>(histogram.GetBinContent(etaBin, ptBin));
}

void processSignal(
    BinState& state,
    const EventTask& event,
    const RunConfig& config) {
    ++state.counters.signalEvents;

    for (std::size_t first = 0; first < event.tracks.size(); ++first) {
        for (std::size_t second = first + 1;
             second < event.tracks.size();
             ++second) {
            const TrackRecord& track1 = event.tracks[first];
            const TrackRecord& track2 = event.tracks[second];
            const int chargeProduct = track1.charge * track2.charge;
            if (chargeProduct == 0) continue;
            if (!isGoodPairSplit(
                    track1.momentum, track2.momentum, config)) {
                continue;
            }

            const double qlcms = getQLCMS(track1.momentum, track2.momentum);
            const double pairWeight =
                track1.correctionWeight * track2.correctionWeight;
            const double betaT = getBetaT(track1.momentum, track2.momentum);
            const double qinv = getQinv(track1.momentum, track2.momentum);
            if (chargeProduct > 0) {
                state.histograms.signalSS->Fill(qlcms, pairWeight);
                state.histograms.signalQinvSS->Fill(qinv, pairWeight);
                state.histograms.signalBetaTSS->Fill(betaT, pairWeight);
                ++state.counters.signalPairsSS;
            } else {
                state.histograms.signalOS->Fill(qlcms, pairWeight);
                state.histograms.signalQinvOS->Fill(qinv, pairWeight);
                state.histograms.signalBetaTOS->Fill(betaT, pairWeight);
                ++state.counters.signalPairsOS;
            }
        }
    }
}

void processMixing(
    BinState& state,
    const EventTask& currentEvent,
    const RunConfig& config) {
    auto& pool =
        state.pools.at(static_cast<std::size_t>(currentEvent.zBin));
    if (pool.empty()) return;

    ++state.counters.mixedEvents;
    for (const TrackRecord& currentTrack : currentEvent.tracks) {
        for (const SharedEvent& pastEvent : pool) {
            for (const TrackRecord& pastTrack : pastEvent->tracks) {
                const int chargeProduct = currentTrack.charge * pastTrack.charge;
                if (chargeProduct == 0) continue;
                if (!isGoodPairSplit(
                        currentTrack.momentum, pastTrack.momentum, config)) {
                    continue;
                }

                const double qlcms =
                    getQLCMS(currentTrack.momentum, pastTrack.momentum);
                const double pairWeight =
                    currentTrack.correctionWeight *
                    pastTrack.correctionWeight;
                const double betaT = getBetaT(currentTrack.momentum, pastTrack.momentum);
                const double qinv = getQinv(currentTrack.momentum, pastTrack.momentum);
                if (chargeProduct > 0) {
                    state.histograms.mixedSS->Fill(qlcms, pairWeight);
                    state.histograms.mixedQinvSS->Fill(qinv, pairWeight);
                    state.histograms.mixedBetaTSS->Fill(betaT, pairWeight);
                    ++state.counters.mixedPairsSS;
                } else {
                    state.histograms.mixedOS->Fill(qlcms, pairWeight);
                    state.histograms.mixedQinvOS->Fill(qinv, pairWeight);
                    state.histograms.mixedBetaTOS->Fill(betaT, pairWeight);
                    ++state.counters.mixedPairsOS;
                }
            }
        }
    }
}

void updatePools(
    BinState& state,
    const SharedEvent& event,
    const RunConfig& config) {
    const std::size_t zBin = static_cast<std::size_t>(event->zBin);
    auto& pool = state.pools.at(zBin);
    pool.push_back(event);
    if (pool.size() > config.poolSize) pool.pop_front();
}

void processEvent(
    BinState& state,
    const SharedEvent& event,
    const RunConfig& config) {
    ++state.routedEvents;

    auto start = Clock::now();
    processMixing(state, *event, config);
    state.mixSeconds +=
        std::chrono::duration<double>(Clock::now() - start).count();

    start = Clock::now();
    processSignal(state, *event, config);
    state.signalSeconds +=
        std::chrono::duration<double>(Clock::now() - start).count();

    updatePools(state, event, config);
}

void requireBranches(TTree& tree, const std::vector<std::string>& branches) {
    tree.SetBranchStatus("*", 0);
    for (const std::string& branch : branches) {
        if (!tree.GetBranch(branch.c_str())) {
            throw std::runtime_error(
                "Required branch '" + branch +
                "' was not found in tree '" + tree.GetName() + "'.");
        }
        tree.SetBranchStatus(branch.c_str(), 1);
    }
}

int checkedInt(std::uint64_t value) {
    const auto maximum =
        static_cast<std::uint64_t>(std::numeric_limits<int>::max());
    return static_cast<int>(std::min(value, maximum));
}

std::string qlcmsPrefix(
    const RunConfig& config,
    const BinState& state) {
    std::ostringstream prefix;
    prefix << "qlcms_eta-abs" << config.etaCut
           << "_" << getSelVarName(config.selectionVarType)
           << "_" << formatEdge(state.low)
           << "-" << formatEdge(state.high)
           << "_corrected";
    return prefix.str();
}

void saveHistogramPair(
    const TH1D& signal,
    const TH1D& mixed,
    const TH1D& signalBeta,
    const TH1D& mixedBeta,
    const std::string& signalName,
    const std::string& mixedName,
    const std::string& outputDirectory,
    const std::string& prefix,
    double low,
    double high) {
    auto signalClone =
        std::unique_ptr<TH1D>(dynamic_cast<TH1D*>(signal.Clone(signalName.c_str())));
    auto mixedClone =
        std::unique_ptr<TH1D>(dynamic_cast<TH1D*>(mixed.Clone(mixedName.c_str())));
    const std::string chargeTag = signalName == "hSigOS" ? "OS" : "SS";
    auto signalBetaClone = std::unique_ptr<TH1D>(
        dynamic_cast<TH1D*>(signalBeta.Clone(("hSigBetaT" + chargeTag).c_str())));
    auto mixedBetaClone = std::unique_ptr<TH1D>(
        dynamic_cast<TH1D*>(mixedBeta.Clone(("hMixBetaT" + chargeTag).c_str())));
    if (!signalClone || !mixedClone || !signalBetaClone || !mixedBetaClone) {
        throw std::runtime_error(
            "Could not clone histograms for output prefix: " + prefix);
    }
    signalClone->SetDirectory(nullptr);
    mixedClone->SetDirectory(nullptr);
    signalBetaClone->SetDirectory(nullptr);
    mixedBetaClone->SetDirectory(nullptr);

    TH1D* histograms[] = {signalClone.get(), mixedClone.get(),
                          signalBetaClone.get(), mixedBetaClone.get()};
    save_histograms(
        histograms,
        4,
        outputDirectory.c_str(),
        prefix.c_str(),
        static_cast<int>(low),
        static_cast<int>(high));
}

void saveQinvPair(const TH1D& signal, const TH1D& mixed,
                  const std::string& charge, const std::string& directory,
                  const std::string& prefix, double low, double high) {
    auto sig = std::unique_ptr<TH1D>(static_cast<TH1D*>(
        signal.Clone(("hSig" + charge).c_str())));
    auto mix = std::unique_ptr<TH1D>(static_cast<TH1D*>(
        mixed.Clone(("hMix" + charge).c_str())));
    sig->SetDirectory(nullptr);
    mix->SetDirectory(nullptr);
    TH1D* histograms[] = {sig.get(), mix.get()};
    save_histograms(histograms, 2, directory.c_str(), prefix.c_str(),
                    static_cast<int>(low), static_cast<int>(high));
}

void saveAllHistograms(
    const RunConfig& config,
    const std::vector<std::unique_ptr<BinState>>& bins,
    const std::string& outputDirectory) {
    std::string directoryWithSeparator = outputDirectory;
    if (!directoryWithSeparator.empty() &&
        directoryWithSeparator.back() != '/') {
        directoryWithSeparator.push_back('/');
    }

    for (const auto& statePointer : bins) {
        const BinState& state = *statePointer;

        saveHistogramPair(
            *state.histograms.signalSS,
            *state.histograms.mixedSS,
            *state.histograms.signalBetaTSS,
            *state.histograms.mixedBetaTSS,
            "hSigSS",
            "hMixSS",
            directoryWithSeparator,
            qlcmsPrefix(config, state),
            state.low,
            state.high);

        std::string osPrefix = qlcmsPrefix(config, state);
        osPrefix.insert(std::string("qlcms").size(), "_OS");
        saveHistogramPair(
            *state.histograms.signalOS,
            *state.histograms.mixedOS,
            *state.histograms.signalBetaTOS,
            *state.histograms.mixedBetaTOS,
            "hSigOS",
            "hMixOS",
            directoryWithSeparator,
            osPrefix,
            state.low,
            state.high);

        std::string qinvPrefix = qlcmsPrefix(config, state);
        qinvPrefix.replace(0, std::string("qlcms").size(), "qinv");
        saveQinvPair(*state.histograms.signalQinvSS, *state.histograms.mixedQinvSS,
                     "SS", directoryWithSeparator, qinvPrefix, state.low, state.high);
        qinvPrefix.insert(std::string("qinv").size(), "_OS");
        saveQinvPair(*state.histograms.signalQinvOS, *state.histograms.mixedQinvOS,
                     "OS", directoryWithSeparator, qinvPrefix, state.low, state.high);
    }
}

void savePerBinBenchmarks(
    const RunConfig& config,
    const std::vector<std::unique_ptr<BinState>>& bins) {
    for (const auto& statePointer : bins) {
        const BinState& state = *statePointer;
        const std::string prefix =
            qlcmsPrefix(config, state) + "_one_pass_parallel";
        save_benchmark_chrono(
            {state.signalSeconds, state.mixSeconds},
            {"Signal", "Mix"},
            config.benchmarkDir.c_str(),
            prefix.c_str(),
            checkedInt(state.counters.signalEvents),
            checkedInt(state.counters.mixedEvents));
    }
}

std::uint64_t totalSignalEvents(
    const std::vector<std::unique_ptr<BinState>>& bins) {
    std::uint64_t total = 0;
    for (const auto& state : bins) {
        total += state->counters.signalEvents;
    }
    return total;
}

std::uint64_t totalMixedEvents(
    const std::vector<std::unique_ptr<BinState>>& bins) {
    std::uint64_t total = 0;
    for (const auto& state : bins) {
        total += state->counters.mixedEvents;
    }
    return total;
}

double totalSignalSeconds(
    const std::vector<std::unique_ptr<BinState>>& bins) {
    double total = 0.0;
    for (const auto& state : bins) {
        total += state->signalSeconds;
    }
    return total;
}

double totalMixSeconds(
    const std::vector<std::unique_ptr<BinState>>& bins) {
    double total = 0.0;
    for (const auto& state : bins) {
        total += state->mixSeconds;
    }
    return total;
}

void printUsage(const char* program) {
    std::cout
        << "Usage: " << program << " [options]\n"
        << "  --threads N         Total thread budget: reader + workers (default: automatic)\n"
        << "  --workers N         Persistent workers; reader is additional (legacy)\n"
        << "  --max-entries N     Read at most N tree entries\n"
        << "  --queue-capacity N  Maximum queued events per worker (default: 16)\n"
        << "  --input PATH        Input ROOT file\n"
        << "  --tree NAME         Input TTree path\n"
        << "  --corrections PATH  Bin-specific correction ROOT file\n"
        << "  --output-base PATH  Base directory for test histogram runs\n"
        << "  --no-save           Process without writing histograms/benchmarks/log\n"
        << "  --help              Show this message\n";
}

std::string requireOptionValue(
    int& index,
    int argc,
    char** argv,
    const std::string& option) {
    if (index + 1 >= argc) {
        throw std::invalid_argument("Missing value for " + option);
    }
    return argv[++index];
}

RunConfig parseArguments(int argc, char** argv) {
    RunConfig config;
    bool threadsSpecified = false;
    bool workersSpecified = false;
    for (int index = 1; index < argc; ++index) {
        const std::string option = argv[index];
        if (option == "--threads") {
            const unsigned long parsed = std::stoul(
                requireOptionValue(index, argc, argv, option));
            if (parsed < 2 ||
                parsed > std::numeric_limits<unsigned int>::max()) {
                throw std::invalid_argument(
                    "--threads must be an integer of at least 2");
            }
            config.threadCount = static_cast<unsigned int>(parsed);
            threadsSpecified = true;
        } else if (option == "--workers") {
            config.workerCount = static_cast<unsigned int>(
                std::stoul(requireOptionValue(index, argc, argv, option)));
            if (config.workerCount == 0) {
                throw std::invalid_argument(
                    "--workers must be a positive integer");
            }
            workersSpecified = true;
        } else if (option == "--max-entries") {
            config.maxEntries = static_cast<Long64_t>(
                std::stoll(requireOptionValue(index, argc, argv, option)));
        } else if (option == "--queue-capacity") {
            config.queueCapacity = static_cast<std::size_t>(
                std::stoull(requireOptionValue(index, argc, argv, option)));
        } else if (option == "--input") {
            config.inputFile = requireOptionValue(index, argc, argv, option);
        } else if (option == "--tree") {
            config.treeName = requireOptionValue(index, argc, argv, option);
        } else if (option == "--corrections") {
            config.correctionFile =
                requireOptionValue(index, argc, argv, option);
        } else if (option == "--output-base") {
            config.outputBase =
                requireOptionValue(index, argc, argv, option);
        } else if (option == "--no-save") {
            config.saveOutputs = false;
        } else if (option == "--help") {
            printUsage(argv[0]);
            std::exit(0);
        } else {
            throw std::invalid_argument("Unknown option: " + option);
        }
    }

    if (threadsSpecified && workersSpecified) {
        throw std::invalid_argument(
            "Use either --threads or --workers, not both.");
    }

    if (config.binEdges.size() < 2 ||
        !std::is_sorted(config.binEdges.begin(), config.binEdges.end()) ||
        std::adjacent_find(
            config.binEdges.begin(),
            config.binEdges.end(),
            std::greater_equal<double>()) != config.binEdges.end()) {
        throw std::invalid_argument(
            "Analysis bin edges must be strictly increasing.");
    }
    if (config.queueCapacity == 0) {
        throw std::invalid_argument("Queue capacity must be greater than zero.");
    }
    if (config.poolSize == 0) {
        throw std::invalid_argument("Mixing pool size must be greater than zero.");
    }
    if (config.vertexDistance <= 0.0f || config.zBinWidth <= 0.0f) {
        throw std::invalid_argument(
            "Vertex distance and z-bin width must be greater than zero.");
    }
    if (config.maxEntries < -1) {
        throw std::invalid_argument(
            "--max-entries must be non-negative or omitted.");
    }
    return config;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        RunConfig config = parseArguments(argc, argv);
        ROOT::EnableThreadSafety();
        TH1::AddDirectory(false);

        const std::size_t numberOfBins = config.binEdges.size() - 1;
        const unsigned int hardwareThreads =
            std::max(1u, std::thread::hardware_concurrency());
        if (config.threadCount != 0) {
            config.workerCount = static_cast<unsigned int>(
                std::min<std::size_t>(
                    numberOfBins,
                    static_cast<std::size_t>(config.threadCount - 1)));
        } else if (config.workerCount == 0) {
            config.threadCount = hardwareThreads;
            if (config.threadCount < 2) config.threadCount = 2;
            config.workerCount = static_cast<unsigned int>(
                std::min<std::size_t>(
                    numberOfBins,
                    static_cast<std::size_t>(config.threadCount - 1)));
        } else {
            config.workerCount = static_cast<unsigned int>(
                std::min<std::size_t>(
                    numberOfBins,
                    std::max<std::size_t>(1, config.workerCount)));
            config.threadCount = config.workerCount + 1;
        }

        const int numberOfZBins = static_cast<int>(
            std::ceil(
                (2.0 * config.vertexDistance) / config.zBinWidth));

        std::cout << "[STEP-START] name=one_pass_parallel_qlcms"
                  << " input=" << absolutePath(config.inputFile)
                  << " tree=" << config.treeName
                  << " bins=" << numberOfBins
                  << " threads=" << config.threadCount
                  << " workers=" << config.workerCount
                  << " assignment=bin_index_mod_worker_count"
                  << " save=" << std::boolalpha << config.saveOutputs
                  << '\n';

        std::vector<std::unique_ptr<TH2D>> correctionHistograms =
            loadCorrectionHistograms(config);

        std::vector<std::unique_ptr<BinState>> bins;
        bins.reserve(numberOfBins);
        for (std::size_t bin = 0; bin < numberOfBins; ++bin) {
            bins.push_back(std::make_unique<BinState>(
                config.binEdges[bin],
                config.binEdges[bin + 1],
                bin,
                numberOfZBins));
        }

        std::vector<std::vector<std::size_t>> ownedBins(config.workerCount);
        for (std::size_t bin = 0; bin < numberOfBins; ++bin) {
            ownedBins[bin % config.workerCount].push_back(bin);
        }
        for (std::size_t worker = 0; worker < ownedBins.size(); ++worker) {
            std::cout << "[ASSIGN] worker=" << worker << " bins=";
            for (std::size_t position = 0;
                 position < ownedBins[worker].size();
                 ++position) {
                const std::size_t bin = ownedBins[worker][position];
                if (position != 0) std::cout << ',';
                std::cout << formatEdge(config.binEdges[bin])
                          << '-' << formatEdge(config.binEdges[bin + 1]);
            }
            std::cout << '\n';
        }

        std::vector<std::unique_ptr<BoundedWorkerQueue>> queues;
        queues.reserve(config.workerCount);
        for (unsigned int worker = 0;
             worker < config.workerCount;
             ++worker) {
            queues.push_back(
                std::make_unique<BoundedWorkerQueue>(config.queueCapacity));
        }

        std::vector<std::thread> workers;
        workers.reserve(config.workerCount);
        WorkerShutdownGuard workerShutdown(queues, workers);
        for (unsigned int worker = 0;
             worker < config.workerCount;
             ++worker) {
            workers.emplace_back([&, worker] {
                WorkItem work;
                while (queues[worker]->pop(work)) {
                    processEvent(*bins[work.binIndex], work.event, config);
                }
            });
        }

        TFile* inputFileRaw = nullptr;
        TTree* tree = nullptr;
        if (!getFileTree(
                config.inputFile.c_str(),
                config.treeName.c_str(),
                inputFileRaw,
                tree)) {
            throw std::runtime_error(
                "Could not open input file/tree: " +
                config.inputFile + "/" + config.treeName);
        }
        std::unique_ptr<TFile> inputFile(inputFileRaw);

        requireBranches(
            *tree,
            {
                "HFsumET",
                "zdcSum",
                "Ntrk",
                "hiBin",
                "pvZ",
                "trkNpixLayers",
                "trkCharge",
                "trkPt",
                "trkEta",
                "trkPhi",
                "trkNvalidHits"
            });

        Int_t numberOfTracks = 0;
        Int_t hiBin = 0;
        Float_t hfSumEt = 0.0f;
        Float_t zdcSum = 0.0f;
        Float_t primaryVertexZ = 0.0f;
        std::array<Int_t, kMaxTracks> trackCharge{};
        std::array<Float_t, kMaxTracks> trackPt{};
        std::array<Float_t, kMaxTracks> trackEta{};
        std::array<Float_t, kMaxTracks> trackPhi{};
        std::array<Float_t, kMaxTracks> trackPixelLayers{};
        std::array<Float_t, kMaxTracks> trackValidHits{};

        tree->SetBranchAddress("HFsumET", &hfSumEt);
        tree->SetBranchAddress("zdcSum", &zdcSum);
        tree->SetBranchAddress("Ntrk", &numberOfTracks);
        tree->SetBranchAddress("hiBin", &hiBin);
        tree->SetBranchAddress("pvZ", &primaryVertexZ);
        tree->SetBranchAddress("trkNpixLayers", trackPixelLayers.data());
        tree->SetBranchAddress("trkCharge", trackCharge.data());
        tree->SetBranchAddress("trkPt", trackPt.data());
        tree->SetBranchAddress("trkEta", trackEta.data());
        tree->SetBranchAddress("trkPhi", trackPhi.data());
        tree->SetBranchAddress("trkNvalidHits", trackValidHits.data());

        const Long64_t availableEntries = tree->GetEntries();
        const Long64_t entriesToRead =
            config.maxEntries >= 0
            ? std::min(availableEntries, config.maxEntries)
            : availableEntries;
        std::cout << "[READ] file=" << absolutePath(config.inputFile)
                  << " type=ROOT object=" << config.treeName
                  << " available_entries=" << availableEntries
                  << " requested_entries=" << entriesToRead
                  << " branches=11\n";

        ReaderCounters readerCounters;
        const auto processingStart = Clock::now();
        for (Long64_t entry = 0; entry < entriesToRead; ++entry) {
            if (tree->GetEntry(entry) <= 0) {
                throw std::runtime_error(
                    "Failed to read tree entry " + std::to_string(entry));
            }
            ++readerCounters.treeEntriesRead;

            if (numberOfTracks < 0 ||
                static_cast<std::size_t>(numberOfTracks) > kMaxTracks) {
                throw std::runtime_error(
                    "Ntrk is outside the supported range at entry " +
                    std::to_string(entry) + ": " +
                    std::to_string(numberOfTracks));
            }

            const double eventSelectionValue = selectionValue(
                config.selectionVarType,
                hiBin,
                numberOfTracks,
                hfSumEt);
            const std::size_t binIndex =
                findAnalysisBin(eventSelectionValue, config.binEdges);
            if (binIndex >= numberOfBins) {
                ++readerCounters.outsideAnalysisBins;
                continue;
            }

            if (!std::isfinite(primaryVertexZ) ||
                std::abs(primaryVertexZ) >= config.vertexDistance) {
                ++readerCounters.failedVertexCut;
                continue;
            }
            if (!passesPileUpCut(zdcSum, hfSumEt, config)) {
                ++readerCounters.failedPileUpCut;
                continue;
            }

            int zBin = static_cast<int>(
                (primaryVertexZ + config.vertexDistance) /
                config.zBinWidth);
            zBin = std::max(0, std::min(zBin, numberOfZBins - 1));

            auto event = std::make_shared<EventTask>();
            event->zBin = zBin;
            event->tracks.reserve(static_cast<std::size_t>(numberOfTracks));
            const TH2D& correction = *correctionHistograms[binIndex];

            for (Int_t track = 0; track < numberOfTracks; ++track) {
                if (!passesBaseTrackCuts(
                        trackPt[track],
                        trackEta[track],
                        trackPixelLayers[track],
                        trackValidHits[track],
                        config)) {
                    continue;
                }

                const Float_t correctionWeight = getCorrectionWeight(
                    correction, trackPt[track], trackEta[track]);
                if (!std::isfinite(correctionWeight) ||
                    correctionWeight == 0.0f) {
                    continue;
                }

                event->tracks.push_back({
                    FourVector(
                        trackPt[track],
                        trackEta[track],
                        trackPhi[track],
                        kPionMass),
                    trackCharge[track],
                    correctionWeight
                });
            }

            if (event->tracks.size() < 2) {
                ++readerCounters.fewerThanTwoCorrectedTracks;
                continue;
            }

            const std::size_t worker =
                binIndex % static_cast<std::size_t>(config.workerCount);
            queues[worker]->push({binIndex, std::move(event)});
            ++readerCounters.routedEvents;

            if ((entry + 1) % 1000 == 0 || entry + 1 == entriesToRead) {
                printProgressBar(entry + 1, entriesToRead);
            }
        }

        workerShutdown.closeAndJoin();
        const double processingSeconds =
            std::chrono::duration<double>(
                Clock::now() - processingStart).count();
        const double signalSeconds = totalSignalSeconds(bins);
        const double mixSeconds = totalMixSeconds(bins);

        inputFile->Close();
        inputFile.reset();

        std::cout << "[STEP-END] name=one_pass_parallel_processing"
                  << " tree_entries_read=" << readerCounters.treeEntriesRead
                  << " routed_events=" << readerCounters.routedEvents
                  << " signal_events="
                  << totalSignalEvents(bins)
                  << " mixed_events="
                  << totalMixedEvents(bins)
                  << " total_seconds=" << processingSeconds
                  << " signal_seconds=" << signalSeconds
                  << " mix_seconds=" << mixSeconds
                  << " status=success\n";

        double savingSeconds = 0.0;
        std::string outputDirectory;
        if (config.saveOutputs) {
            outputDirectory = makeUniqueRunDirectory(config.outputBase);
            const auto savingStart = Clock::now();
            saveAllHistograms(config, bins, outputDirectory);
            savingSeconds =
                std::chrono::duration<double>(
                    Clock::now() - savingStart).count();

            std::filesystem::create_directories(config.benchmarkDir);
            savePerBinBenchmarks(config, bins);
            save_benchmark_chrono(
                {processingSeconds, signalSeconds, mixSeconds},
                {"Total", "Signal", "Mix"},
                config.benchmarkDir.c_str(),
                "qlcms_all_bins_one_pass_parallel",
                checkedInt(totalSignalEvents(bins)),
                checkedInt(totalMixedEvents(bins)));
            AnalysisLog::instance().save(
                config.logDir,
                "sig_qlcms_one_pass_parallel");

            std::cout << "[STEP-END] name=one_pass_parallel_outputs"
                      << " output_directory="
                      << absolutePath(outputDirectory)
                      << " root_files=" << numberOfBins * 4
                      << " histograms=" << numberOfBins * 12
                      << " seconds=" << savingSeconds
                      << " status=success\n";
        } else {
            std::cout << "[SKIP] step=save_outputs"
                      << " reason=--no-save"
                      << " impact=no_ROOT_benchmark_or_log_artifacts_written\n";
        }

        return 0;
    } catch (const std::exception& error) {
        std::cerr << "[ERROR] step=one_pass_parallel"
                  << " reason=" << error.what()
                  << " impact=run_aborted action=abort\n";
        return 1;
    }
}
