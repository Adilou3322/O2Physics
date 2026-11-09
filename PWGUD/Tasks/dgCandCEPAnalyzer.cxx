// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.
//
// \brief  CEP analysis in proton-proton DGcandProducer events inspired by dgCandAnalyzer.cxx by Paul Beuhler
// \author Adel Bensaoula (Ph.D candidate) adel.bensaoula@cern.ch, Adisa Wobogo (Ph.D candidate) adisa.wogbogo@cern.ch
// \since  XX.XX.XXXX

#include "PWGUD/Core/DGPIDSelector.h"
#include "PWGUD/Core/UDGoodRunSelector.h"
#include "PWGUD/Core/UDHelpers.h"
#include "PWGUD/DataModel/UDTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/LHCConstants.h>
#include <CommonUtils/NameConf.h>
#include <DataFormatsParameters/GRPLHCIFData.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/Expressions.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/runDataProcessing.h>

#include <Math/GenVector/VectorUtil.h>
#include <Math/Vector4D.h>
#include <TDatabasePDG.h>
#include <TH1.h>
#include <TH2.h>
#include <TString.h>

#include <Rtypes.h>

#include <algorithm>
#include <array>
#include <bitset>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <set>
#include <string>
#include <string_view>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

namespace
{
// histogram folder per charge class of the candidates: 0 = unlike-sign, 1 = like-sign
constexpr int kUnlike = 0;
constexpr int kLike = 1;
constexpr std::string_view kSign[] = {"unlike/", "like/"};

// FIT QA folder: 0 = before, 1 = after the event selection
constexpr std::string_view kFITQA[] = {"FIT/QABefore/", "FIT/QAAfter/"};

// exclusivity modes
enum ExclusivityMode {
  kInclusive = 0,       // no requirement
  kSingleCandidate = 1, // exactly one candidate left after the candidate cuts
  kAllPVTracks = 2,     // the candidate uses all PV tracks
  kNoExtraTracks = 3    // kAllPVTracks and at most maxExtraTracks good-quality non-PV tracks
};

// bins of the event selection counter
enum EventSelection {
  kEvAll = 0,
  kEvBBCollision,
  kEvDGClass,
  kEvPVTracksMatch,
  kEvNTracks,
  kEvNetCharge,
  kEvPrimTrackWithTOF,
  kEvFITVeto,
  kEvFwdTrackVeto,
  kEvQuality,
  kEvHasCandidate,
  kEvCandidateCuts,
  kEvExclusive,
  kNEvSelection
};

// bins of the event quality counter, each requirement is evaluated independently
enum EventQuality {
  kEqAll = 0,
  kEqNoCollInRofStandard,
  kEqNoCollInTimeRangeStandard,
  kEqNoHighMultCollInPrevRof,
  kEqNoSameBunchPileup,
  kEqNoTFBorder,
  kEqNoITSROFBorder,
  kEqVertexITSTPC,
  kEqOccupancy,
  kEqAccepted,
  kNEventQuality
};

// bins of the candidate rejection counter
enum CandidateRejection {
  kCandAll = 0,
  kCandPtSys,
  kCandAngle,
  kCandDCAxyPtDep,
  kCandDCAzPtDep,
  kCandAccepted,
  kNCandRejection
};

// bins of the track rejection counter, in the order of the cuts in DGPIDSelector::isGoodTrack
enum TrackRejection {
  kTrkAll = 0,
  kTrkTPCRequired,
  kTrkTPCNCl,
  kTrkTPCChi2NCl,
  kTrkPt,
  kTrkEta,
  kTrkDCAxy,
  kTrkDCAz,
  kTrkPID,
  kTrkDCAxyPtDep,
  kTrkDCAzPtDep,
  kTrkAccepted,
  kNTrkRejection
};
} // namespace

struct DGCandCEPAnalyzer {

  // configurables
  Configurable<bool> verbose{"Verbose", false, "Additional printouts"};
  Configurable<int> exclusivityMode{"exclusivityMode", 2, "0: inclusive, 1: single candidate after candidate cuts, 2: candidate uses all PV tracks, 3: as 2 and at most maxExtraTracks good non-PV tracks"};
  Configurable<int> candCaseSel{"CandCase", 0, "0: all Cands, 1: only ColCands,2: only BCCands"};
  Configurable<std::string> goodRunsFile{"goodRunsFile", {}, "json with list of good runs"};

  // event quality and pile-up selection (event selection bits stored in UDCollisionSelExtras)
  // kIsGoodZvtxFT0vsPV is not offered: it requires an FT0 signal, which is vetoed in DG events
  Configurable<bool> requireNoCollInRofStandard{"requireNoCollInRofStandard", true, "Reject events with another collision in the same ITS readout frame (kNoCollInRofStandard)"};
  Configurable<bool> requireNoCollInTimeRangeStandard{"requireNoCollInTimeRangeStandard", false, "Reject events with another collision in the standard time range (kNoCollInTimeRangeStandard)"};
  Configurable<bool> requireNoHighMultCollInPrevRof{"requireNoHighMultCollInPrevRof", false, "Reject events with a high multiplicity collision in the previous ITS readout frame (kNoHighMultCollInPrevRof)"};
  Configurable<bool> requireNoSameBunchPileup{"requireNoSameBunchPileup", false, "Reject same bunch pile-up (kNoSameBunchPileup)"};
  Configurable<bool> requireNoTFBorder{"requireNoTFBorder", false, "Reject events at the time frame border (kNoTimeFrameBorder)"};
  Configurable<bool> requireNoITSROFBorder{"requireNoITSROFBorder", false, "Reject events at the ITS readout frame border (kNoITSROFrameBorder)"};
  Configurable<bool> requireVertexITSTPC{"requireVertexITSTPC", false, "Require at least one ITS-TPC track in the vertex (kIsVertexITSTPC)"};
  Configurable<int> maxOccupancyInTime{"maxOccupancyInTime", -1, "Maximum track occupancy in the time range, -1: no cut"};

  // forward (muon arm) tracks
  Configurable<int> maxFwdTracks{"maxFwdTracks", -1, "Maximum number of forward tracks associated to the event, -1: no cut"};

  // non-PV tracks stored with the event (only available if the producer ran with saveAllTracks)
  Configurable<int> maxExtraTracks{"maxExtraTracks", 0, "exclusivityMode 3: maximum number of good-quality non-PV tracks"};
  Configurable<int> extraTrackMinTPCNCl{"extraTrackMinTPCNCl", 50, "Minimum number of found TPC clusters of a good-quality non-PV track (ITS and TPC are required)"};

  // pT-dependent DCAxy cut on the candidate daughters: |DCAxy| < p0 + p1 / pT^p2
  Configurable<bool> applyPtDepDCAxy{"applyPtDepDCAxy", false, "Apply the pT-dependent DCAxy cut to all candidate daughters"};
  Configurable<float> dcaXYPtDepP0{"dcaXYPtDepP0", 0.0105, "pT-dependent DCAxy cut: constant term p0 (cm)"};
  Configurable<float> dcaXYPtDepP1{"dcaXYPtDepP1", 0.035, "pT-dependent DCAxy cut: coefficient p1 (cm)"};
  Configurable<float> dcaXYPtDepP2{"dcaXYPtDepP2", 1.1, "pT-dependent DCAxy cut: exponent p2"};

  // pT-dependent DCAz cut on the candidate daughters: |DCAz| < p0 + p1 / pT^p2
  Configurable<bool> applyPtDepDCAz{"applyPtDepDCAz", false, "Apply the pT-dependent DCAz cut to all candidate daughters"};
  Configurable<float> dcaZPtDepP0{"dcaZPtDepP0", 0.0105, "pT-dependent DCAz cut: constant term p0 (cm)"};
  Configurable<float> dcaZPtDepP1{"dcaZPtDepP1", 0.035, "pT-dependent DCAz cut: coefficient p1 (cm)"};
  Configurable<float> dcaZPtDepP2{"dcaZPtDepP2", 1.1, "pT-dependent DCAz cut: exponent p2"};

  // ccdb
  Service<o2::ccdb::BasicCCDBManager> ccdb;

  // a pdg object
  TDatabasePDG* pdg = nullptr;

  // analysis cuts
  DGAnaparHolder anaPars = DGAnaparHolder();
  Configurable<DGAnaparHolder> DGPars{"anaPars", {}, "Analysis parameters"};

  // default binning is optimised for 2-prong pi pi candidates
  ConfigurableAxis IVMAxis{"IVMAxis", {550, 0.25, 3.0}, "Invariant mass of the candidates"};
  ConfigurableAxis pairMassAxis{"pairMassAxis", {375, 0.25, 4.0}, "Invariant mass of daughter pairs in 4-prong candidates"};
  ConfigurableAxis ptAxis{"ptAxis", {400, 0.0, 4.0}, "System and track transverse momentum"};
  ConfigurableAxis pAxis{"pAxis", {250, 0., 5.}, "Track momentum at the TPC inner wall"};
  ConfigurableAxis nsTOFAxis{"nsTOFAxis", {320, -80.0, 80.0}, "TOF n sigma"};
  ConfigurableAxis nsTPCAxis{"nsTPCAxis", {300, -15.0, 15.0}, "TPC n sigma"};
  ConfigurableAxis DcaAxis{"DcaAxis", {200, -0.1, 0.1}, "Track DCAxy and DCAz"};
  ConfigurableAxis etaAxis{"etaAxis", {100, -1.0, 1.0}, "Track pseudorapidity"};
  ConfigurableAxis rapAxis{"rapAxis", {100, -1.0, 1.0}, "System rapidity"};
  ConfigurableAxis angleAxis{"angleAxis", {160, 0.0, 3.2}, "Opening angle of 2-prong candidates"};
  ConfigurableAxis maxDcaAxis{"maxDcaAxis", {100, 0.0, 0.1}, "Maximum |DCAxy| of the daughters"};
  ConfigurableAxis occupancyAxis{"occupancyAxis", {105, -50., 1000.}, "Track occupancy in time range, -1: not available"};
  ConfigurableAxis tpcSignalAxis{"tpcSignalAxis", {300, 0., 300.}, "TPC dE/dx"};
  ConfigurableAxis tofSignalAxis{"tofSignalAxis", {700, -2., 5.}, "TOF signal / 1E4"};
  ConfigurableAxis nClTPCAxis{"nClTPCAxis", {160, 0., 160.}, "Number of found TPC clusters"};
  ConfigurableAxis chi2Axis{"chi2Axis", {100, 0., 10.}, "TPC chi2 per cluster"};
  ConfigurableAxis fitAmpAxis{"fitAmpAxis", {2000, 0., 20000.}, "Total FIT amplitude, no signal (-1) goes to the underflow"};

  // PID and goodRun selector
  DGPIDSelector pidsel = DGPIDSelector();
  UDGoodRunSelector grsel = UDGoodRunSelector();

  // filling scheme
  int lastRun = -1;                                          // last run number (needed to access ccdb only if run!=lastRun)
  std::bitset<o2::constants::lhc::LHCMaxBunches> bcPatternB; // bc pattern of colliding bunches

  // a global container to contain bcnum of accepted candidates
  std::set<uint64_t> bcnums;

  // define histograms
  HistogramRegistry registry{
    "registry",
    {}};

  using UDCollisionsFull = soa::Join<aod::UDCollisions, aod::UDCollisionsSels, aod::UDCollisionSelExtras>;
  using UDCollisionFull = UDCollisionsFull::iterator;
  using UDTracksFull = soa::Join<aod::UDTracks, aod::UDTracksDCA, aod::UDTracksPID, aod::UDTracksExtra, aod::UDTracksFlags>;

  using LorentzVector = ROOT::Math::PxPyPzMVector;

  // a reconstructed candidate: track indices (w.r.t. PV contributors), daughter 4-vectors and their sum
  // the daughters are PV tracks; V0 legs can be added here once a UD V0 table is available
  struct Candidate {
    std::vector<int> trkinds;
    std::vector<LorentzVector> daughters;
    LorentzVector p4;
    float maxDCAxy = 0.;          // maximum |DCAxy| of the daughters
    bool passesPtDepDCAxy = true; // all daughters pass the pT-dependent DCAxy cut
    bool passesPtDepDCAz = true;  // all daughters pass the pT-dependent DCAz cut
  };

  // per-event information used when filling the candidate histograms
  struct EventInfo {
    int occupancy = 0;
    int noCollInRof = 1;
  };

  void init(InitContext& context)
  {
    // initalise ccdb
    ccdb->setURL(o2::base::NameConf::getCCDBServer());
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();

    // PDG
    pdg = TDatabasePDG::Instance();

    anaPars = (DGAnaparHolder)DGPars;
    pidsel.init(anaPars);
    grsel.init(goodRunsFile);

    if (verbose) {
      pidsel.Print();
      grsel.Print();
    }
    bcnums.clear();

    // Histogram Axis
    const AxisSpec axisIVM{IVMAxis, "M (GeV/c^{2})"};
    const AxisSpec axispt{ptAxis, "#it{p_{T}} (GeV/c)"};
    const AxisSpec axisnsTOF{nsTOFAxis, "n#sigma TOF"};
    const AxisSpec axisnsTPC{nsTPCAxis, "n#sigma TPC"};
    const AxisSpec axisDcaZ{DcaAxis, "DCA_{z} (cm)"};
    const AxisSpec axisDcaXY{DcaAxis, "DCA_{xy} (cm)"};
    const AxisSpec axisEta{etaAxis, "#eta"};
    const AxisSpec axisRap{rapAxis, "y"};
    const AxisSpec axisP{pAxis, "p_{TPC Inner.} (GeV/c)"};
    const AxisSpec axisAngle{angleAxis, "(#alpha) (rad)"};
    const AxisSpec axisMaxDca{maxDcaAxis, "max |DCA_{xy}| of daughters (cm)"};
    const AxisSpec axisOccupancy{occupancyAxis, "occupancy in time range"};
    const AxisSpec axisPairMass{pairMassAxis, "M_{pair} (GeV/c^{2})"};
    const AxisSpec axisTPCSignal{tpcSignalAxis, "TPC dE/dx"};
    const AxisSpec axisTOFSignal{tofSignalAxis, "TOF signal"};
    const AxisSpec axisNClTPC{nClTPCAxis, "N_{cl} TPC"};
    const AxisSpec axisChi2{chi2Axis, "#chi^{2}/N_{cl} TPC"};
    const AxisSpec axisFITAmp{fitAmpAxis, "total amplitude"};

    if (context.mOptions.get<bool>("processReco")) {
      // event selection counter (signal chain: unlike-sign candidates)
      const std::array<std::string, kNEvSelection> selectionCuts = {
        "NoSelection",
        "BBCollisions",
        "DGClass",
        "PVtracksMatch",
        "NtrackCut",
        "NetChargeCut",
        "PrimTrackWithTOF",
        "FITVeto",
        "FwdTrackVeto",
        "EventQuality",
        "HasCandidate",
        "CandidateCuts",
        "Exclusive"};
      auto hSelectionCounter = registry.add<TH1>("stat/hSelectionCounter", "hSelectionCounter;;NEvents", HistType::kTH1I, {{kNEvSelection, 0., static_cast<double>(kNEvSelection)}});
      for (int i = 0; i < kNEvSelection; i++) {
        hSelectionCounter->GetXaxis()->SetBinLabel(i + 1, selectionCuts[i].c_str());
      }

      // event quality counter: events failing each requirement, evaluated independently of the configuration
      const std::array<std::string, kNEventQuality> qualityCuts = {"All", "CollInRof", "CollInTimeRange", "HighMultCollInPrevRof", "SameBunchPileup", "TFBorder", "ITSROFBorder", "NoVertexITSTPC", "Occupancy", "Accepted"};
      auto hEventQuality = registry.add<TH1>("stat/hEventQuality", "Events failing each quality requirement;;NEvents", HistType::kTH1I, {{kNEventQuality, 0., static_cast<double>(kNEventQuality)}});
      for (int i = 0; i < kNEventQuality; i++) {
        hEventQuality->GetXaxis()->SetBinLabel(i + 1, qualityCuts[i].c_str());
      }
      registry.add("stat/occupancy", "Track occupancy in time range of events passing the FIT veto", {HistType::kTH1F, {axisOccupancy}});
      registry.add("stat/nFwdTracks", "Number of forward tracks of events passing the FIT veto", {HistType::kTH1F, {{21, -0.5, 20.5}}});

      // candidate rejection counter: first failed candidate cut
      const std::array<std::string, kNCandRejection> candidateCuts = {"All", "PtSys", "Angle", "DCAxyPtDep", "DCAzPtDep", "Accepted"};
      for (const auto& sign : kSign) {
        auto hCandidateCuts = registry.add<TH1>(("stat/" + std::string(sign) + "hCandidateCuts").c_str(), "Candidate rejections (first failed cut);;NCandidates", HistType::kTH1I, {{kNCandRejection, 0., static_cast<double>(kNCandRejection)}});
        for (int i = 0; i < kNCandRejection; i++) {
          hCandidateCuts->GetXaxis()->SetBinLabel(i + 1, candidateCuts[i].c_str());
        }
      }

      // non-PV tracks stored with the event, input for a future V0 reconstruction
      registry.add("extraTracks/nExtraTracks", "Number of non-PV tracks per event", {HistType::kTH1F, {{51, -0.5, 50.5}}});
      registry.add("extraTracks/nGoodExtraTracks", "Number of good-quality non-PV tracks per event", {HistType::kTH1F, {{51, -0.5, 50.5}}});
      registry.add("extraTracks/ptDcaXY", "DCA_{xy} versus #it{p_{T}} of good-quality non-PV tracks", {HistType::kTH2F, {axispt, axisDcaXY}});
      registry.add("extraTracks/ptDcaZ", "DCA_{z} versus #it{p_{T}} of good-quality non-PV tracks", {HistType::kTH2F, {axispt, axisDcaZ}});

      // candidate steps for the background chain: like-sign candidates
      const std::vector<std::string> likeSignCuts = {"HasCandidate", "CandidateCuts", "Exclusive"};
      auto hLikeSignCounter = registry.add<TH1>("stat/hLikeSignCounter", "hLikeSignCounter;;NEvents", HistType::kTH1I, {{static_cast<int>(likeSignCuts.size()), 0., static_cast<double>(likeSignCuts.size())}});
      for (std::size_t i = 0; i < likeSignCuts.size(); i++) {
        hLikeSignCounter->GetXaxis()->SetBinLabel(i + 1, likeSignCuts[i].c_str());
      }

      // track rejection counter: first failed cut versus PID hypothesis
      const std::array<std::string, kNTrkRejection> trackCuts = {"All", "TPCRequired", "TPCNCl", "TPCChi2NCl", "Pt", "Eta", "DCAxy", "DCAz", "PID", "DCAxyPtDep", "DCAzPtDep", "Accepted"};
      const int nHypos = static_cast<int>(anaPars.nCombine());
      auto hTrackRejection = registry.add<TH2>("stat/hTrackRejection", "Track rejections (first failed cut);;PID hypothesis", HistType::kTH2I, {{kNTrkRejection, 0., static_cast<double>(kNTrkRejection)}, {nHypos, -0.5, nHypos - 0.5}});
      for (int i = 0; i < kNTrkRejection; i++) {
        hTrackRejection->GetXaxis()->SetBinLabel(i + 1, trackCuts[i].c_str());
      }
      auto pids = anaPars.PIDs();
      for (int i = 0; i < nHypos && i < static_cast<int>(pids.size()); i++) {
        hTrackRejection->GetYaxis()->SetBinLabel(i + 1, Form("%d: %d", i, pids[i]));
      }

      registry.add("stat/candCaseAll", "Types of all DG candidates", {HistType::kTH1F, {{3, -0.5, 2.5}}});
      registry.add("stat/candCaseSel", "Types of all selectedDG candidates", {HistType::kTH1F, {{5, -0.5, 4.5}}});
      registry.add("stat/nDGperRun", "Number of DG collisions per run", {HistType::kTH1D, {{1, 0, 1}}});
      registry.add("stat/nPVtracks", "Number of PV tracks of analyzed collisions", {HistType::kTH1D, {{51, -0.5, 50.5}}});

      // FIT signals, before and after the event selection
      for (const auto& qa : kFITQA) {
        const std::string dir(qa);
        registry.add((dir + "FT0AAmplitude").c_str(), "Total amplitude in FT0A", {HistType::kTH1F, {axisFITAmp}});
        registry.add((dir + "FT0CAmplitude").c_str(), "Total amplitude in FT0C", {HistType::kTH1F, {axisFITAmp}});
        registry.add((dir + "FV0AAmplitude").c_str(), "Total amplitude in FV0A", {HistType::kTH1F, {axisFITAmp}});
        registry.add((dir + "FDDAAmplitude").c_str(), "Total amplitude in FDDA", {HistType::kTH1F, {axisFITAmp}});
        registry.add((dir + "FDDCAmplitude").c_str(), "Total amplitude in FDDC", {HistType::kTH1F, {axisFITAmp}});
        registry.add((dir + "BBFV0A").c_str(), "FV0A signal in neighbouring BCs", {HistType::kTH1F, {{32, -16.5, 15.5}}});
        registry.add((dir + "BBFT0A").c_str(), "FT0A signal in neighbouring BCs", {HistType::kTH1F, {{32, -16.5, 15.5}}});
        registry.add((dir + "BBFT0C").c_str(), "FT0C signal in neighbouring BCs", {HistType::kTH1F, {{32, -16.5, 15.5}}});
        registry.add((dir + "BBFDDA").c_str(), "FDDA signal in neighbouring BCs", {HistType::kTH1F, {{32, -16.5, 15.5}}});
        registry.add((dir + "BBFDDC").c_str(), "FDDC signal in neighbouring BCs", {HistType::kTH1F, {{32, -16.5, 15.5}}});
      }

      for (const auto& sign : kSign) {
        const std::string sys = "system/" + std::string(sign);
        const std::string trk = "tracks/" + std::string(sign);

        // system summary plots, valid for any number of prongs
        registry.add((sys + "nIVMs").c_str(), "Number of candidates passing the candidate cuts per DG collision", {HistType::kTH1F, {{36, -0.5, 35.5}}});
        registry.add((sys + "IVMptSysDG").c_str(), "Invariant mass versus system #it{p_{T}} in DG candidates", {HistType::kTH2F, {axisIVM, axispt}});
        registry.add((sys + "IVMptTrkDG").c_str(), "Invariant mass versus track #it{p_{T}} in DG candidates", {HistType::kTH2F, {axisIVM, axispt}});
        registry.add((sys + "rapSysDG").c_str(), "System rapidity in DG candidates", {HistType::kTH1F, {axisRap}});
        registry.add((sys + "IVMrapSysDG").c_str(), "Invariant mass versus system rapidity in DG candidates", {HistType::kTH2F, {axisIVM, axisRap}});

        // diagnostics of non-exclusive and secondary contributions (e.g. K0s)
        registry.add((sys + "IVMmaxDcaXY").c_str(), "Invariant mass versus max |DCA_{xy}| of the daughters", {HistType::kTH2F, {axisIVM, axisMaxDca}});
        registry.add((sys + "IVMoccupancy").c_str(), "Invariant mass versus track occupancy", {HistType::kTH2F, {axisIVM, axisOccupancy}});
        registry.add((sys + "IVMnoCollInRof").c_str(), "Invariant mass versus kNoCollInRofStandard", {HistType::kTH2F, {axisIVM, {2, -0.5, 1.5}}});

        // track QA of all candidate daughters
        registry.add((trk + "nSigmaTPCPEl").c_str(), "n#sigma tpc for electrons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTPC}});
        registry.add((trk + "nSigmaTPCPPi").c_str(), "n#sigma tpc for pions versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTPC}});
        registry.add((trk + "nSigmaTPCPMu").c_str(), "n#sigma tpc for muons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTPC}});
        registry.add((trk + "nSigmaTPCPKa").c_str(), "n#sigma tpc for kaons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTPC}});
        registry.add((trk + "nSigmaTPCPPr").c_str(), "n#sigma tpc for protons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTPC}});
        registry.add((trk + "nSigmaTOFPEl").c_str(), "n#sigma tof for electrons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTOF}});
        registry.add((trk + "nSigmaTOFPPi").c_str(), "n#sigma tof for pions versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTOF}});
        registry.add((trk + "nSigmaTOFPMu").c_str(), "n#sigma tof for muons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTOF}});
        registry.add((trk + "nSigmaTOFPKa").c_str(), "n#sigma tof for kaons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTOF}});
        registry.add((trk + "nSigmaTOFPPr").c_str(), "n#sigma tof for protons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTOF}});
        registry.add((trk + "trackHits").c_str(), "track hits in various detectors", {HistType::kTH1F, {{5, -0.5, 4.5}}});
        registry.add((trk + "dcaXYDG").c_str(), "dcaxy in dg candidates", {HistType::kTH1F, {axisDcaXY}});
        registry.add((trk + "dcaZDG").c_str(), "dcaz in dg candidates", {HistType::kTH1F, {axisDcaZ}});
        registry.add((trk + "TPCNCl").c_str(), "number of found tpc clusters", {HistType::kTH1F, {axisNClTPC}});
        registry.add((trk + "TPCChi2NCl").c_str(), "tpc chi2 per cluster of tracks", {HistType::kTH1F, {axisChi2}});
        registry.add((trk + "ptTrkdcaXYDG").c_str(), "dcaxy versus track #it{p_{t}} in dg candidates", {HistType::kTH2F, {axispt, axisDcaXY}});
        registry.add((trk + "ptTrkdcaZDG").c_str(), "dcaz versus track #it{p_{t}} in dg candidates", {HistType::kTH2F, {axispt, axisDcaZ}});
        registry.add((trk + "ptEta").c_str(), "#it{p_{T}} versus eta of candidate daughters", {HistType::kTH2F, {axispt, axisEta}});

        // 2-prong specific histograms
        if (anaPars.nCombine() == 2) {
          const std::string two = "2Prong/" + std::string(sign);
          registry.add((two + "TPCNCl1").c_str(), "Number of found TPC clusters of track 1", {HistType::kTH1F, {axisNClTPC}});
          registry.add((two + "TPCNCl2").c_str(), "Number of found TPC clusters of track 2", {HistType::kTH1F, {axisNClTPC}});
          registry.add((two + "TPCChi2NCl1").c_str(), "TPC chi2 of track 1", {HistType::kTH1F, {axisChi2}});
          registry.add((two + "TPCChi2NCl2").c_str(), "TPC chi2 of track 2", {HistType::kTH1F, {axisChi2}});
          registry.add((two + "TPCsignal1").c_str(), "TPC signal of track 1", {HistType::kTH2F, {axisP, axisTPCSignal}});
          registry.add((two + "TPCsignal2").c_str(), "TPC signal of track 2", {HistType::kTH2F, {axisP, axisTPCSignal}});
          registry.add((two + "sig1VsSig2TPC").c_str(), "TPC signals of track 1 versus track 2", {HistType::kTH2F, {axisTPCSignal, axisTPCSignal}});
          registry.add((two + "TOFsignal1").c_str(), "TOF signal of track 1", {HistType::kTH2F, {axisP, axisTOFSignal}});
          registry.add((two + "TOFsignal2").c_str(), "TOF signal of track 2", {HistType::kTH2F, {axisP, axisTOFSignal}});
          registry.add((two + "sig1VsSig2TOF").c_str(), "TOF signals of track 1 versus track 2", {HistType::kTH2F, {axisTOFSignal, axisTOFSignal}});
          registry.add((two + "eta1Vseta2").c_str(), "etas of track 1 versus track 2", {HistType::kTH2F, {axisEta, axisEta}});
          registry.add((two + "pt1pt2").c_str(), "#it{p_{T}} of track 1 versus track 2", {HistType::kTH2F, {axispt, axispt}});
          registry.add((two + "pt1eta1").c_str(), "#it{p_{T}} versus eta of track 1", {HistType::kTH2F, {axispt, axisEta}});
          registry.add((two + "pt2eta2").c_str(), "#it{p_{T}} versus eta of track 2", {HistType::kTH2F, {axispt, axisEta}});
          registry.add((two + "Angle").c_str(), "Angle between both tracks", {HistType::kTH1F, {axisAngle}});
          registry.add((two + "AngleIVM").c_str(), "Angle versus invariant mass", {HistType::kTH2F, {axisIVM, axisAngle}});
          registry.add((two + "IVMass").c_str(), "invariant mass", {HistType::kTH1F, {axisIVM}});
          registry.add((two + "pt1IVM").c_str(), "#it{p_{T}} of track 1 versus invariant mass", {HistType::kTH2F, {axisIVM, axispt}});
          registry.add((two + "pt2IVM").c_str(), "#it{p_{T}} of track 2 versus invariant mass", {HistType::kTH2F, {axisIVM, axispt}});
          registry.add((two + "eta1IVM").c_str(), "eta of track 1 versus invariant mass", {HistType::kTH2F, {axisIVM, axisEta}});
          registry.add((two + "eta2IVM").c_str(), "eta of track 2 versus invariant mass", {HistType::kTH2F, {axisIVM, axisEta}});
          registry.add((two + "chi2NCl1IVM").c_str(), "TPC chi2 of track 1 versus invariant mass", {HistType::kTH2F, {axisIVM, axisChi2}});
          registry.add((two + "chi2NCl2IVM").c_str(), "TPC chi2 of track 2 versus invariant mass", {HistType::kTH2F, {axisIVM, axisChi2}});
          registry.add((two + "NCl1IVM").c_str(), "Number of found TPC clusters of track 1 versus invariant mass", {HistType::kTH2F, {axisIVM, axisNClTPC}});
          registry.add((two + "NCl2IVM").c_str(), "Number of found TPC clusters of track 2 versus invariant mass", {HistType::kTH2F, {axisIVM, axisNClTPC}});
        }

        // 4-prong specific histograms
        if (anaPars.nCombine() == 4) {
          const std::string four = "4Prong/" + std::string(sign);
          registry.add((four + "IVMass").c_str(), "invariant mass", {HistType::kTH1F, {axisIVM}});
          registry.add((four + "IVMpt").c_str(), "Invariant mass versus system #it{p_{T}}", {HistType::kTH2F, {axisIVM, axispt}});
          registry.add((four + "mPair").c_str(), "Invariant mass of all opposite-sign daughter pairs", {HistType::kTH1F, {axisPairMass}});
          registry.add((four + "mPairIVM").c_str(), "Opposite-sign pair mass versus invariant mass", {HistType::kTH2F, {axisIVM, axisPairMass}});
          registry.add((four + "m12m34").c_str(), "Masses of the two neutral pairs (both pairings);M_{12} (GeV/c^{2});M_{34} (GeV/c^{2})", {HistType::kTH2F, {axisPairMass, axisPairMass}});
        }
      }
    }

    if (context.mOptions.get<bool>("processMcTruth")) {
      registry.add("mcTruth/collType", "Collision type", {HistType::kTH1F, {{4, -0.5, 3.5}}});
      registry.add("mcTruth/IVMpt", "Invariant mass versus p_{T}", {HistType::kTH2F, {axisIVM, axispt}});
    }
  }

  // PV contributors
  Filter PVContributorFilter = aod::udtrack::isPVContributor == true;
  using PVTracks = soa::Filtered<UDTracksFull>;

  // fill FIT QA histograms, before (I = 0) or after (I = 1) the event selection
  template <int I>
  void fillFITQA(UDCollisionFull const& dgcand)
  {
    registry.fill(HIST(kFITQA[I]) + HIST("FT0AAmplitude"), dgcand.totalFT0AmplitudeA(), 1.);
    registry.fill(HIST(kFITQA[I]) + HIST("FT0CAmplitude"), dgcand.totalFT0AmplitudeC(), 1.);
    registry.fill(HIST(kFITQA[I]) + HIST("FV0AAmplitude"), dgcand.totalFV0AmplitudeA(), 1.);
    registry.fill(HIST(kFITQA[I]) + HIST("FDDAAmplitude"), dgcand.totalFDDAmplitudeA(), 1.);
    registry.fill(HIST(kFITQA[I]) + HIST("FDDCAmplitude"), dgcand.totalFDDAmplitudeC(), 1.);
    for (auto bit = 0; bit < 32; bit++) {
      registry.fill(HIST(kFITQA[I]) + HIST("BBFV0A"), bit - 16, TESTBIT(dgcand.bbFV0Apf(), bit));
      registry.fill(HIST(kFITQA[I]) + HIST("BBFT0A"), bit - 16, TESTBIT(dgcand.bbFT0Apf(), bit));
      registry.fill(HIST(kFITQA[I]) + HIST("BBFT0C"), bit - 16, TESTBIT(dgcand.bbFT0Cpf(), bit));
      registry.fill(HIST(kFITQA[I]) + HIST("BBFDDA"), bit - 16, TESTBIT(dgcand.bbFDDApf(), bit));
      registry.fill(HIST(kFITQA[I]) + HIST("BBFDDC"), bit - 16, TESTBIT(dgcand.bbFDDCpf(), bit));
    }
  }

  // first cut of DGPIDSelector::isGoodTrack which is failed by a track for PID hypothesis hypo
  template <typename TTrack>
  int trackRejection(TTrack const& track, int hypo)
  {
    // the non-PID cuts follow the order of DGPIDSelector::isGoodTrack
    int result = kTrkAccepted;
    auto nTPCCL = track.tpcNClsFindable() - track.tpcNClsFindableMinusFound();
    auto dcaXYMax = std::abs(anaPars.maxDCAxy());
    auto dcaZMax = std::abs(anaPars.maxDCAz());
    LorentzVector v(track.px(), track.py(), track.pz(), 0.);
    if (!anaPars.ITSOnlyTracks() && !track.hasTPC()) {
      result = kTrkTPCRequired;
    } else if (nTPCCL < anaPars.minNClTPC() || nTPCCL > anaPars.maxNClTPC()) {
      result = kTrkTPCNCl;
    } else if (track.tpcChi2NCl() < anaPars.minChi2NClTPC() || track.tpcChi2NCl() > anaPars.maxChi2NClTPC()) {
      result = kTrkTPCChi2NCl;
    } else if (track.pt() < anaPars.minpt() || track.pt() > anaPars.maxpt()) {
      result = kTrkPt;
    } else if (v.Eta() < anaPars.mineta() || v.Eta() > anaPars.maxeta()) {
      result = kTrkEta;
    } else if (track.dcaXY() < -dcaXYMax || track.dcaXY() > dcaXYMax) {
      result = kTrkDCAxy;
    } else if (track.dcaZ() < -dcaZMax || track.dcaZ() > dcaZMax) {
      result = kTrkDCAz;
    }

    // the final decision is taken by the PID selector
    bool isGood = pidsel.isGoodTrack(track, hypo);
    if (result == kTrkAccepted && !isGood) {
      result = kTrkPID;
    } else if (result != kTrkAccepted && isGood) {
      LOGF(warning, "Track rejection counter (bin %d) inconsistent with DGPIDSelector::isGoodTrack", result);
      result = kTrkAccepted;
    }

    // pT-dependent DCA cuts of this task, applied after the selector cuts
    if (result == kTrkAccepted && !passesPtDepDCAxy(track)) {
      result = kTrkDCAxyPtDep;
    } else if (result == kTrkAccepted && !passesPtDepDCAz(track)) {
      result = kTrkDCAzPtDep;
    }
    return result;
  }

  // pT-dependent DCAxy cut: |DCAxy| < p0 + p1 / pT^p2
  template <typename TTrack>
  bool passesPtDepDCAxy(TTrack const& track)
  {
    if (!applyPtDepDCAxy) {
      return true;
    }
    auto maxDCAxy = dcaXYPtDepP0 + dcaXYPtDepP1 / std::pow(track.pt(), static_cast<float>(dcaXYPtDepP2));
    return std::abs(track.dcaXY()) < maxDCAxy;
  }

  // pT-dependent DCAz cut: |DCAz| < p0 + p1 / pT^p2
  template <typename TTrack>
  bool passesPtDepDCAz(TTrack const& track)
  {
    if (!applyPtDepDCAz) {
      return true;
    }
    auto maxDCAz = dcaZPtDepP0 + dcaZPtDepP1 / std::pow(track.pt(), static_cast<float>(dcaZPtDepP2));
    return std::abs(track.dcaZ()) < maxDCAz;
  }

  // build a candidate from the track indices of a DGParticle; masses follow the order of the PID hypotheses
  template <typename TTracks>
  Candidate makeCandidate(DGParticle& ivm, TTracks const& tracks)
  {
    Candidate cand;
    cand.trkinds = ivm.trkinds();
    auto pids = anaPars.PIDs();
    for (std::size_t i = 0; i < cand.trkinds.size(); i++) {
      auto track = tracks.begin() + cand.trkinds[i];
      LorentzVector daughter(track.px(), track.py(), track.pz(), particleMass(pdg, pids[i]));
      cand.daughters.push_back(daughter);
      cand.p4 += daughter;
      cand.maxDCAxy = std::max(cand.maxDCAxy, std::abs(track.dcaXY()));
      cand.passesPtDepDCAxy = cand.passesPtDepDCAxy && passesPtDepDCAxy(track);
      cand.passesPtDepDCAz = cand.passesPtDepDCAz && passesPtDepDCAz(track);
    }
    return cand;
  }

  // first candidate cut which is failed by a candidate
  int candidateRejection(Candidate const& cand)
  {
    // cut on pt-system
    if (cand.p4.Pt() < anaPars.minptsys() || cand.p4.Pt() > anaPars.maxptsys()) {
      return kCandPtSys;
    }
    // applicable to 2-track candidates - cut on angle between two tracks
    if (cand.daughters.size() == 2) {
      auto angle = ROOT::Math::VectorUtil::Angle(cand.daughters[0], cand.daughters[1]);
      LOGF(debug, "angle %f (%f / %f)", angle, anaPars.minAlpha(), anaPars.maxAlpha());
      if (angle < anaPars.minAlpha() || angle > anaPars.maxAlpha()) {
        return kCandAngle;
      }
    }
    // pT-dependent DCA cuts on all daughters
    if (!cand.passesPtDepDCAxy) {
      return kCandDCAxyPtDep;
    }
    if (!cand.passesPtDepDCAz) {
      return kCandDCAzPtDep;
    }
    return kCandAccepted;
  }

  // build the candidates of one charge class (S = kUnlike or kLike) and apply the candidate cuts
  template <int S, typename TTracks>
  std::vector<Candidate> selectCandidates(std::vector<DGParticle> ivms, TTracks const& tracks)
  {
    std::vector<Candidate> cands;
    for (auto& ivm : ivms) {
      auto cand = makeCandidate(ivm, tracks);
      auto result = candidateRejection(cand);
      registry.fill(HIST("stat/") + HIST(kSign[S]) + HIST("hCandidateCuts"), kCandAll);
      registry.fill(HIST("stat/") + HIST(kSign[S]) + HIST("hCandidateCuts"), result);
      if (result == kCandAccepted) {
        cands.push_back(cand);
      }
    }
    return cands;
  }

  // event quality and pile-up selection, the counter is filled for each requirement independently
  bool passesEventQuality(UDCollisionFull const& dgcand)
  {
    const std::array<bool, kNEventQuality> failed = {
      false,
      !dgcand.trofs(),
      !dgcand.trs(),
      !dgcand.hmpr(),
      !dgcand.sbp(),
      !dgcand.tfb(),
      !dgcand.itsROFb(),
      !dgcand.vtxITSTPC(),
      maxOccupancyInTime >= 0 && dgcand.occupancyInTime() > maxOccupancyInTime,
      false};
    const std::array<bool, kNEventQuality> required = {
      false,
      requireNoCollInRofStandard,
      requireNoCollInTimeRangeStandard,
      requireNoHighMultCollInPrevRof,
      requireNoSameBunchPileup,
      requireNoTFBorder,
      requireNoITSROFBorder,
      requireVertexITSTPC,
      maxOccupancyInTime >= 0,
      false};

    registry.fill(HIST("stat/hEventQuality"), kEqAll);
    bool accepted = true;
    for (int i = kEqAll + 1; i < kEqAccepted; i++) {
      if (failed[i]) {
        registry.fill(HIST("stat/hEventQuality"), i);
        accepted = accepted && !required[i];
      }
    }
    if (accepted) {
      registry.fill(HIST("stat/hEventQuality"), kEqAccepted);
    }
    return accepted;
  }

  // non-PV tracks of good quality (ITS and TPC); these are the input for a future V0 reconstruction
  template <typename TTracks>
  int countGoodExtraTracks(TTracks const& tracks)
  {
    int nExtra = 0;
    int nGoodExtra = 0;
    for (const auto& track : tracks) {
      if (track.isPVContributor()) {
        continue;
      }
      nExtra++;
      auto nTPCCL = track.tpcNClsFindable() - track.tpcNClsFindableMinusFound();
      if (!track.hasITS() || !track.hasTPC() || nTPCCL < extraTrackMinTPCNCl) {
        continue;
      }
      nGoodExtra++;
      registry.fill(HIST("extraTracks/ptDcaXY"), track.pt(), track.dcaXY());
      registry.fill(HIST("extraTracks/ptDcaZ"), track.pt(), track.dcaZ());
    }
    registry.fill(HIST("extraTracks/nExtraTracks"), nExtra);
    registry.fill(HIST("extraTracks/nGoodExtraTracks"), nGoodExtra);
    return nGoodExtra;
  }

  // exclusivity decision for nCands candidates which passed the candidate cuts
  bool isExclusive(int nCands, int nPVTracks, int nGoodExtraTracks)
  {
    if (nCands == 0) {
      return false;
    }
    switch (exclusivityMode) {
      case kInclusive:
        return true;
      case kSingleCandidate:
        return nCands == 1;
      case kAllPVTracks:
        return nPVTracks == static_cast<int>(anaPars.nCombine());
      case kNoExtraTracks:
        return nPVTracks == static_cast<int>(anaPars.nCombine()) && nGoodExtraTracks <= maxExtraTracks;
      default:
        LOGF(fatal, "Unknown exclusivityMode %d", static_cast<int>(exclusivityMode));
    }
    return false;
  }

  // fill the histograms of the accepted candidates of one charge class (S = kUnlike or kLike)
  template <int S, typename TTracks>
  void fillCandidates(std::vector<Candidate> const& cands, TTracks const& tracks, EventInfo const& info)
  {
    for (const auto& cand : cands) {
      registry.fill(HIST("system/") + HIST(kSign[S]) + HIST("IVMptSysDG"), cand.p4.M(), cand.p4.Pt());
      registry.fill(HIST("system/") + HIST(kSign[S]) + HIST("rapSysDG"), cand.p4.Rapidity());
      registry.fill(HIST("system/") + HIST(kSign[S]) + HIST("IVMrapSysDG"), cand.p4.M(), cand.p4.Rapidity());
      registry.fill(HIST("system/") + HIST(kSign[S]) + HIST("IVMmaxDcaXY"), cand.p4.M(), cand.maxDCAxy);
      registry.fill(HIST("system/") + HIST(kSign[S]) + HIST("IVMoccupancy"), cand.p4.M(), info.occupancy);
      registry.fill(HIST("system/") + HIST(kSign[S]) + HIST("IVMnoCollInRof"), cand.p4.M(), info.noCollInRof);

      // loop over daughters and fill related histograms
      for (std::size_t i = 0; i < cand.trkinds.size(); i++) {
        auto track = tracks.begin() + cand.trkinds[i];
        registry.fill(HIST("system/") + HIST(kSign[S]) + HIST("IVMptTrkDG"), cand.p4.M(), track.pt());

        registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("trackHits"), 0., 1.);
        registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("trackHits"), 1., track.hasITS() * 1.);
        registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("trackHits"), 2., track.hasTPC() * 1.);
        registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("trackHits"), 3., track.hasTRD() * 1.);
        registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("trackHits"), 4., track.hasTOF() * 1.);

        registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("dcaXYDG"), track.dcaXY());
        registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("ptTrkdcaXYDG"), track.pt(), track.dcaXY());
        registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("dcaZDG"), track.dcaZ());
        registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("ptTrkdcaZDG"), track.pt(), track.dcaZ());
        registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("TPCNCl"), track.tpcNClsFindable() - track.tpcNClsFindableMinusFound(), 1.);
        registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("TPCChi2NCl"), track.tpcChi2NCl(), 1.);
        registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("ptEta"), track.pt(), cand.daughters[i].Eta());

        // fill nSigma histograms
        registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("nSigmaTPCPEl"), track.pt(), track.tpcNSigmaEl());
        registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("nSigmaTPCPPi"), track.pt(), track.tpcNSigmaPi());
        registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("nSigmaTPCPMu"), track.pt(), track.tpcNSigmaMu());
        registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("nSigmaTPCPKa"), track.pt(), track.tpcNSigmaKa());
        registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("nSigmaTPCPPr"), track.pt(), track.tpcNSigmaPr());
        if (track.hasTOF()) {
          LOGF(debug, "tofNSigmaPi %f", track.tofNSigmaPi());
          registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("nSigmaTOFPEl"), track.pt(), track.tofNSigmaEl());
          registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("nSigmaTOFPPi"), track.pt(), track.tofNSigmaPi());
          registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("nSigmaTOFPMu"), track.pt(), track.tofNSigmaMu());
          registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("nSigmaTOFPKa"), track.pt(), track.tofNSigmaKa());
          registry.fill(HIST("tracks/") + HIST(kSign[S]) + HIST("nSigmaTOFPPr"), track.pt(), track.tofNSigmaPr());
        }
      }

      if (cand.daughters.size() == 2) {
        fillTwoProngHists<S>(cand, tracks);
      } else if (cand.daughters.size() == 4) {
        fillFourProngHists<S>(cand, tracks);
      }
    }
  }

  // a function to fill 2Prong histograms
  template <int S, typename TTracks>
  void fillTwoProngHists(Candidate const& cand, TTracks const& tracks)
  {
    auto trk1 = tracks.begin() + cand.trkinds[0];
    auto trk2 = tracks.begin() + cand.trkinds[1];
    const auto& v1 = cand.daughters[0];
    const auto& v2 = cand.daughters[1];
    auto signalTPC1 = trk1.tpcSignal();
    auto signalTPC2 = trk2.tpcSignal();
    auto signalTOF1 = trk1.tofSignal() / 1.E4;
    auto signalTOF2 = trk2.tofSignal() / 1.E4;
    auto angle = ROOT::Math::VectorUtil::Angle(v1, v2);
    auto mass = cand.p4.M();

    LOGF(debug, "TOF signals %f %f", signalTOF1, signalTOF2);

    // two-prong daughter track angle
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("Angle"), angle, 1.);
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("AngleIVM"), mass, angle, 1.);
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("IVMass"), mass, 1.);
    // daughter track features
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("TPCChi2NCl1"), trk1.tpcChi2NCl(), 1.);
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("TPCChi2NCl2"), trk2.tpcChi2NCl(), 1.);
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("pt1eta1"), trk1.pt(), v1.Eta(), 1.);
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("pt2eta2"), trk2.pt(), v2.Eta(), 1.);
    // daughter track 1 v daughter track 2
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("pt1pt2"), trk1.pt(), trk2.pt(), 1.);
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("eta1Vseta2"), v1.Eta(), v2.Eta());
    // daughter track features v invariant mass
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("pt1IVM"), mass, trk1.pt(), 1.);
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("pt2IVM"), mass, trk2.pt(), 1.);
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("eta1IVM"), mass, v1.Eta(), 1.);
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("eta2IVM"), mass, v2.Eta(), 1.);
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("chi2NCl1IVM"), mass, trk1.tpcChi2NCl(), 1.);
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("chi2NCl2IVM"), mass, trk2.tpcChi2NCl(), 1.);
    // daughter track # TPC Clusters
    auto nTPCCL = trk1.tpcNClsFindable() - trk1.tpcNClsFindableMinusFound();
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("TPCNCl1"), nTPCCL, 1.);
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("NCl1IVM"), mass, nTPCCL, 1.);
    nTPCCL = trk2.tpcNClsFindable() - trk2.tpcNClsFindableMinusFound();
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("TPCNCl2"), nTPCCL, 1.);
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("NCl2IVM"), mass, nTPCCL, 1.);
    // daughter track TPC features
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("TPCsignal1"), trk1.tpcInnerParam(), signalTPC1);
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("TPCsignal2"), trk2.tpcInnerParam(), signalTPC2);
    registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("sig1VsSig2TPC"), signalTPC1, signalTPC2);
    // daughter track TOF features - if defined
    if (trk1.hasTOF()) {
      registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("TOFsignal1"), v1.P(), signalTOF1);
    }
    if (trk2.hasTOF()) {
      registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("TOFsignal2"), v2.P(), signalTOF2);
    }
    if (trk1.hasTOF() && trk2.hasTOF()) {
      registry.fill(HIST("2Prong/") + HIST(kSign[S]) + HIST("sig1VsSig2TOF"), signalTOF1, signalTOF2);
    }
  }

  // a function to fill 4Prong histograms
  template <int S, typename TTracks>
  void fillFourProngHists(Candidate const& cand, TTracks const& tracks)
  {
    auto mass = cand.p4.M();
    registry.fill(HIST("4Prong/") + HIST(kSign[S]) + HIST("IVMass"), mass, 1.);
    registry.fill(HIST("4Prong/") + HIST(kSign[S]) + HIST("IVMpt"), mass, cand.p4.Pt(), 1.);

    // split daughters by charge
    std::vector<std::size_t> pos, neg;
    for (std::size_t i = 0; i < cand.trkinds.size(); i++) {
      auto track = tracks.begin() + cand.trkinds[i];
      (track.sign() > 0 ? pos : neg).push_back(i);
    }

    // all opposite-sign daughter pairs
    for (auto ip : pos) {
      for (auto in : neg) {
        auto mPair = (cand.daughters[ip] + cand.daughters[in]).M();
        registry.fill(HIST("4Prong/") + HIST(kSign[S]) + HIST("mPair"), mPair, 1.);
        registry.fill(HIST("4Prong/") + HIST(kSign[S]) + HIST("mPairIVM"), mass, mPair, 1.);
      }
    }

    // the two pairings into two neutral pairs, only possible for 2 positive and 2 negative daughters
    if (pos.size() == 2 && neg.size() == 2) {
      for (std::size_t k = 0; k < 2; k++) {
        auto m12 = (cand.daughters[pos[0]] + cand.daughters[neg[k]]).M();
        auto m34 = (cand.daughters[pos[1]] + cand.daughters[neg[1 - k]]).M();
        registry.fill(HIST("4Prong/") + HIST(kSign[S]) + HIST("m12m34"), m12, m34, 1.);
      }
    }
  }

  void processReco(UDCollisionFull const& dgcand, UDTracksFull const& dgtracks, PVTracks const& PVContributors, aod::UDFwdTracks const& fwdtracks)
  {
    // count collisions
    registry.fill(HIST("stat/candCaseAll"), 0., 1.);
    registry.fill(HIST("stat/nPVtracks"), dgcand.numContrib(), 1.);
    registry.fill(HIST("stat/hSelectionCounter"), kEvAll);

    // accept only selected run numbers
    int run = dgcand.runNumber();
    if (!grsel.isGoodRun(run)) {
      return;
    }

    // extract bc pattern from CCDB for data or anchored MC only
    if (run != lastRun && run >= 500000) {
      LOGF(info, "Updating bcPattern %d ...", run);
      auto tss = ccdb->getRunDuration(run);
      auto grplhcif = ccdb->getForTimeStamp<o2::parameters::GRPLHCIFData>("GLO/Config/GRPLHCIF", tss.first);
      bcPatternB = grplhcif->getBunchFilling().getBCPattern();
      lastRun = run;
      LOGF(info, "done!");
    }

    // fill FIT histograms before event selections
    fillFITQA<0>(dgcand);

    // start of event selections
    // is BB bunch?
    auto bcnum = dgcand.globalBC();
    if (run >= 500000 && bcPatternB[bcnum % o2::constants::lhc::LHCMaxBunches] == 0) {
      LOGF(debug, "bcnum[1] %d is not a BB BC", bcnum % o2::constants::lhc::LHCMaxBunches);
      return;
    }
    registry.fill(HIST("stat/candCaseAll"), 1, 1.);
    registry.fill(HIST("stat/hSelectionCounter"), kEvBBCollision);

    // skip unwanted cases
    // 0. all candidates
    // 1. candidate has associated BC and associated collision
    // 2. candidate has associated BC but no associated collision
    // 3. candidate has no associated BC
    int candCase = 1;
    if (dgcand.posX() == -1. && dgcand.posY() == 1. && dgcand.posZ() == -1.) {
      candCase = 2;
    } else if (dgcand.posX() == -2. && dgcand.posY() == 2. && dgcand.posZ() == -2.) {
      candCase = 3;
    } else if (dgcand.posX() == -3. && dgcand.posY() == 3. && dgcand.posZ() == -3.) {
      candCase = 3;
    }
    if (candCaseSel > 0 && candCase != candCaseSel) {
      return;
    }
    registry.fill(HIST("stat/candCaseAll"), 2, 1.);
    registry.fill(HIST("stat/hSelectionCounter"), kEvDGClass);

    // skip events where the number of PV contributors does not match the stored tracks
    if (dgcand.numContrib() != PVContributors.size()) {
      LOGF(info, "Missmatch of PVContributors %d != %d", dgcand.numContrib(), PVContributors.size());
      return;
    }
    registry.fill(HIST("stat/hSelectionCounter"), kEvPVTracksMatch);

    // check if number of track in event within range
    if (dgcand.numContrib() < anaPars.minNTracks() || dgcand.numContrib() > anaPars.maxNTracks()) {
      LOGF(debug, "Rejected 1: %d not in range [%d, %d].", dgcand.numContrib(), anaPars.minNTracks(), anaPars.maxNTracks());
      return;
    }
    registry.fill(HIST("stat/hSelectionCounter"), kEvNTracks);

    // skip events with out-of-range net charge
    auto netChargeValues = anaPars.netCharges();
    if (std::find(netChargeValues.begin(), netChargeValues.end(), dgcand.netCharge()) == netChargeValues.end()) {
      LOGF(debug, "Rejected 2: %d not in set.", dgcand.netCharge());
      return;
    }
    registry.fill(HIST("stat/hSelectionCounter"), kEvNetCharge);

    // skip events with out-of-range rgtrwTOF
    auto rtrwTOF = udhelpers::rPVtrwTOF<false>(dgtracks, PVContributors.size());
    auto minRgtrwTOF = candCase != 1 ? 1.0 : anaPars.minRgtrwTOF();
    if (rtrwTOF < minRgtrwTOF) {
      LOGF(debug, "Rejected 3: %f below threshold of %f.", rtrwTOF, minRgtrwTOF);
      return;
    }
    registry.fill(HIST("stat/hSelectionCounter"), kEvPrimTrackWithTOF);

    // check FIT information
    auto bitMin = anaPars.dBCMin() + 16;
    auto bitMax = anaPars.dBCMax() + 16;
    for (auto bit = bitMin; bit <= bitMax; bit++) {
      if (anaPars.FITvetoes()[0] && TESTBIT(dgcand.bbFV0Apf(), bit))
        return;
      if (anaPars.FITvetoes()[1] && TESTBIT(dgcand.bbFT0Apf(), bit))
        return;
      if (anaPars.FITvetoes()[2] && TESTBIT(dgcand.bbFT0Cpf(), bit))
        return;
      if (anaPars.FITvetoes()[3] && TESTBIT(dgcand.bbFDDApf(), bit))
        return;
      if (anaPars.FITvetoes()[4] && TESTBIT(dgcand.bbFDDCpf(), bit))
        return;
    }
    registry.fill(HIST("stat/hSelectionCounter"), kEvFITVeto);
    registry.fill(HIST("stat/occupancy"), dgcand.occupancyInTime());
    registry.fill(HIST("stat/nFwdTracks"), fwdtracks.size());

    // veto on forward (muon arm) tracks
    if (maxFwdTracks >= 0 && fwdtracks.size() > maxFwdTracks) {
      LOGF(debug, "Rejected: %d forward tracks.", fwdtracks.size());
      return;
    }
    registry.fill(HIST("stat/hSelectionCounter"), kEvFwdTrackVeto);

    // event quality and pile-up
    if (!passesEventQuality(dgcand)) {
      return;
    }
    registry.fill(HIST("stat/hSelectionCounter"), kEvQuality);

    // track rejection counter for all PV tracks and PID hypotheses
    const int nHypos = static_cast<int>(anaPars.nCombine());
    for (const auto& track : PVContributors) {
      for (int hypo = 0; hypo < nHypos; hypo++) {
        registry.fill(HIST("stat/hTrackRejection"), kTrkAll, hypo);
        registry.fill(HIST("stat/hTrackRejection"), trackRejection(track, hypo), hypo);
      }
    }

    // find track combinations which are compatible with PID cuts
    auto nIVMs = pidsel.computeIVMs(PVContributors);
    LOGF(debug, "nIVMs; Unlike %d / Like %d", nIVMs[kUnlike], nIVMs[kLike]);
    if (nIVMs[kUnlike] == 0 && nIVMs[kLike] == 0) {
      LOGF(debug, "Rejected 4: no IVMs.");
      return;
    }

    // apply the candidate cuts
    std::array<std::vector<Candidate>, 2> cands = {
      selectCandidates<kUnlike>(pidsel.unlikeIVMs(), PVContributors),
      selectCandidates<kLike>(pidsel.likeIVMs(), PVContributors)};
    LOGF(debug, "good candidates; Unlike %d / Like %d", cands[kUnlike].size(), cands[kLike].size());
    registry.fill(HIST("system/unlike/nIVMs"), cands[kUnlike].size(), 1.);
    registry.fill(HIST("system/like/nIVMs"), cands[kLike].size(), 1.);

    // exclusivity
    const int nPVTracks = PVContributors.size();
    const int nGoodExtraTracks = countGoodExtraTracks(dgtracks);
    std::array<bool, 2> exclusive{};
    for (int s = kUnlike; s <= kLike; s++) {
      exclusive[s] = isExclusive(cands[s].size(), nPVTracks, nGoodExtraTracks);
    }

    // update the candidate steps of the counters
    if (nIVMs[kUnlike] > 0) {
      registry.fill(HIST("stat/hSelectionCounter"), kEvHasCandidate);
      if (!cands[kUnlike].empty()) {
        registry.fill(HIST("stat/hSelectionCounter"), kEvCandidateCuts);
        if (exclusive[kUnlike]) {
          registry.fill(HIST("stat/hSelectionCounter"), kEvExclusive);
        }
      }
    }
    if (nIVMs[kLike] > 0) {
      registry.fill(HIST("stat/hLikeSignCounter"), 0);
      if (!cands[kLike].empty()) {
        registry.fill(HIST("stat/hLikeSignCounter"), 1);
        if (exclusive[kLike]) {
          registry.fill(HIST("stat/hLikeSignCounter"), 2);
        }
      }
    }
    if (!exclusive[kUnlike] && !exclusive[kLike]) {
      LOGF(debug, "Rejected 5: no candidates left for exclusivityMode %d.", static_cast<int>(exclusivityMode));
      return;
    }
    // End of event selections

    // update histogram stat/candCase and stat/nDGperRun
    registry.fill(HIST("stat/candCaseSel"), 0, 1.);
    registry.fill(HIST("stat/candCaseSel"), candCase, 1.);

    // fill FIT histograms after event selections
    fillFITQA<1>(dgcand);
    registry.get<TH1>(HIST("stat/nDGperRun"))->Fill(Form("%d", run), 1);

    // fill the candidate histograms
    EventInfo info;
    info.occupancy = dgcand.occupancyInTime();
    info.noCollInRof = dgcand.trofs();
    if (exclusive[kUnlike]) {
      fillCandidates<kUnlike>(cands[kUnlike], PVContributors, info);
    }
    if (exclusive[kLike]) {
      fillCandidates<kLike>(cands[kLike], PVContributors, info);
    }
  }

  PROCESS_SWITCH(DGCandCEPAnalyzer, processReco, "Analyse reconstructed data", true);

  using UDMcCollisionsFull = aod::UDMcCollisions;
  using UDMcCollisionFull = UDMcCollisionsFull::iterator;
  using UDMcTracksFull = aod::UDMcParticles;

  void processMcTruth(UDMcCollisionFull const& /*mcCollison*/, UDMcTracksFull const& mcParts)
  {

    // which type of event is this
    // 0: MB
    // 1: Pythia diffractive
    // 2: GRANIITTI diffractive
    bool isPythiaDiff = udhelpers::isPythiaCDE(mcParts);
    bool isGraniittiDiff = udhelpers::isGraniittiCDE(mcParts);
    registry.get<TH1>(HIST("mcTruth/collType"))->Fill(0., 1.);
    registry.get<TH1>(HIST("mcTruth/collType"))->Fill(1., (!isPythiaDiff && !isGraniittiDiff) * 1.);
    registry.get<TH1>(HIST("mcTruth/collType"))->Fill(2., isPythiaDiff * 1.);
    registry.get<TH1>(HIST("mcTruth/collType"))->Fill(3., isGraniittiDiff * 1.);

    // compute GRANIITTI event invariant mass
    if (!isGraniittiDiff) {
      return;
    }
    auto ivm = udhelpers::ivmGraniittiCDE(mcParts);

    // update histograms
    registry.get<TH2>(HIST("mcTruth/IVMpt"))->Fill(ivm.M(), ivm.Perp(), 1.);
  }

  PROCESS_SWITCH(DGCandCEPAnalyzer, processMcTruth, "Analyse MC truth", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<DGCandCEPAnalyzer>(cfgc, TaskName{"dgcandcepanalyzer"}),
  };
}
