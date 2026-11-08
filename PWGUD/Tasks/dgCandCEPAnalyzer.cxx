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

#include <TDatabasePDG.h>
#include <TH1.h>
#include <TH2.h>
#include <TLorentzVector.h>
#include <TString.h>
#include <TVector3.h>

#include <Rtypes.h>

#include <algorithm>
#include <bitset>
#include <cstdint>
#include <set>
#include <string>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

struct DGCandCEPAnalyzer {

  // configurables
  Configurable<bool> verbose{"Verbose", false, "Additional printouts"};
  Configurable<bool> exclusiveFlag{"exclusiveFlag", false, "Flag for reco. in exclusive events"};
  Configurable<int> candCaseSel{"CandCase", 0, "0: all Cands, 1: only ColCands,2: only BCCands"};
  Configurable<std::string> goodRunsFile{"goodRunsFile", {}, "json with list of good runs"};

  // ccdb
  Service<o2::ccdb::BasicCCDBManager> ccdb;

  // a pdg object
  TDatabasePDG* pdg = nullptr;

  // analysis cuts
  DGAnaparHolder anaPars = DGAnaparHolder();
  Configurable<DGAnaparHolder> DGPars{"anaPars", {}, "Analysis parameters"};

  ConfigurableAxis IVMAxis{"IVMAxis", {350, 0.0, 3.5}, ""};
  ConfigurableAxis ptAxis{"ptAxis", {250, 0.0, 2.5}, ""};
  ConfigurableAxis pAxis{"pAxis", {1000, 0., 10.}, ""};
  ConfigurableAxis nsTOFAxis{"nsTOFAxis", {100, -100.0, 100.0}, ""};
  ConfigurableAxis nsTPCAxis{"nsTPCAxis", {100, -20.0, 20.0}, ""};
  ConfigurableAxis DcaAxis{"DcaAxis", {100, -0.5, 0.5}, ""};
  ConfigurableAxis etaAxis{"etaAxis", {200, -2.0, 2.0}, ""};
  ConfigurableAxis angleAxis{"angleAxis", {175, -0.2, 3.3}, ""};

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

  using UDCollisionsFull = soa::Join<aod::UDCollisions, aod::UDCollisionsSels>;
  using UDCollisionFull = UDCollisionsFull::iterator;
  using UDTracksFull = soa::Join<aod::UDTracks, aod::UDTracksDCA, aod::UDTracksPID, aod::UDTracksExtra, aod::UDTracksFlags>;
  // using UDTracksFull = soa::Join<aod::UDTracks, aod::UDTracksPID, aod::UDTracksExtra, aod::UDTracksFlags>;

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
    const AxisSpec axisP{pAxis, "p_{TPC Inner.} (GeV/c)"};
    const AxisSpec axisAngle{angleAxis, "(#alpha) (rad)"};

    if (context.mOptions.get<bool>("processReco")) {
      // Event statistics and QA
      auto hSelectionCounter = registry.add<TH1>("stat/hSelectionCounter", "hSelectionCounter;;NEvents", HistType::kTH1I, {{11, 0., 11.}});

      TString SelectionCuts[11] = {
        "NoSelection",
        "BBCollisions",
        "DGClass",
        "PVtracksMatch",
        "NtrackCut",
        "NetChargeCut",
        "PrimTrackWithTOF",
        "FITVeto",
        "Unlike-sign Ev.",
        "like-sign Ev.",
        "Single Cand."};
      // now we can set BinLabel in histogram Registry
      for (int i = 0; i < 11; i++) {
        hSelectionCounter->GetXaxis()->SetBinLabel(i + 1, SelectionCuts[i].Data());
      };

      registry.add("stat/candCaseAll", "Types of all DG candidates", {HistType::kTH1F, {{3, -0.5, 2.5}}});
      registry.add("stat/candCaseSel", "Types of all selectedDG candidates", {HistType::kTH1F, {{5, -0.5, 4.5}}});
      registry.add("stat/nDGperRun", "Number of DG collisions per run", {HistType::kTH1D, {{1, 0, 1}}});
      registry.add("stat/nPVtracks", "Number of PV tracks of analyzed collisions", {HistType::kTH1D, {{51, -0.5, 50.5}}});

      // FIT signals
      registry.add("FIT/QABefore/FT0AAmplitude", "Total amplitude in FT0A", {HistType::kTH1F, {{5000, 0., 5000.}}});
      registry.add("FIT/QABefore/FT0CAmplitude", "Total amplitude in FT0C", {HistType::kTH1F, {{5000, 0., 5000.}}});
      registry.add("FIT/QABefore/FV0AAmplitude", "Total amplitude in FV0A", {HistType::kTH1F, {{5000, 0., 5000.}}});
      registry.add("FIT/QABefore/FDDAAmplitude", "Total amplitude in FDDA", {HistType::kTH1F, {{5000, 0., 5000.}}});
      registry.add("FIT/QABefore/FDDCAmplitude", "Total amplitude in FDDC", {HistType::kTH1F, {{5000, 0., 5000.}}});
      registry.add("FIT/QABefore/BBFV0A", "FV0A signal in neighbouring BCs", {HistType::kTH1F, {{32, -16.5, 15.5}}});
      registry.add("FIT/QABefore/BBFT0A", "FT0A signal in neighbouring BCs", {HistType::kTH1F, {{32, -16.5, 15.5}}});
      registry.add("FIT/QABefore/BBFT0C", "FT0C signal in neighbouring BCs", {HistType::kTH1F, {{32, -16.5, 15.5}}});
      registry.add("FIT/QABefore/BBFDDA", "FDDA signal in neighbouring BCs", {HistType::kTH1F, {{32, -16.5, 15.5}}});
      registry.add("FIT/QABefore/BBFDDC", "FDDC signal in neighbouring BCs", {HistType::kTH1F, {{32, -16.5, 15.5}}});

      registry.add("FIT/QAAfter/FT0AAmplitude", "Total amplitude in FT0A", {HistType::kTH1F, {{5000, 0., 5000.}}});
      registry.add("FIT/QAAfter/FT0CAmplitude", "Total amplitude in FT0C", {HistType::kTH1F, {{5000, 0., 5000.}}});
      registry.add("FIT/QAAfter/FV0AAmplitude", "Total amplitude in FV0A", {HistType::kTH1F, {{5000, 0., 5000.}}});
      registry.add("FIT/QAAfter/FDDAAmplitude", "Total amplitude in FDDA", {HistType::kTH1F, {{5000, 0., 5000.}}});
      registry.add("FIT/QAAfter/FDDCAmplitude", "Total amplitude in FDDC", {HistType::kTH1F, {{5000, 0., 5000.}}});
      registry.add("FIT/QAAfter/BBFV0A", "FV0A signal in neighbouring BCs", {HistType::kTH1F, {{32, -16.5, 15.5}}});
      registry.add("FIT/QAAfter/BBFT0A", "FT0A signal in neighbouring BCs", {HistType::kTH1F, {{32, -16.5, 15.5}}});
      registry.add("FIT/QAAfter/BBFT0C", "FT0C signal in neighbouring BCs", {HistType::kTH1F, {{32, -16.5, 15.5}}});
      registry.add("FIT/QAAfter/BBFDDA", "FDDA signal in neighbouring BCs", {HistType::kTH1F, {{32, -16.5, 15.5}}});
      registry.add("FIT/QAAfter/BBFDDC", "FDDC signal in neighbouring BCs", {HistType::kTH1F, {{32, -16.5, 15.5}}});

      // system summary plots
      registry.add("system/nUnlikeIVMs", "Number of IVMs per DG collision", {HistType::kTH1F, {{36, -0.5, 35.5}}});
      registry.add("system/unlikeIVMptSysDG", "Invariant mass versus system #it{p_{T}} in DG candidates", {HistType::kTH2F, {axisIVM, axispt}});
      registry.add("system/unlikeIVMptTrkDG", "Invariant mass versus track #it{p_{T}} in DG candidates", {HistType::kTH2F, {axisIVM, axispt}});
      registry.add("system/nLikeIVMs", "Number of IVMs per DG collision", {HistType::kTH1F, {{36, -0.5, 35.5}}});
      registry.add("system/likeIVMptSysDG", "Invariant mass versus system #it{p_{T}} in DG candidates", {HistType::kTH2F, {axisIVM, axispt}});
      registry.add("system/likeIVMptTrkDG", "Invariant mass versus track #it{p_{T}} in DG candidates", {HistType::kTH2F, {axisIVM, axispt}});

      // track statistics and QA Unlike sign IVMs
      // tpc nsigma
      registry.add("tracks/unlike/nSigmaTPCPEl", "n#sigma tpc for electrons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTPC}});
      registry.add("tracks/unlike/nSigmaTPCPPi", "n#sigma tpc for pions versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTPC}});
      registry.add("tracks/unlike/nSigmaTPCPMu", "n#sigma tpc for muons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTPC}});
      registry.add("tracks/unlike/nSigmaTPCPKa", "n#sigma tpc for kaons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTPC}});
      registry.add("tracks/unlike/nSigmaTPCPPr", "n#sigma tpc for protons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTPC}});
      // tof nsigma
      registry.add("tracks/unlike/nSigmaTOFPEl", "n#sigma tof for electrons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTOF}});
      registry.add("tracks/unlike/nSigmaTOFPPi", "n#sigma tof for pions versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTOF}});
      registry.add("tracks/unlike/nSigmaTOFPMu", "n#sigma tof for muons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTOF}});
      registry.add("tracks/unlike/nSigmaTOFPKa", "n#sigma tof for kaons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTOF}});
      registry.add("tracks/unlike/nSigmaTOFPPr", "n#sigma tof for protons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTOF}});
      // topo. features
      registry.add("tracks/unlike/trackHits", "track hits in various detectors", {HistType::kTH1F, {{5, -0.5, 4.5}}});
      registry.add("tracks/unlike/dcaXYDG", "dcaxy in dg candidates", {HistType::kTH1F, {axisDcaXY}});
      registry.add("tracks/unlike/dcaZDG", "dcaz in dg candidates", {HistType::kTH1F, {axisDcaZ}});
      registry.add("tracks/unlike/TPCNCl", "number of found tpc clusters", {HistType::kTH1F, {{200, 0., 200.}}});
      registry.add("tracks/unlike/TPCChi2NCl", "tpc chi2 per cluster of tracks", {HistType::kTH1F, {{200, 0., 50.}}});
      registry.add("tracks/unlike/ptTrkdcaXYDG", "dcaxy versus track #it{p_{t}} in dg candidates", {HistType::kTH2F, {axispt, axisDcaXY}});
      registry.add("tracks/unlike/ptTrkdcaZDG", "dcaz versus track #it{p_{t}} in dg candidates", {HistType::kTH2F, {axispt, axisDcaZ}});

      // track statistics and QA Like sign IVMs
      // tpc nsigma
      registry.add("tracks/like/nSigmaTPCPEl", "n#sigma tpc for electrons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTPC}});
      registry.add("tracks/like/nSigmaTPCPPi", "n#sigma tpc for pions versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTPC}});
      registry.add("tracks/like/nSigmaTPCPMu", "n#sigma tpc for muons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTPC}});
      registry.add("tracks/like/nSigmaTPCPKa", "n#sigma tpc for kaons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTPC}});
      registry.add("tracks/like/nSigmaTPCPPr", "n#sigma tpc for protons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTPC}});
      // tof nsigma
      registry.add("tracks/like/nSigmaTOFPEl", "n#sigma tof for electrons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTOF}});
      registry.add("tracks/like/nSigmaTOFPPi", "n#sigma tof for pions versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTOF}});
      registry.add("tracks/like/nSigmaTOFPMu", "n#sigma tof for muons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTOF}});
      registry.add("tracks/like/nSigmaTOFPKa", "n#sigma tof for kaons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTOF}});
      registry.add("tracks/like/nSigmaTOFPPr", "n#sigma tof for protons versus #it{p_{t}}", {HistType::kTH2F, {axispt, axisnsTOF}});
      // topo. features
      registry.add("tracks/like/trackHits", "track hits in various detectors", {HistType::kTH1F, {{5, -0.5, 4.5}}});
      registry.add("tracks/like/dcaXYDG", "dcaxy in dg candidates", {HistType::kTH1F, {axisDcaXY}});
      registry.add("tracks/like/dcaZDG", "dcaz in dg candidates", {HistType::kTH1F, {axisDcaZ}});
      registry.add("tracks/like/TPCNCl", "number of found tpc clusters", {HistType::kTH1F, {{200, 0., 200.}}});
      registry.add("tracks/like/TPCChi2NCl", "tpc chi2 per cluster of tracks", {HistType::kTH1F, {{200, 0., 50.}}});
      registry.add("tracks/like/ptTrkdcaXYDG", "dcaxy versus track #it{p_{t}} in dg candidates", {HistType::kTH2F, {axispt, axisDcaXY}});
      registry.add("tracks/like/ptTrkdcaZDG", "dcaz versus track #it{p_{t}} in dg candidates", {HistType::kTH2F, {axispt, axisDcaZ}});

      // 2 track events
      registry.add("2Prong/unlike/TPCNCl1", "Number of found TPC clusters of track 1", {HistType::kTH1F, {{200, 0., 200.}}});
      registry.add("2Prong/unlike/TPCNCl2", "Number of found TPC clusters of track 2", {HistType::kTH1F, {{200, 0., 200.}}});
      registry.add("2Prong/unlike/TPCChi2NCl1", "TPC chi2 of track 1", {HistType::kTH1F, {{100, 0., 5.}}});
      registry.add("2Prong/unlike/TPCChi2NCl2", "TPC chi2 of track 2", {HistType::kTH1F, {{100, 0., 5.}}});
      registry.add("2Prong/unlike/TPCsignal1", "TPC signal of track 1", {HistType::kTH2F, {axisP, {5000, 0., 500.}}});
      registry.add("2Prong/unlike/TPCsignal2", "TPC signal of track 2", {HistType::kTH2F, {axisP, {5000, 0., 500.}}});
      registry.add("2Prong/unlike/sig1VsSig2TPC", "TPC signals of track 1 versus track 2", {HistType::kTH2F, {{300, 0., 150.}, {300, 0., 150.}}});
      registry.add("2Prong/unlike/TOFsignal1", "TOF signal of track 1", {HistType::kTH2F, {axisP, {2000, -5., 5.}}});
      registry.add("2Prong/unlike/TOFsignal2", "TOF signal of track 2", {HistType::kTH2F, {axisP, {2000, -5., 5.}}});
      registry.add("2Prong/unlike/sig1VsSig2TOF", "TOF signals of track 1 versus track 2", {HistType::kTH2F, {{1000, -5., 5.}, {1000, -5., 5.}}});
      registry.add("2Prong/unlike/eta1Vseta2", "etas of track 1 versus track 2", {HistType::kTH2F, {axisEta, axisEta}});
      registry.add("2Prong/unlike/pt1pt2", "#it{p_{T}} of track 1 versus track 2", {HistType::kTH2F, {axispt, axispt}});
      registry.add("2Prong/unlike/pt1eta1", "#it{p_{T}} versus eta of track 1", {HistType::kTH2F, {axispt, axisEta}});
      registry.add("2Prong/unlike/pt2eta2", "#it{p_{T}} versus eta of track 2", {HistType::kTH2F, {axispt, axisEta}});
      registry.add("2Prong/unlike/Angle", "Angle between both tracks", {HistType::kTH1F, {angleAxis}});
      registry.add("2Prong/unlike/AngleIVM", "Angle versus invariant mass", {HistType::kTH2F, {axisIVM, angleAxis}});
      registry.add("2Prong/unlike/IVMass", "invariant mass", {HistType::kTH1F, {axisIVM}});
      registry.add("2Prong/unlike/pt1IVM", "#it{p_{T}} of track 1 versus invariant mass", {HistType::kTH2F, {axisIVM, axispt}});
      registry.add("2Prong/unlike/pt2IVM", "#it{p_{T}} of track 2 versus invariant mass", {HistType::kTH2F, {axisIVM, axispt}});
      registry.add("2Prong/unlike/eta1IVM", "eta of track 1 versus invariant mass", {HistType::kTH2F, {axisIVM, axisEta}});
      registry.add("2Prong/unlike/eta2IVM", "eta of track 2 versus invariant mass", {HistType::kTH2F, {axisIVM, axisEta}});
      registry.add("2Prong/unlike/chi2NCl1IVM", "TPC chi2 of track 1 versus invariant mass", {HistType::kTH2F, {axisIVM, {100, 0, 5.0}}});
      registry.add("2Prong/unlike/chi2NCl2IVM", "TPC chi2 of track 2 versus invariant mass", {HistType::kTH2F, {axisIVM, {100, 0, 5.0}}});
      registry.add("2Prong/unlike/NCl1IVM", "Number of found TPC clusters of track 1 versus invariant mass", {HistType::kTH2F, {axisIVM, {200, 0, 200.}}});
      registry.add("2Prong/unlike/NCl2IVM", "Number of found TPC clusters of track 2 versus invariant mass", {HistType::kTH2F, {axisIVM, {200, 0, 200.}}});

      // 2 track events
      registry.add("2Prong/like/TPCNCl1", "Number of found TPC clusters of track 1", {HistType::kTH1F, {{200, 0., 200.}}});
      registry.add("2Prong/like/TPCNCl2", "Number of found TPC clusters of track 2", {HistType::kTH1F, {{200, 0., 200.}}});
      registry.add("2Prong/like/TPCChi2NCl1", "TPC chi2 of track 1", {HistType::kTH1F, {{100, 0., 5.}}});
      registry.add("2Prong/like/TPCChi2NCl2", "TPC chi2 of track 2", {HistType::kTH1F, {{100, 0., 5.}}});
      registry.add("2Prong/like/TPCsignal1", "TPC signal of track 1", {HistType::kTH2F, {axisP, {5000, 0., 500.}}});
      registry.add("2Prong/like/TPCsignal2", "TPC signal of track 2", {HistType::kTH2F, {axisP, {5000, 0., 500.}}});
      registry.add("2Prong/like/sig1VsSig2TPC", "TPC signals of track 1 versus track 2", {HistType::kTH2F, {{300, 0., 150.}, {300, 0., 150.}}});
      registry.add("2Prong/like/TOFsignal1", "TOF signal of track 1", {HistType::kTH2F, {axisP, {2000, -5., 5.}}});
      registry.add("2Prong/like/TOFsignal2", "TOF signal of track 2", {HistType::kTH2F, {axisP, {2000, -5., 5.}}});
      registry.add("2Prong/like/sig1VsSig2TOF", "TOF signals of track 1 versus track 2", {HistType::kTH2F, {{1000, -5., 5.}, {1000, -5., 5.}}});
      registry.add("2Prong/like/eta1Vseta2", "etas of track 1 versus track 2", {HistType::kTH2F, {axisEta, axisEta}});
      registry.add("2Prong/like/pt1pt2", "#it{p_{T}} of track 1 versus track 2", {HistType::kTH2F, {axispt, axispt}});
      registry.add("2Prong/like/pt1eta1", "#it{p_{T}} versus eta of track 1", {HistType::kTH2F, {axispt, axisEta}});
      registry.add("2Prong/like/pt2eta2", "#it{p_{T}} versus eta of track 2", {HistType::kTH2F, {axispt, axisEta}});
      registry.add("2Prong/like/Angle", "Angle between both tracks", {HistType::kTH1F, {angleAxis}});
      registry.add("2Prong/like/AngleIVM", "Angle versus invariant mass", {HistType::kTH2F, {axisIVM, angleAxis}});
      registry.add("2Prong/like/IVMass", "invariant mass", {HistType::kTH1F, {axisIVM}});
      registry.add("2Prong/like/pt1IVM", "#it{p_{T}} of track 1 versus invariant mass", {HistType::kTH2F, {axisIVM, axispt}});
      registry.add("2Prong/like/pt2IVM", "#it{p_{T}} of track 2 versus invariant mass", {HistType::kTH2F, {axisIVM, axispt}});
      registry.add("2Prong/like/eta1IVM", "eta of track 1 versus invariant mass", {HistType::kTH2F, {axisIVM, axisEta}});
      registry.add("2Prong/like/eta2IVM", "eta of track 2 versus invariant mass", {HistType::kTH2F, {axisIVM, axisEta}});
      registry.add("2Prong/like/chi2NCl1IVM", "TPC chi2 of track 1 versus invariant mass", {HistType::kTH2F, {axisIVM, {100, 0, 5.0}}});
      registry.add("2Prong/like/chi2NCl2IVM", "TPC chi2 of track 2 versus invariant mass", {HistType::kTH2F, {axisIVM, {100, 0, 5.0}}});
      registry.add("2Prong/like/NCl1IVM", "Number of found TPC clusters of track 1 versus invariant mass", {HistType::kTH2F, {axisIVM, {200, 0, 200.}}});
      registry.add("2Prong/like/NCl2IVM", "Number of found TPC clusters of track 2 versus invariant mass", {HistType::kTH2F, {axisIVM, {200, 0, 200.}}});
    }

    if (context.mOptions.get<bool>("processMcTruth")) {
      registry.add("mcTruth/collType", "Collision type", {HistType::kTH1F, {{4, -0.5, 3.5}}});
      registry.add("mcTruth/IVMpt", "Invariant mass versus p_{T}", {HistType::kTH2F, {axisIVM, axispt}});
    }
  }

  // PV contributors
  Filter PVContributorFilter = aod::udtrack::isPVContributor == true;
  using PVTracks = soa::Filtered<UDTracksFull>;

  void processReco(UDCollisionFull const& dgcand, UDTracksFull const& dgtracks, PVTracks const& PVContributors)
  {
    // count collisions
    registry.fill(HIST("stat/candCaseAll"), 0., 1.);
    registry.fill(HIST("stat/nPVtracks"), dgcand.numContrib(), 1.);
    registry.fill(HIST("stat/hSelectionCounter"), 0);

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

    // fill FIT amplitude histograms
    registry.fill(HIST("FIT/QABefore/FT0AAmplitude"), dgcand.totalFT0AmplitudeA(), 1.);
    registry.fill(HIST("FIT/QABefore/FT0CAmplitude"), dgcand.totalFT0AmplitudeC(), 1.);
    registry.fill(HIST("FIT/QABefore/FV0AAmplitude"), dgcand.totalFV0AmplitudeA(), 1.);
    registry.fill(HIST("FIT/QABefore/FDDAAmplitude"), dgcand.totalFDDAmplitudeA(), 1.);
    registry.fill(HIST("FIT/QABefore/FDDCAmplitude"), dgcand.totalFDDAmplitudeC(), 1.);
    // fill BBFlag histograms
    for (auto bit = 0; bit < 33; bit++) {
      registry.fill(HIST("FIT/QABefore/BBFV0A"), bit - 16, TESTBIT(dgcand.bbFV0Apf(), bit));
      registry.fill(HIST("FIT/QABefore/BBFT0A"), bit - 16, TESTBIT(dgcand.bbFT0Apf(), bit));
      registry.fill(HIST("FIT/QABefore/BBFT0C"), bit - 16, TESTBIT(dgcand.bbFT0Cpf(), bit));
      registry.fill(HIST("FIT/QABefore/BBFDDA"), bit - 16, TESTBIT(dgcand.bbFDDApf(), bit));
      registry.fill(HIST("FIT/QABefore/BBFDDC"), bit - 16, TESTBIT(dgcand.bbFDDCpf(), bit));
    }

    // start of event selections
    // is BB bunch?
    auto bcnum = dgcand.globalBC();
    if (run >= 500000 && bcPatternB[bcnum % o2::constants::lhc::LHCMaxBunches] == 0) {
      LOGF(debug, "bcnum[1] %d is not a BB BC", bcnum % o2::constants::lhc::LHCMaxBunches);
      return;
    }
    registry.fill(HIST("stat/candCaseAll"), 1, 1.);
    registry.fill(HIST("stat/hSelectionCounter"), 1);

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
    registry.fill(HIST("stat/hSelectionCounter"), 2);

    // skip events where the number of PV contributors does not match the stored tracks
    if (dgcand.numContrib() != PVContributors.size()) {
      LOGF(info, "Missmatch of PVContributors %d != %d", dgcand.numContrib(), PVContributors.size());
      return;
    }
    registry.fill(HIST("stat/hSelectionCounter"), 3);

    // check if number of track in event within range
    if (dgcand.numContrib() < anaPars.minNTracks() || dgcand.numContrib() > anaPars.maxNTracks()) {
      LOGF(debug, "Rejected 1: %d not in range [%d, %d].", dgcand.numContrib(), anaPars.minNTracks(), anaPars.maxNTracks());
      return;
    }
    registry.fill(HIST("stat/hSelectionCounter"), 4);

    // skip events with out-of-range net charge
    auto netChargeValues = anaPars.netCharges();
    if (std::find(netChargeValues.begin(), netChargeValues.end(), dgcand.netCharge()) == netChargeValues.end()) {
      LOGF(debug, "Rejected 2: %d not in set.", dgcand.netCharge());
      return;
    }
    registry.fill(HIST("stat/hSelectionCounter"), 5);

    // skip events with out-of-range rgtrwTOF
    auto rtrwTOF = udhelpers::rPVtrwTOF<false>(dgtracks, PVContributors.size());
    auto minRgtrwTOF = candCase != 1 ? 1.0 : anaPars.minRgtrwTOF();
    if (rtrwTOF < minRgtrwTOF) {
      LOGF(debug, "Rejected 3: %f below threshold of %f.", rtrwTOF, minRgtrwTOF);
      return;
    }
    registry.fill(HIST("stat/hSelectionCounter"), 6);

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

    registry.fill(HIST("stat/hSelectionCounter"), 7);

    // find track combinations which are compatible with PID cuts
    auto nIVMs = pidsel.computeIVMs(PVContributors);

    // check if reco. candidates is not empty
    if (nIVMs[0] == 0 && nIVMs[1] == 0) {
      LOGF(debug, "Rejected 4: no IVMs.");
      return;
    }
    LOGF(debug, "nIVMs; Unlike %d / Like %d", nIVMs[0], nIVMs[1]);

    // End of event selections

    if (nIVMs[0] != 0) {
      registry.fill(HIST("stat/hSelectionCounter"), 8);
    }

    if (nIVMs[1] != 0) {
      registry.fill(HIST("stat/hSelectionCounter"), 9);
    }

    if (exclusiveFlag && nIVMs[0] > 1) {
      LOGF(debug, "Rejected 5: %d > 1 Unlike IVM found; process is not exclusive for %d nCombine chosen.", nIVMs[0], anaPars.nCombine());
      return;
    }
    if (nIVMs[0] == 1 && nIVMs[1] == 0) {
      registry.fill(HIST("stat/hSelectionCounter"), 10);
    }
    // update histogram stat/candCase and stat/nDGperRun
    registry.fill(HIST("stat/candCaseSel"), 0, 1.);
    registry.fill(HIST("stat/candCaseSel"), candCase, 1.);

    /*
    // check bcnum
    if (bcnums.find(bcnum) != bcnums.end()) {
      LOGF(debug, "candCase %d bcnum %d allready found! ", candCase, bcnum);
      registry.fill(HIST("stat/candCaseSel"), 4, 1.);
    } else {
      bcnums.insert(bcnum);
    }
    */

    // fill FIT amplitude histograms after event selections
    registry.fill(HIST("FIT/QAAfter/FT0AAmplitude"), dgcand.totalFT0AmplitudeA(), 1.);
    registry.fill(HIST("FIT/QAAfter/FT0CAmplitude"), dgcand.totalFT0AmplitudeC(), 1.);
    registry.fill(HIST("FIT/QAAfter/FV0AAmplitude"), dgcand.totalFV0AmplitudeA(), 1.);
    registry.fill(HIST("FIT/QAAfter/FDDAAmplitude"), dgcand.totalFDDAmplitudeA(), 1.);
    registry.fill(HIST("FIT/QAAfter/FDDCAmplitude"), dgcand.totalFDDAmplitudeC(), 1.);

    // fill BBFlag histograms after event selections
    for (auto bit = 0; bit < 33; bit++) {
      registry.fill(HIST("FIT/QAAfter/BBFV0A"), bit - 16, TESTBIT(dgcand.bbFV0Apf(), bit));
      registry.fill(HIST("FIT/QAAfter/BBFT0A"), bit - 16, TESTBIT(dgcand.bbFT0Apf(), bit));
      registry.fill(HIST("FIT/QAAfter/BBFT0C"), bit - 16, TESTBIT(dgcand.bbFT0Cpf(), bit));
      registry.fill(HIST("FIT/QAAfter/BBFDDA"), bit - 16, TESTBIT(dgcand.bbFDDApf(), bit));
      registry.fill(HIST("FIT/QAAfter/BBFDDC"), bit - 16, TESTBIT(dgcand.bbFDDCpf(), bit));
    }

    registry.get<TH1>(HIST("stat/nDGperRun"))->Fill(Form("%d", run), 1);

    // process unlike-sign candidates
    int goodIVMs = 0;
    for (auto ivm : pidsel.unlikeIVMs()) {
      // cut on pt-system
      if (ivm.Perp() < anaPars.minptsys() || ivm.Perp() > anaPars.maxptsys()) {
        continue;
      }

      // loop over tracks of IVM and fill related histograms
      for (auto ind : ivm.trkinds()) {
        auto track = PVContributors.begin() + ind;
        registry.fill(HIST("system/unlikeIVMptTrkDG"), ivm.M(), track.pt());

        registry.fill(HIST("tracks/unlike/trackHits"), 0., 1.);
        registry.fill(HIST("tracks/unlike/trackHits"), 1., track.hasITS() * 1.);
        registry.fill(HIST("tracks/unlike/trackHits"), 2., track.hasTPC() * 1.);
        registry.fill(HIST("tracks/unlike/trackHits"), 3., track.hasTRD() * 1.);
        registry.fill(HIST("tracks/unlike/trackHits"), 4., track.hasTOF() * 1.);

        registry.fill(HIST("tracks/unlike/dcaXYDG"), track.dcaXY());
        registry.fill(HIST("tracks/unlike/ptTrkdcaXYDG"), track.pt(), track.dcaXY());
        registry.fill(HIST("tracks/unlike/dcaZDG"), track.dcaZ());
        registry.fill(HIST("tracks/unlike/ptTrkdcaZDG"), track.pt(), track.dcaZ());
        registry.fill(HIST("tracks/unlike/TPCNCl"), track.tpcNClsFindable() - track.tpcNClsFindableMinusFound(), 1.);
        registry.fill(HIST("tracks/unlike/TPCChi2NCl"), track.tpcChi2NCl(), 1.);

        // fill nSigma histograms
        registry.fill(HIST("tracks/unlike/nSigmaTPCPEl"), track.pt(), track.tpcNSigmaEl());
        registry.fill(HIST("tracks/unlike/nSigmaTPCPPi"), track.pt(), track.tpcNSigmaPi());
        registry.fill(HIST("tracks/unlike/nSigmaTPCPMu"), track.pt(), track.tpcNSigmaMu());
        registry.fill(HIST("tracks/unlike/nSigmaTPCPKa"), track.pt(), track.tpcNSigmaKa());
        registry.fill(HIST("tracks/unlike/nSigmaTPCPPr"), track.pt(), track.tpcNSigmaPr());

        if (track.hasTOF()) {
          //
          LOGF(debug, "tofNSigmaPi %f", track.tofNSigmaPi());
          registry.fill(HIST("tracks/unlike/nSigmaTOFPEl"), track.pt(), track.tofNSigmaEl());
          registry.fill(HIST("tracks/unlike/nSigmaTOFPPi"), track.pt(), track.tofNSigmaPi());
          registry.fill(HIST("tracks/unlike/nSigmaTOFPMu"), track.pt(), track.tofNSigmaMu());
          registry.fill(HIST("tracks/unlike/nSigmaTOFPKa"), track.pt(), track.tofNSigmaKa());
          registry.fill(HIST("tracks/unlike/nSigmaTOFPPr"), track.pt(), track.tofNSigmaPr());
        }
      }

      // applicable to 2-track events - cut on angle between two tracks
      if (anaPars.nCombine() == 2) {

        auto ind1 = ivm.trkinds()[0];
        auto trk1 = PVContributors.begin() + ind1;
        auto v1 = TVector3(trk1.px(), trk1.py(), trk1.pz());

        auto ind2 = ivm.trkinds()[1];
        auto trk2 = PVContributors.begin() + ind2;
        auto v2 = TVector3(trk2.px(), trk2.py(), trk2.pz());

        // start of cut selection in reco. system
        // cut on angle
        auto angle = v1.Angle(v2);
        LOGF(debug, "angle %f (%f / %f)", angle, anaPars.minAlpha(), anaPars.maxAlpha());
        if (angle < anaPars.minAlpha() || angle > anaPars.maxAlpha()) {
          continue;
        }
        // fill histograms
        fillTwoProngHists(ivm, PVContributors, pidsel, true);
      }
      goodIVMs++;
      // update system/IVMptSysDG
      registry.fill(HIST("system/unlikeIVMptSysDG"), ivm.M(), ivm.Perp());
    }
    LOGF(debug, "goodIVMs %d", goodIVMs);
    registry.fill(HIST("system/nUnlikeIVMs"), goodIVMs, 1.);

    // process the like sign combinations
    goodIVMs = 0;
    for (auto ivm : pidsel.likeIVMs()) {
      // cut on pt-system
      if (ivm.Perp() < anaPars.minptsys() || ivm.Perp() > anaPars.maxptsys()) {
        continue;
      }

      // loop over tracks of IVM and fill related histograms
      for (auto ind : ivm.trkinds()) {
        auto track = PVContributors.begin() + ind;
        registry.fill(HIST("system/likeIVMptTrkDG"), ivm.M(), track.pt());

        registry.fill(HIST("tracks/like/trackHits"), 0., 1.);
        registry.fill(HIST("tracks/like/trackHits"), 1., track.hasITS() * 1.);
        registry.fill(HIST("tracks/like/trackHits"), 2., track.hasTPC() * 1.);
        registry.fill(HIST("tracks/like/trackHits"), 3., track.hasTRD() * 1.);
        registry.fill(HIST("tracks/like/trackHits"), 4., track.hasTOF() * 1.);

        registry.fill(HIST("tracks/like/dcaXYDG"), track.dcaXY());
        registry.fill(HIST("tracks/like/ptTrkdcaXYDG"), track.pt(), track.dcaXY());
        registry.fill(HIST("tracks/like/dcaZDG"), track.dcaZ());
        registry.fill(HIST("tracks/like/ptTrkdcaZDG"), track.pt(), track.dcaZ());
        registry.fill(HIST("tracks/like/TPCNCl"), track.tpcNClsFindable() - track.tpcNClsFindableMinusFound(), 1.);
        registry.fill(HIST("tracks/like/TPCChi2NCl"), track.tpcChi2NCl(), 1.);

        // fill nSigma histograms
        registry.fill(HIST("tracks/like/nSigmaTPCPEl"), track.pt(), track.tpcNSigmaEl());
        registry.fill(HIST("tracks/like/nSigmaTPCPPi"), track.pt(), track.tpcNSigmaPi());
        registry.fill(HIST("tracks/like/nSigmaTPCPMu"), track.pt(), track.tpcNSigmaMu());
        registry.fill(HIST("tracks/like/nSigmaTPCPKa"), track.pt(), track.tpcNSigmaKa());
        registry.fill(HIST("tracks/like/nSigmaTPCPPr"), track.pt(), track.tpcNSigmaPr());

        if (track.hasTOF()) {
          //
          LOGF(debug, "tofNSigmaPi %f", track.tofNSigmaPi());
          registry.fill(HIST("tracks/like/nSigmaTOFPEl"), track.pt(), track.tofNSigmaEl());
          registry.fill(HIST("tracks/like/nSigmaTOFPPi"), track.pt(), track.tofNSigmaPi());
          registry.fill(HIST("tracks/like/nSigmaTOFPMu"), track.pt(), track.tofNSigmaMu());
          registry.fill(HIST("tracks/like/nSigmaTOFPKa"), track.pt(), track.tofNSigmaKa());
          registry.fill(HIST("tracks/like/nSigmaTOFPPr"), track.pt(), track.tofNSigmaPr());
        }
      }

      // applicable to 2-track events - cut on angle between two tracks
      if (anaPars.nCombine() == 2) {

        auto ind1 = ivm.trkinds()[0];
        auto trk1 = PVContributors.begin() + ind1;
        auto v1 = TVector3(trk1.px(), trk1.py(), trk1.pz());

        auto ind2 = ivm.trkinds()[1];
        auto trk2 = PVContributors.begin() + ind2;
        auto v2 = TVector3(trk2.px(), trk2.py(), trk2.pz());

        // cut on angle
        auto angle = v1.Angle(v2);
        LOGF(debug, "angle %f (%f / %f)", angle, anaPars.minAlpha(), anaPars.maxAlpha());
        if (angle < anaPars.minAlpha() || angle > anaPars.maxAlpha()) {
          continue;
        }
        // fill histograms
        fillTwoProngHists(ivm, PVContributors, pidsel, false);
      }
      goodIVMs++;

      // update system/IVMptSysDG
      registry.fill(HIST("system/likeIVMptSysDG"), ivm.M(), ivm.Perp());
    }
    registry.fill(HIST("system/nLikeIVMs"), goodIVMs, 1.);
  }

  // a function to fill 2Prong histograms
  template <typename TTrack>
  void fillTwoProngHists(DGParticle ivm, TTrack const& dgtracks, DGPIDSelector pidsel, bool UnlikeSign)
  {
    // process only events with 2 tracks
    if (ivm.trkinds().size() != 2) {
      return;
    }

    auto trk1 = dgtracks.begin() + ivm.trkinds()[0];
    auto m1 = particleMass(pdg, pidsel.getAnaPars().PIDs()[0]);
    TLorentzVector v1;
    v1.SetXYZM(trk1.px(), trk1.py(), trk1.pz(), m1);
    auto gv1 = TVector3(trk1.px(), trk1.py(), trk1.pz());
    auto signalTPC1 = trk1.tpcSignal();
    auto signalTOF1 = trk1.tofSignal() / 1.E4;

    auto trk2 = dgtracks.begin() + ivm.trkinds()[1];
    auto m2 = particleMass(pdg, pidsel.getAnaPars().PIDs()[1]);
    TLorentzVector v2;
    v2.SetXYZM(trk2.px(), trk2.py(), trk2.pz(), m2);
    auto gv2 = TVector3(trk2.px(), trk2.py(), trk2.pz());
    auto signalTPC2 = trk2.tpcSignal();
    auto signalTOF2 = trk2.tofSignal() / 1.E4;

    auto angle = gv1.Angle(gv2);

    LOGF(debug, "TOF signals %f %f", signalTOF1, signalTOF2);

    // update 2Prong histograms

    if (UnlikeSign) {
      // two-prong daughter track angle
      registry.fill(HIST("2Prong/unlike/Angle"), angle, 1.);
      registry.fill(HIST("2Prong/unlike/AngleIVM"), ivm.M(), angle, 1.);
      registry.fill(HIST("2Prong/unlike/IVMass"), ivm.M(), 1.);
      // daughter track features
      registry.fill(HIST("2Prong/unlike/TPCChi2NCl1"), trk1.tpcChi2NCl(), 1.);
      registry.fill(HIST("2Prong/unlike/TPCChi2NCl2"), trk2.tpcChi2NCl(), 1.);
      registry.fill(HIST("2Prong/unlike/pt1eta1"), trk1.pt(), v1.Eta(), 1.);
      registry.fill(HIST("2Prong/unlike/pt2eta2"), trk2.pt(), v2.Eta(), 1.);
      // daughter track 1 v daughter track 2
      registry.fill(HIST("2Prong/unlike/pt1pt2"), trk1.pt(), trk2.pt(), 1.);
      registry.fill(HIST("2Prong/unlike/eta1Vseta2"), v1.Eta(), v2.Eta());
      // daughter track features invariant mass
      registry.fill(HIST("2Prong/unlike/pt1IVM"), ivm.M(), trk1.pt(), 1.);
      registry.fill(HIST("2Prong/unlike/pt2IVM"), ivm.M(), trk2.pt(), 1.);
      registry.fill(HIST("2Prong/unlike/eta1IVM"), ivm.M(), v1.Eta(), 1.);
      registry.fill(HIST("2Prong/unlike/eta2IVM"), ivm.M(), v2.Eta(), 1.);
      registry.fill(HIST("2Prong/unlike/chi2NCl1IVM"), ivm.M(), trk1.tpcChi2NCl(), 1.);
      registry.fill(HIST("2Prong/unlike/chi2NCl2IVM"), ivm.M(), trk2.tpcChi2NCl(), 1.);
      // daughter track # TPC Clusters
      auto nTPCCL = trk1.tpcNClsFindable() - trk1.tpcNClsFindableMinusFound();
      registry.fill(HIST("2Prong/unlike/TPCNCl1"), nTPCCL, 1.);
      registry.fill(HIST("2Prong/unlike/NCl1IVM"), ivm.M(), nTPCCL, 1.);
      nTPCCL = trk2.tpcNClsFindable() - trk2.tpcNClsFindableMinusFound();
      registry.fill(HIST("2Prong/unlike/TPCNCl2"), nTPCCL, 1.);
      registry.fill(HIST("2Prong/unlike/NCl2IVM"), ivm.M(), nTPCCL, 1.);
      // daughter track TPC features
      registry.fill(HIST("2Prong/unlike/TPCsignal1"), trk1.tpcInnerParam(), signalTPC1);
      registry.fill(HIST("2Prong/unlike/TPCsignal2"), trk2.tpcInnerParam(), signalTPC2);
      registry.fill(HIST("2Prong/unlike/sig1VsSig2TPC"), signalTPC1, signalTPC2);
      // daughter track TOF features - if defined
      if (trk1.hasTOF()) {
        registry.fill(HIST("2Prong/unlike/TOFsignal1"), v1.P(), signalTOF1);
      }
      if (trk2.hasTOF()) {
        registry.fill(HIST("2Prong/unlike/TOFsignal2"), v2.P(), signalTOF2);
      }
      if (trk1.hasTOF() && trk2.hasTOF()) {
        registry.fill(HIST("2Prong/unlike/sig1VsSig2TOF"), signalTOF1, signalTOF2);
      }
    } else {
      // two-prong daughter track angle
      registry.fill(HIST("2Prong/like/Angle"), angle, 1.);
      registry.fill(HIST("2Prong/like/AngleIVM"), ivm.M(), angle, 1.);
      registry.fill(HIST("2Prong/like/IVMass"), ivm.M(), 1.);

      // daughter track features
      registry.fill(HIST("2Prong/like/TPCChi2NCl1"), trk1.tpcChi2NCl(), 1.);
      registry.fill(HIST("2Prong/like/TPCChi2NCl2"), trk2.tpcChi2NCl(), 1.);
      registry.fill(HIST("2Prong/like/pt1eta1"), trk1.pt(), v1.Eta(), 1.);
      registry.fill(HIST("2Prong/like/pt2eta2"), trk2.pt(), v2.Eta(), 1.);
      // daughter track 1 v daughter track 2
      registry.fill(HIST("2Prong/like/pt1pt2"), trk1.pt(), trk2.pt(), 1.);
      registry.fill(HIST("2Prong/like/eta1Vseta2"), v1.Eta(), v2.Eta());
      // daughter track features v invariant mass
      registry.fill(HIST("2Prong/like/pt1IVM"), ivm.M(), trk1.pt(), 1.);
      registry.fill(HIST("2Prong/like/pt2IVM"), ivm.M(), trk2.pt(), 1.);
      registry.fill(HIST("2Prong/like/eta1IVM"), ivm.M(), v1.Eta(), 1.);
      registry.fill(HIST("2Prong/like/eta2IVM"), ivm.M(), v2.Eta(), 1.);
      registry.fill(HIST("2Prong/like/chi2NCl1IVM"), ivm.M(), trk1.tpcChi2NCl(), 1.);
      registry.fill(HIST("2Prong/like/chi2NCl2IVM"), ivm.M(), trk2.tpcChi2NCl(), 1.);
      // daughter track # TPC Clusters
      auto nTPCCL = trk1.tpcNClsFindable() - trk1.tpcNClsFindableMinusFound();
      registry.fill(HIST("2Prong/like/TPCNCl1"), nTPCCL, 1.);
      registry.fill(HIST("2Prong/like/NCl1IVM"), ivm.M(), nTPCCL, 1.);
      nTPCCL = trk2.tpcNClsFindable() - trk2.tpcNClsFindableMinusFound();
      registry.fill(HIST("2Prong/like/TPCNCl2"), nTPCCL, 1.);
      registry.fill(HIST("2Prong/like/NCl2IVM"), ivm.M(), nTPCCL, 1.);
      // daughter track TPC features
      registry.fill(HIST("2Prong/like/TPCsignal1"), trk1.tpcInnerParam(), signalTPC1);
      registry.fill(HIST("2Prong/like/TPCsignal2"), trk2.tpcInnerParam(), signalTPC2);
      registry.fill(HIST("2Prong/like/sig1VsSig2TPC"), signalTPC1, signalTPC2);
      // daughter track TOF features - if defined
      if (trk1.hasTOF()) {
        registry.fill(HIST("2Prong/like/TOFsignal1"), v1.P(), signalTOF1);
      }
      if (trk2.hasTOF()) {
        registry.fill(HIST("2Prong/like/TOFsignal2"), v2.P(), signalTOF2);
      }
      if (trk1.hasTOF() && trk2.hasTOF()) {
        registry.fill(HIST("2Prong/like/sig1VsSig2TOF"), signalTOF1, signalTOF2);
      }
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
