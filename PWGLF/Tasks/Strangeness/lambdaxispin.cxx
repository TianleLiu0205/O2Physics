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

/// \file lambdaxispin.cxx
/// \brief Strange-derived Lambda spin analysis. Adapted from TianleLiu0205/O2Physics 2c18b437 (kaon_mass).
///
/// Original reader author: sourav.kundu@cern.ch
/// Derived-data adaptation: 2026-12-30. Validation and analysis modes are distinct.

#include "PWGLF/DataModel/LFStrangenessPIDTables.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"
#include <TH2.h>
#include <Math/GenVector/PtEtaPhiM4D.h>
#include <tuple>
#include <Math/GenVector/PxPyPzM4D.h>

#include "Common/Core/RecoDecay.h"

#include <CCDB/BasicCCDBManager.h>
#include <CCDB/CcdbApi.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoAHelpers.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/EndOfStreamContext.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <Math/GenVector/Boost.h>
#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TH3.h>
#include <TMath.h>
#include <TVector3.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath> // for std::abs
#include <cstddef>
#include <cstdint>
#include <deque>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
// kaon_mass 2c18b437 lacks the two event-table versions written by the
// 20261230 production. These declarations are local to this executable.
// Do not change the old aliases used by the other tasks.
namespace o2::aod
{
namespace xispincol
{
DECLARE_SOA_COLUMN(CentFT0MOuterA, centFT0MOuterA, float);
}
DECLARE_SOA_TABLE_VERSIONED(StraCents_003, "AOD", "STRACENTS", 3,
                            cent::CentFT0M, xispincol::CentFT0MOuterA, cent::CentFT0A, cent::CentFT0C,
                            cent::CentFV0A, cent::CentFT0CVariant1, cent::CentFT0CVariant2,
                            cent::CentMFT, cent::CentNGlobal, cent::CentNTPV);
DECLARE_SOA_TABLE_VERSIONED(StraEvSels_006, "AOD", "STRAEVSELS", 6,
                            evsel::Sel8, evsel::Selection, mult::MultFT0A, mult::MultFT0C, mult::MultFV0A,
                            mult::MultFDDA, mult::MultFDDC, mult::MultNTracksPVeta1,
                            mult::MultPVTotalContributors, mult::MultNTracksGlobal, collision::Flags, evsel::Alias, evsel::Rct);
} // namespace o2::aod
using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::soa;

static inline double getKStar(
  const ROOT::Math::PtEtaPhiMVector& p1,
  const ROOT::Math::PtEtaPhiMVector& p2)
{
  const auto pair = p1 + p2;

  ROOT::Math::Boost boostToPairCM(pair.BoostToCM());
  const auto p1CM = boostToPairCM(p1);

  return std::sqrt(
    p1CM.Px() * p1CM.Px() +
    p1CM.Py() * p1CM.Py() +
    p1CM.Pz() * p1CM.Pz());
}

struct PionKin {
  double pt, eta, phi;
};

static inline PionKin getPionKinematics(
  double lambdaPt, double lambdaEta, double lambdaPhi,
  double protonPt, double protonEta, double protonPhi)
{
  // const double mP = o2::constants::physics::MassProton;

  // Λ momentum energy
  const double pxL = lambdaPt * std::cos(lambdaPhi);
  const double pyL = lambdaPt * std::sin(lambdaPhi);
  const double pzL = lambdaPt * std::sinh(lambdaEta);
  // const double EL  = std::sqrt(pxL*pxL + pyL*pyL + pzL*pzL + lambdaMass*lambdaMass);

  // proton momentum and energy
  const double pxP = protonPt * std::cos(protonPhi);
  const double pyP = protonPt * std::sin(protonPhi);
  const double pzP = protonPt * std::sinh(protonEta);
  // const double EP  = std::sqrt(pxP*pxP + pyP*pyP + pzP*pzP + mP*mP);

  // π momentum and energy
  const double pxPi = pxL - pxP;
  const double pyPi = pyL - pyP;
  const double pzPi = pzL - pzP;

  PionKin out{};
  out.pt = std::sqrt(pxPi * pxPi + pyPi * pyPi);

  if (out.pt < 1e-6) {
    out.eta = 0.0;
    out.phi = 0.0;
    return out;
  }
  out.eta = std::asinh(pzPi / out.pt);
  out.phi = std::atan2(pyPi, pxPi);
  return out;
}

// Optional fixed-leg correction pointers kept outside the task struct.
static TH3D* gFixedLLRep1 = nullptr;
static TH3D* gFixedULRep1 = nullptr;
static TH3D* gFixedALALRep1 = nullptr;

static TH3D* gFixedLLRep2 = nullptr;
static TH3D* gFixedULRep2 = nullptr;
static TH3D* gFixedALALRep2 = nullptr;

struct lambdaxispin {
  // BinningType colBinning;
  struct : ConfigurableGroup {
    Configurable<std::string> cfgURL{"cfgURL", "http://alice-ccdb.cern.ch", "Address of the CCDB to browse"};
    Configurable<int64_t> nolaterthan{"ccdb-no-later-than", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(), "Latest acceptable timestamp of creation for the object"};
    Configurable<bool> useFixedWeight{"useFixedWeight", false, "Use additional fixed-leg correction with useweight"};
    Configurable<std::vector<std::string>> ConfWeightPaths{
      "ConfWeightPaths",
      std::vector<std::string>{},
      "Replaced-leg CCDB paths in order: REP_LL_leg1,REP_UL_leg1,REP_ALAL_leg1,REP_LL_leg2,REP_UL_leg2,REP_ALAL_leg2"};
    Configurable<std::vector<std::string>> ConfFixedWeightPaths{
      "ConfFixedWeightPaths",
      std::vector<std::string>{},
      "Fixed-leg CCDB paths in order: FIX_LL_forRepLeg1,FIX_UL_forRepLeg1,FIX_ALAL_forRepLeg1,FIX_LL_forRepLeg2,FIX_UL_forRepLeg2,FIX_ALAL_forRepLeg2"};
  } cfgCcdbParam;

  struct : ConfigurableGroup {
    ConfigurableAxis cfgMixRadiusBins{"cfgMixRadiusBins", {VARIABLE_WIDTH, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 33.0}, "Radius bins for V6 radius buffer"};
  } cfgMixRadiusParam;

  // Enable access to the CCDB for the offset and correction constants and save them in dedicated variables.
  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  o2::ccdb::CcdbApi ccdbApi;
  TH3D* hweight1 = nullptr;
  TH3D* hweight2 = nullptr;
  TH3D* hweight3 = nullptr;
  TH3D* hweight4 = nullptr;

  TH3D* hweight12 = nullptr;
  TH3D* hweight22 = nullptr;
  TH3D* hweight32 = nullptr;
  TH3D* hweight42 = nullptr;

  // ---------- NUA single-particle weights in (phi, eta) ----------
  TH2D* hNUALambda = nullptr;
  TH2D* hNUAAntiLambda = nullptr;

  Configurable<bool> useNUA{"useNUA", false, "Apply single-candidate NUA weight in (phi,eta)"};
  Configurable<std::string> ConfNUAPathLambda{"ConfNUAPathLambda", "", "CCDB path for Lambda NUA TH2D(phi,eta)"};
  Configurable<std::string> ConfNUAPathAntiLambda{"ConfNUAPathAntiLambda", "", "CCDB path for AntiLambda NUA TH2D(phi,eta)"};

  // Mixing selection and binning
  Configurable<std::vector<float>> massMixEdges{"massMixEdges", {1.09f, 1.108f, 1.122f, 1.14f}, "Mass-mixing region edges: [SB low | signal | SB high]"};
  Configurable<int> cfgMixLegMode{"cfgMixLegMode", 0, "0=replace leg-1 only, 1=replace leg-2 only, 2=do both one-leg replacements"};
  Configurable<int> cfgV5MassBins{"cfgV5MassBins", 5, "Number of fixed mass bins for V5 mixing"};
  Configurable<int> cfgV5NeighborPt{"cfgV5NeighborPt", 0, "v5: neighbor bins in pT (use symmetric ±N, edge-safe)"};
  Configurable<int> cfgV5NeighborEta{"cfgV5NeighborEta", 0, "v5: neighbor bins in eta (use symmetric ±N, edge-safe)"};
  Configurable<int> cfgV5NeighborPhi{"cfgV5NeighborPhi", 0, "v5: neighbor bins in phi (use symmetric ±N, periodic wrap)"};
  Configurable<int> cfgV5MaxMatches{"cfgV5MaxMatches", 50, "v5: max ME replacements per SE pair (after all cuts)"};
  Configurable<uint64_t> cfgMixSeed{"cfgMixSeed", 0xdecafbadULL, "RNG seed for downsampling matches (deterministic)"};
  Configurable<bool> cfgV6CarryUnmatched{"cfgV6CarryUnmatched", false, "Carry data and MC V6 replacement branches with zero matches to later data frames"};
  Configurable<int> cfgV6MaxPendingBranches{"cfgV6MaxPendingBranches", 0, "Maximum retained V6 branches per data or MC buffer; <=0 means unlimited"};
  Configurable<int> cfgV6MaxPendingAge{"cfgV6MaxPendingAge", 0, "Maximum later data frames searched by a retained V6 branch; <=0 means unlimited"};
  Configurable<bool> cfgV6LogPending{"cfgV6LogPending", false, "Print one V6 pending-branch summary per data frame"};

  // Event and candidate mixing cuts
  Configurable<float> centMin{"centMin", 0, "Minimum Centrality"};
  Configurable<float> centMax{"centMax", 80, "Maximum Centrality"};
  Configurable<int> nEvtMixing{"nEvtMixing", 10, "Number of events to mix"};
  ConfigurableAxis CfgVtxBins{"CfgVtxBins", {VARIABLE_WIDTH, -10, -8, -6, -4, -2, 0, 2, 4, 6, 8, 10}, "Mixing bins - z-vertex"};
  ConfigurableAxis CfgMultBins{"CfgMultBins", {VARIABLE_WIDTH, 0, 110}, "Mixing bins - centrality"};
  Configurable<float> etaMix{"etaMix", 0.1, "Eta cut on event mixing"};
  Configurable<float> ptMix{"ptMix", 0.1, "Pt cut on event mixing"};
  Configurable<float> phiMix{"phiMix", 0.1, "Phi cut on event mixing"};
  Configurable<float> massMix{"massMix", 0.0028, "Masscut on event mixing"};
  Configurable<bool> userapidity{"userapidity", 1, "Use Rapidity for mixing"};

  // Lambda selection ////////////
  Configurable<unsigned> harmonic{"harmonic", 1, "Harmonic phi"};
  Configurable<unsigned> harmonicDphi{"harmonicDphi", 1, "Harmonic delta phi"};
  Configurable<bool> useweight{"useweight", 0, "Use weight"};
  Configurable<bool> usePDGM{"usePDGM", 1, "Use PDG mass"};
  Configurable<bool> useAdditionalHisto{"useAdditionalHisto", 0, "Backward-compatible switch for extra Rap/Phi/PairMass THnSparse"};

  // Output-control switches.  Keep the final mass-mass-costheta sparse on by default,
  // but allow heavy QA/additional sparses to be disabled in production.

  struct : ConfigurableGroup {
    Configurable<bool> fillBasicQAHistos{"fillBasicQAHistos", true, "Fill light QA histograms: pT-y, phi-eta, centrality, dphi, pt/eta vs cent"};
    Configurable<bool> fillReplacementQAHistos{"fillReplacementQAHistos", true, "Fill raw TGT/REP single-candidate replacement QA maps"};
    Configurable<bool> fillFixedLegQAHistos{"fillFixedLegQAHistos", false, "Fill fixed-leg TGT/SUC QA maps"};
    Configurable<bool> fillWeightQAHistos{"fillWeightQAHistos", true, "Fill weighted/final-weighted REP/FIX QA maps"};
    Configurable<bool> fillAnalysisSparses{"fillAnalysisSparses", false, "Fill extra deltaR/deltaRap/deltaPhi Analysis THnSparse objects"};
    Configurable<bool> fillAdditionalSparses{"fillAdditionalSparses", false, "Fill extra rapidity/dphi/pair-mass THnSparse objects"};
    Configurable<bool> checkDoubleStatus{"checkDoubleStatus", 0, "Check Double status"};

    Configurable<bool> fillkStarSparses{"fillkStarSparses", true, "Fill extra deltaR/deltaRap/deltaPhi kStar THnSparse objects"};

  } fillHistConfig;

  Configurable<float> ptMin{"ptMin", 0.5, "V0 Pt minimum"};
  Configurable<float> ptMax{"ptMax", 3.0, "V0 Pt maximum"};
  Configurable<float> MassMin{"MassMin", 1.09, "V0 Mass minimum"};
  Configurable<float> MassMax{"MassMax", 1.14, "V0 Mass maximum"};

  Configurable<float> rapidity{"rapidity", 0.5, "Rapidity cut on lambda"};
  Configurable<float> v0eta{"v0eta", 0.8, "Eta cut on lambda"};

  struct : ConfigurableGroup {
    std::string prefix = "v0Configuration";
    Configurable<float> cosPA{"cosPA", 0.995, "Cosine Pointing Angle"};
    Configurable<float> radiusMin{"radiusMin", 3, "Minimum V0 radius"};
    Configurable<float> radiusMax{"radiusMax", 30, "Maximum V0 radius"};
    Configurable<float> dcaProton{"dcaProton", 0.1, "DCA Proton"};
    Configurable<float> dcaPion{"dcaPion", 0.2, "DCA Pion"};
    Configurable<float> dcaDaughters{"dcaDaughters", 1.0, "DCA between daughters"};
    Configurable<float> dcaV0ToPV{"dcaV0ToPV", 1.2, "DCA V0 to PV cut on lambda"};
    Configurable<float> v0etaMixBuffer{"v0etaMixBuffer", 0.5, "Eta cut on mix event buffer"};

    Configurable<bool> useK0sRejection{"useK0sRejection", false, "Apply K0s competing mass rejection"};
    Configurable<float> confK0sMassWindow{"confK0sMassWindow", 0.01f, "K0s competing mass rejection window (GeV/c^2)"};

    Configurable<bool> useTPCPID{"useTPCPID", true, "Apply daughter TPC PID selection"};
    Configurable<float> protonTPCNSigmaMax{"protonTPCNSigmaMax", 4.f, "Maximum absolute TPC nsigma for proton-like daughter"};
    Configurable<float> pionTPCNSigmaMax{"pionTPCNSigmaMax", 4.f, "Maximum absolute TPC nsigma for pion-like daughter"};

    Configurable<bool> useCrossedRowsCut{"useCrossedRowsCut", true, "Apply daughter TPC crossed rows cut"};
    Configurable<int> minTpcNClsCrossedRows{"minTpcNClsCrossedRows", 70, "Minimum daughter TPC crossed rows"};
    Configurable<bool> useCtauCut{"useCtauCut", true, "Apply reconstructed Lambda ctau cut"};
    Configurable<float> maxCtau{"maxCtau", 30.f, "Maximum reconstructed Lambda ctau (cm)"};

  } v0Configurations;

  // Event Mixing
  Configurable<int> cosDef{"cosDef", 1, "Defination of cos"};

  ConfigurableAxis ax_dphi_h{"ax_dphi_h", {VARIABLE_WIDTH, 0.0, 2.0 * TMath::Pi()}, "Δφ_h"};
  ConfigurableAxis ax_deta{"ax_deta", {VARIABLE_WIDTH, -1.0, 1.0}, "Δη"};
  ConfigurableAxis ax_ptpair{"ax_ptpair", {VARIABLE_WIDTH, 0.0, 10.0}, "p_{T,pair} (GeV/c)"};

  // THnsparse bining
  ConfigurableAxis configThnAxisInvMass{"configThnAxisInvMass", {50, 1.09, 1.14}, "#it{M} (GeV/#it{c}^{2})"};
  ConfigurableAxis configThnAxisR{"configThnAxisR", {VARIABLE_WIDTH, 0., 0.5, 1.2, 2., 3.1, 4., 8.}, "#it{R}"};
  ConfigurableAxis configThnAxisPt{"configThnAxisPt", {40, 0.5, 4.5}, "#it{R}"};
  ConfigurableAxis configThnAxisRap{"configThnAxisRap", {16, -0.8, 0.8}, "#it{R}"};
  ConfigurableAxis configThnAxisPol{"configThnAxisPol", {20, -1.0, 1.0}, "cos#it{#theta *}"};
  ConfigurableAxis configThnAxisCentrality{"configThnAxisCentrality", {VARIABLE_WIDTH, 0.0, 80.0}, "Centrality"};
  ConfigurableAxis configThnAxisRapidity{"configThnAxisRapidity", {VARIABLE_WIDTH, 0.0, 1.0}, "Rapidity"};
  ConfigurableAxis configThnAxisPairMass{"configThnAxisPairMass", {VARIABLE_WIDTH, 2.0, 3.0}, "PairMass"};
  ConfigurableAxis configThnAxisPhi{"configThnAxisPhi", {VARIABLE_WIDTH, 0.0, 2.0 * TMath::Pi()}, "Phi"};

  ConfigurableAxis configThnAxisDeltaPhi{"configThnAxisDeltaPhi", {VARIABLE_WIDTH, 0.0, TMath::Pi() / 6, 2.0 * TMath::Pi() / 6, 3.0 * TMath::Pi() / 6, 4.0 * TMath::Pi() / 6, 5.0 * TMath::Pi() / 6, TMath::Pi()}, "Delta Phi"};
  ConfigurableAxis configThnAxisDeltaR{"configThnAxisDeltaR", {VARIABLE_WIDTH, 0.0, 0.5, 1.2, 2.0, 3.1, 4.0}, "Delta R"};
  ConfigurableAxis configThnAxisDeltaRnew{"configThnAxisDeltaRnew", {VARIABLE_WIDTH, 0.0, 0.4, 0.8, 1.2, 1.8, 2.4, 3.1}, "Delta R"};
  ConfigurableAxis configThnAxisDeltaRap{"configThnAxisDeltaRap", {VARIABLE_WIDTH, 0.0, 0.2, 0.5, 1.0, 1.6}, "Delta Rap"};

  ConfigurableAxis configThnAxisKStar{"configThnAxisKStar", {VARIABLE_WIDTH, 0.0, 0.1, 0.2, 1.0}, "#it{k}^{*} (GeV/#it{c})"};

  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};

  using Events = soa::Join<aod::StraCollisions, aod::StraCents_003, aod::StraEvSels_006, aod::StraStamps_001>;
  using V0Input = soa::Join<aod::V0CollRefs, aod::V0CoresBase, aod::V0Extras>;
  using XiInput = soa::Join<aod::CascCollRefs, aod::StoredCascCores, aod::CascExtras, aod::CascBBs>;
  using Daughters = soa::Join<aod::DauTrackExtras_003, aod::DauTrackTPCPIDs_001>;
  using BinningType = ColumnBinningPolicy<aod::collision::PosZ, aod::cent::CentFT0M>;
  BinningType colBinning{{CfgVtxBins, CfgMultBins}, true};
  Configurable<int> xiMode{"xiMode", 1, "0 inclusive V0 x V0, 1 V0 x Xi daughter, 2 Xi daughter x Xi daughter"};
  Configurable<bool> xiVetoTagged{"xiVetoTagged", true, "Veto signal-tagged ordinary V0 in mode 1"};
  Configurable<bool> xiMix{"xiMix", true, "Enable V6 replacement mixing"};
  Configurable<bool> xiCheck{"xiCheck", false, "Loose file validation only: sel8, z, three mass windows, optional PID"};
  Configurable<bool> xiCheckPID{"xiCheckPID", true, "Require TPC signal and |nSigma| <= 3 in validation"};
  Configurable<float> xiZMax{"xiZMax", 10.f, "Maximum |vertex z| (cm)"};
  Configurable<float> xiMassLow{"xiMassLow", 1.31671f, "Xi mass lower bound (GeV)"};
  Configurable<float> xiMassHigh{"xiMassHigh", 1.32671f, "Xi mass upper bound (GeV)"};
  Configurable<float> xiCosMin{"xiCosMin", 0.97f, "Xi pointing cosine to PV"};
  Configurable<float> xiRMin{"xiRMin", 0.9f, "Minimum Xi radius (cm)"};
  Configurable<float> xiDcaMax{"xiDcaMax", 1.f, "Maximum Xi daughter DCA (cm)"};
  Configurable<float> xiBachDcaMin{"xiBachDcaMin", 0.05f, "Minimum bachelor DCA to PV (cm)"};
  Configurable<float> xiLambdaCosMin{"xiLambdaCosMin", 0.97f, "Lambda pointing cosine to Xi decay vertex"};
  Configurable<float> dauPtMin{"dauPtMin", 0.15f, "Daughter pt lower bound"};
  Configurable<float> dauEtaMax{"dauEtaMax", 0.8f, "Maximum absolute daughter eta"};
  Configurable<int> dauFoundMin{"dauFoundMin", 90, "Minimum TPC found clusters"};
  Configurable<bool> standardV0Only{"standardV0Only", true, "Require V0 type 1 for ordinary leg"};
  uint64_t frame = 0;
  static constexpr double xiRef = 1.32171;
  static constexpr double lamRef = 1.115683;
  using LVLab = ROOT::Math::PtEtaPhiMVector;
  using Cartesian = ROOT::Math::PxPyPzMVector;
  void init(o2::framework::InitContext&)
  {
    if (xiMode.value < 0 || xiMode.value > 2 || xiMassLow.value >= xiMassHigh.value ||
        cfgMixLegMode.value < 0 || cfgMixLegMode.value > 2 || cfgV5MassBins.value < 2) {
      LOGF(fatal, "Invalid xiMode, Xi window, mixing leg or number of mixing mass classes");
    }
    histos.add("XiQA/Mass", "Before Xi cuts;M_{#Xi} (GeV)", kTH1F, {{320, 1.26, 1.58}});
    histos.add("XiQA/LambdaMass", "Cascade daughter;M_{p#pi} (GeV)", kTH1F, {{120, 1.085, 1.145}});
    histos.add("XiQA/Event", "0 input, 1 selected, 2 has SE pair", kTH1D, {{3, -0.5, 2.5}});
    histos.add("XiQA/ChannelsSE", "LL, LA, AL, AA before weights", kTH1D, {{4, -0.5, 3.5}});
    histos.add("XiQA/CosSE", "Selected pairs;cos(#theta^{*})", kTH1D, {{20, -1., 1.}}, true);
    histos.add("XiQA/ChannelsME", "LL, LA, AL, AA after weights", kTH1D, {{4, -0.5, 3.5}}, true);
    histos.add("XiQA/PairSE", "charge;M1;M2;cos;dR;Xi1;Xi2", kTHnSparseF,
               {{4, -0.5, 3.5}, configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, {321, 1.259, 1.58}, {321, 1.259, 1.58}}, true);
    histos.add("XiQA/PairME", "charge;M1;M2;cos;dR;Xi1;Xi2", kTHnSparseF,
               {{4, -0.5, 3.5}, configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, {321, 1.259, 1.58}, {321, 1.259, 1.58}}, true);
    // Laura: Δη–Δφ for same-charge ΛΛ in the first ΔR bin
    const int nBinsDEta = 80;
    const double dEtaMin = -0.15;
    const double dEtaMax = 0.15;

    const int nBinsDPhi = 80;
    const double dPhiMin = -0.15;
    const double dPhiMax = 0.15;

    histos.add("hDEtaDPhiKStar_pp_SE",
               "p-p #Delta#eta vs #Delta#phi vs #DeltaR vs #it{k}^{*} (same-charge #Lambda#Lambda);#Delta#eta;#Delta#phi;#DeltaR;#it{k}^{*}",
               HistType::kTHnSparseF,
               {{nBinsDEta, dEtaMin, dEtaMax},
                {nBinsDPhi, dPhiMin, dPhiMax},
                {configThnAxisDeltaRnew},
                {configThnAxisKStar}});

    histos.add("hDEtaDPhiKStar_pipi_SE",
               "#pi-#pi #Delta#eta vs #Delta#phi vs #DeltaR vs #it{k}^{*} (same-charge #Lambda#Lambda);#Delta#eta;#Delta#phi;#DeltaR;#it{k}^{*}",
               HistType::kTHnSparseF,
               {{nBinsDEta, dEtaMin, dEtaMax},
                {nBinsDPhi, dPhiMin, dPhiMax},
                {configThnAxisDeltaRnew},
                {configThnAxisKStar}});

    histos.add("hDEtaDPhiKStar_ppi_SE",
               "p-#pi #Delta#eta vs #Delta#phi vs #DeltaR vs #it{k}^{*} (same-charge #Lambda#Lambda);#Delta#eta;#Delta#phi;#DeltaR;#it{k}^{*}",
               HistType::kTHnSparseF,
               {{nBinsDEta, dEtaMin, dEtaMax},
                {nBinsDPhi, dPhiMin, dPhiMax},
                {configThnAxisDeltaRnew},
                {configThnAxisKStar}});

    histos.add("hDEtaDPhiKStar_pip_SE",
               "#pi-p #Delta#eta vs #Delta#phi vs #DeltaR vs #it{k}^{*} (same-charge #Lambda#Lambda);#Delta#eta;#Delta#phi;#DeltaR;#it{k}^{*}",
               HistType::kTHnSparseF,
               {{nBinsDEta, dEtaMin, dEtaMax},
                {nBinsDPhi, dPhiMin, dPhiMax},
                {configThnAxisDeltaRnew},
                {configThnAxisKStar}});

    if (fillHistConfig.fillBasicQAHistos) {
      histos.add("hPtRadiusV0", "V0 QA;#it{p}_{T}^{V0} (GeV/#it{c});V0 decay radius (cm)", kTH2F, {{100, 0.0, 10.0}, {120, 0.0, 45.0}});
      histos.add("hPtYSame", "hPtYSame", kTH2F, {{100, 0.0, 10.0}, {200, -1.0, 1.0}});
      histos.add("hPtYMix", "hPtYMix", kTH2F, {{100, 0.0, 10.0}, {200, -1.0, 1.0}});
      histos.add("hPhiEtaSame", "hPhiEtaSame", kTH2F, {{720, 0.0, 2.0 * TMath::Pi()}, {200, -1.0, 1.0}});
      histos.add("hPhiEtaMix", "hPhiEtaMix", kTH2F, {{720, 0.0, 2.0 * TMath::Pi()}, {200, -1.0, 1.0}});
      histos.add("hCentrality", "Centrality distribution", kTH1F, {{configThnAxisCentrality}});
      histos.add("deltaPhiSame", "deltaPhiSame", HistType::kTH1D, {{72, -TMath::Pi(), TMath::Pi()}}, true);
      histos.add("deltaPhiMix", "deltaPhiMix", HistType::kTH1D, {{72, -TMath::Pi(), TMath::Pi()}}, true);
      histos.add("ptCent", "ptCent", HistType::kTH2D, {{100, 0.0, 10.0}, {8, 0.0, 80.0}}, true);
      histos.add("etaCent", "etaCent", HistType::kTH2D, {{32, -0.8, 0.8}, {8, 0.0, 80.0}}, true);
      histos.add("hNMEperSE_leg1", "ME replacements per SE pair, leg1", HistType::kTH1D, {{12, -0.5, 11.5}}, true);
      histos.add("hNMEperSE_leg2", "ME replacements per SE pair, leg2", HistType::kTH1D, {{12, -0.5, 11.5}}, true);
    }

    if (fillHistConfig.fillWeightQAHistos) {
      // QA for weighting
      histos.add("REP_LL_leg1_weighted",
                 "Weighted repl LL leg1;#phi;y/#eta;p_{T}",
                 HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_LAL_leg1_weighted",
                 "Weighted repl LAL leg1;#phi;y/#eta;p_{T}",
                 HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_ALL_leg1_weighted",
                 "Weighted repl ALL leg1;#phi;y/#eta;p_{T}",
                 HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_ALAL_leg1_weighted",
                 "Weighted repl ALAL leg1;#phi;y/#eta;p_{T}",
                 HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_LL_leg2_weighted",
                 "Weighted repl LL leg2;#phi;y/#eta;p_{T}",
                 HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_LAL_leg2_weighted",
                 "Weighted repl LAL leg2;#phi;y/#eta;p_{T}",
                 HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_ALL_leg2_weighted",
                 "Weighted repl ALL leg2;#phi;y/#eta;p_{T}",
                 HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_ALAL_leg2_weighted",
                 "Weighted repl ALAL leg2;#phi;y/#eta;p_{T}",
                 HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
    }
    if (fillHistConfig.fillFixedLegQAHistos) {
      // Fixed-leg QA for replacement-leg bias check.
      // For repLeg1: leg1 is replaced, fixed leg is original leg2.
      // For repLeg2: leg2 is replaced, fixed leg is original leg1.

      // Target fixed-leg maps: all requested SE pairs
      histos.add("TGT_FIX_LL_forRepLeg1", "Target fixed LL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_FIX_LAL_forRepLeg1", "Target fixed LAL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_FIX_ALL_forRepLeg1", "Target fixed ALL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_FIX_ALAL_forRepLeg1", "Target fixed ALAL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("TGT_FIX_LL_forRepLeg2", "Target fixed LL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_FIX_LAL_forRepLeg2", "Target fixed LAL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_FIX_ALL_forRepLeg2", "Target fixed ALL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_FIX_ALAL_forRepLeg2", "Target fixed ALAL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      // Successful fixed-leg maps: only pairs where replacement was found
      histos.add("SUC_FIX_LL_forRepLeg1", "Successful fixed LL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_LAL_forRepLeg1", "Successful fixed LAL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_ALL_forRepLeg1", "Successful fixed ALL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_ALAL_forRepLeg1", "Successful fixed ALAL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("SUC_FIX_LL_forRepLeg2", "Successful fixed LL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_LAL_forRepLeg2", "Successful fixed LAL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_ALL_forRepLeg2", "Successful fixed ALL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_ALAL_forRepLeg2", "Successful fixed ALAL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
    }

    histos.add("hEtaPhiLambdaRaw", "Lambda raw;#phi;#eta", kTH2D,
               {{360, 0.0, 2.0 * TMath::Pi()}, {32, -0.8, 0.8}});
    histos.add("hEtaPhiAntiLambdaRaw", "AntiLambda raw;#phi;#eta", kTH2D,
               {{360, 0.0, 2.0 * TMath::Pi()}, {32, -0.8, 0.8}});

    histos.add("hNUAWeightLambda", "Lambda NUA weight", kTH1D, {{200, 0.0, 5.0}});
    histos.add("hNUAWeightAntiLambda", "AntiLambda NUA weight", kTH1D, {{200, 0.0, 5.0}});

    if (fillHistConfig.fillReplacementQAHistos) {
      // --- target/replacement single-leg occupancy maps for replacement correction
      histos.add("TGT_LL_leg1", "Target LL leg1", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_LAL_leg1", "Target LAL leg1", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_ALL_leg1", "Target ALL leg1", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_ALAL_leg1", "Target ALAL leg1", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_LL_leg1", "Repl LL leg1", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_LAL_leg1", "Repl LAL leg1", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_ALL_leg1", "Repl ALL leg1", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_ALAL_leg1", "Repl ALAL leg1", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("TGT_LL_leg2", "Target LL leg2", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_LAL_leg2", "Target LAL leg2", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_ALL_leg2", "Target ALL leg2", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_ALAL_leg2", "Target ALAL leg2", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_LL_leg2", "Repl LL leg2", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_LAL_leg2", "Repl LAL leg2", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_ALL_leg2", "Repl ALL leg2", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_ALAL_leg2", "Repl ALAL leg2", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
    }
    if (fillHistConfig.fillWeightQAHistos) {
      // Final-weighted QA: filled with the exact same mixing correction weight
      // used for the mixed-event sparse, excluding NUA.
      // Correction categories are LL, UL=(LAL+ALL), ALAL.
      histos.add("REP_LL_leg1_finalWeighted", "Final weighted REP LL leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_UL_leg1_finalWeighted", "Final weighted REP UL leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_ALAL_leg1_finalWeighted", "Final weighted REP ALAL leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_LL_leg2_finalWeighted", "Final weighted REP LL leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_UL_leg2_finalWeighted", "Final weighted REP UL leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_ALAL_leg2_finalWeighted", "Final weighted REP ALAL leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("SUC_FIX_LL_forRepLeg1_finalWeighted", "Final weighted fixed LL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_UL_forRepLeg1_finalWeighted", "Final weighted fixed UL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_ALAL_forRepLeg1_finalWeighted", "Final weighted fixed ALAL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("SUC_FIX_LL_forRepLeg2_finalWeighted", "Final weighted fixed LL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_UL_forRepLeg2_finalWeighted", "Final weighted fixed UL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_ALAL_forRepLeg2_finalWeighted", "Final weighted fixed ALAL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
    }
    histos.add("hSparseLambdaLambda", "hSparseLambdaLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR}, true);
    histos.add("hSparseLambdaAntiLambda", "hSparseLambdaAntiLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR}, true);
    histos.add("hSparseAntiLambdaLambda", "hSparseAntiLambdLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR}, true);
    histos.add("hSparseAntiLambdaAntiLambda", "hSparseAntiLambdaAntiLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR}, true);

    histos.add("hSparseLambdaLambdaMixed", "hSparseLambdaLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR}, true);
    histos.add("hSparseLambdaAntiLambdaMixed", "hSparseLambdaAntiLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR}, true);
    histos.add("hSparseAntiLambdaLambdaMixed", "hSparseAntiLambdaLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR}, true);
    histos.add("hSparseAntiLambdaAntiLambdaMixed", "hSparseAntiLambdaAntiLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR}, true);

    if (fillHistConfig.fillkStarSparses) {

      histos.add("hSparseLambdaLambda_kStar", "hSparseLambdaLambda_kStar", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, configThnAxisKStar}, true);
      histos.add("hSparseLambdaAntiLambda_kStar", "hSparseLambdaAntiLambda_kStar", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, configThnAxisKStar}, true);
      histos.add("hSparseAntiLambdaLambda_kStar", "hSparseAntiLambdaLambda_kStar", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, configThnAxisKStar}, true);
      histos.add("hSparseAntiLambdaAntiLambda_kStar", "hSparseAntiLambdaAntiLambda_kStar", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, configThnAxisKStar}, true);

      histos.add("hSparseLambdaLambdaMixed_kStar", "hSparseLambdaLambdaMixed_kStar", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, configThnAxisKStar}, true);
      histos.add("hSparseLambdaAntiLambdaMixed_kStar", "hSparseLambdaAntiLambdaMixed_kStar", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, configThnAxisKStar}, true);
      histos.add("hSparseAntiLambdaLambdaMixed_kStar", "hSparseAntiLambdaLambdaMixed_kStar", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, configThnAxisKStar}, true);
      histos.add("hSparseAntiLambdaAntiLambdaMixed_kStar", "hSparseAntiLambdaAntiLambdaMixed_kStar", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, configThnAxisKStar}, true);
    }

    if (fillHistConfig.fillAnalysisSparses) {
      histos.add("hSparseLambdaLambdaAnalysis", "hSparseLambdaLambdaAnalysis", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisDeltaR, configThnAxisDeltaRap, configThnAxisDeltaPhi}, true);
      histos.add("hSparseLambdaAntiLambdaAnalysis", "hSparseLambdaAntiLambdaAnalysis", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisDeltaR, configThnAxisDeltaRap, configThnAxisDeltaPhi}, true);
      histos.add("hSparseAntiLambdaLambdaAnalysis", "hSparseAntiLambdLambdaAnalysis", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisDeltaR, configThnAxisDeltaRap, configThnAxisDeltaPhi}, true);
      histos.add("hSparseAntiLambdaAntiLambdaAnalysis", "hSparseAntiLambdaAntiLambdaAnalysis", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisDeltaR, configThnAxisDeltaRap, configThnAxisDeltaPhi}, true);

      histos.add("hSparseLambdaLambdaMixedAnalysis", "hSparseLambdaLambdaMixedAnalysis", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisDeltaR, configThnAxisDeltaRap, configThnAxisDeltaPhi}, true);
      histos.add("hSparseLambdaAntiLambdaMixedAnalysis", "hSparseLambdaAntiLambdaMixedAnalysis", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisDeltaR, configThnAxisDeltaRap, configThnAxisDeltaPhi}, true);
      histos.add("hSparseAntiLambdaLambdaMixedAnalysis", "hSparseAntiLambdaLambdaMixedAnalysis", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisDeltaR, configThnAxisDeltaRap, configThnAxisDeltaPhi}, true);
      histos.add("hSparseAntiLambdaAntiLambdaMixedAnalysis", "hSparseAntiLambdaAntiLambdaMixedAnalysis", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisDeltaR, configThnAxisDeltaRap, configThnAxisDeltaPhi}, true);
    }

    if (useAdditionalHisto || fillHistConfig.fillAdditionalSparses) {
      histos.add("hSparseRapLambdaLambda", "hSparseRapLambdaLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisRapidity}, true);
      histos.add("hSparseRapLambdaAntiLambda", "hSparseRapLambdaAntiLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisRapidity}, true);
      histos.add("hSparseRapAntiLambdaLambda", "hSparseRapAntiLambdLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisRapidity}, true);
      histos.add("hSparseRapAntiLambdaAntiLambda", "hSparseRapAntiLambdaAntiLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisRapidity}, true);

      histos.add("hSparseRapLambdaLambdaMixed", "hSparseRapLambdaLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisRapidity}, true);
      histos.add("hSparseRapLambdaAntiLambdaMixed", "hSparseRapLambdaAntiLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisRapidity}, true);
      histos.add("hSparseRapAntiLambdaLambdaMixed", "hSparseRapAntiLambdaLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisRapidity}, true);
      histos.add("hSparseRapAntiLambdaAntiLambdaMixed", "hSparseRapAntiLambdaAntiLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisRapidity}, true);

      histos.add("hSparsePhiLambdaLambda", "hSparsePhiLambdaLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, ax_dphi_h}, true);
      histos.add("hSparsePhiLambdaAntiLambda", "hSparsePhiLambdaAntiLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, ax_dphi_h}, true);
      histos.add("hSparsePhiAntiLambdaLambda", "hSparsePhiAntiLambdLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, ax_dphi_h}, true);
      histos.add("hSparsePhiAntiLambdaAntiLambda", "hSparsePhiAntiLambdaAntiLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, ax_dphi_h}, true);

      histos.add("hSparsePhiLambdaLambdaMixed", "hSparsePhiLambdaLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, ax_dphi_h}, true);
      histos.add("hSparsePhiLambdaAntiLambdaMixed", "hSparsePhiLambdaAntiLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, ax_dphi_h}, true);
      histos.add("hSparsePhiAntiLambdaLambdaMixed", "hSparsePhiAntiLambdaLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, ax_dphi_h}, true);
      histos.add("hSparsePhiAntiLambdaAntiLambdaMixed", "hSparsePhiAntiLambdaAntiLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, ax_dphi_h}, true);

      histos.add("hSparsePairMassLambdaLambda", "hSparsePairMassLambdaLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisPairMass}, true);
      histos.add("hSparsePairMassLambdaAntiLambda", "hSparsePairMassLambdaAntiLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisPairMass}, true);
      histos.add("hSparsePairMassAntiLambdaLambda", "hSparsePairMassAntiLambdLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisPairMass}, true);
      histos.add("hSparsePairMassAntiLambdaAntiLambda", "hSparsePairMassAntiLambdaAntiLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisPairMass}, true);

      histos.add("hSparsePairMassLambdaLambdaMixed", "hSparsePairMassLambdaLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisPairMass}, true);
      histos.add("hSparsePairMassLambdaAntiLambdaMixed", "hSparsePairMassLambdaAntiLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisPairMass}, true);
      histos.add("hSparsePairMassAntiLambdaLambdaMixed", "hSparsePairMassAntiLambdaLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisPairMass}, true);
      histos.add("hSparsePairMassAntiLambdaAntiLambdaMixed", "hSparsePairMassAntiLambdaAntiLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisPairMass}, true);
    }
    if (!useweight.value && !useNUA.value) {
      return;
    }
    ccdb->setURL(cfgCcdbParam.cfgURL);
    ccdbApi.init("http://alice-ccdb.cern.ch");
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setCreatedNotAfter(cfgCcdbParam.nolaterthan.value);
    LOGF(info, "Getting alignment offsets from the CCDB (check carefully)...");
    if (useweight) {
      const auto& repPaths = cfgCcdbParam.ConfWeightPaths.value;
      if (repPaths.size() < 6) {
        LOGF(fatal, "ConfWeightPaths must contain 6 paths: REP_LL_leg1, REP_UL_leg1, REP_ALAL_leg1, REP_LL_leg2, REP_UL_leg2, REP_ALAL_leg2. Found %zu", repPaths.size());
      }
      for (size_t i = 0; i < repPaths.size(); ++i) {
        LOGF(info, "ConfWeightPaths[%zu] = '%s'", i, repPaths[i].c_str());
      }

      auto loadRep = [&](int idx, const char* name) -> TH3D* {
        if (idx < 0 || idx >= static_cast<int>(repPaths.size()) || repPaths[idx].empty()) {
          LOGF(fatal, "Missing replaced-leg path index %d for %s", idx, name);
          return nullptr;
        }
        auto* h = ccdb->getForTimeStamp<TH3D>(repPaths[idx], cfgCcdbParam.nolaterthan.value);
        if (!h) {
          LOGF(fatal, "Could not load replaced-leg weight %s from path %s", name, repPaths[idx].c_str());
        }
        return h;
      };

      hweight1 = loadRep(0, "REP_LL_leg1");
      hweight2 = loadRep(1, "REP_UL_leg1");
      hweight4 = loadRep(2, "REP_ALAL_leg1");
      hweight12 = loadRep(3, "REP_LL_leg2");
      hweight22 = loadRep(4, "REP_UL_leg2");
      hweight42 = loadRep(5, "REP_ALAL_leg2");

      // Keep the old ALL pointers as aliases to the UL maps to avoid accidental null access.
      hweight3 = hweight2;
      hweight32 = hweight22;

      if (cfgCcdbParam.useFixedWeight) {
        const auto& fixPaths = cfgCcdbParam.ConfFixedWeightPaths.value;
        if (fixPaths.size() < 6) {
          LOGF(fatal, "ConfFixedWeightPaths must contain 6 paths: FIX_LL_forRepLeg1, FIX_UL_forRepLeg1, FIX_ALAL_forRepLeg1, FIX_LL_forRepLeg2, FIX_UL_forRepLeg2, FIX_ALAL_forRepLeg2. Found %zu", fixPaths.size());
        }
        for (size_t i = 0; i < fixPaths.size(); ++i) {
          LOGF(info, "ConfFixedWeightPaths[%zu] = '%s'", i, fixPaths[i].c_str());
        }

        auto loadFixed = [&](int idx, const char* name) -> TH3D* {
          if (idx < 0 || idx >= static_cast<int>(fixPaths.size()) || fixPaths[idx].empty()) {
            LOGF(fatal, "Missing fixed-leg path index %d for %s", idx, name);
            return nullptr;
          }
          auto* h = ccdb->getForTimeStamp<TH3D>(fixPaths[idx], cfgCcdbParam.nolaterthan.value);
          if (!h) {
            LOGF(fatal, "Could not load fixed-leg weight %s from path %s", name, fixPaths[idx].c_str());
          }
          return h;
        };

        gFixedLLRep1 = loadFixed(0, "FIX_LL_forRepLeg1");
        gFixedULRep1 = loadFixed(1, "FIX_UL_forRepLeg1");
        gFixedALALRep1 = loadFixed(2, "FIX_ALAL_forRepLeg1");
        gFixedLLRep2 = loadFixed(3, "FIX_LL_forRepLeg2");
        gFixedULRep2 = loadFixed(4, "FIX_UL_forRepLeg2");
        gFixedALALRep2 = loadFixed(5, "FIX_ALAL_forRepLeg2");

        LOGF(info, "Fixed-leg weights enabled. Loaded paths: %zu", fixPaths.size());
      }
    }
    if (useNUA) {
      hNUALambda = ccdb->getForTimeStamp<TH2D>(ConfNUAPathLambda.value, cfgCcdbParam.nolaterthan.value);
      hNUAAntiLambda = ccdb->getForTimeStamp<TH2D>(ConfNUAPathAntiLambda.value, cfgCcdbParam.nolaterthan.value);

      if (!hNUALambda) {
        LOGF(fatal, "NUA enabled but Lambda NUA histogram not found at path: %s", ConfNUAPathLambda.value.data());
      }
      if (!hNUAAntiLambda) {
        LOGF(fatal, "NUA enabled but AntiLambda NUA histogram not found at path: %s", ConfNUAPathAntiLambda.value.data());
      }
    }
  }

  template <typename T>
  bool selectionV0(T const& candidate)
  {
    auto particle = ROOT::Math::PtEtaPhiMVector(candidate.lambdaPt(), candidate.lambdaEta(), candidate.lambdaPhi(), candidate.lambdaMass());
    if (std::abs(particle.Rapidity()) > rapidity || std::abs(particle.Eta()) > v0eta) {
      return false;
    }
    if (candidate.lambdaMass() < MassMin || candidate.lambdaMass() > MassMax) {
      return false;
    }
    if (candidate.v0Cospa() < v0Configurations.cosPA) {
      return false;
    }
    if (fillHistConfig.checkDoubleStatus && candidate.doubleStatus()) {
      return false;
    }
    if (candidate.v0Radius() > v0Configurations.radiusMax) {
      return false;
    }
    if (candidate.v0Radius() < v0Configurations.radiusMin) {
      return false;
    }
    if (candidate.dcaBetweenDaughter() > v0Configurations.dcaDaughters) {
      return false;
    }

    if (candidate.dcaV0ToPV() > v0Configurations.dcaV0ToPV) {
      return false;
    }

    if (candidate.v0Status() == 0 && (std::abs(candidate.dcaPositive()) < v0Configurations.dcaProton || std::abs(candidate.dcaNegative()) < v0Configurations.dcaPion)) {
      return false;
    }
    if (candidate.v0Status() == 1 && (std::abs(candidate.dcaPositive()) < v0Configurations.dcaPion || std::abs(candidate.dcaNegative()) < v0Configurations.dcaProton)) {
      return false;
    }
    if (candidate.lambdaPt() < ptMin) {
      return false;
    }
    if (candidate.lambdaPt() > ptMax) {
      return false;
    }
    if (v0Configurations.useK0sRejection) {
      const float mK0s = candidate.k0sCompetingMass();
      if (std::abs(mK0s - o2::constants::physics::MassK0Short) < v0Configurations.confK0sMassWindow) {
        return false;
      }
    }
    if (v0Configurations.useTPCPID) {
      if (std::abs(candidate.protonTPCNSigma()) >= v0Configurations.protonTPCNSigmaMax || std::abs(candidate.pionTPCNSigma()) >=
                                                                                            v0Configurations.pionTPCNSigmaMax) {
        return false;
      }
    }

    return true;
  }

  template <typename T1, typename T2>
  bool checkKinematics(T1 const& c1, T2 const& c2)
  {
    if (c1.run != c2.run || c1.fromXi() != c2.fromXi() || c1.v0Status() != c2.v0Status()) {
      return false;
    }

    if (std::abs(c1.lambdaPt() - c2.lambdaPt()) > ptMix) {
      return false;
    }

    if (!userapidity) {
      if (std::abs(c1.lambdaEta() - c2.lambdaEta()) > etaMix) {
        return false;
      }
    } else {
      const auto l1 = ROOT::Math::PtEtaPhiMVector(c1.lambdaPt(), c1.lambdaEta(), c1.lambdaPhi(), c1.lambdaMass());
      const auto l2 = ROOT::Math::PtEtaPhiMVector(c2.lambdaPt(), c2.lambdaEta(), c2.lambdaPhi(), c2.lambdaMass());
      if (std::abs(l1.Rapidity() - l2.Rapidity()) > etaMix) { // etaMix used as Δy
        return false;
      }
    }

    const float dphi = deltaPhiMinusPiToPi(static_cast<float>(c1.lambdaPhi()), static_cast<float>(c2.lambdaPhi()));
    if (std::abs(dphi) > phiMix) {
      return false;
    }

    if (std::abs(c1.lambdaMass() - c2.lambdaMass()) > massMix) {
      return false;
    }

    return true;
  }
  double getNUAWeight(int v0Status, double phi, double eta)
  {
    if (!useNUA) {
      return 1.0;
    }

    TH2D* h = (v0Status == 0) ? hNUALambda : hNUAAntiLambda;
    if (!h) {
      return 1.0;
    }

    const double phiWrap = RecoDecay::constrainAngle(phi, 0.0F, harmonic); // [0,2pi)
    const int bin = h->FindBin(phiWrap, eta);                              // assumes axes are (phi, eta)
    const double w = h->GetBinContent(bin);

    if (!std::isfinite(w) || w <= 0.0) {
      return 1.0;
    }
    return w;
  }

  int getWeightCategory(int tag1, int tag2) const
  {
    // Correction categories:
    // 0 = LL, 1 = UL = LAL + ALL, 2 = ALAL
    if (tag1 == 0 && tag2 == 0) {
      return 0;
    }
    if (tag1 == 1 && tag2 == 1) {
      return 2;
    }
    return 1;
  }

  template <typename LV>
  void fillFinalWeightedMixingQA(int tag1, int tag2,
                                 int mapLeg,
                                 int replacedPos,
                                 LV const& particle1,
                                 LV const& particle2,
                                 double weight)
  {
    // This QA is filled with the exact same mixing-correction weight used
    // for the mixed-event sparse, before the NUA factor is applied.
    // mapLeg      = physical replacement branch used for the CCDB map (1 or 2)
    // replacedPos = position of the replaced candidate after possible L#bar{L} reordering (1 or 2)
    if (!fillHistConfig.fillWeightQAHistos) {
      return;
    }
    if (!std::isfinite(weight) || weight <= 0.0) {
      return;
    }
    if (mapLeg != 1 && mapLeg != 2) {
      return;
    }

    auto getEtaOrY = [&](LV const& p) {
      return userapidity ? p.Rapidity() : p.Eta();
    };

    const LV& rep = (replacedPos == 2) ? particle2 : particle1;
    const LV& fix = (replacedPos == 2) ? particle1 : particle2;

    const double ptRep = rep.Pt();
    const double phiRep = RecoDecay::constrainAngle(rep.Phi(), 0.0F, harmonic);
    const double etaRep = getEtaOrY(rep);

    const double ptFix = fix.Pt();
    const double phiFix = RecoDecay::constrainAngle(fix.Phi(), 0.0F, harmonic);
    const double etaFix = getEtaOrY(fix);

    // Exact four pair tags are filled for the legacy REP_*_weighted maps.
    // These are useful because UL can be formed later as LAL+ALL.
    if (mapLeg == 1) {
      if (tag1 == 0 && tag2 == 0) {
        histos.fill(HIST("REP_LL_leg1_weighted"), phiRep, etaRep, ptRep, weight);
      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("REP_LAL_leg1_weighted"), phiRep, etaRep, ptRep, weight);
      } else if (tag1 == 1 && tag2 == 0) {
        histos.fill(HIST("REP_ALL_leg1_weighted"), phiRep, etaRep, ptRep, weight);
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("REP_ALAL_leg1_weighted"), phiRep, etaRep, ptRep, weight);
      }
    } else { // mapLeg == 2
      if (tag1 == 0 && tag2 == 0) {
        histos.fill(HIST("REP_LL_leg2_weighted"), phiRep, etaRep, ptRep, weight);
      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("REP_LAL_leg2_weighted"), phiRep, etaRep, ptRep, weight);
      } else if (tag1 == 1 && tag2 == 0) {
        histos.fill(HIST("REP_ALL_leg2_weighted"), phiRep, etaRep, ptRep, weight);
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("REP_ALAL_leg2_weighted"), phiRep, etaRep, ptRep, weight);
      }
    }

    // Combined categories are filled for the final-weighted QA maps.
    const int wcat = getWeightCategory(tag1, tag2); // 0=LL, 1=UL, 2=ALAL

    if (mapLeg == 1) {
      if (wcat == 0) {
        histos.fill(HIST("REP_LL_leg1_finalWeighted"), phiRep, etaRep, ptRep, weight);
        histos.fill(HIST("SUC_FIX_LL_forRepLeg1_finalWeighted"), phiFix, etaFix, ptFix, weight);
      } else if (wcat == 1) {
        histos.fill(HIST("REP_UL_leg1_finalWeighted"), phiRep, etaRep, ptRep, weight);
        histos.fill(HIST("SUC_FIX_UL_forRepLeg1_finalWeighted"), phiFix, etaFix, ptFix, weight);
      } else if (wcat == 2) {
        histos.fill(HIST("REP_ALAL_leg1_finalWeighted"), phiRep, etaRep, ptRep, weight);
        histos.fill(HIST("SUC_FIX_ALAL_forRepLeg1_finalWeighted"), phiFix, etaFix, ptFix, weight);
      }
    } else { // mapLeg == 2
      if (wcat == 0) {
        histos.fill(HIST("REP_LL_leg2_finalWeighted"), phiRep, etaRep, ptRep, weight);
        histos.fill(HIST("SUC_FIX_LL_forRepLeg2_finalWeighted"), phiFix, etaFix, ptFix, weight);
      } else if (wcat == 1) {
        histos.fill(HIST("REP_UL_leg2_finalWeighted"), phiRep, etaRep, ptRep, weight);
        histos.fill(HIST("SUC_FIX_UL_forRepLeg2_finalWeighted"), phiFix, etaFix, ptFix, weight);
      } else if (wcat == 2) {
        histos.fill(HIST("REP_ALAL_leg2_finalWeighted"), phiRep, etaRep, ptRep, weight);
        histos.fill(HIST("SUC_FIX_ALAL_forRepLeg2_finalWeighted"), phiFix, etaFix, ptFix, weight);
      }
    }
  }

  void fillHistograms(int tag1, int tag2,
                      const ROOT::Math::PtEtaPhiMVector& particle1, const ROOT::Math::PtEtaPhiMVector& particle2,
                      const ROOT::Math::PtEtaPhiMVector& daughpart1, const ROOT::Math::PtEtaPhiMVector& daughpart2,
                      int datatype, float mixpairweight, int replacedLeg = 1, int weightMapLeg = -1, float mx1 = 0.f, float mx2 = 0.f)
  {
    auto lambda1Mass = 0.0;
    auto lambda2Mass = 0.0;
    if (!usePDGM) {
      lambda1Mass = particle1.M();
      lambda2Mass = particle2.M();
    } else {
      lambda1Mass = o2::constants::physics::MassLambda;
      lambda2Mass = o2::constants::physics::MassLambda;
    }

    const auto pion1 = getPionKinematics(
      particle1.Pt(), particle1.Eta(), particle1.Phi(),
      daughpart1.Pt(), daughpart1.Eta(), daughpart1.Phi());

    const auto pion2 = getPionKinematics(
      particle2.Pt(), particle2.Eta(), particle2.Phi(),
      daughpart2.Pt(), daughpart2.Eta(), daughpart2.Phi());

    const auto pion1Vec = ROOT::Math::PtEtaPhiMVector(
      pion1.pt, pion1.eta, pion1.phi, o2::constants::physics::MassPionCharged);
    const auto pion2Vec = ROOT::Math::PtEtaPhiMVector(
      pion2.pt, pion2.eta, pion2.phi, o2::constants::physics::MassPionCharged);

    const double kStar_pp = getKStar(daughpart1, daughpart2);
    const double kStar_pipi = getKStar(pion1Vec, pion2Vec);
    const double kStar_ppi = getKStar(daughpart1, pion2Vec);
    const double kStar_pip = getKStar(pion1Vec, daughpart2);

    auto particle1Dummy = ROOT::Math::PtEtaPhiMVector(particle1.Pt(), particle1.Eta(), particle1.Phi(), lambda1Mass);
    auto particle2Dummy = ROOT::Math::PtEtaPhiMVector(particle2.Pt(), particle2.Eta(), particle2.Phi(), lambda2Mass);
    auto pairDummy = particle1Dummy + particle2Dummy;
    ROOT::Math::Boost boostPairToCM{pairDummy.BoostToCM()};

    // Step1: Boost both Lambdas to pair rest frame
    auto lambda1CM = boostPairToCM(particle1Dummy);
    auto lambda2CM = boostPairToCM(particle2Dummy);

    // Step2: Boost each Lambda to its own rest frame
    ROOT::Math::Boost boostLambda1ToCM{lambda1CM.BoostToCM()};
    ROOT::Math::Boost boostLambda2ToCM{lambda2CM.BoostToCM()};

    // Also boost daughter protons to pair CM
    auto proton1pairCM = boostPairToCM(daughpart1);
    auto proton2pairCM = boostPairToCM(daughpart2);

    // Then into each Lambda rest frame
    auto proton1LambdaRF = boostLambda1ToCM(proton1pairCM);
    auto proton2LambdaRF = boostLambda2ToCM(proton2pairCM);

    // STAR-style alternative
    ROOT::Math::Boost boostL1_LabToRF{particle1Dummy.BoostToCM()};
    ROOT::Math::Boost boostL2_LabToRF{particle2Dummy.BoostToCM()};

    auto p1_LRF = boostL1_LabToRF(daughpart1);
    auto p2_LRF = boostL2_LabToRF(daughpart2);

    TVector3 u1 = TVector3(p1_LRF.Px(), p1_LRF.Py(), p1_LRF.Pz()).Unit();
    TVector3 u2 = TVector3(p2_LRF.Px(), p2_LRF.Py(), p2_LRF.Pz()).Unit();

    TVector3 k1(proton1LambdaRF.Px(), proton1LambdaRF.Py(), proton1LambdaRF.Pz());
    k1 = k1.Unit();
    TVector3 k2(proton2LambdaRF.Px(), proton2LambdaRF.Py(), proton2LambdaRF.Pz());
    k2 = k2.Unit();

    const double cosine = cosDef.value == 0 ? u1.Dot(u2) : k1.Dot(k2);
    if (!std::isfinite(cosine)) {
      return;
    }
    const double cosThetaDiff = std::clamp(cosine, -1., std::nextafter(1., 0.));

    double pt1 = particle1.Pt();
    double dphi1 = RecoDecay::constrainAngle(particle1.Phi(), 0.0F, harmonic);
    double deta1 = particle1.Eta();

    double pt2 = particle2.Pt();
    double dphi2 = RecoDecay::constrainAngle(particle2.Phi(), 0.0F, harmonic);
    double deta2 = particle2.Eta();

    double nuaWeight1 = getNUAWeight(tag1, particle1.Phi(), particle1.Eta());
    double nuaWeight2 = getNUAWeight(tag2, particle2.Phi(), particle2.Eta());
    const double pairNUAWeight = nuaWeight1 * nuaWeight2;

    double dphi_pair = RecoDecay::constrainAngle(dphi1 - dphi2, -TMath::Pi(), harmonicDphi);
    double deltaRap = std::abs(particle1.Rapidity() - particle2.Rapidity());
    double deltaR = TMath::Sqrt(deltaRap * deltaRap + dphi_pair * dphi_pair);

    // only for weight lookup; must match fillReplacementControlMap()
    double yOrEta1_forWeight = deta1;
    double yOrEta2_forWeight = deta2;

    if (userapidity) {
      yOrEta1_forWeight = particle1.Rapidity();
      yOrEta2_forWeight = particle2.Rapidity();
    }

    // `replacedLeg` is the position of the replaced candidate in the ordered pair
    // passed to fillHistograms: 1 -> particle1, 2 -> particle2.
    // `weightMapLeg` is the physical replacement branch used to select the CCDB map:
    // 1 -> REP_*_leg1, 2 -> REP_*_leg2.  This distinction is needed for unlike-sign
    // pairs where the pair is reordered to Lambda-AntiLambda before filling.
    const int replacedPos = replacedLeg;
    const int ccdbMapLeg = (weightMapLeg > 0) ? weightMapLeg : replacedLeg;

    double epsWeightReplaced = 1.0;
    double epsWeightFixed = 1.0;

    if (useweight && datatype == 1) {
      const int wcat = getWeightCategory(tag1, tag2);

      auto getRepEps = [&](int mapLeg, double phi, double yOrEta, double pt) -> double {
        TH3D* h = nullptr;
        if (mapLeg == 1) {
          if (wcat == 0) {
            h = hweight1;
          } else if (wcat == 1) {
            h = hweight2;
          } else if (wcat == 2) {
            h = hweight4;
          }
        } else if (mapLeg == 2) {
          if (wcat == 0) {
            h = hweight12;
          } else if (wcat == 1) {
            h = hweight22;
          } else if (wcat == 2) {
            h = hweight42;
          }
        }
        if (!h) {
          return 1.0;
        }
        return h->GetBinContent(h->FindBin(phi, yOrEta, pt));
      };

      auto getFixedEps = [&](int mapLeg, double phi, double yOrEta, double pt) -> double {
        TH3D* h = nullptr;
        if (mapLeg == 1) {
          if (wcat == 0) {
            h = gFixedLLRep1;
          } else if (wcat == 1) {
            h = gFixedULRep1;
          } else if (wcat == 2) {
            h = gFixedALALRep1;
          }
        } else if (mapLeg == 2) {
          if (wcat == 0) {
            h = gFixedLLRep2;
          } else if (wcat == 1) {
            h = gFixedULRep2;
          } else if (wcat == 2) {
            h = gFixedALALRep2;
          }
        }
        if (!h) {
          return 1.0;
        }
        return h->GetBinContent(h->FindBin(phi, yOrEta, pt));
      };

      const double phiRep = (replacedPos == 2) ? dphi2 : dphi1;
      const double yRep = (replacedPos == 2) ? yOrEta2_forWeight : yOrEta1_forWeight;
      const double ptRep = (replacedPos == 2) ? pt2 : pt1;
      epsWeightReplaced = getRepEps(ccdbMapLeg, phiRep, yRep, ptRep);

      if (cfgCcdbParam.useFixedWeight) {
        const int fixedPos = (replacedPos == 2) ? 1 : 2;
        const double phiFix = (fixedPos == 2) ? dphi2 : dphi1;
        const double yFix = (fixedPos == 2) ? yOrEta2_forWeight : yOrEta1_forWeight;
        const double ptFix = (fixedPos == 2) ? pt2 : pt1;
        epsWeightFixed = getFixedEps(ccdbMapLeg, phiFix, yFix, ptFix);
      }
    }

    if (datatype == 0) {
      const double weight = pairNUAWeight;
      histos.fill(HIST("XiQA/CosSE"), cosThetaDiff, weight);
      histos.fill(HIST("XiQA/PairSE"), 2*tag1 + tag2, particle1.M(), particle2.M(), cosThetaDiff, deltaR, mx1 > 0 ? mx1 : 1.2595f, mx2 > 0 ? mx2 : 1.2595f, weight);

      // ---- Δη–Δφ for same-charge ΛΛ, first ΔR bin ----
      if (tag1 == tag2) {
        if (particle1.M() > 1.11 && particle1.M() < 1.12 &&
            particle2.M() > 1.11 && particle2.M() < 1.12) {

          if (deltaR >= 0.0 && deltaR < 3.1) {

            histos.fill(HIST("hDEtaDPhiKStar_pp_SE"),
                        daughpart1.Eta() - daughpart2.Eta(),
                        deltaPhiMinusPiToPi(daughpart1.Phi(), daughpart2.Phi()),
                        deltaR,
                        kStar_pp);

            histos.fill(HIST("hDEtaDPhiKStar_pipi_SE"),
                        pion1.eta - pion2.eta,
                        deltaPhiMinusPiToPi(pion1.phi, pion2.phi),
                        deltaR,
                        kStar_pipi);

            histos.fill(HIST("hDEtaDPhiKStar_ppi_SE"),
                        daughpart1.Eta() - pion2.eta,
                        deltaPhiMinusPiToPi(daughpart1.Phi(), pion2.phi),
                        deltaR,
                        kStar_ppi);

            histos.fill(HIST("hDEtaDPhiKStar_pip_SE"),
                        pion1.eta - daughpart2.Eta(),
                        deltaPhiMinusPiToPi(pion1.phi, daughpart2.Phi()),
                        deltaR,
                        kStar_pip);
          }
        }
      }

      if (tag1 == 0 && tag2 == 0) {
        if (fillHistConfig.fillBasicQAHistos) {
          histos.fill(HIST("hPtYSame"), particle1.Pt(), particle1.Rapidity(), nuaWeight1);
        }
        if (fillHistConfig.fillBasicQAHistos) {
          histos.fill(HIST("hPhiEtaSame"), dphi1, particle1.Eta(), nuaWeight1);
        }
        histos.fill(HIST("hSparseLambdaLambda"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, weight);

        if (fillHistConfig.fillkStarSparses) {
          histos.fill(HIST("hSparseLambdaLambda_kStar"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, kStar_pp, weight);
        }

        if (fillHistConfig.fillAnalysisSparses) {
          histos.fill(HIST("hSparseLambdaLambdaAnalysis"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, deltaRap, std::abs(dphi_pair), weight);
        }
        if (useAdditionalHisto || fillHistConfig.fillAdditionalSparses) {
          histos.fill(HIST("hSparseRapLambdaLambda"), particle1.M(), particle2.M(), cosThetaDiff, deltaRap, weight);
          histos.fill(HIST("hSparsePhiLambdaLambda"), particle1.M(), particle2.M(), cosThetaDiff, dphi_pair, weight);
          histos.fill(HIST("hSparsePairMassLambdaLambda"), particle1.M(), particle2.M(), cosThetaDiff, pairDummy.M(), weight);
        }
      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("hSparseLambdaAntiLambda"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, weight);
        if (fillHistConfig.fillAnalysisSparses) {
          histos.fill(HIST("hSparseLambdaAntiLambdaAnalysis"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, deltaRap, std::abs(dphi_pair), weight);
        }
        if (useAdditionalHisto || fillHistConfig.fillAdditionalSparses) {
          histos.fill(HIST("hSparseRapLambdaAntiLambda"), particle1.M(), particle2.M(), cosThetaDiff, deltaRap, weight);
          histos.fill(HIST("hSparsePhiLambdaAntiLambda"), particle1.M(), particle2.M(), cosThetaDiff, dphi_pair, weight);
          histos.fill(HIST("hSparsePairMassLambdaAntiLambda"), particle1.M(), particle2.M(), cosThetaDiff, pairDummy.M(), weight);
        }
        if (fillHistConfig.fillkStarSparses) {
          histos.fill(HIST("hSparseLambdaAntiLambda_kStar"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, kStar_pp, weight);
        }

      } else if (tag1 == 1 && tag2 == 0) {
        histos.fill(HIST("hSparseAntiLambdaLambda"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, weight);
        if (fillHistConfig.fillAnalysisSparses) {
          histos.fill(HIST("hSparseAntiLambdaLambdaAnalysis"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, deltaRap, std::abs(dphi_pair), weight);
        }
        if (useAdditionalHisto || fillHistConfig.fillAdditionalSparses) {
          histos.fill(HIST("hSparseRapAntiLambdaLambda"), particle1.M(), particle2.M(), cosThetaDiff, deltaRap, weight);
          histos.fill(HIST("hSparsePhiAntiLambdaLambda"), particle1.M(), particle2.M(), cosThetaDiff, dphi_pair, weight);
          histos.fill(HIST("hSparsePairMassAntiLambdaLambda"), particle1.M(), particle2.M(), cosThetaDiff, pairDummy.M(), weight);
        }
        if (fillHistConfig.fillkStarSparses) {
          histos.fill(HIST("hSparseAntiLambdaLambda_kStar"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, kStar_pp, weight);
        }
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("hSparseAntiLambdaAntiLambda"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, weight);
        if (fillHistConfig.fillAnalysisSparses) {
          histos.fill(HIST("hSparseAntiLambdaAntiLambdaAnalysis"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, deltaRap, std::abs(dphi_pair), weight);
        }
        if (useAdditionalHisto || fillHistConfig.fillAdditionalSparses) {
          histos.fill(HIST("hSparseRapAntiLambdaAntiLambda"), particle1.M(), particle2.M(), cosThetaDiff, deltaRap, weight);
          histos.fill(HIST("hSparsePhiAntiLambdaAntiLambda"), particle1.M(), particle2.M(), cosThetaDiff, dphi_pair, weight);
          histos.fill(HIST("hSparsePairMassAntiLambdaAntiLambda"), particle1.M(), particle2.M(), cosThetaDiff, pairDummy.M(), weight);
        }

        if (fillHistConfig.fillkStarSparses) {
          histos.fill(HIST("hSparseAntiLambdaAntiLambda_kStar"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, kStar_pp, weight);
        }
      }

    } else if (datatype == 1) {
      double weight = mixpairweight;

      if (useweight) {
        const double epsWeightTotal = epsWeightReplaced * epsWeightFixed;

        if (!std::isfinite(epsWeightTotal) || epsWeightTotal <= 0.0) {
          return;
        }
        weight = mixpairweight / epsWeightTotal;
      }

      // This is the pure mixing-correction weight.
      // Do not include NUA here, because TGT/REP/FIX QA maps were filled without NUA.
      const double weightMixingQA = weight;

      if (useweight) {
        fillFinalWeightedMixingQA(tag1, tag2, ccdbMapLeg, replacedPos, particle1, particle2, weightMixingQA);
      }

      weight *= pairNUAWeight;
      if (!std::isfinite(weight) || weight <= 0.0) {
        return;
      }

      histos.fill(HIST("XiQA/ChannelsME"), 2*tag1 + tag2, weight);
      histos.fill(HIST("XiQA/PairME"), 2*tag1 + tag2, particle1.M(), particle2.M(), cosThetaDiff, deltaR, mx1 > 0 ? mx1 : 1.2595f, mx2 > 0 ? mx2 : 1.2595f, weight);
      if (tag1 == 0 && tag2 == 0) {
        if (replacedLeg == 1 || replacedLeg == 2) {
          if (fillHistConfig.fillBasicQAHistos) {
            histos.fill(HIST("hPtYMix"), particle1.Pt(), particle1.Rapidity(), nuaWeight1 * mixpairweight);
          }
          if (fillHistConfig.fillBasicQAHistos) {
            histos.fill(HIST("hPhiEtaMix"), dphi1, particle1.Eta(), nuaWeight1 * mixpairweight);
          }
        }
        histos.fill(HIST("hSparseLambdaLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, weight);

        if (fillHistConfig.fillkStarSparses) {
          histos.fill(HIST("hSparseLambdaLambdaMixed_kStar"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, kStar_pp, weight);
        }

        if (fillHistConfig.fillAnalysisSparses) {
          histos.fill(HIST("hSparseLambdaLambdaMixedAnalysis"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, deltaRap, std::abs(dphi_pair), weight);
        }
        if (useAdditionalHisto || fillHistConfig.fillAdditionalSparses) {
          histos.fill(HIST("hSparseRapLambdaLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaRap, weight);
          histos.fill(HIST("hSparsePhiLambdaLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, dphi_pair, weight);
          histos.fill(HIST("hSparsePairMassLambdaLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, pairDummy.M(), weight);
        }

      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("hSparseLambdaAntiLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, weight);
        if (fillHistConfig.fillAnalysisSparses) {
          histos.fill(HIST("hSparseLambdaAntiLambdaMixedAnalysis"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, deltaRap, std::abs(dphi_pair), weight);
        }
        if (useAdditionalHisto || fillHistConfig.fillAdditionalSparses) {
          histos.fill(HIST("hSparseRapLambdaAntiLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaRap, weight);
          histos.fill(HIST("hSparsePhiLambdaAntiLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, dphi_pair, weight);
          histos.fill(HIST("hSparsePairMassLambdaAntiLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, pairDummy.M(), weight);
        }
        if (fillHistConfig.fillkStarSparses) {
          histos.fill(HIST("hSparseLambdaAntiLambdaMixed_kStar"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, kStar_pp, weight);
        }
      } else if (tag1 == 1 && tag2 == 0) {
        histos.fill(HIST("hSparseAntiLambdaLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, weight);
        if (fillHistConfig.fillAnalysisSparses) {
          histos.fill(HIST("hSparseAntiLambdaLambdaMixedAnalysis"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, deltaRap, std::abs(dphi_pair), weight);
        }
        if (useAdditionalHisto || fillHistConfig.fillAdditionalSparses) {
          histos.fill(HIST("hSparseRapAntiLambdaLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaRap, weight);
          histos.fill(HIST("hSparsePhiAntiLambdaLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, dphi_pair, weight);
          histos.fill(HIST("hSparsePairMassAntiLambdaLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, pairDummy.M(), weight);
        }
        if (fillHistConfig.fillkStarSparses) {
          histos.fill(HIST("hSparseAntiLambdaLambdaMixed_kStar"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, kStar_pp, weight);
        }
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("hSparseAntiLambdaAntiLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, weight);
        if (fillHistConfig.fillAnalysisSparses) {
          histos.fill(HIST("hSparseAntiLambdaAntiLambdaMixedAnalysis"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, deltaRap, std::abs(dphi_pair), weight);
        }
        if (useAdditionalHisto || fillHistConfig.fillAdditionalSparses) {
          histos.fill(HIST("hSparseRapAntiLambdaAntiLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaRap, weight);
          histos.fill(HIST("hSparsePhiAntiLambdaAntiLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, dphi_pair, weight);
          histos.fill(HIST("hSparsePairMassAntiLambdaAntiLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, pairDummy.M(), weight);
        }
        if (fillHistConfig.fillkStarSparses) {
          histos.fill(HIST("hSparseAntiLambdaAntiLambdaMixed_kStar"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, kStar_pp, weight);
        }
      }
    }
  }
  static inline int pairTypeCode(int tag1, int tag2)
  {
    if (tag1 == 0 && tag2 == 0) {
      return 0; // LL
    } else if (tag1 == 0 && tag2 == 1) {
      return 1; // LAL
    } else if (tag1 == 1 && tag2 == 0) {
      return 2; // ALL
    } else {
      return 3; // ALAL
    }
  }

  template <typename LV>
  void fillReplacementControlMap(int tag1, int tag2, int leg, bool isTarget, LV const& particle, float weight)
  {

    if (!fillHistConfig.fillReplacementQAHistos) {
      return;
    }
    const double pt = particle.Pt();
    const double phi = RecoDecay::constrainAngle(particle.Phi(), 0.0F, harmonic);

    double etaOrY = particle.Eta();
    if (userapidity) {
      etaOrY = particle.Rapidity();
    }

    if (leg == 1 && isTarget) {
      if (tag1 == 0 && tag2 == 0) {
        histos.fill(HIST("TGT_LL_leg1"), phi, etaOrY, pt, weight);
      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("TGT_LAL_leg1"), phi, etaOrY, pt, weight);
      } else if (tag1 == 1 && tag2 == 0) {
        histos.fill(HIST("TGT_ALL_leg1"), phi, etaOrY, pt, weight);
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("TGT_ALAL_leg1"), phi, etaOrY, pt, weight);
      }
      return;
    }

    if (leg == 1 && !isTarget) {

      // Raw REP map: used to produce CCDB weight.
      if (tag1 == 0 && tag2 == 0) {
        histos.fill(HIST("REP_LL_leg1"), phi, etaOrY, pt, weight);
      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("REP_LAL_leg1"), phi, etaOrY, pt, weight);
      } else if (tag1 == 1 && tag2 == 0) {
        histos.fill(HIST("REP_ALL_leg1"), phi, etaOrY, pt, weight);
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("REP_ALAL_leg1"), phi, etaOrY, pt, weight);
      }
      // Correct weighted REP QA is filled in fillHistograms(), after the exact final weight is computed.
      return;
    }

    if (leg == 2 && isTarget) {
      if (tag1 == 0 && tag2 == 0) {
        histos.fill(HIST("TGT_LL_leg2"), phi, etaOrY, pt, weight);
      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("TGT_LAL_leg2"), phi, etaOrY, pt, weight);
      } else if (tag1 == 1 && tag2 == 0) {
        histos.fill(HIST("TGT_ALL_leg2"), phi, etaOrY, pt, weight);
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("TGT_ALAL_leg2"), phi, etaOrY, pt, weight);
      }
      return;
    }

    if (leg == 2 && !isTarget) {

      // Raw REP map: used to produce CCDB weight.
      if (tag1 == 0 && tag2 == 0) {
        histos.fill(HIST("REP_LL_leg2"), phi, etaOrY, pt, weight);
      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("REP_LAL_leg2"), phi, etaOrY, pt, weight);
      } else if (tag1 == 1 && tag2 == 0) {
        histos.fill(HIST("REP_ALL_leg2"), phi, etaOrY, pt, weight);
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("REP_ALAL_leg2"), phi, etaOrY, pt, weight);
      }
      // Correct weighted REP QA is filled in fillHistograms(), after the exact final weight is computed.
      return;
    }
  }
  template <typename LV>
  void fillFixedLegControlMap(int tag1, int tag2,
                              int repLeg,
                              bool isTarget,
                              LV const& fixedParticle,
                              float weight)
  {
    if (!fillHistConfig.fillFixedLegQAHistos) {
      return;
    }
    const double pt = fixedParticle.Pt();
    const double phi = RecoDecay::constrainAngle(fixedParticle.Phi(), 0.0F, harmonic);

    double etaOrY = fixedParticle.Eta();
    if (userapidity) {
      etaOrY = fixedParticle.Rapidity();
    }

    if (repLeg == 1) {
      // leg1 is replaced, fixed leg is original leg2
      if (isTarget) {
        if (tag1 == 0 && tag2 == 0) {
          histos.fill(HIST("TGT_FIX_LL_forRepLeg1"), phi, etaOrY, pt, weight);
        } else if (tag1 == 0 && tag2 == 1) {
          histos.fill(HIST("TGT_FIX_LAL_forRepLeg1"), phi, etaOrY, pt, weight);
        } else if (tag1 == 1 && tag2 == 0) {
          histos.fill(HIST("TGT_FIX_ALL_forRepLeg1"), phi, etaOrY, pt, weight);
        } else if (tag1 == 1 && tag2 == 1) {
          histos.fill(HIST("TGT_FIX_ALAL_forRepLeg1"), phi, etaOrY, pt, weight);
        }
      } else {
        if (tag1 == 0 && tag2 == 0) {
          histos.fill(HIST("SUC_FIX_LL_forRepLeg1"), phi, etaOrY, pt, weight);
        } else if (tag1 == 0 && tag2 == 1) {
          histos.fill(HIST("SUC_FIX_LAL_forRepLeg1"), phi, etaOrY, pt, weight);
        } else if (tag1 == 1 && tag2 == 0) {
          histos.fill(HIST("SUC_FIX_ALL_forRepLeg1"), phi, etaOrY, pt, weight);
        } else if (tag1 == 1 && tag2 == 1) {
          histos.fill(HIST("SUC_FIX_ALAL_forRepLeg1"), phi, etaOrY, pt, weight);
        }
      }
      return;
    }

    if (repLeg == 2) {
      // leg2 is replaced, fixed leg is original leg1
      if (isTarget) {
        if (tag1 == 0 && tag2 == 0) {
          histos.fill(HIST("TGT_FIX_LL_forRepLeg2"), phi, etaOrY, pt, weight);
        } else if (tag1 == 0 && tag2 == 1) {
          histos.fill(HIST("TGT_FIX_LAL_forRepLeg2"), phi, etaOrY, pt, weight);
        } else if (tag1 == 1 && tag2 == 0) {
          histos.fill(HIST("TGT_FIX_ALL_forRepLeg2"), phi, etaOrY, pt, weight);
        } else if (tag1 == 1 && tag2 == 1) {
          histos.fill(HIST("TGT_FIX_ALAL_forRepLeg2"), phi, etaOrY, pt, weight);
        }
      } else {
        if (tag1 == 0 && tag2 == 0) {
          histos.fill(HIST("SUC_FIX_LL_forRepLeg2"), phi, etaOrY, pt, weight);
        } else if (tag1 == 0 && tag2 == 1) {
          histos.fill(HIST("SUC_FIX_LAL_forRepLeg2"), phi, etaOrY, pt, weight);
        } else if (tag1 == 1 && tag2 == 0) {
          histos.fill(HIST("SUC_FIX_ALL_forRepLeg2"), phi, etaOrY, pt, weight);
        } else if (tag1 == 1 && tag2 == 1) {
          histos.fill(HIST("SUC_FIX_ALAL_forRepLeg2"), phi, etaOrY, pt, weight);
        }
      }
      return;
    }
  }
  static constexpr int N_STATUS = 2; // v0Status ∈ {0,1}
  struct MatchRef {
    int64_t collisionIdx;
    int64_t rowIndex;
  };

  static inline void limitMatchesToNEvents(std::vector<MatchRef>& matches, int nMixEvents)
  {
    if (nMixEvents <= 0 || matches.empty()) {
      return;
    }
    std::vector<MatchRef> kept;
    kept.reserve(matches.size());

    std::unordered_set<int64_t> usedEvents;
    usedEvents.reserve(nMixEvents * 2);

    for (const auto& m : matches) {
      if (usedEvents.count(m.collisionIdx) || static_cast<int>(usedEvents.size()) < nMixEvents) {
        kept.push_back(m);
        usedEvents.insert(m.collisionIdx);
      }
    }
    matches.swap(kept);
  }

  struct MixBinnerR {
    float ptMin, ptMax, ptStep;
    float etaMin, etaMax, etaStep;
    float phiMin = 0.f;
    float phiMax, phiStep;

    float mMin, mMax;
    float mStep = 0.f;
    int nM_;

    std::vector<double> rEdges;
    int nR_ = 0;

    int nPt_ = 0;
    int nEta_ = 0;
    int nPhi_ = 0;

    MixBinnerR(float ptMin_, float ptMax_, float ptStep_,
               float etaAbsMax, float etaStep_,
               float phiStep_,
               float mMin_, float mMax_, int nMassBins_,
               std::vector<double> rEdges_)
      : ptMin(ptMin_),
        ptMax(ptMax_),
        ptStep(ptStep_),
        etaMin(-etaAbsMax),
        etaMax(+etaAbsMax),
        etaStep(etaStep_),
        phiMax(static_cast<float>(2.0 * TMath::Pi())),
        phiStep(phiStep_),
        mMin(mMin_),
        mMax(mMax_),
        nM_(std::max(1, nMassBins_)),
        rEdges(std::move(rEdges_))
    {
      ptStep = (ptStep > 0.f ? ptStep : 0.1f);
      etaStep = (etaStep > 0.f ? etaStep : 0.1f);
      phiStep = (phiStep > 0.f ? phiStep : 0.1f);

      if (!(mMax > mMin)) {
        mMin = 1.09f;
        mMax = 1.14f;
      }
      mStep = (mMax - mMin) / static_cast<float>(nM_);
      if (!(mStep > 0.f)) {
        nM_ = 5;
        mMin = 1.09f;
        mMax = 1.14f;
        mStep = (mMax - mMin) / static_cast<float>(nM_);
      }

      if (rEdges.size() < 2) {
        rEdges = {3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0};
      }
      nR_ = static_cast<int>(rEdges.size()) - 1;

      nPt_ = std::max(1, static_cast<int>(std::floor((ptMax - ptMin) / ptStep + 0.5f)));
      nEta_ = std::max(1, static_cast<int>(std::floor((etaMax - etaMin) / etaStep + 0.5f)));
      nPhi_ = std::max(1, static_cast<int>(std::ceil((phiMax - phiMin) / phiStep)));
    }

    inline int nPt() const { return nPt_; }
    inline int nEta() const { return nEta_; }
    inline int nPhi() const { return nPhi_; }
    inline int nM() const { return nM_; }
    inline int nR() const { return nR_; }

    inline int binFromValue(float v, float vmin, float step, int nBins) const
    {
      if (!std::isfinite(v) || !std::isfinite(vmin) || !std::isfinite(step) || step <= 0.f || nBins <= 0) {
        return -1;
      }
      const float x = (v - vmin) / step;
      int b = static_cast<int>(std::floor(x + 1e-6f));
      if (b < 0) {
        return -1;
      }
      if (b >= nBins) {
        b = nBins - 1;
      }
      return b;
    }

    inline int ptBin(float pt) const { return binFromValue(pt, ptMin, ptStep, nPt_); }
    inline int etaBin(float eta) const { return binFromValue(eta, etaMin, etaStep, nEta_); }
    inline int phiBin(float phi) const { return binFromValue(phi, phiMin, phiStep, nPhi_); }
    inline int radiusBin(float r) const
    {
      if (!std::isfinite(r) || nR_ <= 0) {
        return -1;
      }
      if (r < rEdges.front() || r >= rEdges.back()) {
        return -1;
      }
      auto it = std::upper_bound(rEdges.begin(), rEdges.end(), static_cast<double>(r));
      return static_cast<int>(it - rEdges.begin()) - 1;
    }
  };

  struct BufferCandR {
    int64_t collisionIdx;
    int64_t rowIndex;
    uint8_t v0Status;
    uint16_t ptBin, etaBin, phiBin, mBin, rBin;
  };

  struct StoredV6Candidate {
    int64_t collisionIdx = -1;
    int64_t globalIdx = -1;
    int run = -1;
    uint64_t df = 0;
    int64_t bachelor = -1;
    float massXi = 0, dcaPV = 0, massK = 0, pidP = 0, pidPi = 0;
    bool fromXi() const { return bachelor >= 0; }
    float dcaV0ToPV() const { return dcaPV; }
    float k0sCompetingMass() const { return massK; }
    float protonTPCNSigma() const { return pidP; }
    float pionTPCNSigma() const { return pidPi; }
    LVLab lab() const { return LVLab(lPt, lEta, lPhi, lMass); }
    LVLab baryon() const { return LVLab(pPt, pEta, pPhi, o2::constants::physics::MassProton); }
    int status = -1;
    bool isDouble = false;
    float cospa = 0.f;
    float radius = 0.f;
    float dcaPos = 0.f;
    float dcaNeg = 0.f;
    float dcaDau = 0.f;
    float lPt = 0.f;
    float lEta = 0.f;
    float lPhi = 0.f;
    float lMass = 0.f;
    float pPt = 0.f;
    float pEta = 0.f;
    float pPhi = 0.f;
    int64_t pIndex = -1;
    int64_t piIndex = -1;

    int v0Status() const { return status; }
    bool doubleStatus() const { return isDouble; }
    float v0Cospa() const { return cospa; }
    float v0Radius() const { return radius; }
    float dcaPositive() const { return dcaPos; }
    float dcaNegative() const { return dcaNeg; }
    float dcaBetweenDaughter() const { return dcaDau; }
    float lambdaPt() const { return lPt; }
    float lambdaEta() const { return lEta; }
    float lambdaPhi() const { return lPhi; }
    float lambdaMass() const { return lMass; }
    float protonPt() const { return pPt; }
    float protonEta() const { return pEta; }
    float protonPhi() const { return pPhi; }
    int64_t protonIndex() const { return pIndex; }
    int64_t pionIndex() const { return piIndex; }
    int64_t globalIndex() const { return globalIdx; }
  };

  struct PendingV6Branch {
    StoredV6Candidate target;
    StoredV6Candidate fixed;
    int colBin = -1;
    int replacedLeg = 1;
    int age = 0;
    uint64_t seed = 0;
  };

  using Cand = StoredV6Candidate;
  struct Event {
    int64_t id = -1;
    float z = 0.f, ft = 0.f;
    std::vector<Cand> entries;
    std::set<std::pair<int64_t, int64_t>> tags;
    int64_t index() const { return id; }
    float posz() const { return z; }
    float cent() const { return ft; }
  };
  struct PendingState {
    std::deque<PendingV6Branch> data;
  };
  PendingState v6Pending;

  static bool hasSharedDaughters(const Cand& a, const Cand& b)
  {
    if (a.df != b.df) {
      return false;
    }
    for (auto i : {a.pIndex, a.piIndex, a.bachelor}) {
      if (i >= 0 && (i == b.pIndex || i == b.piIndex || i == b.bachelor)) {
        return true;
      }
    }
    return false;
  }

  static Cand storeV6Candidate(Cand t, int64_t)
  {
    // An outstanding target will only be used in later DFs. Its former
    // row number must never be compared with a row of the new DF.
    t.globalIdx = -1;
    return t;
  }

  bool pairOK(const Cand& a, const Cand& b) const
  {
    if (xiMode.value == 1) {
      if (a.fromXi() || !b.fromXi()) {
        return false;
      }
    } else if (b.globalIdx <= a.globalIdx) {
      return false;
    }
    return !hasSharedDaughters(a, b);
  }

  template <typename T>
  bool trackOK(T const& track, const Cartesian& p, bool isProton) const
  {
    const double ns = std::abs(isProton ? track.tpcNSigmaPr() : track.tpcNSigmaPi());
    if (xiCheck.value) {
      return !xiCheckPID.value || (track.tpcSignal() > 0 && ns <= 3.);
    }
    if (p.Pt() < dauPtMin.value || std::abs(p.Eta()) > dauEtaMax.value ||
        track.tpcNClsFound() < dauFoundMin.value ||
        (v0Configurations.useCrossedRowsCut.value && track.tpcNClsCrossedRows() < v0Configurations.minTpcNClsCrossedRows.value)) {
      return false;
    }
    return !v0Configurations.useTPCPID.value ||
           (track.tpcSignal() > 0 && ns < (isProton ? v0Configurations.protonTPCNSigmaMax.value : v0Configurations.pionTPCNSigmaMax.value));
  }

  template <bool Cascade, typename Row, typename Collision>
  bool build(Cand& out, const Row& v, const Collision& col, const Daughters& tracks, bool anti)
  {
    const int64_t pos = v.posTrackExtraId(), neg = v.negTrackExtraId();
    auto valid = [&](int64_t id) { return id >= 0 && id < static_cast<int64_t>(tracks.size()); };
    if (!valid(pos) || !valid(neg) || pos == neg) {
      return false;
    }
    out.status = anti ? 1 : 0;
    out.df = frame;
    out.run = col.runNumber();
    out.collisionIdx = v.straCollisionId();
    out.pIndex = anti ? neg : pos;
    out.piIndex = anti ? pos : neg;
    const auto tp = tracks.iteratorAt(out.pIndex);
    const auto ti = tracks.iteratorAt(out.piIndex);
    const double mp = o2::constants::physics::MassProton;
    const double mpi = o2::constants::physics::MassPionCharged;
    Cartesian plus(v.pxpos(), v.pypos(), v.pzpos(), anti ? mpi : mp);
    Cartesian minus(v.pxneg(), v.pyneg(), v.pzneg(), anti ? mp : mpi);
    const auto& p = anti ? minus : plus;
    const auto& pi = anti ? plus : minus;
    const auto l = p + pi;
    if (!(l.Pt() > 0 && p.Pt() > 0 && std::isfinite(l.M()) && std::isfinite(l.Eta()) && std::isfinite(p.Eta()))) {
      return false;
    }
    out.lPt = l.Pt();
    out.lEta = l.Eta();
    out.lPhi = l.Phi();
    out.lMass = l.M();
    out.pPt = p.Pt();
    out.pEta = p.Eta();
    out.pPhi = p.Phi();
    out.radius = v.v0radius();
    out.dcaDau = v.dcaV0daughters();
    out.dcaPos = v.dcapostopv();
    out.dcaNeg = v.dcanegtopv();
    out.pidP = tp.tpcNSigmaPr();
    out.pidPi = ti.tpcNSigmaPi();
    out.massK = (Cartesian(p.Px(), p.Py(), p.Pz(), mpi) + pi).M();
    if constexpr (Cascade) {
      out.bachelor = v.bachTrackExtraId();
      out.massXi = v.mXi();
      if (!valid(out.bachelor) || out.bachelor == pos || out.bachelor == neg || !std::isfinite(out.massXi)) {
        return false;
      }
      histos.fill(HIST("XiQA/Mass"), out.massXi);
      histos.fill(HIST("XiQA/LambdaMass"), out.lMass);
      if (!trackOK(tracks.iteratorAt(out.bachelor), Cartesian(v.pxbach(), v.pybach(), v.pzbach(), mpi), false)) {
        return false;
      }
      out.cospa = v.v0cosPA(v.x(), v.y(), v.z());
      if (!xiCheck.value && (v.cascradius() < xiRMin.value || v.dcacascdaughters() > xiDcaMax.value ||
          std::abs(v.dcabachtopv()) < xiBachDcaMin.value ||
          !(v.casccosPA(col.posX(), col.posY(), col.posZ()) >= xiCosMin.value) ||
          !(out.cospa >= xiLambdaCosMin.value))) {
        return false;
      }
    } else {
      out.cospa = v.v0cosPA();
      out.dcaPV = std::abs(v.dcav0topv());
      if (!xiCheck.value && standardV0Only.value && v.v0Type() != 1) {
        return false;
      }
    }
    if (!trackOK(tp, p, true) || !trackOK(ti, pi, false)) {
      return false;
    }
    if (xiCheck.value) {
      return std::abs(l.M() - lamRef) < 0.005;
    }
    if constexpr (!Cascade) {
      const double dist = std::hypot(v.x()-col.posX(), v.y()-col.posY(), v.z()-col.posZ());
      return (!v0Configurations.useCtauCut.value || dist * lamRef / l.P() <= v0Configurations.maxCtau.value) && selectionV0(out);
    }
    // Lambda from Xi: never use PV-based V0 DCA, pointing or lifetime cuts.
    return l.Pt() >= ptMin.value && l.Pt() <= ptMax.value && std::abs(l.Rapidity()) <= rapidity.value &&
           std::abs(l.Eta()) <= v0eta.value && l.M() >= MassMin.value && l.M() <= MassMax.value &&
           out.dcaDau <= v0Configurations.dcaDaughters.value &&
           (!v0Configurations.useK0sRejection.value || std::abs(out.massK - o2::constants::physics::MassK0Short) >= v0Configurations.confK0sMassWindow.value);
  }

  void process(Events const& events, V0Input const& v0s, XiInput const& cascades, Daughters const& tracks)
  {
    ++frame;
    std::vector<Event> collisions(events.size());
    for (auto const& col : events) {
      histos.fill(HIST("XiQA/Event"), 0.);
      const auto ft = col.centFT0M();
      if (!col.sel8() || !(std::abs(col.posZ()) < xiZMax.value) ||
          (!xiCheck.value && !(ft > centMin.value && ft < centMax.value))) {
        continue;
      }
      auto& e = collisions.at(col.globalIndex());
      e.id = col.globalIndex();
      e.z = col.posZ();
      e.ft = ft;
      histos.fill(HIST("XiQA/Event"), 1.);
    }
    if (xiMode.value != 0) {
      for (auto const& c : cascades) {
        const int64_t id = c.straCollisionId();
        if (id < 0 || id >= static_cast<int64_t>(collisions.size()) || collisions[id].id < 0 || !c.sign()) {
          continue;
        }
        auto& e = collisions[id];
        const auto key = std::make_pair(c.posTrackExtraId(), c.negTrackExtraId());
        Cand x;
        const bool ok = build<true>(x, c, events.iteratorAt(id), tracks, c.sign() > 0);
        // Validation reproduces the earlier loose mass-only tag on the V0 side.
        if (std::abs(x.massXi - xiRef) < 0.005 && std::abs(x.lMass - lamRef) < 0.005 && (xiCheck.value || ok)) {
          e.tags.emplace(key.first, key.second);
        }
        if (ok && x.massXi >= xiMassLow.value && x.massXi < xiMassHigh.value) {
          e.entries.push_back(x);
        }
      }
    }
    if (xiMode.value != 2) {
      for (auto const& v : v0s) {
        const int64_t id = v.straCollisionId();
        if (id < 0 || id >= static_cast<int64_t>(collisions.size()) || collisions[id].id < 0) {
          continue;
        }
        auto& e = collisions[id];
        if (xiMode.value == 1 && xiVetoTagged.value && e.tags.count({v.posTrackExtraId(), v.negTrackExtraId()})) {
          continue;
        }
        Cand l, a;
        const auto col = events.iteratorAt(id);
        const bool okL = build<false>(l, v, col, tracks, false);
        const bool okA = build<false>(a, v, col, tracks, true);
        if ((!okL && !okA) || (okL && okA && fillHistConfig.checkDoubleStatus.value)) {
          continue;
        }
        auto x = okL && (!okA || std::abs(l.lMass-lamRef) < std::abs(a.lMass-lamRef)) ? l : a;
        x.isDouble = okL && okA;
        e.entries.push_back(x);
      }
    }
    std::vector<Cand> pool;
    for (auto& e : collisions) {
      if (e.id < 0) {
        continue;
      }
      for (auto& t : e.entries) {
        t.globalIdx = static_cast<int64_t>(pool.size());
        pool.push_back(t);
        if (fillHistConfig.fillBasicQAHistos.value) {
          histos.fill(HIST("hPtRadiusV0"), t.lPt, t.radius);
          histos.fill(HIST("ptCent"), t.lPt, e.ft);
          histos.fill(HIST("etaCent"), t.lEta, e.ft);
        }
        const double phi = RecoDecay::constrainAngle(t.lPhi, 0.f, harmonic);
        if (t.status == 0) {
          histos.fill(HIST("hEtaPhiLambdaRaw"), phi, t.lEta, getNUAWeight(0, t.lPhi, t.lEta));
        } else {
          histos.fill(HIST("hEtaPhiAntiLambdaRaw"), phi, t.lEta, getNUAWeight(1, t.lPhi, t.lEta));
        }
      }
      bool found = false;
      for (const auto& a : e.entries) {
        for (const auto& b : e.entries) {
          if (!pairOK(a, b)) {
            continue;
          }
          found = true;
          histos.fill(HIST("XiQA/ChannelsSE"), 2*a.status + b.status);
          if (a.status != b.status && fillHistConfig.fillBasicQAHistos.value) {
            histos.fill(HIST("deltaPhiSame"), deltaPhiMinusPiToPi(a.lPhi, b.lPhi));
          }
          fillHistograms(a.status, b.status, a.lab(), b.lab(), a.baryon(), b.baryon(), 0, 1.f, 1, 1, a.massXi, b.massXi);
        }
      }
      if (found) {
        histos.fill(HIST("XiQA/Event"), 2.);
      }
    }
    if (xiMix.value) {
      mixFrame(collisions, pool);
    }
  }
  template <typename TRep, typename TFixed>
  void fillV6MixedBranch(TRep const& replacement, TFixed const& fixed, int replacedLeg, float controlWeight, float mixWeight)
  {
    const auto repProton = ROOT::Math::PtEtaPhiMVector(replacement.protonPt(), replacement.protonEta(), replacement.protonPhi(), o2::constants::physics::MassProton);
    const auto repLambda = ROOT::Math::PtEtaPhiMVector(replacement.lambdaPt(), replacement.lambdaEta(), replacement.lambdaPhi(), replacement.lambdaMass());
    const auto fixedProton = ROOT::Math::PtEtaPhiMVector(fixed.protonPt(), fixed.protonEta(), fixed.protonPhi(), o2::constants::physics::MassProton);
    const auto fixedLambda = ROOT::Math::PtEtaPhiMVector(fixed.lambdaPt(), fixed.lambdaEta(), fixed.lambdaPhi(), fixed.lambdaMass());
    const int repStatus = replacement.v0Status();
    const int fixedStatus = fixed.v0Status();

    if (replacedLeg == 1) {
      fillReplacementControlMap(repStatus, fixedStatus, 1, false, repLambda, controlWeight);
      fillFixedLegControlMap(repStatus, fixedStatus, 1, false, fixedLambda, controlWeight);
      if ((repStatus == 0 && fixedStatus == 1) || (repStatus == 1 && fixedStatus == 0)) {
        if (fillHistConfig.fillBasicQAHistos) {
          histos.fill(HIST("deltaPhiMix"), deltaPhiMinusPiToPi(static_cast<float>(repLambda.Phi()), static_cast<float>(fixedLambda.Phi())), mixWeight);
        }
      }
      if (repStatus == 0 && fixedStatus == 1) {
        fillHistograms(0, 1, repLambda, fixedLambda, repProton, fixedProton, 1, mixWeight, 1, 1, replacement.massXi, fixed.massXi);
      } else if (repStatus == 1 && fixedStatus == 0) {
        fillHistograms(1, 0, repLambda, fixedLambda, repProton, fixedProton, 1, mixWeight, 1, 1, replacement.massXi, fixed.massXi);
      } else {
        fillHistograms(repStatus, fixedStatus, repLambda, fixedLambda, repProton, fixedProton, 1, mixWeight, 1, 1, replacement.massXi, fixed.massXi);
      }
      return;
    }

    fillReplacementControlMap(fixedStatus, repStatus, 2, false, repLambda, controlWeight);
    fillFixedLegControlMap(fixedStatus, repStatus, 2, false, fixedLambda, controlWeight);
    if (fillHistConfig.fillBasicQAHistos) {
      histos.fill(HIST("deltaPhiMix"), deltaPhiMinusPiToPi(static_cast<float>(fixedLambda.Phi()), static_cast<float>(repLambda.Phi())), mixWeight);
    }
    if (fixedStatus == 0 && repStatus == 1) {
      fillHistograms(0, 1, fixedLambda, repLambda, fixedProton, repProton, 1, mixWeight, 2, 2, fixed.massXi, replacement.massXi);
    } else if (fixedStatus == 1 && repStatus == 0) {
      fillHistograms(1, 0, fixedLambda, repLambda, fixedProton, repProton, 1, mixWeight, 2, 2, fixed.massXi, replacement.massXi);
    } else {
      fillHistograms(fixedStatus, repStatus, fixedLambda, repLambda, fixedProton, repProton, 1, mixWeight, 2, 2, fixed.massXi, replacement.massXi);
    }
  }
  static inline size_t linearKeyR(int colBin, int statBin,
                                  int ptBin, int etaBin, int phiBin, int mBin, int rBin,
                                  int nStatus, int nPt, int nEta, int nPhi, int nM, int nR)
  {
    return (((((((static_cast<size_t>(colBin) * nStatus + statBin) * nPt + ptBin) * nEta + etaBin) * nPhi + phiBin) * nM + mBin) * nR + rBin));
  }

  static inline float phi0To2Pi(float phi)
  {
    // harmonic=1, min=0 => [0, 2pi)
    return RecoDecay::constrainAngle(phi, 0.0f, 1);
  }

  static inline float deltaPhiMinusPiToPi(float phiA, float phiB)
  {
    // returns in [-pi, pi)
    const float d = phi0To2Pi(phiA) - phi0To2Pi(phiB);
    return RecoDecay::constrainAngle(d, -TMath::Pi(), 1);
  }

  static inline float absDeltaPhi(float phiA, float phiB)
  {
    return std::abs(deltaPhiMinusPiToPi(phiA, phiB));
  }

  // symmetric neighbors for phi with periodic wrap at 0/2pi
  static inline void collectNeighborBinsPhi(int b, int nPhi, int nNeighbor, std::vector<int>& out)
  {
    out.clear();
    if (nPhi <= 0 || b < 0 || b >= nPhi) {
      return;
    }

    if (2 * nNeighbor + 1 >= nPhi) {
      out.reserve(nPhi);
      for (int bb = 0; bb < nPhi; ++bb) {
        out.push_back(bb);
      }
      return;
    }

    out.reserve(2 * nNeighbor + 1);
    for (int d = -nNeighbor; d <= nNeighbor; ++d) {
      int bb = (b + d) % nPhi;
      if (bb < 0) {
        bb += nPhi;
      }
      out.push_back(bb);
    }

    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
  }

  static inline void collectNeighborBinsClamp(int b, int nBins, int nNeighbor, std::vector<int>& out)
  {
    out.clear();
    out.reserve(2 * nNeighbor + 1);
    for (int d = -nNeighbor; d <= nNeighbor; ++d) {
      const int bb = b + d;
      if (bb >= 0 && bb < nBins) {
        out.push_back(bb);
      }
    }
  }
  static inline void collectNeighborBinsMass(int b, int nBins, int nNeighbor, std::vector<int>& out)
  {
    out.clear();
    out.reserve(2 * nNeighbor + 1);

    for (int d = -nNeighbor; d <= nNeighbor; ++d) {
      const int bb = b + d;
      if (bb >= 0 && bb < nBins) {
        out.push_back(bb);
      }
    }

    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
  }

  static inline int getMassRegionFromEdges(float m, const std::vector<float>& edges)
  {
    if (edges.size() != 4) {
      return -1;
    }

    if (m >= edges[0] && m < edges[1]) {
      return 0; // low sideband
    }
    if (m >= edges[1] && m < edges[2]) {
      return 1; // signal
    }
    if (m >= edges[2] && m < edges[3]) {
      return 2; // high sideband
    }

    return -1;
  }
  static inline int getMassMixClassFromEdges(float m, const std::vector<float>& edges)
  {
    // no mass separation
    if (edges.size() == 2) {
      if (m >= edges[0] && m < edges[1]) {
        return 0;
      }
      return -1;
    }

    // 3 regions: SB low, signal, SB high
    if (edges.size() == 4) {
      if (m >= edges[0] && m < edges[1]) {
        return 0; // low sideband
      }
      if (m >= edges[1] && m < edges[2]) {
        return 1; // signal
      }
      if (m >= edges[2] && m < edges[3]) {
        return 0; // high sideband merged with low sideband
      }
      return -1;
    }

    return -1;
  }
  static inline uint64_t splitmix64(uint64_t x)
  {
    // simple deterministic hash for reproducible shuffling
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
  }

  void mixFrame(const std::vector<Event>& collisions, const std::vector<Cand>& pool)
  {
    MixBinnerR mb{
      ptMin.value,
      ptMax.value,
      ptMix.value,
      v0Configurations.v0etaMixBuffer.value,
      etaMix.value,
      phiMix.value,
      MassMin.value,
      MassMax.value,
      cfgV5MassBins.value,
      cfgMixRadiusParam.cfgMixRadiusBins.value};

    const int nStat = N_STATUS;
    const int nPt = mb.nPt();
    const int nEta = mb.nEta();
    const int nPhi = mb.nPhi();
    const int nM = mb.nM();
    const int nR = mb.nR();

    std::unordered_map<size_t, std::vector<BufferCandR>> buffer;
    // -------- PASS 1: fill buffer --------
    for (auto const& col : collisions) {
      if (col.entries.empty()) {
        continue;
      }
      const int colBin = colBinning.getBin(std::make_tuple(col.posz(), col.cent()));
      if (colBin < 0) {
        continue;
      }

      auto const& slice = col.entries;

      for (auto const& t : slice) {

        const int status = static_cast<int>(t.v0Status());
        if (status < 0 || status >= nStat) {
          continue;
        }

        const int ptB = mb.ptBin(t.lambdaPt());

        int etaB = mb.etaBin(t.lambdaEta());
        if (userapidity) {
          const auto lv = ROOT::Math::PtEtaPhiMVector(t.lambdaPt(), t.lambdaEta(), t.lambdaPhi(), t.lambdaMass());
          etaB = mb.etaBin(lv.Rapidity());
        }

        const int phiB = mb.phiBin(RecoDecay::constrainAngle(t.lambdaPhi(), 0.0, harmonic));
        const int mB = getMassMixClassFromEdges(t.lambdaMass(), massMixEdges.value);
        const int rB = mb.radiusBin(t.v0Radius());

        if (ptB < 0 || etaB < 0 || phiB < 0 || mB < 0 || rB < 0) {
          continue;
        }

        const size_t key = linearKeyR(colBin, status, ptB, etaB, phiB, mB, rB,
                                      nStat, nPt, nEta, nPhi, nM, nR);

        buffer[key].push_back(BufferCandR{
          .collisionIdx = col.index(),
          .rowIndex = t.globalIndex(),
          .v0Status = static_cast<uint8_t>(status),
          .ptBin = static_cast<uint16_t>(ptB),
          .etaBin = static_cast<uint16_t>(etaB),
          .phiBin = static_cast<uint16_t>(phiB),
          .mBin = static_cast<uint16_t>(mB),
          .rBin = static_cast<uint16_t>(rB)});
      }
    }

    const int nN_pt = std::max(0, cfgV5NeighborPt.value);
    const int nN_eta = std::max(0, cfgV5NeighborEta.value);
    const int nN_phi = std::max(0, cfgV5NeighborPhi.value);

    std::vector<int> ptBins, etaBins, phiBins;
    std::vector<MatchRef> matches1, matches2;
    matches1.reserve(256);
    matches2.reserve(256);

    auto collectMatchesForReplacedLeg = [&](auto const& tRep, auto const& tKeep, int colBin, int64_t curColIdx, std::vector<MatchRef>& matches) {
      matches.clear();

      const int status = static_cast<int>(tRep.v0Status());
      if (status < 0 || status >= nStat) {
        return;
      }

      const int ptB = mb.ptBin(tRep.lambdaPt());

      int etaB = mb.etaBin(tRep.lambdaEta());
      if (userapidity) {
        const auto lv = ROOT::Math::PtEtaPhiMVector(tRep.lambdaPt(), tRep.lambdaEta(), tRep.lambdaPhi(), tRep.lambdaMass());
        etaB = mb.etaBin(lv.Rapidity());
      }

      const int phiB = mb.phiBin(RecoDecay::constrainAngle(tRep.lambdaPhi(), 0.0, harmonic));
      const int mB = getMassMixClassFromEdges(tRep.lambdaMass(), massMixEdges.value);
      const int rB = mb.radiusBin(tRep.v0Radius());

      if (ptB < 0 || etaB < 0 || phiB < 0 || mB < 0 || rB < 0) {
        return;
      }
      auto collectFromBins = [&](const std::vector<int>& ptUseBins,
                                 const std::vector<int>& etaUseBins,
                                 const std::vector<int>& phiUseBins) {
        for (const auto& ptUse : ptUseBins) {
          for (const auto& etaUse : etaUseBins) {
            for (const auto& phiUse : phiUseBins) {
              const auto hit = buffer.find(linearKeyR(colBin, status, ptUse, etaUse, phiUse, mB, rB,
                                                       nStat, nPt, nEta, nPhi, nM, nR));
              if (hit == buffer.end()) {
                continue;
              }
              const auto& vec = hit->second;

              for (auto const& bc : vec) {
                if (bc.collisionIdx == curColIdx) {
                  continue;
                }

                auto tX = pool.at(static_cast<uint64_t>(bc.rowIndex));

                if (!checkKinematics(tRep, tX)) {
                  continue;
                }

                if (tX.globalIndex() == tRep.globalIndex()) {
                  continue;
                }
                if (tX.globalIndex() == tKeep.globalIndex()) {
                  continue;
                }

                if (hasSharedDaughters(tX, tKeep)) {
                  continue;
                }
                if (hasSharedDaughters(tX, tRep)) {
                  continue;
                }

                matches.push_back(MatchRef{.collisionIdx = bc.collisionIdx, .rowIndex = bc.rowIndex});
              }
            }
          }
        }
      };

      matches.clear();

      // 1) exact bin first
      ptBins.clear();
      etaBins.clear();
      phiBins.clear();

      ptBins.push_back(ptB);
      etaBins.push_back(etaB);
      phiBins.push_back(phiB);

      collectFromBins(ptBins, etaBins, phiBins);

      // 2) if exact bin gives fewer than required matches, also search neighbors
      const int targetMatches = (cfgV5MaxMatches.value > 0) ? cfgV5MaxMatches.value : 1;

      if (static_cast<int>(matches.size()) < targetMatches) {
        std::vector<int> ptBinsN, etaBinsN, phiBinsN;
        collectNeighborBinsClamp(ptB, nPt, nN_pt, ptBinsN);
        collectNeighborBinsClamp(etaB, nEta, nN_eta, etaBinsN);
        collectNeighborBinsPhi(phiB, nPhi, nN_phi, phiBinsN);

        for (const auto& ptUse : ptBinsN) {
          for (const auto& etaUse : etaBinsN) {
            for (const auto& phiUse : phiBinsN) {
              if (ptUse == ptB && etaUse == etaB && phiUse == phiB) {
                continue;
              }

              const auto hit = buffer.find(linearKeyR(colBin, status, ptUse, etaUse, phiUse, mB, rB,
                                                       nStat, nPt, nEta, nPhi, nM, nR));
              if (hit == buffer.end()) {
                continue;
              }
              const auto& vec = hit->second;

              for (auto const& bc : vec) {
                if (bc.collisionIdx == curColIdx) {
                  continue;
                }

                auto tX = pool.at(static_cast<uint64_t>(bc.rowIndex));

                if (!checkKinematics(tRep, tX)) {
                  continue;
                }

                if (tX.globalIndex() == tRep.globalIndex()) {
                  continue;
                }
                if (tX.globalIndex() == tKeep.globalIndex()) {
                  continue;
                }

                if (hasSharedDaughters(tX, tKeep)) {
                  continue;
                }
                if (hasSharedDaughters(tX, tRep)) {
                  continue;
                }

                matches.push_back(MatchRef{.collisionIdx = bc.collisionIdx, .rowIndex = bc.rowIndex});
              }
            }
          }
        }
      }

      std::sort(matches.begin(), matches.end(),
                [](auto const& a, auto const& b) {
                  return std::tie(a.collisionIdx, a.rowIndex) < std::tie(b.collisionIdx, b.rowIndex);
                });
      matches.erase(std::unique(matches.begin(), matches.end(),
                                [](auto const& a, auto const& b) {
                                  return a.collisionIdx == b.collisionIdx && a.rowIndex == b.rowIndex;
                                }),
                    matches.end());
    };

    auto downsampleMatches = [&](std::vector<MatchRef>& matches, uint64_t seedBase) {
      if (cfgV5MaxMatches.value > 0 && static_cast<int>(matches.size()) > cfgV5MaxMatches.value) {
        uint64_t seed = cfgMixSeed.value ^ splitmix64(seedBase);
        const int K = cfgV5MaxMatches.value;
        for (int i = 0; i < K; ++i) {
          seed = splitmix64(seed);
          const int j = i + static_cast<int>((seed % static_cast<uint64_t>((matches.size() - i))));
          std::swap(matches[i], matches[j]);
        }
        matches.resize(K);
      }
    };

    const size_t pendingAtStart = v6Pending.data.size();
    size_t pendingMatched = 0;
    size_t pendingExpired = 0;
    size_t pendingAdded = 0;
    if (!cfgV6CarryUnmatched) {
      v6Pending.data.clear();
    } else {
      for (auto it = v6Pending.data.begin(); it != v6Pending.data.end();) {
        auto& pending = *it;
        ++pending.age;
        if (cfgV6MaxPendingAge.value > 0 && pending.age > cfgV6MaxPendingAge.value) {
          ++pendingExpired;
          it = v6Pending.data.erase(it);
          continue;
        }

        auto& matches = pending.replacedLeg == 1 ? matches1 : matches2;
        collectMatchesForReplacedLeg(pending.target, pending.fixed, pending.colBin, -1, matches);
        limitMatchesToNEvents(matches, nEvtMixing.value);
        downsampleMatches(matches, pending.seed ^ splitmix64(static_cast<uint64_t>(pending.age)));

        int nAccepted = 0;
        for (auto const& m : matches) {
          auto replacement = pool.at(static_cast<uint64_t>(m.rowIndex));
          if (!checkKinematics(pending.target, replacement)) {
            continue;
          }
          if (replacement.globalIndex() == pending.target.globalIndex() || replacement.globalIndex() == pending.fixed.globalIndex()) {
            continue;
          }
          if (hasSharedDaughters(replacement, pending.target) || hasSharedDaughters(replacement, pending.fixed)) {
            continue;
          }
          ++nAccepted;
        }

        if (nAccepted == 0) {
          ++it;
          continue;
        }

        const float controlWeight = 1.0f / static_cast<float>(nAccepted);
        const float branchNorm = cfgMixLegMode.value == 2 ? 0.5f : 1.0f;
        const float mixWeight = branchNorm * controlWeight;
        for (auto const& m : matches) {
          auto replacement = pool.at(static_cast<uint64_t>(m.rowIndex));
          if (!checkKinematics(pending.target, replacement)) {
            continue;
          }
          if (replacement.globalIndex() == pending.target.globalIndex() || replacement.globalIndex() == pending.fixed.globalIndex()) {
            continue;
          }
          if (hasSharedDaughters(replacement, pending.target) || hasSharedDaughters(replacement, pending.fixed)) {
            continue;
          }
          fillV6MixedBranch(replacement, pending.fixed, pending.replacedLeg, controlWeight, mixWeight);
        }
        ++pendingMatched;
        it = v6Pending.data.erase(it);
      }
    }

    // -------- PASS 2: configurable one-leg / two-leg mixing --------
    for (auto const& col1 : collisions) {
      if (col1.entries.size() < 2) {
        continue;
      }
      const int colBin = colBinning.getBin(std::make_tuple(col1.posz(), col1.cent()));
      if (colBin < 0) {
        continue;
      }

      const int64_t curColIdx = col1.index();
      for (auto const& t1 : col1.entries) {
        for (auto const& t2 : col1.entries) {
          if (!pairOK(t1, t2)) {
            continue;
          }
          const bool doMixLeg1 = (cfgMixLegMode.value == 0 || cfgMixLegMode.value == 2);
          const bool doMixLeg2 = (cfgMixLegMode.value == 1 || cfgMixLegMode.value == 2);

          // Fill TGT maps before searching for replacements.  This makes TGT the
          // true same-event target phase space for the selected pair, matching the
          // hPtYSame definition.  REP below is filled only for accepted replacements.
          if (doMixLeg1) {
            fillReplacementControlMap(t1.v0Status(), t2.v0Status(), 1, true,
                                      ROOT::Math::PtEtaPhiMVector(t1.lambdaPt(), t1.lambdaEta(), t1.lambdaPhi(), t1.lambdaMass()),
                                      1.0f);
            fillFixedLegControlMap(t1.v0Status(), t2.v0Status(), 1, true,
                                   ROOT::Math::PtEtaPhiMVector(t2.lambdaPt(), t2.lambdaEta(), t2.lambdaPhi(), t2.lambdaMass()),
                                   1.0f);
          }
          if (doMixLeg2) {
            fillReplacementControlMap(t1.v0Status(), t2.v0Status(), 2, true,
                                      ROOT::Math::PtEtaPhiMVector(t2.lambdaPt(), t2.lambdaEta(), t2.lambdaPhi(), t2.lambdaMass()),
                                      1.0f);
            fillFixedLegControlMap(t1.v0Status(), t2.v0Status(), 2, true,
                                   ROOT::Math::PtEtaPhiMVector(t1.lambdaPt(), t1.lambdaEta(), t1.lambdaPhi(), t1.lambdaMass()),
                                   1.0f);
          }

          if (doMixLeg1) {
            collectMatchesForReplacedLeg(t1, t2, colBin, curColIdx, matches1);
            limitMatchesToNEvents(matches1, nEvtMixing.value);
            downsampleMatches(matches1, static_cast<uint64_t>(t1.globalIndex()) ^ (splitmix64(static_cast<uint64_t>(t2.globalIndex())) + 0x111ULL) ^ splitmix64(static_cast<uint64_t>(curColIdx)));
          } else {
            matches1.clear();
          }

          if (doMixLeg2) {
            collectMatchesForReplacedLeg(t2, t1, colBin, curColIdx, matches2);
            limitMatchesToNEvents(matches2, nEvtMixing.value);
            downsampleMatches(matches2, static_cast<uint64_t>(t2.globalIndex()) ^ (splitmix64(static_cast<uint64_t>(t1.globalIndex())) + 0x222ULL) ^ splitmix64(static_cast<uint64_t>(curColIdx)));
          } else {
            matches2.clear();
          }
          const int nFill1 = static_cast<int>(matches1.size());
          const int nFill2 = static_cast<int>(matches2.size());
          if (cfgV6CarryUnmatched) {
            const auto hasPendingSpace = [&]() {
              return cfgV6MaxPendingBranches.value <= 0 || static_cast<int>(v6Pending.data.size()) < cfgV6MaxPendingBranches.value;
            };
            if (doMixLeg1 && nFill1 == 0 && hasPendingSpace()) {
              v6Pending.data.push_back({.target = storeV6Candidate(t1, curColIdx),
                                        .fixed = storeV6Candidate(t2, curColIdx),
                                        .colBin = colBin,
                                        .replacedLeg = 1,
                                        .age = 0,
                                        .seed = static_cast<uint64_t>(t1.globalIndex()) ^ splitmix64(static_cast<uint64_t>(t2.globalIndex())) ^ splitmix64(static_cast<uint64_t>(curColIdx))});
              ++pendingAdded;
            }
            if (doMixLeg2 && nFill2 == 0 && hasPendingSpace()) {
              v6Pending.data.push_back({.target = storeV6Candidate(t2, curColIdx),
                                        .fixed = storeV6Candidate(t1, curColIdx),
                                        .colBin = colBin,
                                        .replacedLeg = 2,
                                        .age = 0,
                                        .seed = static_cast<uint64_t>(t2.globalIndex()) ^ splitmix64(static_cast<uint64_t>(t1.globalIndex())) ^ splitmix64(static_cast<uint64_t>(curColIdx))});
              ++pendingAdded;
            }
          }
          if (fillHistConfig.fillBasicQAHistos.value) {
            histos.fill(HIST("hNMEperSE_leg2"), nFill2);
            histos.fill(HIST("hNMEperSE_leg1"), nFill1);
          }
          if (nFill1 <= 0 && nFill2 <= 0) {
            continue;
          }
          // Residual-weight QA needs a leg-specific normalization:
          // TGT_leg is filled once per same-event target candidate with weight 1.
          // REP_leg is the average replacement distribution for that same target.
          const float wSELeg1 = (nFill1 > 0) ? 1.0f / static_cast<float>(nFill1) : 0.0f;
          const float wSELeg2 = (nFill2 > 0) ? 1.0f / static_cast<float>(nFill2) : 0.0f;

          const int nActiveMixBranches = ((doMixLeg1 && nFill1 > 0) ? 1 : 0) +
                                         ((doMixLeg2 && nFill2 > 0) ? 1 : 0);
          float branchNorm = 1.0f;
          if (cfgMixLegMode.value == 2) {
            branchNorm = cfgV6CarryUnmatched ? 0.5f : 1.0f / static_cast<float>(nActiveMixBranches);
          }
          const float finalMixWeightLeg1 = branchNorm * wSELeg1;
          const float finalMixWeightLeg2 = branchNorm * wSELeg2;

          for (const auto& m : matches1) {
            fillV6MixedBranch(pool.at(m.rowIndex), t2, 1, wSELeg1, finalMixWeightLeg1);
          }
          for (const auto& m : matches2) {
            fillV6MixedBranch(pool.at(m.rowIndex), t1, 2, wSELeg2, finalMixWeightLeg2);
          }
        }
      }
    }
    if (cfgV6LogPending) {
      LOGF(info, "MEV6 data pending branches: carriedIn=%zu matched=%zu expired=%zu newlyPropagated=%zu carriedToNext=%zu",
           pendingAtStart, pendingMatched, pendingExpired, pendingAdded, v6Pending.data.size());
    }
  }
  void endOfStream(EndOfStreamContext&)
  {
    LOGF(info, "Unmatched V6 branches at end: %zu", v6Pending.data.size());
    v6Pending.data.clear();
  }
};
WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<lambdaxispin>(cfgc)};
}
