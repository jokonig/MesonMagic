// CorrectSignal.cxx
// Corrections of the raw yields obtained with ExtractSignal.cxx.
//
// Usage:
//   root -l -b -q 'macros/CorrectSignal.cxx+("config/myConfig.json", "Pi0")'
//
// Inputs:  <outputDir>/ExtractSignal_<meson>_data.root   raw yields of the data
//          <outputDir>/ExtractSignal_<meson>_mc.root     MC true yields (+ MC reconstructed yields for the closure test)
//          input.mc (train output)                       generated mesons: <taskMC>/Generated/<Meson>/hPt
//
// For every raw-yield variation (normalisation region x fit function x integration window):
//   eps(pT)   = N_true,prim(pT) / N_gen(pT)                          (efficiency x acceptance, |y| < yMax;
//                                                                    includes the BR as the generated histogram counts all decays)
//   f_sec(pT) = N_true,sec / (N_true,prim + N_true,sec)               (secondaries from weak decays and hadronic interactions)
//   1/N_ev d2N/(dpT dy)          = N_raw (1 - f_sec) / (eps * N_ev * dpT * dy) * eventNormFactor / signalLoss [/ BR]
//   1/N_ev E d3N/dp3             = 1/(2 pi pT) * 1/N_ev d2N/(dpT dy)
// The true yields are taken with the same integration window as the raw yield of the variation.

#include "../include/Common.h"
#include "../include/Config.h"

#include <TFile.h>
#include <TH1D.h>
#include <TKey.h>
#include <TMath.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

using namespace nmfw;

namespace
{

double ReadNEvents(TFile* f)
{
  auto* p = dynamic_cast<TParameter<double>*>(f->Get("nEvents"));
  if (!p) {
    throw std::runtime_error(std::string("nEvents not found in ") + f->GetName());
  }
  return p->GetVal();
}

/// Sum of the true-yield components for one integration window
TH1D* SumTrue(TFile* fMC, const std::vector<std::string>& comps, const std::string& window, const std::string& name)
{
  TH1D* sum = nullptr;
  for (const auto& comp : comps) {
    const std::string cname = comp.rfind("hs_", 0) == 0 ? comp.substr(3) : comp;
    auto* h = GetObject<TH1D>(fMC, "True/hTrueYield_" + cname + "_" + window, false);
    if (!h) {
      std::cout << "[CorrectSignal] warning: true component " << cname << " not found, ignored" << std::endl;
      continue;
    }
    if (!sum) {
      sum = h;
      sum->SetName(name.c_str());
    } else {
      sum->Add(h);
      delete h;
    }
  }
  if (!sum) {
    throw std::runtime_error("No true-yield components found for window " + window);
  }
  return sum;
}

/// Apply all corrections to a raw-yield histogram
TH1D* Correct(const TH1D* hRaw, const TH1D* hEff, const TH1D* hSecFrac, const TH1D* hSignalLoss, const TH1D* hPtCenter,
              double nEv, double dy, double factor, const std::string& name, bool invariant)
{
  auto* h = static_cast<TH1D*>(hRaw->Clone(name.c_str()));
  h->SetDirectory(nullptr);
  for (int b = 1; b <= h->GetNbinsX(); ++b) {
    const double eff = hEff->GetBinContent(b);
    const double fsec = hSecFrac ? hSecFrac->GetBinContent(b) : 0.;
    const double sl = hSignalLoss ? hSignalLoss->GetBinContent(b) : 1.;
    const double dpt = h->GetBinWidth(b);
    const double pt = hPtCenter->GetBinContent(b);
    double norm = (eff > 0 && nEv > 0 && sl > 0) ? (1. - fsec) * factor / (eff * nEv * dpt * dy * sl) : 0.;
    if (invariant) {
      norm /= (TMath::TwoPi() * pt);
    }
    // statistical uncertainty of the raw yield only (efficiency uncertainty is stored separately)
    h->SetBinContent(b, hRaw->GetBinContent(b) * norm);
    h->SetBinError(b, hRaw->GetBinError(b) * norm);
  }
  return h;
}

/// Generated spectrum per event (optionally invariant)
TH1D* GeneratedYield(const TH1D* hGen, const TH1D* hPtCenter, double nEv, double dy, const std::string& name, bool invariant)
{
  auto* h = static_cast<TH1D*>(hGen->Clone(name.c_str()));
  h->SetDirectory(nullptr);
  for (int b = 1; b <= h->GetNbinsX(); ++b) {
    double norm = nEv > 0 ? 1. / (nEv * h->GetBinWidth(b) * dy) : 0.;
    if (invariant) {
      norm /= (TMath::TwoPi() * hPtCenter->GetBinContent(b));
    }
    h->SetBinContent(b, hGen->GetBinContent(b) * norm);
    h->SetBinError(b, hGen->GetBinError(b) * norm);
  }
  return h;
}

/// All raw-yield variations (hRawYield_<region>_<window>[_<fit function>]) present in the file: {variation name, window name}
std::vector<std::pair<std::string, std::string>> RawYieldVariations(TFile* f, const MesonSettings& meson)
{
  std::vector<std::pair<std::string, std::string>> out;
  for (const auto& r : meson.background.normRegions) {
    for (const auto& func : meson.FitFunctions()) {
      for (const auto& w : meson.windows) {
        const std::string n = meson.VariationName(r.name, w.name, func);
        if (f->Get(("Reco/hRawYield_" + n).c_str())) {
          out.emplace_back(n, w.name);
        }
      }
    }
  }
  return out;
}

} // namespace

// =============================================================================================
void CorrectSignal(const char* configPath, const char* mesonName = "Pi0")
{
  try {
    TH1::AddDirectory(false);
    const auto cfg = LoadConfig(configPath);
    const auto& meson = cfg.GetMeson(mesonName);
    const auto& cc = cfg.correction;
    const double dy = 2. * cc.rapidityMax;
    std::cout << "[CorrectSignal] config " << cfg.name << ", meson " << meson.name << ", |y| < " << cc.rapidityMax << std::endl;

    auto fData = OpenFile(cfg.OutputFile("ExtractSignal", meson.name, "data"));
    auto fMCext = OpenFile(cfg.OutputFile("ExtractSignal", meson.name, "mc"));
    auto fTrain = OpenFile(cfg.fileMC);
    const double nEvData = ReadNEvents(fData.get());
    const double nEvMC = ReadNEvents(fMCext.get());

    auto fOut = OpenFile(cfg.OutputFile("CorrectSignal", meson.name, "results"), "RECREATE");
    TNamed("config", cfg.raw.dump(2).c_str()).Write();
    TParameter<double>("nEventsData", nEvData).Write();
    TParameter<double>("nEventsMC", nEvMC).Write();

    // ---- generated mesons -------------------------------------------------------------------
    std::unique_ptr<TH1> hGenFine(GetObject<TH1>(fTrain.get(), cfg.taskMC + "/Generated/" + meson.trueFolder + "/hPt"));
    auto* hGen = RebinToEdges(hGenFine.get(), meson.ptBins, "hGenerated");
    hGen->SetTitle("generated;#it{p}_{T} (GeV/#it{c});#it{N}_{gen}");
    auto* hMeanPt = MeanInBins(hGenFine.get(), meson.ptBins, "hMeanPt");
    hMeanPt->SetTitle("mean #it{p}_{T} of generated mesons;#it{p}_{T} (GeV/#it{c});#LT#it{p}_{T}#GT (GeV/#it{c})");
    auto* hPtCenter = static_cast<TH1D*>(hMeanPt->Clone("hPtCenter"));
    if (cc.ptCenter == "binCenter") {
      for (int b = 1; b <= hPtCenter->GetNbinsX(); ++b) {
        hPtCenter->SetBinContent(b, hPtCenter->GetBinCenter(b));
      }
    } else if (cc.ptCenter != "meanFromGen") {
      throw std::runtime_error("correction.ptCenter must be binCenter or meanFromGen");
    }

    // ---- optional signal loss -----------------------------------------------------------------
    TH1D* hSignalLoss = nullptr;
    if (cc.applySignalLoss) {
      auto fSL = OpenFile(cc.signalLossFile);
      std::unique_ptr<TH1> hNum(GetObject<TH1>(fSL.get(), cc.signalLossNum));
      std::unique_ptr<TH1> hDen(GetObject<TH1>(fSL.get(), cc.signalLossDen));
      hSignalLoss = RebinToEdges(hNum.get(), meson.ptBins, "hSignalLoss");
      std::unique_ptr<TH1D> hDenR(RebinToEdges(hDen.get(), meson.ptBins, "hSignalLossDen"));
      hSignalLoss->Divide(hSignalLoss, hDenR.get(), 1., 1., "B");
      hSignalLoss->SetTitle("signal loss;#it{p}_{T} (GeV/#it{c});#it{N}_{sel}/#it{N}_{all}");
    }
    double factor = cc.eventNormFactor;
    if (cc.applyBranchingRatio) {
      factor /= meson.branchingRatio;
    }

    // ---- efficiency and secondary fraction per integration window ----------------------------------
    std::map<std::string, TH1D*> hEff, hSecFrac;
    TDirectory* dEff = MkDir(fOut.get(), "Efficiency");
    for (const auto& w : meson.windows) {
      auto* hPrim = SumTrue(fMCext.get(), cc.primaryComponents, w.name, "hTruePrimary_" + w.name);
      auto* e = static_cast<TH1D*>(hPrim->Clone(("hEfficiency_" + w.name).c_str()));
      e->Divide(hPrim, hGen, 1., 1., "B");
      e->SetTitle("efficiency #times acceptance;#it{p}_{T} (GeV/#it{c});#varepsilon #times A");
      hEff[w.name] = e;

      TH1D* fsec = nullptr;
      if (!cc.secondaryComponents.empty()) {
        auto* hSec = SumTrue(fMCext.get(), cc.secondaryComponents, w.name, "hTrueSecondary_" + w.name);
        auto* hAll = static_cast<TH1D*>(hPrim->Clone("hTrueAll"));
        hAll->Add(hSec);
        fsec = static_cast<TH1D*>(hSec->Clone(("hSecondaryFraction_" + w.name).c_str()));
        fsec->Divide(hSec, hAll, 1., 1., "B");
        fsec->SetTitle("secondary fraction;#it{p}_{T} (GeV/#it{c});#it{N}_{sec}/#it{N}_{all}");
        dEff->cd();
        hSec->Write();
        delete hSec;
        delete hAll;
      }
      hSecFrac[w.name] = fsec;
      dEff->cd();
      hPrim->Write();
      e->Write();
      if (fsec) {
        fsec->Write();
      }
      delete hPrim;
    }
    const auto& defW = meson.windows.front().name;
    const auto& defR = meson.background.normRegions.front().name;

    // ---- data -------------------------------------------------------------------------------
    TDirectory* dVar = MkDir(fOut.get(), "Variations");
    std::map<std::string, TH1D*> corrected;
    for (const auto& [var, window] : RawYieldVariations(fData.get(), meson)) {
      std::unique_ptr<TH1D> hRaw(GetObject<TH1D>(fData.get(), "Reco/hRawYield_" + var));
      auto* hInv = Correct(hRaw.get(), hEff.at(window), hSecFrac.at(window), hSignalLoss, hPtCenter, nEvData, dy, factor,
                           "hInvYield_" + var, true);
      hInv->SetTitle(Form("invariant yield;#it{p}_{T} (GeV/#it{c});#frac{1}{2#pi#it{N}_{ev}#it{p}_{T}} #frac{d^{2}#it{N}}{d#it{p}_{T}d#it{y}} ((GeV/#it{c})^{-2})"));
      dVar->cd();
      hInv->Write();
      corrected[var] = hInv;
    }
    const std::string defVar = defR + "_" + defW;
    if (!corrected.count(defVar)) {
      throw std::runtime_error("Default raw yield hRawYield_" + defVar + " not found in data extraction output");
    }
    // ratio of each variation to the default (input for systematic uncertainties)
    TDirectory* dSys = MkDir(fOut.get(), "Systematics");
    for (auto& [var, h] : corrected) {
      if (var == defVar) {
        continue;
      }
      auto* r = static_cast<TH1D*>(h->Clone(("hRatio_" + var).c_str()));
      r->Divide(corrected[defVar]);
      r->SetTitle(Form("%s / default;#it{p}_{T} (GeV/#it{c});ratio", var.c_str()));
      for (int b = 1; b <= r->GetNbinsX(); ++b) {
        r->SetBinError(b, 0.); // fully correlated with the default
      }
      dSys->cd();
      r->Write();
      delete r;
    }

    std::unique_ptr<TH1D> hRawDef(GetObject<TH1D>(fData.get(), "Reco/hRawYield_" + defVar));
    auto* hYield = Correct(hRawDef.get(), hEff.at(defW), hSecFrac.at(defW), hSignalLoss, hPtCenter, nEvData, dy, factor, "hYield", false);
    hYield->SetTitle("yield;#it{p}_{T} (GeV/#it{c});#frac{1}{#it{N}_{ev}} #frac{d^{2}#it{N}}{d#it{p}_{T}d#it{y}} (GeV/#it{c})^{-1}");
    auto* hInvYield = static_cast<TH1D*>(corrected[defVar]->Clone("hInvYield"));

    auto* hGenInvMC = GeneratedYield(hGen, hPtCenter, nEvMC, dy, "hGeneratedInvYield", true);
    hGenInvMC->SetTitle("MC generated;#it{p}_{T} (GeV/#it{c});#frac{1}{2#pi#it{N}_{ev}#it{p}_{T}} #frac{d^{2}#it{N}}{d#it{p}_{T}d#it{y}} ((GeV/#it{c})^{-2})");
    auto* hRatioDataMC = static_cast<TH1D*>(hInvYield->Clone("hRatioDataToMCGen"));
    hRatioDataMC->Divide(hGenInvMC);
    hRatioDataMC->SetTitle("data / MC generated;#it{p}_{T} (GeV/#it{c});data / MC");

    fOut->cd();
    hGen->Write();
    hMeanPt->Write();
    hPtCenter->Write();
    if (hSignalLoss) {
      hSignalLoss->Write();
    }
    hEff.at(defW)->Write("hEfficiency");
    if (hSecFrac.at(defW)) {
      hSecFrac.at(defW)->Write("hSecondaryFraction");
    }
    hRawDef->Write("hRawYield");
    hYield->Write();
    hInvYield->Write();
    hGenInvMC->Write();
    hRatioDataMC->Write();

    // ---- MC closure: MC reconstructed yield corrected with the MC efficiency vs. MC generated ----------
    if (fMCext->Get(("Reco/hRawYield_" + defVar).c_str())) {
      std::unique_ptr<TH1D> hRawMC(GetObject<TH1D>(fMCext.get(), "Reco/hRawYield_" + defVar));
      // eventNormFactor / signal loss are not applied: the generated histogram is filled for accepted events only
      auto* hInvMC = Correct(hRawMC.get(), hEff.at(defW), hSecFrac.at(defW), nullptr, hPtCenter, nEvMC, dy, 1., "hMCRecInvYield", true);
      auto* hClosure = static_cast<TH1D*>(hInvMC->Clone("hClosure"));
      hClosure->Divide(hGenInvMC);
      hClosure->SetTitle("MC closure;#it{p}_{T} (GeV/#it{c});corrected MC rec. / MC gen.");
      TDirectory* dCl = MkDir(fOut.get(), "Closure");
      dCl->cd();
      hRawMC->Write("hMCRawYield");
      hInvMC->Write();
      hClosure->Write();
      std::cout << "[CorrectSignal] MC closure (corrected MC rec. / MC gen.):" << std::endl;
      for (int b = 1; b <= hClosure->GetNbinsX(); ++b) {
        std::cout << Form("   pT %5.2f-%5.2f : %.3f +- %.3f", hClosure->GetXaxis()->GetBinLowEdge(b), hClosure->GetXaxis()->GetBinUpEdge(b),
                          hClosure->GetBinContent(b), hClosure->GetBinError(b))
                  << std::endl;
      }
    } else {
      std::cout << "[CorrectSignal] no MC reconstructed yields -> no closure test" << std::endl;
    }

    fOut->Close();
    std::cout << "[CorrectSignal] written " << cfg.OutputFile("CorrectSignal", meson.name, "results") << std::endl;
  } catch (const std::exception& e) {
    std::cerr << "[CorrectSignal] ERROR: " << e.what() << std::endl;
    gSystem->Exit(1);
  }
}
