// ExtractSignal.cxx
// Raw-yield extraction for neutral mesons (pi0, eta) from the O2Physics task Pi0EtaToGammaGamma(MC).
//
// Usage (from the framework base directory, ROOT environment loaded):
//   root -l -b -q 'macros/ExtractSignal.cxx+("config/myConfig.json", "Pi0", "data")'
//   root -l -b -q 'macros/ExtractSignal.cxx+("config/myConfig.json", "Pi0", "mc")'
// or simply via scripts/run.sh.
//
// mode "data": same-event / mixed-event of the data task in the data file.
//              The MC file is only needed for the "template" background method.
// mode "mc"  : same-event / mixed-event of the data task run on MC (closure test, if present in the MC file)
//              + MC true reconstructed mesons from the MC task (Pair/<Meson>/hs_Primary, hs_FromWD, ...).
//
// Per pT bin:  project mass for same / mixed event -> scale mixed event (sideband: const or pol1-3 fitted to
//              same/mixed in the normalisation region; or template fit)
//              -> subtract -> fit (Gaussian + exp. tail + pol1) -> integrate around fitted mass.
// Repeated for all background normalisation regions, fit functions and integration windows (systematic variations).
// The default normalisation region / fit function / first integration window define the default result.

#include "../include/Common.h"
#include "../include/Config.h"
#include "../include/SignalFitter.h"

#include <TFile.h>
#include <TH1D.h>
#include <THnSparse.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TSystem.h>

#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

using namespace nmfw;

namespace
{

const std::vector<std::string> kTrueComponents = {"hs_Primary", "hs_FromWD", "hs_FromHS", "hs_FromSameGamma"};

/// Collection of result histograms vs. pT
struct PtHists {
  std::map<std::string, TH1D*> h;
  const std::vector<double>* edges = nullptr;

  TH1D* Get(const std::string& name, const std::string& title = "")
  {
    auto it = h.find(name);
    if (it != h.end()) {
      return it->second;
    }
    auto* hist = MakePtHist(name, title, *edges);
    h[name] = hist;
    return hist;
  }
  void Set(const std::string& name, int bin, double val, double err, const std::string& title = "")
  {
    auto* hist = Get(name, title);
    hist->SetBinContent(bin, val);
    hist->SetBinError(bin, err);
  }
  void Write(TDirectory* d)
  {
    d->cd();
    for (auto& [n, hist] : h) {
      hist->Write(n.c_str(), TObject::kOverwrite);
    }
  }
};

TH1D* PrepareMassHist(TH1D* h, int rebin)
{
  if (rebin > 1) {
    h->Rebin(rebin);
  }
  return h;
}

// ---------------------------------------------------------------------------------------------
// Reconstructed same/mixed event: background subtraction, fit, integration
// ---------------------------------------------------------------------------------------------
void ExtractReco(TFile* fIn, const std::string& pairTask, TFile* fTemplate, const AnalysisConfig& cfg,
                 const MesonSettings& meson, TFile* fOut, double nEvents)
{
  std::unique_ptr<THnSparse> hsSame(GetObject<THnSparse>(fIn, pairTask + "/" + cfg.histSame));
  std::unique_ptr<THnSparse> hsMixed(GetObject<THnSparse>(fIn, pairTask + "/" + cfg.histMixed));
  CheckEdges(hsSame->GetAxis(cfg.sparsePtAxis), meson.ptBins, "same-event pT axis");

  // MC true template (sum of all true components) for the template background method
  std::vector<std::unique_ptr<THnSparse>> templParts;
  const bool useTemplate = meson.background.method == "template";
  if (useTemplate) {
    if (!fTemplate) {
      throw std::runtime_error("Background method 'template' requires the MC file (input.mc)");
    }
    for (const auto& comp : kTrueComponents) {
      auto* hs = GetObject<THnSparse>(fTemplate, cfg.taskMC + "/Pair/" + meson.trueFolder + "/" + comp, false);
      if (hs) {
        templParts.emplace_back(hs);
      }
    }
    if (templParts.empty()) {
      throw std::runtime_error("No MC true histograms found for the template fit in " + std::string(fTemplate->GetName()));
    }
  } else if (meson.background.method != "sideband") {
    throw std::runtime_error("Unknown background method '" + meson.background.method + "' (sideband, template)");
  }

  if (!useTemplate) {
    for (const auto& region : meson.background.normRegions) {
      if (region.ScalingOrder() > 0 && IsOneSided(region, meson.pdgMass)) {
        std::cout << "[ExtractSignal] WARNING: norm region '" << region.name << "' uses " << region.scaling
                  << " scaling but lies on one side of the peak -> the scaling is extrapolated under the peak" << std::endl;
      }
    }
  }

  PtHists res;
  res.edges = &meson.ptBins;
  const auto& defRegion = meson.background.normRegions.front();
  const auto& defWindow = meson.windows.front();

  for (size_t i = 0; i + 1 < meson.ptBins.size(); ++i) {
    const double ptLo = meson.ptBins[i];
    const double ptHi = meson.ptBins[i + 1];
    const int bin = static_cast<int>(i) + 1;
    const int rebin = meson.GetMassRebin(i);
    TDirectory* dBin = MkDir(fOut, "Reco/" + PtBinName(i, ptLo, ptHi));

    auto* hSame = PrepareMassHist(ProjectMass(hsSame.get(), cfg.sparseMassAxis, cfg.sparsePtAxis, ptLo, ptHi, "hSame"), rebin);
    auto* hMixed = PrepareMassHist(ProjectMass(hsMixed.get(), cfg.sparseMassAxis, cfg.sparsePtAxis, ptLo, ptHi, "hMixed"), rebin);
    TH1D* hTemplate = nullptr;
    if (useTemplate) {
      for (auto& part : templParts) {
        auto* hp = PrepareMassHist(ProjectMass(part.get(), 0, 1, ptLo, ptHi, "hTmp"), rebin);
        if (!hTemplate) {
          hTemplate = static_cast<TH1D*>(hp->Clone("hTrueTemplate"));
          hTemplate->SetDirectory(nullptr);
        } else {
          hTemplate->Add(hp);
        }
        delete hp;
      }
    }
    dBin->cd();
    hSame->Write();
    hMixed->Write();
    if (hTemplate) {
      hTemplate->Write();
    }

    if (hSame->Integral() <= 0. || hMixed->Integral() <= 0.) {
      std::cout << "[ExtractSignal] " << meson.name << " pT " << ptLo << "-" << ptHi << ": empty same or mixed event, skipping" << std::endl;
      continue;
    }

    for (const auto& region : meson.background.normRegions) {
      const std::string tag = region.name;
      TH1D* hBack = nullptr;
      TF1* fTempl = nullptr;
      double scale = 0.;
      if (useTemplate) {
        hBack = TemplateBackground(hSame, hMixed, hTemplate, meson, region, "hBackground_" + tag, fTempl);
        scale = hMixed->Integral() > 0 ? hBack->Integral() / hMixed->Integral() : 0.;
      } else {
        // constant or mass-dependent (pol1-3) scaling of the mixed event, fitted in the region's intervals
        TF1* fScale = nullptr;
        TH1D* hRatio = nullptr;
        hBack = ScaledMixedBackground(hSame, hMixed, region, "hBackground_" + tag, fScale, hRatio);
        scale = fScale->Eval(meson.pdgMass); // scale factor at the nominal peak position
        dBin->cd();
        fScale->Write(("fBackgroundScale_" + tag).c_str());
        if (&region == &meson.background.normRegions.front()) {
          hRatio->Write("hRatioSameMixed"); // identical for all regions
        }
        delete fScale;
        delete hRatio;
      }
      auto* hSignal = static_cast<TH1D*>(hSame->Clone(("hSignal_" + tag).c_str()));
      hSignal->SetDirectory(nullptr);
      hSignal->Add(hBack, -1.);

      dBin->cd();
      hBack->Write();
      hSignal->Write();
      if (fTempl) {
        // the template-fit TF1 wraps a C++ lambda and cannot be read back -> store the fitted template
        auto* hTemplScaled = static_cast<TH1D*>(hTemplate->Clone(("hTemplateScaled_" + tag).c_str()));
        hTemplScaled->Scale(fTempl->GetParameter(0));
        hTemplScaled->Write();
        delete hTemplScaled;
        delete fTempl;
      }

      const bool isDefRegion = (&region == &defRegion);
      for (const auto& func : meson.FitFunctions()) {
        const bool isDefFunc = (func == meson.fit.function);
        const std::string fitName = "fSignal_" + tag + (isDefFunc ? "" : "_" + func);
        auto fit = FitPeak(hSignal, meson, func, fitName);
        dBin->cd();
        fit.func->Write();
        if (fit.residual) {
          fit.residual->Write();
        }
        if (isDefRegion && isDefFunc) {
          res.Set("hMass", bin, fit.mass, fit.massErr, "peak position;#it{p}_{T} (GeV/#it{c});#it{M} (GeV/#it{c}^{2})");
          res.Set("hSigma", bin, fit.sigma, fit.sigmaErr, "peak width;#it{p}_{T} (GeV/#it{c});#sigma (GeV/#it{c}^{2})");
          res.Set("hFWHM", bin, fit.fwhm / 2.3548, 0., "FWHM/2.35;#it{p}_{T} (GeV/#it{c});FWHM/2.35 (GeV/#it{c}^{2})");
          res.Set("hLambda", bin, fit.lambda, fit.lambdaErr, "tail parameter;#it{p}_{T} (GeV/#it{c});#lambda (GeV/#it{c}^{2})");
          res.Set("hChi2NDF", bin, fit.chi2ndf, 0., "fit quality;#it{p}_{T} (GeV/#it{c});#chi^{2}/ndf");
          res.Set("hFitStatus", bin, fit.status, 0., "fit status;#it{p}_{T} (GeV/#it{c});status");
          res.Set("hBackgroundScale", bin, scale, 0., "background scale at PDG mass;#it{p}_{T} (GeV/#it{c});scale");
        }

        for (const auto& w : meson.windows) {
          auto y = IntegrateSignal(hSignal, fit, w, hBack);
          const std::string var = meson.VariationName(tag, w.name, func);
          res.Set("hRawYield_" + var, bin, y.yield, y.error, "raw yield;#it{p}_{T} (GeV/#it{c});#it{N}_{raw}");
          if (isDefRegion && isDefFunc && &w == &defWindow) {
            res.Set("hRawYield", bin, y.yield, y.error, "raw yield;#it{p}_{T} (GeV/#it{c});#it{N}_{raw}");
            const double sb = y.background > 0 ? y.yield / y.background : 0.;
            const double signif = (y.yield + y.background) > 0 ? y.yield / std::sqrt(y.yield + y.background) : 0.;
            res.Set("hSB", bin, sb, y.background > 0 ? y.error / y.background : 0., "S/B;#it{p}_{T} (GeV/#it{c});S/B");
            res.Set("hSignificance", bin, signif, 0., "significance;#it{p}_{T} (GeV/#it{c});S/#sqrt{S+B}");
            res.Set("hIntegrationLow", bin, y.low, 0.);
            res.Set("hIntegrationHigh", bin, y.high, 0.);
          }
        }
        delete fit.func;
        delete fit.residual;
      } // fit functions
      delete hBack;
      delete hSignal;
    }
    std::cout << Form("[ExtractSignal] %s pT %5.2f-%5.2f: raw yield = %10.1f +- %8.1f  M = %.4f  sigma = %.4f",
                      meson.name.c_str(), ptLo, ptHi, res.Get("hRawYield")->GetBinContent(bin), res.Get("hRawYield")->GetBinError(bin),
                      res.Get("hMass")->GetBinContent(bin), res.Get("hSigma")->GetBinContent(bin))
              << std::endl;
    delete hSame;
    delete hMixed;
    delete hTemplate;
  }

  // per-event normalisation of all raw-yield histograms
  std::vector<std::string> names;
  for (auto& [n, h] : res.h) {
    if (n.rfind("hRawYield", 0) == 0) {
      names.push_back(n);
    }
  }
  for (const auto& n : names) {
    auto* hn = static_cast<TH1D*>(res.h[n]->Clone((n + "PerEvent").c_str()));
    hn->SetDirectory(nullptr);
    hn->Scale(nEvents > 0 ? 1. / nEvents : 0.);
    hn->GetYaxis()->SetTitle("#it{N}_{raw}/#it{N}_{ev}");
    res.h[n + "PerEvent"] = hn;
  }
  res.Write(MkDir(fOut, "Reco"));
}

// ---------------------------------------------------------------------------------------------
// MC true reconstructed mesons: fit + integration (no background)
// ---------------------------------------------------------------------------------------------
void ExtractTrue(TFile* fIn, const AnalysisConfig& cfg, const MesonSettings& meson, TFile* fOut)
{
  std::map<std::string, std::unique_ptr<THnSparse>> comps;
  for (const auto& comp : kTrueComponents) {
    auto* hs = GetObject<THnSparse>(fIn, cfg.taskMC + "/Pair/" + meson.trueFolder + "/" + comp, false);
    if (hs) {
      comps[comp].reset(hs);
    }
  }
  if (!comps.count("hs_Primary")) {
    throw std::runtime_error("MC true histogram " + cfg.taskMC + "/Pair/" + meson.trueFolder + "/hs_Primary not found");
  }
  CheckEdges(comps["hs_Primary"]->GetAxis(1), meson.ptBins, "MC true pT axis");

  PtHists res;
  res.edges = &meson.ptBins;
  // true peaks contain no combinatorial background -> fit without residual pol1
  const std::string trueFunc = HasTail(meson.fit.function) ? "GausExp" : "Gaus";

  for (size_t i = 0; i + 1 < meson.ptBins.size(); ++i) {
    const double ptLo = meson.ptBins[i];
    const double ptHi = meson.ptBins[i + 1];
    const int bin = static_cast<int>(i) + 1;
    const int rebin = meson.GetMassRebin(i);
    TDirectory* dBin = MkDir(fOut, "True/" + PtBinName(i, ptLo, ptHi));

    std::map<std::string, TH1D*> hists;
    for (auto& [comp, hs] : comps) {
      hists[comp] = PrepareMassHist(ProjectMass(hs.get(), 0, 1, ptLo, ptHi, "hTrue_" + comp.substr(3)), rebin);
      dBin->cd();
      hists[comp]->Write();
    }

    // fit the primary component; all components are integrated in the window around this peak
    auto fit = FitPeak(hists["hs_Primary"], meson, trueFunc, "fTrue_Primary");
    dBin->cd();
    fit.func->Write();
    res.Set("hTrueMass", bin, fit.mass, fit.massErr, "true peak position;#it{p}_{T} (GeV/#it{c});#it{M} (GeV/#it{c}^{2})");
    res.Set("hTrueSigma", bin, fit.sigma, fit.sigmaErr, "true peak width;#it{p}_{T} (GeV/#it{c});#sigma (GeV/#it{c}^{2})");
    res.Set("hTrueFWHM", bin, fit.fwhm / 2.3548, 0., "true FWHM/2.35;#it{p}_{T} (GeV/#it{c});FWHM/2.35 (GeV/#it{c}^{2})");
    res.Set("hTrueLambda", bin, fit.lambda, fit.lambdaErr, "true tail;#it{p}_{T} (GeV/#it{c});#lambda (GeV/#it{c}^{2})");
    res.Set("hTrueFitStatus", bin, fit.status, 0.);

    for (const auto& w : meson.windows) {
      for (auto& [comp, h] : hists) {
        auto y = IntegrateSignal(h, fit, w);
        res.Set("hTrueYield_" + comp.substr(3) + "_" + w.name, bin, y.yield, y.error, "true yield;#it{p}_{T} (GeV/#it{c});#it{N}_{true}");
      }
    }
    // total counts without window (to judge the fraction outside of the integration window)
    for (auto& [comp, h] : hists) {
      double err = 0.;
      const double val = h->IntegralAndError(1, h->GetNbinsX(), err);
      res.Set("hTrueYield_" + comp.substr(3) + "_all", bin, val, err);
      delete h;
    }
    delete fit.func;
  }
  res.Write(MkDir(fOut, "True"));
}

} // namespace

// =============================================================================================
void ExtractSignal(const char* configPath, const char* mesonName = "Pi0", const char* mode = "data")
{
  try {
    TH1::AddDirectory(false);
    const auto cfg = LoadConfig(configPath);
    const auto& meson = cfg.GetMeson(mesonName);
    const std::string smode(mode);
    if (smode != "data" && smode != "mc") {
      throw std::runtime_error("mode must be 'data' or 'mc'");
    }
    std::cout << "[ExtractSignal] config " << cfg.name << ", meson " << meson.name << ", mode " << smode << std::endl;

    // open the inputs first, so that a failure does not leave an empty output file behind
    std::unique_ptr<TFile> fMC;
    if (!cfg.fileMC.empty() && !gSystem->AccessPathName(cfg.fileMC.c_str())) {
      fMC = OpenFile(cfg.fileMC);
    }
    std::unique_ptr<TFile> fData;
    if (smode == "data") {
      fData = OpenFile(cfg.fileData);
    } else if (!fMC) {
      throw std::runtime_error("MC file not found: " + cfg.fileMC);
    }
    const double nEv = smode == "data" ? GetNEvents(fData.get(), cfg, cfg.taskData) : GetNEvents(fMC.get(), cfg, cfg.taskDataInMC);
    std::cout << "[ExtractSignal] number of " << (smode == "data" ? "" : "MC ") << "events: " << nEv << std::endl;

    gSystem->mkdir(cfg.outputDir.c_str(), true);
    auto fOut = OpenFile(cfg.OutputFile("ExtractSignal", meson.name, smode), "RECREATE");
    TNamed("config", cfg.raw.dump(2).c_str()).Write();
    TNamed("meson", meson.name.c_str()).Write();
    TNamed("mode", smode.c_str()).Write();
    TParameter<double>("nEvents", nEv).Write();

    if (smode == "data") {
      ExtractReco(fData.get(), cfg.taskData, fMC.get(), cfg, meson, fOut.get(), nEv);
    } else {
      if (fMC->GetDirectory(cfg.taskDataInMC.c_str())) {
        ExtractReco(fMC.get(), cfg.taskDataInMC, fMC.get(), cfg, meson, fOut.get(), nEv);
      } else {
        std::cout << "[ExtractSignal] data task '" << cfg.taskDataInMC << "' not in MC file -> no MC reconstructed (closure) extraction" << std::endl;
      }
      ExtractTrue(fMC.get(), cfg, meson, fOut.get());
    }
    fOut->Close();
    std::cout << "[ExtractSignal] written " << cfg.OutputFile("ExtractSignal", meson.name, smode) << std::endl;
  } catch (const std::exception& e) {
    std::cerr << "[ExtractSignal] ERROR: " << e.what() << std::endl;
    gSystem->Exit(1);
  }
}
