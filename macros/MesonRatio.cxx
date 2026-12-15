// MesonRatio.cxx
// Ratio of two mesons (e.g. eta/pi0, etaPrime/eta) from the CorrectSignal outputs.
//
// Usage:
//   root -l -b -q 'macros/MesonRatio.cxx+("config/myConfig.json")'                       // all ratios listed in the config
//   root -l -b -q 'macros/MesonRatio.cxx+("config/myConfig.json", "EtaPrime", "Eta")'    // one ratio
//
// Config:  "ratios": [["Eta", "Pi0"], ["EtaPrime", "Eta"]]     (numerator, denominator; default: eta/pi0)
//
// Both mesons are needed in the same pT bins. The denominator is taken
//  1. from a config entry that inherits from the denominator and has exactly the numerator's pT bins
//     (e.g. "Pi0EtaBinning": {"inherit": "Pi0", "ptBins": [<eta bins>]}  or
//           "EtaEtaPrimeBinning": {"inherit": "Eta", "ptBins": [<etaPrime bins>]}),
//     if its CorrectSignal output exists (recommended: extracted directly in the numerator binning), or
//  2. from the denominator itself, merged into the numerator bins (only if all numerator bin edges are denominator edges).
// Explicitly: MesonRatio(config, num, den, denSource) uses the meson entry denSource for the denominator.
//
// The ratio is computed from the yields 1/N_ev d2N/(dpT dy) (not from the invariant yields, whose 1/pT may be evaluated
// at different mean pT for the two mesons). Event normalisation, rapidity interval and eventNormFactor cancel.
// Variations with the same name for both mesons give the ratio variations.
// Output: <outputDir>/<Num>To<Den>_results.root, <outputDir>/plots/<Num>To<Den>/<Num>To<Den>.pdf

#include "../include/Common.h"
#include "../include/Config.h"
#include "../include/Plotting_Class2.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TKey.h>
#include <TMath.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

using namespace nmfw;

namespace mesonratio
{

/// 1/N_ev d2N/(dpT dy) from an invariant yield: Y = inv * 2 pi pT_center
inline TH1D* YieldFromInvariant(TFile* f, const std::string& path, const std::string& name)
{
  std::unique_ptr<TH1D> inv(GetObject<TH1D>(f, path));
  std::unique_ptr<TH1D> ptc(GetObject<TH1D>(f, "hPtCenter"));
  auto* y = static_cast<TH1D*>(inv->Clone(name.c_str()));
  y->SetDirectory(nullptr);
  for (int b = 1; b <= y->GetNbinsX(); ++b) {
    const double s = TMath::TwoPi() * ptc->GetBinContent(b);
    y->SetBinContent(b, inv->GetBinContent(b) * s);
    y->SetBinError(b, inv->GetBinError(b) * s);
  }
  return y;
}

/// Merge a pT-differential yield (per GeV/c) into coarser bins: Y = sum(Y_i dpT_i) / dpT
inline TH1D* MergeDifferential(const TH1D* h, const std::vector<double>& edges, const std::string& name)
{
  auto* out = MakePtHist(name, h->GetTitle(), edges);
  for (size_t i = 0; i + 1 < edges.size(); ++i) {
    const auto [b1, b2] = FindBinRange(h->GetXaxis(), edges[i], edges[i + 1], std::string("denominator yield ") + h->GetName());
    double sum = 0., err2 = 0.;
    for (int b = b1; b <= b2; ++b) {
      const double w = h->GetBinWidth(b);
      sum += h->GetBinContent(b) * w;
      err2 += std::pow(h->GetBinError(b) * w, 2);
    }
    const double dpt = edges[i + 1] - edges[i];
    out->SetBinContent(static_cast<int>(i) + 1, sum / dpt);
    out->SetBinError(static_cast<int>(i) + 1, std::sqrt(err2) / dpt);
  }
  return out;
}

inline bool SameEdges(const std::vector<double>& a, const std::vector<double>& b)
{
  if (a.size() != b.size()) {
    return false;
  }
  for (size_t i = 0; i < a.size(); ++i) {
    if (std::fabs(a[i] - b[i]) > kEdgeTolerance) {
      return false;
    }
  }
  return true;
}

inline std::vector<double> Edges(const TH1* h)
{
  std::vector<double> e;
  for (int b = 1; b <= h->GetNbinsX() + 1; ++b) {
    e.push_back(h->GetXaxis()->GetBinLowEdge(b));
  }
  return e;
}

inline bool HasResults(const AnalysisConfig& cfg, const std::string& meson)
{
  return !gSystem->AccessPathName(cfg.OutputFile("CorrectSignal", meson, "results").c_str());
}

/// Denominator source: an entry inheriting from den with the numerator's pT bins (and results), otherwise den itself
inline std::string FindDenominatorSource(const AnalysisConfig& cfg, const MesonSettings& num, const std::string& den)
{
  for (const auto& m : cfg.mesons) {
    if (m.name != num.name && m.parent == den && SameEdges(m.ptBins, num.ptBins) && HasResults(cfg, m.name)) {
      return m.name;
    }
  }
  for (const auto& m : cfg.mesons) {
    if (m.name != num.name && m.parent == den && SameEdges(m.ptBins, num.ptBins)) {
      std::cout << "[MesonRatio] note: '" << m.name << "' has the " << num.name << " binning but no CorrectSignal output yet -> run extract,correct "
                << m.name << std::endl;
    }
  }
  return den;
}

/// One ratio numerator / denominator
inline void ComputeRatio(const AnalysisConfig& cfg, const std::string& numName, const std::string& denName, std::string denSource)
{
  const auto& num = cfg.GetMeson(numName);
  const auto& den = cfg.GetMeson(denName);
  if (denSource.empty()) {
    denSource = FindDenominatorSource(cfg, num, denName);
  } else {
    cfg.GetMeson(denSource); // must exist
  }
  const std::string tag = num.name + "To" + den.name;
  const std::string label = num.latex + "/" + den.latex;
  std::cout << "[MesonRatio] " << tag << ": numerator " << num.name << ", denominator from " << denSource << std::endl;

  auto fNum = OpenFile(cfg.OutputFile("CorrectSignal", num.name, "results"));
  auto fDen = OpenFile(cfg.OutputFile("CorrectSignal", denSource, "results"));
  const auto& edges = num.ptBins;

  // ---- yields in the numerator binning --------------------------------------------------------
  std::unique_ptr<TH1D> hNumY(GetObject<TH1D>(fNum.get(), "hYield"));
  std::unique_ptr<TH1D> hDenFine(GetObject<TH1D>(fDen.get(), "hYield"));
  const bool same = SameEdges(Edges(hNumY.get()), Edges(hDenFine.get()));
  if (!same) {
    std::cout << "[MesonRatio] different binning -> merging the corrected " << denSource << " yield into the " << num.name << " bins" << std::endl;
    try {
      CheckEdges(hDenFine->GetXaxis(), edges, denSource + " binning");
    } catch (const std::exception&) {
      throw std::runtime_error("The " + num.name + " bin edges are not all " + denSource + " bin edges. Add a " + den.name + " entry in the " + num.name +
                               " binning to the config, e.g.\n  \"" + den.name + num.name + "Binning\": { \"inherit\": \"" + den.name +
                               "\", \"ptBins\": [<" + num.name + " bins>] }\nand run: scripts/run.sh <config> extract,correct " + den.name + num.name +
                               "Binning");
    }
  }
  auto toNumBins = [&](TH1D* h, const std::string& name) -> TH1D* {
    if (same) {
      auto* c = static_cast<TH1D*>(h->Clone(name.c_str()));
      c->SetDirectory(nullptr);
      return c;
    }
    return MergeDifferential(h, edges, name);
  };

  std::unique_ptr<TH1D> hDenY(toNumBins(hDenFine.get(), "h" + den.name + "Yield"));
  auto* hRatio = static_cast<TH1D*>(hNumY->Clone(("h" + tag).c_str()));
  hRatio->Divide(hDenY.get());
  hRatio->SetTitle((label + ";#it{p}_{T} (GeV/#it{c});" + label).c_str());

  // ---- MC generated ratio (same MC events for both mesons -> ratio of counts per bin) ----------
  std::unique_ptr<TH1D> hGenNum(GetObject<TH1D>(fNum.get(), "hGenerated"));
  std::unique_ptr<TH1D> hGenDenFine(GetObject<TH1D>(fDen.get(), "hGenerated"));
  std::unique_ptr<TH1D> hGenDen(same ? static_cast<TH1D*>(hGenDenFine->Clone("hGenDen")) : RebinToEdges(hGenDenFine.get(), edges, "hGenDen"));
  auto* hRatioMC = static_cast<TH1D*>(hGenNum->Clone(("h" + tag + "MCGen").c_str()));
  hRatioMC->Divide(hGenDen.get());
  hRatioMC->SetTitle((label + " MC generated;#it{p}_{T} (GeV/#it{c});" + label).c_str());

  // ---- variations present for both mesons ---------------------------------------------------
  std::map<std::string, TH1D*> varRatios;
  if (auto* d = fNum->GetDirectory("Variations")) {
    for (auto* k : *d->GetListOfKeys()) {
      const std::string n = k->GetName();
      if (!fDen->Get(("Variations/" + n).c_str())) {
        continue;
      }
      const std::string var = n.substr(std::string("hInvYield_").size());
      std::unique_ptr<TH1D> yn(YieldFromInvariant(fNum.get(), "Variations/" + n, "hYn"));
      std::unique_ptr<TH1D> ydFine(YieldFromInvariant(fDen.get(), "Variations/" + n, "hYd"));
      std::unique_ptr<TH1D> yd(toNumBins(ydFine.get(), "hYdNum"));
      auto* r = static_cast<TH1D*>(yn->Clone(("h" + tag + "_" + var).c_str()));
      r->Divide(yd.get());
      varRatios[var] = r;
    }
  }

  // ---- output -------------------------------------------------------------------------------
  gSystem->mkdir(cfg.outputDir.c_str(), true);
  const std::string outName = cfg.outputDir + "/" + tag + "_results.root";
  auto fOut = OpenFile(outName, "RECREATE");
  TNamed("denominatorSource", denSource + (same ? " (same binning)" : " (merged into " + num.name + " bins)")).Write();
  hRatio->Write();
  hRatioMC->Write();
  hNumY->Write(("h" + num.name + "Yield").c_str());
  hDenY->Write();
  TDirectory* dVar = MkDir(fOut.get(), "Variations");
  TDirectory* dSys = MkDir(fOut.get(), "Systematics");
  std::vector<TH1D*> sysRatios;
  for (auto& [var, r] : varRatios) {
    dVar->cd();
    r->Write();
    auto* s = static_cast<TH1D*>(r->Clone(("hRatio_" + var).c_str()));
    s->Divide(hRatio);
    for (int b = 1; b <= s->GetNbinsX(); ++b) {
      s->SetBinError(b, 0.);
    }
    dSys->cd();
    s->Write();
    sysRatios.push_back(s);
  }
  fOut->Close();

  std::cout << "[MesonRatio] " << num.name << "/" << den.name << ":" << std::endl;
  for (int b = 1; b <= hRatio->GetNbinsX(); ++b) {
    std::cout << Form("   pT %5.2f-%5.2f : %.4f +- %.4f   (MC gen.: %.4f)", hRatio->GetXaxis()->GetBinLowEdge(b), hRatio->GetXaxis()->GetBinUpEdge(b),
                      hRatio->GetBinContent(b), hRatio->GetBinError(b), hRatioMC->GetBinContent(b))
              << std::endl;
  }

  // ---- plots --------------------------------------------------------------------------------
  const std::string plotDir = cfg.outputDir + "/plots/" + tag;
  gSystem->mkdir(plotDir.c_str(), true);
  gStyle->SetOptStat(0);
  MyPlot plot;
  auto* c = new TCanvas(("c" + tag).c_str(), "", 1000, 900);
  plot.GetCanvas(c, 0.12, 0.14, 0.03, 0.03);
  const std::string pdf = plotDir + "/" + tag + ".pdf";
  const std::string header = "ALICE work in progress;" + cfg.collisionSystem + ";" + label + ", " + cfg.pairType;
  c->Print((pdf + "[").c_str());

  double ymax = 0.;
  for (int b = 1; b <= hRatio->GetNbinsX(); ++b) {
    ymax = std::max(ymax, hRatio->GetBinContent(b) + hRatio->GetBinError(b));
    ymax = std::max(ymax, hRatioMC->GetBinContent(b));
  }
  hRatio->GetYaxis()->SetRangeUser(0., 1.4 * ymax);
  plot.DrawHist(c, hRatio, "pT;" + label, "leg:Data;Draw:pe", kBlack, 20, 1.5, 42, 0.045, 1.1, 1.4);
  plot.DrawHist(c, hRatioMC, "", "leg:MC generated;Draw:pe,same", plot.GetColors(0), 25, 1.5, 42, 0.045, 1.1, 1.4);
  plot.DrawLatex(0.18, 0.92, header, false, 0.035, 42, 0.045);
  plot.DrawLegend(0.6, 0.8, 0.95, 0.93, 42, 0.035);
  c->Print(pdf.c_str());

  for (size_t i = 0; i < sysRatios.size(); i += 6) {
    c->Clear();
    for (size_t j = i; j < std::min(sysRatios.size(), i + 6); ++j) {
      auto* s = sysRatios[j];
      s->GetYaxis()->SetRangeUser(0.7, 1.3);
      const std::string vlabel = std::string(s->GetName()).substr(7);
      plot.DrawHist(c, s, j == i ? "pT;variation / default" : "", "leg:" + vlabel + ";Draw:p" + std::string(j == i ? "" : ",same"), plot.GetColors(j - i),
                    plot.GetMarker(j - i), 1.5, 42, 0.045, 1.1, 1.4);
    }
    plot.DrawLine(edges.front(), 1., edges.back(), 1., 2, 2, kGray + 1);
    plot.DrawLatex(0.18, 0.92, header, false, 0.035, 42, 0.045);
    plot.DrawLegend(0.6, 0.72, 0.95, 0.93, 42, 0.035);
    c->Print(pdf.c_str());
  }
  c->Print((pdf + "]").c_str());
  delete c;
  std::cout << "[MesonRatio] written " << outName << " and " << pdf << std::endl;
}

} // namespace mesonratio

// =============================================================================================
/// numerator empty: all ratios of the config ("ratios"); denominatorSource empty: automatic choice
void MesonRatio(const char* configPath, const char* numerator = "", const char* denominator = "", const char* denominatorSource = "")
{
  try {
    TH1::AddDirectory(false);
    gROOT->SetBatch(true);
    const auto cfg = LoadConfig(configPath);
    if (std::string(numerator).empty()) {
      for (const auto& [n, d] : cfg.ratios) {
        mesonratio::ComputeRatio(cfg, n, d, "");
      }
    } else {
      if (std::string(denominator).empty()) {
        throw std::runtime_error("numerator given without denominator");
      }
      mesonratio::ComputeRatio(cfg, numerator, denominator, denominatorSource);
    }
  } catch (const std::exception& e) {
    std::cerr << "[MesonRatio] ERROR: " << e.what() << std::endl;
    gSystem->Exit(1);
  }
}
