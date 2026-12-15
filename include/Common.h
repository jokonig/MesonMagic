// Common.h
// Helpers shared by ExtractSignal, CorrectSignal and Plotting:
//  - reading objects from (Hyperloop) AnalysisResults.root files
//  - projecting the THnSparse (mass x pT) into mass distributions for a pT bin
//  - checking that analysis bin edges coincide with histogram bin edges
//  - event counting

#ifndef NMFW_COMMON_H
#define NMFW_COMMON_H

#include "Config.h"

#include <TAxis.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH1.h>
#include <TH1D.h>
#include <THnSparse.h>
#include <TMath.h>
#include <TString.h>
#include <TSystem.h>

#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace nmfw
{

constexpr double kEdgeTolerance = 1e-5;

inline std::unique_ptr<TFile> OpenFile(const std::string& path, const char* mode = "READ")
{
  if (std::string(mode) == "READ" && gSystem->AccessPathName(path.c_str())) {
    throw std::runtime_error("File does not exist: " + path);
  }
  std::unique_ptr<TFile> f(TFile::Open(path.c_str(), mode));
  if (!f || f->IsZombie()) {
    throw std::runtime_error("Cannot open file: " + path);
  }
  return f;
}

/// Get an object from a file; the returned object is owned by the caller (cloned, detached from the file)
template <typename T>
T* GetObject(TFile* f, const std::string& path, bool required = true)
{
  auto* obj = f->Get(path.c_str());
  if (!obj) {
    if (required) {
      throw std::runtime_error(std::string("Object '") + path + "' not found in " + f->GetName());
    }
    return nullptr;
  }
  auto* casted = dynamic_cast<T*>(obj);
  if (!casted) {
    throw std::runtime_error(std::string("Object '") + path + "' in " + f->GetName() + " has unexpected type " + obj->ClassName());
  }
  auto* clone = static_cast<T*>(casted->Clone());
  if constexpr (std::is_base_of_v<TH1, T>) {
    clone->SetDirectory(nullptr);
  }
  return clone;
}

/// Find the axis bin range [first, last] that exactly covers [low, high]. Throws if edges do not coincide.
inline std::pair<int, int> FindBinRange(const TAxis* ax, double low, double high, const std::string& what)
{
  const int b1 = ax->FindFixBin(low + kEdgeTolerance);
  const int b2 = ax->FindFixBin(high - kEdgeTolerance);
  const double e1 = ax->GetBinLowEdge(b1);
  const double e2 = ax->GetBinUpEdge(b2);
  if (std::fabs(e1 - low) > kEdgeTolerance || std::fabs(e2 - high) > kEdgeTolerance || b1 < 1 || b2 > ax->GetNbins()) {
    throw std::runtime_error(Form("%s: analysis bin [%g, %g] does not coincide with histogram bin edges (closest: [%g, %g])",
                                  what.c_str(), low, high, e1, e2));
  }
  return {b1, b2};
}

/// Check that all analysis edges are bin edges of the axis
inline void CheckEdges(const TAxis* ax, const std::vector<double>& edges, const std::string& what)
{
  for (size_t i = 0; i + 1 < edges.size(); ++i) {
    FindBinRange(ax, edges[i], edges[i + 1], what);
  }
}

/// Project the mass axis of a THnSparse for pT in [ptLow, ptHigh]
inline TH1D* ProjectMass(THnSparse* hs, int massAxis, int ptAxis, double ptLow, double ptHigh, const std::string& name)
{
  auto* axPt = hs->GetAxis(ptAxis);
  const auto [b1, b2] = FindBinRange(axPt, ptLow, ptHigh, std::string(hs->GetName()) + " pT axis");
  axPt->SetRange(b1, b2);
  auto* h = hs->Projection(massAxis, "E");
  axPt->SetRange(0, 0);
  h->SetName(name.c_str());
  h->SetTitle("");
  h->SetDirectory(nullptr);
  return h;
}

/// Rebin a histogram into the analysis bins (edges must coincide); returns a new histogram
inline TH1D* RebinToEdges(const TH1* h, const std::vector<double>& edges, const std::string& name)
{
  CheckEdges(h->GetXaxis(), edges, std::string("RebinToEdges(") + h->GetName() + ")");
  auto* out = new TH1D(name.c_str(), "", static_cast<int>(edges.size()) - 1, edges.data());
  out->SetDirectory(nullptr);
  out->Sumw2();
  for (size_t i = 0; i + 1 < edges.size(); ++i) {
    const auto [b1, b2] = FindBinRange(h->GetXaxis(), edges[i], edges[i + 1], h->GetName());
    double err = 0.;
    const double val = h->IntegralAndError(b1, b2, err);
    out->SetBinContent(static_cast<int>(i) + 1, val);
    out->SetBinError(static_cast<int>(i) + 1, err);
  }
  return out;
}

/// Mean pT of a (finely binned) distribution within each analysis bin
inline TH1D* MeanInBins(const TH1* h, const std::vector<double>& edges, const std::string& name)
{
  auto* out = new TH1D(name.c_str(), "", static_cast<int>(edges.size()) - 1, edges.data());
  out->SetDirectory(nullptr);
  for (size_t i = 0; i + 1 < edges.size(); ++i) {
    const auto [b1, b2] = FindBinRange(h->GetXaxis(), edges[i], edges[i + 1], h->GetName());
    double sw = 0., swx = 0.;
    for (int b = b1; b <= b2; ++b) {
      sw += h->GetBinContent(b);
      swx += h->GetBinContent(b) * h->GetBinCenter(b);
    }
    out->SetBinContent(static_cast<int>(i) + 1, sw > 0 ? swx / sw : 0.5 * (edges[i] + edges[i + 1]));
  }
  return out;
}

/// Content of the bin with a given label
inline double GetLabeledBinContent(const TH1* h, const std::string& label)
{
  const int bin = h->GetXaxis()->FindFixBin(label.c_str());
  if (bin < 1 || std::string(h->GetXaxis()->GetBinLabel(bin)) != label) {
    std::string avail;
    for (int b = 1; b <= h->GetNbinsX(); ++b) {
      avail += std::string(" '") + h->GetXaxis()->GetBinLabel(b) + "'";
    }
    throw std::runtime_error("Bin label '" + label + "' not found in " + h->GetName() + ". Available:" + avail);
  }
  return h->GetBinContent(bin);
}

/// Number of events used for the normalisation
inline double GetNEvents(TFile* f, const AnalysisConfig& cfg, const std::string& pairTask)
{
  const auto& en = cfg.eventNorm;
  if (en.source == "eventNormTask") {
    std::unique_ptr<TH1> h(GetObject<TH1>(f, cfg.taskEventNorm + "/" + en.histEventNormTask));
    return GetLabeledBinContent(h.get(), en.labelEventNormTask);
  }
  if (en.source == "pairTask") {
    std::unique_ptr<TH1> h(GetObject<TH1>(f, pairTask + "/" + en.histPairTask));
    return GetLabeledBinContent(h.get(), en.labelPairTask);
  }
  throw std::runtime_error("Unknown eventNormalization.source '" + en.source + "' (use eventNormTask or pairTask)");
}

/// Directory name for a pT bin
inline std::string PtBinName(size_t i, double lo, double hi)
{
  return Form("PtBin_%02zu_%.2f_%.2f", i, lo, hi);
}

/// Create (or get) a nested directory in a file
inline TDirectory* MkDir(TDirectory* parent, const std::string& path)
{
  TDirectory* d = parent->GetDirectory(path.c_str());
  if (!d) {
    d = parent->mkdir(path.c_str(), "", true);
  }
  return d;
}

inline TH1D* MakePtHist(const std::string& name, const std::string& title, const std::vector<double>& edges)
{
  auto* h = new TH1D(name.c_str(), title.c_str(), static_cast<int>(edges.size()) - 1, edges.data());
  h->SetDirectory(nullptr);
  h->Sumw2();
  return h;
}

} // namespace nmfw

#endif
