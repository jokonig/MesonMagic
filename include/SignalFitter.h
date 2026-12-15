// SignalFitter.h
// Signal extraction tools:
//  - normalisation of the mixed-event (or rotation) background to the same event in sideband regions
//  - template fit of the same event (MC true signal template + scaled background, see MesonJetFitting.h)
//  - fit of the background-subtracted signal with a Gaussian + low-mass exponential tail (+ residual pol1)
//  - integration of the signal in a window around the fitted peak, with subtraction of the residual background

#ifndef NMFW_SIGNALFITTER_H
#define NMFW_SIGNALFITTER_H

#include "Common.h"
#include "Config.h"
#include "MesonJetFitting.h"

#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TMath.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <string>

namespace nmfw
{

// ---------------------------------------------------------------------------------------------
// Peak functions
//   par: [0] amplitude, [1] mass, [2] sigma, [3] lambda (tail), [4] pol0, [5] pol1, [6] pol2 (residual background)
// The Gaussian with exponential tail on the low-mass side is the standard ALICE PCM peak shape
// (tail from bremsstrahlung of the conversion electrons and energy loss).
// ---------------------------------------------------------------------------------------------
inline double PeakGausExp(double x, const double* p)
{
  const double dx = x - p[1];
  const double gaus = std::exp(-0.5 * dx * dx / (p[2] * p[2]));
  double val = gaus;
  if (dx < 0. && p[3] > 0.) {
    val += std::exp(dx / p[3]) * (1. - gaus);
  }
  return p[0] * val;
}

inline double FuncGausExpPol1(const double* x, const double* p) { return PeakGausExp(x[0], p) + p[4] + p[5] * x[0]; }
inline double FuncGausExpPol2(const double* x, const double* p) { return PeakGausExp(x[0], p) + p[4] + p[5] * x[0] + p[6] * x[0] * x[0]; }
inline double FuncGausExp(const double* x, const double* p) { return PeakGausExp(x[0], p); }
inline double FuncGausPol1(const double* x, const double* p)
{
  const double dx = x[0] - p[1];
  return p[0] * std::exp(-0.5 * dx * dx / (p[2] * p[2])) + p[4] + p[5] * x[0];
}
inline double FuncGausPol2(const double* x, const double* p) { return FuncGausPol1(x, p) + p[6] * x[0] * x[0]; }
inline double FuncGaus(const double* x, const double* p)
{
  const double dx = x[0] - p[1];
  return p[0] * std::exp(-0.5 * dx * dx / (p[2] * p[2]));
}
inline double FuncPol2(const double* x, const double* p) { return p[0] + p[1] * x[0] + p[2] * x[0] * x[0]; }

constexpr int kNParPeak = 7;

inline TF1* MakePeakFunction(const std::string& name, const std::string& type, double xmin, double xmax)
{
  TF1* f = nullptr;
  if (type == "GausExpPol1") {
    f = new TF1(name.c_str(), FuncGausExpPol1, xmin, xmax, kNParPeak);
  } else if (type == "GausExpPol2") {
    f = new TF1(name.c_str(), FuncGausExpPol2, xmin, xmax, kNParPeak);
  } else if (type == "GausExp") {
    f = new TF1(name.c_str(), FuncGausExp, xmin, xmax, kNParPeak);
  } else if (type == "GausPol1") {
    f = new TF1(name.c_str(), FuncGausPol1, xmin, xmax, kNParPeak);
  } else if (type == "GausPol2") {
    f = new TF1(name.c_str(), FuncGausPol2, xmin, xmax, kNParPeak);
  } else if (type == "Gaus") {
    f = new TF1(name.c_str(), FuncGaus, xmin, xmax, kNParPeak);
  } else {
    throw std::runtime_error("Unknown fit function '" + type + "' (GausExpPol1, GausExpPol2, GausExp, GausPol1, GausPol2, Gaus)");
  }
  f->SetParNames("A", "M", "#sigma", "#lambda", "p_{0}", "p_{1}", "p_{2}");
  f->SetNpx(1000);
  return f;
}

inline bool HasTail(const std::string& type) { return type.rfind("GausExp", 0) == 0; }
inline int ResidualOrder(const std::string& type) // -1: no residual background
{
  if (type.size() > 4 && type.compare(type.size() - 4, 3, "Pol") == 0) {
    return type.back() - '0';
  }
  return -1;
}

// ---------------------------------------------------------------------------------------------
// Results
// ---------------------------------------------------------------------------------------------
struct PeakFitResult {
  bool ok = false;
  int status = -1;
  double mass = 0., massErr = 0.;
  double sigma = 0., sigmaErr = 0.;
  double lambda = 0., lambdaErr = 0.;
  double fwhm = 0.;
  double chi2ndf = 0.;
  TF1* func = nullptr;     // full fit function
  TF1* residual = nullptr; // residual background (pol1/pol2) part, nullptr if not fitted
};

struct YieldResult {
  double yield = 0.;
  double error = 0.;
  double background = 0.;  // combinatorial background in window (for S/B and significance)
  double residualBkg = 0.; // residual (pol1/pol2) background subtracted in window
  double low = 0., high = 0.;
};

// ---------------------------------------------------------------------------------------------
// FWHM of the fitted peak (numerically, peak part only)
// ---------------------------------------------------------------------------------------------
inline double ComputeFWHM(const TF1* f)
{
  TF1 peak("peakTmp", FuncGausExp, f->GetXmin(), f->GetXmax(), kNParPeak);
  for (int i = 0; i < kNParPeak; ++i) {
    peak.SetParameter(i, f->GetParameter(i));
  }
  const double m = f->GetParameter(1);
  const double half = 0.5 * peak.Eval(m);
  if (half <= 0.) {
    return 0.;
  }
  const double lo = peak.GetX(half, f->GetXmin(), m);
  const double hi = peak.GetX(half, m, f->GetXmax());
  return hi - lo;
}

// ---------------------------------------------------------------------------------------------
// Fit of a (background-subtracted or MC true) invariant-mass distribution
// ---------------------------------------------------------------------------------------------
inline PeakFitResult FitPeak(TH1D* h, const MesonSettings& meson, const std::string& funcType, const std::string& name)
{
  const auto& fs = meson.fit;
  PeakFitResult res;
  res.func = MakePeakFunction(name, funcType, fs.fitMin, fs.fitMax);
  TF1* f = res.func;

  // start values from the histogram around the expected mass
  const int bLo = h->FindFixBin(meson.pdgMass - fs.massSearch);
  const int bHi = h->FindFixBin(meson.pdgMass + fs.massSearch);
  double maxVal = 0.;
  double maxPos = meson.pdgMass;
  for (int b = bLo; b <= bHi; ++b) {
    if (h->GetBinContent(b) > maxVal) {
      maxVal = h->GetBinContent(b);
      maxPos = h->GetBinCenter(b);
    }
  }
  if (maxVal <= 0.) {
    // nothing to fit: keep nominal values so that integration windows are still well defined
    res.mass = meson.pdgMass;
    res.sigma = fs.sigmaInit;
    res.lambda = fs.lambdaInit;
    for (int i = 0; i < kNParPeak; ++i) {
      f->SetParameter(i, 0.);
    }
    f->SetParameter(1, res.mass);
    f->SetParameter(2, res.sigma);
    return res;
  }

  f->SetParameters(maxVal, maxPos, fs.sigmaInit, fs.lambdaInit, 0., 0., 0.);
  f->SetParLimits(0, 0., 10. * maxVal);
  f->SetParLimits(1, meson.pdgMass - fs.massSearch, meson.pdgMass + fs.massSearch);
  f->SetParLimits(2, fs.sigmaMin, fs.sigmaMax);
  if (HasTail(funcType)) {
    f->SetParLimits(3, fs.lambdaMin, fs.lambdaMax);
  } else {
    f->FixParameter(3, 0.);
  }
  const int resOrder = ResidualOrder(funcType);
  for (int ip = 4 + resOrder + 1; ip < kNParPeak; ++ip) {
    f->FixParameter(ip, 0.); // residual background terms not used by this function
  }

  TFitResultPtr r = h->Fit(f, fs.fitOption.c_str(), "", fs.fitMin, fs.fitMax);
  // retry once with improved minimisation if needed
  if (static_cast<int>(r) != 0) {
    r = h->Fit(f, (fs.fitOption + "M").c_str(), "", fs.fitMin, fs.fitMax);
  }
  res.status = static_cast<int>(r);
  res.ok = (res.status == 0);
  res.mass = f->GetParameter(1);
  res.massErr = f->GetParError(1);
  res.sigma = f->GetParameter(2);
  res.sigmaErr = f->GetParError(2);
  res.lambda = f->GetParameter(3);
  res.lambdaErr = f->GetParError(3);
  res.chi2ndf = f->GetNDF() > 0 ? f->GetChisquare() / f->GetNDF() : 0.;
  res.fwhm = ComputeFWHM(f);

  if (resOrder >= 0) {
    res.residual = new TF1((name + "_residual").c_str(), FuncPol2, fs.fitMin, fs.fitMax, 3);
    res.residual->SetParameters(f->GetParameter(4), f->GetParameter(5), f->GetParameter(6));
  }
  return res;
}

// ---------------------------------------------------------------------------------------------
// Integration in a window [M + low, M + high] around the fitted mass.
// The histogram is integrated (not the function), the residual background is subtracted.
// ---------------------------------------------------------------------------------------------
inline YieldResult IntegrateSignal(const TH1D* hSignal, const PeakFitResult& fit, const IntegrationWindow& w, const TH1D* hBackground = nullptr)
{
  YieldResult y;
  const double scale = w.inSigma ? fit.sigma : 1.;
  y.low = fit.mass + w.low * scale;
  y.high = fit.mass + w.high * scale;
  const int b1 = hSignal->FindFixBin(y.low);
  const int b2 = hSignal->FindFixBin(y.high);
  y.yield = hSignal->IntegralAndError(b1, b2, y.error);
  if (fit.residual) {
    const double lo = hSignal->GetBinLowEdge(b1);
    const double hi = hSignal->GetBinLowEdge(b2) + hSignal->GetBinWidth(b2);
    y.residualBkg = fit.residual->Integral(lo, hi) / hSignal->GetBinWidth(b1);
    y.yield -= y.residualBkg;
  }
  if (hBackground) {
    y.background = hBackground->Integral(b1, b2) + y.residualBkg;
  }
  return y;
}

// ---------------------------------------------------------------------------------------------
// Background normalisation in sideband regions: scale = Int(same) / Int(mixed)
// ---------------------------------------------------------------------------------------------
inline double SidebandScale(const TH1D* hSame, const TH1D* hMixed, const NormRegion& region)
{
  double iSame = 0., iMixed = 0.;
  for (const auto& [lo, hi] : region.intervals) {
    const int b1 = hSame->FindFixBin(lo + kEdgeTolerance);
    const int b2 = hSame->FindFixBin(hi - kEdgeTolerance);
    iSame += hSame->Integral(b1, b2);
    iMixed += hMixed->Integral(b1, b2);
  }
  return iMixed > 0. ? iSame / iMixed : 0.;
}

// ---------------------------------------------------------------------------------------------
// Scaled mixed-event background with a constant or mass-dependent (pol1-3) scaling function f(m):
//   const : f = Int(same) / Int(mixed) in the region (SidebandScale)
//   polN  : f = polynomial fitted (chi2) to the ratio same/mixed, using only the bins inside the region's intervals
// background(m) = f(m) * mixed(m), bin by bin (uncertainty of f not propagated).
// fScale (owned by caller) is a formula TF1 ("pol0".."pol3") and can be stored / read back.
// hRatio (owned by caller) is the ratio same/mixed in the full mass range (for QA plots).
// ---------------------------------------------------------------------------------------------
inline TH1D* ScaledMixedBackground(const TH1D* hSame, const TH1D* hMixed, const NormRegion& region, const std::string& name,
                                   TF1*& fScale, TH1D*& hRatio)
{
  const int order = region.ScalingOrder();
  double lo = 1e9, hi = -1e9;
  for (const auto& [a, b] : region.intervals) {
    lo = std::min(lo, a);
    hi = std::max(hi, b);
  }
  fScale = new TF1((name + "_scale").c_str(), Form("pol%d", order), lo, hi);
  const double scale0 = SidebandScale(hSame, hMixed, region);
  for (int i = 0; i <= order; ++i) {
    fScale->SetParameter(i, i == 0 ? scale0 : 0.);
  }

  hRatio = static_cast<TH1D*>(hSame->Clone((name + "_ratio").c_str()));
  hRatio->SetDirectory(nullptr);
  hRatio->Divide(hMixed);

  if (order > 0) {
    // points of the ratio inside the normalisation intervals
    TGraphErrors gr;
    for (const auto& [a, b] : region.intervals) {
      for (int bin = hSame->FindFixBin(a + kEdgeTolerance); bin <= hSame->FindFixBin(b - kEdgeTolerance); ++bin) {
        if (hSame->GetBinContent(bin) <= 0. || hMixed->GetBinContent(bin) <= 0.) {
          continue; // empty bins have no meaningful ratio uncertainty
        }
        const int n = gr.GetN();
        gr.SetPoint(n, hRatio->GetBinCenter(bin), hRatio->GetBinContent(bin));
        gr.SetPointError(n, 0., hRatio->GetBinError(bin));
      }
    }
    if (gr.GetN() <= order + 1) {
      std::cout << "[SignalFitter] norm region " << region.name << ": only " << gr.GetN() << " points for " << region.scaling
                << " -> constant scaling used" << std::endl;
      fScale->SetParameter(0, scale0);
      for (int i = 1; i <= order; ++i) {
        fScale->FixParameter(i, 0.);
      }
    } else {
      gr.Fit(fScale, "Q0");
    }
  }

  auto* hBack = static_cast<TH1D*>(hMixed->Clone(name.c_str()));
  hBack->SetDirectory(nullptr);
  for (int bin = 1; bin <= hBack->GetNbinsX(); ++bin) {
    const double f = fScale->Eval(hBack->GetBinCenter(bin));
    hBack->SetBinContent(bin, hMixed->GetBinContent(bin) * f);
    hBack->SetBinError(bin, hMixed->GetBinError(bin) * std::fabs(f));
  }
  return hBack;
}

/// true if all intervals of the region are on one side of the peak (mass-dependent scaling is then extrapolated under the peak)
inline bool IsOneSided(const NormRegion& region, double mass)
{
  bool left = false, right = false;
  for (const auto& [a, b] : region.intervals) {
    left |= (b <= mass);
    right |= (a >= mass);
  }
  return !(left && right);
}

// ---------------------------------------------------------------------------------------------
// Template fit: same event = w1 * true template + f(m) * mixed event   (TempFitMeson)
// Returns the scaled background histogram (owned by caller); tf parameters in fitOut.
// ---------------------------------------------------------------------------------------------
inline TH1D* TemplateBackground(TH1D* hSame, TH1D* hMixed, TH1D* hTemplate, const MesonSettings& meson,
                                const NormRegion& region, const std::string& name, TF1*& fitOut)
{
  // the template fit is performed in the full fit range; the norm region only provides start values
  const double xmin = meson.fit.fitMin;
  const double xmax = meson.fit.fitMax;
  auto tf = std::make_shared<TempFitMeson<TH1D>>(meson.background.templateFit, hMixed, hTemplate);
  const int npar = static_cast<int>(tf->GetNPar());
  auto lambda = [tf](double* x, double* p) { return tf->Fit(x, p); };
  fitOut = new TF1((name + "_templateFit").c_str(), lambda, xmin, xmax, npar);

  const double scale0 = SidebandScale(hSame, hMixed, region);
  const double ratioTempl = hTemplate->Integral() > 0 ? hSame->GetMaximum() / hTemplate->GetMaximum() : 1.;
  fitOut->SetParameter(0, 0.5 * ratioTempl);
  fitOut->SetParLimits(0, 0., 1e3 * ratioTempl);
  fitOut->FixParameter(1, 0.); // no "other meson" template
  for (int i = 2; i < npar; ++i) {
    fitOut->SetParameter(i, 0.);
  }
  // constant part of the background scaling starts at the sideband scale
  const auto& mode = meson.background.templateFit;
  if (mode == "FitBackTimesLinear") {
    fitOut->SetParameter(3, scale0);
  } else if (mode == "FitBackTimesConst" || mode == "FitBackPlusLinear") {
    fitOut->SetParameter(2, scale0);
  } else if (mode == "FitBackTimesPol2") {
    fitOut->SetParameter(4, scale0);
  } else if (mode == "FitBackTimesPol3") {
    fitOut->SetParameter(5, scale0);
  }
  hSame->Fit(fitOut, "QRS0", "", xmin, xmax);

  auto* hBack = static_cast<TH1D*>(hMixed->Clone(name.c_str()));
  hBack->SetDirectory(nullptr);
  tf->ScaleBack(hBack, fitOut, (name + "_scaleFunc").c_str());
  return hBack;
}

} // namespace nmfw

#endif
