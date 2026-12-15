// MakeToyInput.cxx
// Creates toy AnalysisResults.root files with the same structure as the Hyperloop output of
//   pi0eta-to-gammagamma-pcmpcm      (Pair/same/hs, Pair/mix/hs, Event/after/hCollisionCounter)
//   pi0eta-to-gammagamma-mc-pcmpcm   (Pair/{Pi0,Eta}/hs_{Primary,FromWD,FromHS,FromSameGamma}, Generated/{Pi0,Eta}/{hPt,hPtY})
//   event-normalization-task         (EventNormalization/hEventCounter)
// The input spectra, efficiencies and secondary fractions are known, so the full chain
// (ExtractSignal -> CorrectSignal) can be validated: the corrected yield must reproduce the generated one.
//
// Usage: root -l -b -q 'tests/MakeToyInput.cxx+("test/input", 1.)'   (2nd argument scales the statistics)

#include <TDirectory.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2F.h>
#include <THnSparse.h>
#include <TMath.h>
#include <TRandom3.h>
#include <TSystem.h>

#include <cmath>
#include <functional>
#include <string>
#include <vector>

namespace toy
{

constexpr double kMPi0 = 0.1349768;
constexpr double kMEta = 0.547862;
constexpr int kNMass = 400;
constexpr double kMassMax = 0.8;

std::vector<double> PtEdges()
{
  // identical to PWGEM/PhotonMeson/Utils/NMHistograms.h
  std::vector<double> e;
  for (int i = 0; i < 2; i++)
    e.push_back(0.05 * i);
  for (int i = 2; i < 51; i++)
    e.push_back(0.1 * (i - 2) + 0.1);
  for (int i = 51; i < 61; i++)
    e.push_back(0.5 * (i - 51) + 5.0);
  for (int i = 61; i < 72; i++)
    e.push_back(1.0 * (i - 61) + 10.0);
  return e;
}

// generated spectra dN/dpT per event in |y| < 0.9 (Tsallis-like)
double SpecPi0(double pt)
{
  const double mt = std::sqrt(pt * pt + kMPi0 * kMPi0);
  return 2.0 * pt * std::pow(1. + (mt - kMPi0) / (6.5 * 0.13), -6.5);
}
double SpecEta(double pt)
{
  const double ptS = std::sqrt(pt * pt + kMEta * kMEta - kMPi0 * kMPi0); // mT scaling
  return 0.48 * SpecPi0(ptS) * pt / ptS;
}
// efficiency x acceptance (incl. BR) and secondary fractions (relative to reconstructed primaries)
double EffPi0(double pt) { return pt > 0.2 ? 3e-3 * (1. - std::exp(-(pt - 0.2) / 1.0)) : 0.; }
double EffEta(double pt) { return pt > 0.5 ? 1.2e-3 * (1. - std::exp(-(pt - 0.5) / 2.0)) : 0.; }
double SecWDPi0(double pt) { return 0.04 * std::exp(-pt / 3.) + 0.01; }
double SecHSPi0(double /*pt*/) { return 0.01; }

// peak shape: Gaussian + exponential low-mass tail
double Peak(double m, double mu, double sigma, double lambda)
{
  const double dx = m - mu;
  const double g = std::exp(-0.5 * dx * dx / (sigma * sigma));
  return dx < 0 ? g + std::exp(dx / lambda) * (1. - g) : g;
}

std::vector<double> MassFractions(const std::function<double(double)>& shape)
{
  std::vector<double> frac(kNMass, 0.);
  double sum = 0.;
  const double bw = kMassMax / kNMass;
  for (int i = 0; i < kNMass; ++i) {
    double v = 0.;
    for (int k = 0; k < 10; ++k) {
      v += shape((i + (k + 0.5) / 10.) * bw);
    }
    frac[i] = v;
    sum += v;
  }
  for (auto& f : frac) {
    f = sum > 0 ? f / sum : 0.;
  }
  return frac;
}

std::vector<double> PeakPi0(double pt)
{
  return MassFractions([pt](double m) { return Peak(m, kMPi0 - 0.0008, 0.0025 + 0.0004 * pt, 0.010); });
}
std::vector<double> PeakEta(double pt)
{
  return MassFractions([pt](double m) { return Peak(m, kMEta - 0.002, 0.0060 + 0.0008 * pt, 0.020); });
}
std::vector<double> CombBkg(double pt)
{
  return MassFractions([pt](double m) { return m * m * std::exp(-m / (0.06 + 0.035 * pt)); });
}

double IntegrateBin(const std::function<double(double)>& f, double lo, double hi)
{
  double s = 0.;
  const int n = 20;
  for (int k = 0; k < n; ++k) {
    s += f(lo + (k + 0.5) * (hi - lo) / n);
  }
  return s * (hi - lo) / n;
}

THnSparseD* MakeSparse(const char* name, const char* title, const std::vector<double>& ptEdges)
{
  int nb[2] = {kNMass, static_cast<int>(ptEdges.size()) - 1};
  double xmin[2] = {0., ptEdges.front()};
  double xmax[2] = {kMassMax, ptEdges.back()};
  auto* hs = new THnSparseD(name, title, 2, nb, xmin, xmax);
  hs->GetAxis(1)->Set(nb[1], ptEdges.data());
  hs->GetAxis(0)->SetTitle("m_{#gamma#gamma} (GeV/c^{2})");
  hs->GetAxis(1)->SetTitle("p_{T,#gamma#gamma} (GeV/c)");
  hs->Sumw2();
  return hs;
}

void Fill(THnSparse* hs, int ptBin, const std::vector<double>& massFrac, double total, TRandom& rnd)
{
  for (int i = 0; i < kNMass; ++i) {
    const double mu = total * massFrac[i];
    if (mu <= 0.) {
      continue;
    }
    const double n = rnd.PoissonD(mu);
    if (n <= 0.) {
      continue;
    }
    int idx[2] = {i + 1, ptBin};
    const Long64_t bin = hs->GetBin(idx, true);
    hs->AddBinContent(bin, n);
    hs->AddBinError2(bin, n);
  }
}

TDirectory* Dir(TFile* f, const std::string& path) { return f->mkdir(path.c_str(), "", true); }

void WriteEventHists(TFile* f, const std::string& pairTask, double nEv, bool writeNormTask)
{
  auto* h = new TH1D("hCollisionCounter", "collision counter;;Number of events", 12, 0.5, 12.5);
  const char* labels[12] = {"all", "No TF border", "No ITS ROF border", "No Same Bunch Pileup", "Is Vertex ITSTPC", "Is Good Zvtx FT0vsPV",
                            "FT0AND", "sel8", "|Z_{vtx}| < 10 cm", "EMC MB Readout", "EMC L0 Triggered", "accepted"};
  for (int i = 0; i < 12; ++i) {
    h->GetXaxis()->SetBinLabel(i + 1, labels[i]);
    h->SetBinContent(i + 1, i == 11 ? nEv : nEv * (1.3 - 0.02 * i));
  }
  Dir(f, pairTask + "/Event/after")->cd();
  h->Write();
  if (!writeNormTask) {
    return;
  }

  const std::vector<std::string> bits = {"all", "has MC coll", "good zVtx", "is FT0AND", "No TFB", "ITS ROFB", "Same bunch Pileup", "ZVtxFT0PV",
                                         "No coll in time range", "good track occi", "Good FT0 occupancy", "kTVXinEMC", "Good centrality", "Good RCT", "Good Sel8"};
  auto* hN = new TH1D("hEventCounter", "Event Counter;category;#it{N}_{evt}", bits.size(), -0.5, bits.size() - 0.5);
  for (size_t i = 0; i < bits.size(); ++i) {
    hN->GetXaxis()->SetBinLabel(i + 1, bits[i].c_str());
    hN->SetBinContent(i + 1, bits[i] == "Good Sel8" ? nEv : nEv * 1.4);
  }
  Dir(f, "event-normalization-task/EventNormalization")->cd();
  hN->Write();
}

/// Same/mixed event of the data task
void WritePairTask(TFile* f, const std::string& task, double nEv, TRandom& rnd)
{
  const auto edges = PtEdges();
  auto* hsSame = MakeSparse("hs", "diphoton", edges);
  auto* hsMix = MakeSparse("hs", "diphoton", edges);
  for (size_t ib = 0; ib + 1 < edges.size(); ++ib) {
    const double lo = edges[ib], hi = edges[ib + 1], pt = 0.5 * (lo + hi);
    const double nPi0 = nEv * IntegrateBin([](double x) { return SpecPi0(x) * EffPi0(x) * (1. + SecWDPi0(x) + SecHSPi0(x)); }, lo, hi);
    const double nEta = nEv * IntegrateBin([](double x) { return SpecEta(x) * EffEta(x); }, lo, hi);
    const double nBkg = nPi0 * (40. * std::exp(-pt / 1.5) + 3.) + 1.;
    const int b = static_cast<int>(ib) + 1;
    Fill(hsSame, b, PeakPi0(pt), nPi0, rnd);
    Fill(hsSame, b, PeakEta(pt), nEta, rnd);
    // combinatorial background in the same event with a small residual (correlated) linear component
    auto comb = CombBkg(pt);
    auto combSE = comb;
    for (int i = 0; i < kNMass; ++i) {
      combSE[i] *= 1. + 0.08 * ((i + 0.5) * kMassMax / kNMass - 0.3);
    }
    Fill(hsSame, b, combSE, nBkg, rnd);
    Fill(hsMix, b, comb, 5. * nBkg, rnd);
  }
  Dir(f, task + "/Pair/same")->cd();
  hsSame->Write();
  Dir(f, task + "/Pair/mix")->cd();
  hsMix->Write();
  WriteEventHists(f, task, nEv, true);
}

/// MC truth task
void WriteMCTask(TFile* f, const std::string& task, double nEv, TRandom& rnd)
{
  const auto edges = PtEdges();
  for (const std::string meson : {"Pi0", "Eta"}) {
    const bool isPi0 = meson == "Pi0";
    auto* hPrim = MakeSparse("hs_Primary", "rec. true", edges);
    auto* hWD = MakeSparse("hs_FromWD", "rec. true from weak decay", edges);
    auto* hHS = MakeSparse("hs_FromHS", "rec. true from hadronic shower", edges);
    auto* hSG = MakeSparse("hs_FromSameGamma", "same gamma", edges);
    auto* hPt = new TH1D("hPt", "pT;p_{T} (GeV/c)", edges.size() - 1, edges.data());
    const double yEdges[3] = {0., 0.8, 0.9};
    auto* hPtY = new TH2F("hPtY", "Generated info", edges.size() - 1, edges.data(), 2, yEdges);
    hPt->Sumw2();
    for (size_t ib = 0; ib + 1 < edges.size(); ++ib) {
      const double lo = edges[ib], hi = edges[ib + 1], pt = 0.5 * (lo + hi);
      const int b = static_cast<int>(ib) + 1;
      const double nGen = nEv * IntegrateBin(isPi0 ? SpecPi0 : SpecEta, lo, hi);
      const double nRec = nEv * IntegrateBin([isPi0](double x) { return isPi0 ? SpecPi0(x) * EffPi0(x) : SpecEta(x) * EffEta(x); }, lo, hi);
      const auto shape = isPi0 ? PeakPi0(pt) : PeakEta(pt);
      Fill(hPrim, b, shape, nRec, rnd);
      if (isPi0) {
        Fill(hWD, b, shape, nRec * SecWDPi0(pt), rnd);
        Fill(hHS, b, shape, nRec * SecHSPi0(pt), rnd);
      }
      const double g = rnd.PoissonD(nGen);
      hPt->SetBinContent(b, g);
      hPt->SetBinError(b, std::sqrt(g));
      hPtY->SetBinContent(b, 1, g * 0.8 / 0.9);
      hPtY->SetBinContent(b, 2, g * 0.1 / 0.9);
    }
    Dir(f, task + "/Pair/" + meson)->cd();
    hPrim->Write();
    hWD->Write();
    hHS->Write();
    hSG->Write();
    Dir(f, task + "/Generated/" + meson)->cd();
    hPt->Write();
    hPtY->Write();
  }
  WriteEventHists(f, task, nEv, false);
}

} // namespace toy

void MakeToyInput(const char* outDir = "test/input", double statScale = 1.)
{
  gSystem->mkdir(outDir, true);
  TRandom3 rnd(12345);
  {
    TFile f(Form("%s/AnalysisResults_data.root", outDir), "RECREATE");
    toy::WritePairTask(&f, "pi0eta-to-gammagamma-pcmpcm", 2e9 * statScale, rnd);
  }
  {
    TFile f(Form("%s/AnalysisResults_mc.root", outDir), "RECREATE");
    const double nEvMC = 5e8 * statScale;
    toy::WritePairTask(&f, "pi0eta-to-gammagamma-pcmpcm", nEvMC, rnd);
    toy::WriteMCTask(&f, "pi0eta-to-gammagamma-mc-pcmpcm", nEvMC, rnd);
  }
  printf("[MakeToyInput] written %s/AnalysisResults_{data,mc}.root\n", outDir);
}
