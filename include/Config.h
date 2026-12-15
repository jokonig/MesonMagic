// Config.h
// Analysis configuration for the neutral-meson framework.
// All settings are read from a JSON file (nlohmann::json, available via the alienv ROOT environment).
//
// One JSON file describes one analysis (collision system + pair type + cut setting).
// Meson-specific settings (pT binning, mass ranges, fit and integration settings) live
// in the "mesons" block, so the same file can be used for Pi0, Eta and (later) EtaPrime.

#ifndef NMFW_CONFIG_H
#define NMFW_CONFIG_H

#include <nlohmann/json.hpp>

#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace nmfw
{

using json = nlohmann::json;

/// A named mass region, used for the mixed-event normalisation (may consist of several intervals)
/// scaling: "const" = integral ratio same/mixed in the intervals,
///          "pol1", "pol2", "pol3" = polynomial fitted to the ratio same/mixed in the intervals (mass-dependent scaling)
struct NormRegion {
  std::string name;
  std::vector<std::pair<double, double>> intervals;
  std::string scaling = "const";

  /// polynomial order of the scaling (0 for "const")
  int ScalingOrder() const
  {
    if (scaling == "const" || scaling == "pol0") {
      return 0;
    }
    if (scaling == "pol1" || scaling == "pol2" || scaling == "pol3") {
      return scaling.back() - '0';
    }
    throw std::runtime_error("Norm region '" + name + "': unknown scaling '" + scaling + "' (const, pol1, pol2, pol3)");
  }
};

/// Integration window relative to the fitted peak position: [M + low, M + high]
/// If inSigma is true, low/high are given in units of the fitted width instead of GeV/c^2.
struct IntegrationWindow {
  std::string name;
  double low = 0.;
  double high = 0.;
  bool inSigma = false;
};

/// Settings for the fit of the background-subtracted signal
struct FitSettings {
  std::string function = "GausExpPol1"; // GausExpPol1, GausExpPol2, GausExp, GausPol1, GausPol2, Gaus
  double fitMin = 0.;                   // fit range
  double fitMax = 0.;
  double massSearch = 0.03; // peak position allowed within PDG mass +- massSearch
  double sigmaInit = 0.005;
  double sigmaMin = 0.001;
  double sigmaMax = 0.03;
  double lambdaInit = 0.01; // exponential low-mass tail
  double lambdaMin = 0.001;
  double lambdaMax = 0.05;
  std::string fitOption = "QRS0";
  std::vector<std::string> variations; // additional fit functions (systematic variations)
};

/// Background description
struct BackgroundSettings {
  std::string method = "sideband";                // "sideband": scale mixed event to same event in normalisation regions
                                                  // "template": fit same event with MC true template + scaled mixed event (MesonJetFitting.h)
  std::string templateFit = "FitBackTimesLinear"; // modes of TempFitMeson (see MesonJetFitting.h)
  std::string scaling = "const";                  // default scaling of the mixed event for regions without own "scaling"
  std::vector<NormRegion> normRegions;            // first entry = default
};

struct MesonSettings {
  std::string name;       // Pi0, Eta, EtaPrime
  std::string parent;     // meson entry this one inherits from ("inherit"), empty otherwise
  std::string trueFolder; // folder in the MC task: Pair/<trueFolder>/hs_Primary, Generated/<trueFolder>/hPt
  std::string latex;      // e.g. "#pi^{0}"
  double pdgMass = 0.;
  double massMin = 0.; // invariant-mass range considered for this meson
  double massMax = 0.;
  std::vector<double> ptBins;
  std::vector<int> massRebin; // one value for all bins, or one value per pT bin
  FitSettings fit;
  BackgroundSettings background;
  std::vector<IntegrationWindow> windows; // first entry = default ("normal")
  double branchingRatio = 1.;             // only used if correction.applyBranchingRatio = true

  /// all fit functions: default first, then the variations
  std::vector<std::string> FitFunctions() const
  {
    std::vector<std::string> v = {fit.function};
    v.insert(v.end(), fit.variations.begin(), fit.variations.end());
    return v;
  }

  /// name of a raw-yield variation; the default fit function carries no suffix
  std::string VariationName(const std::string& region, const std::string& window, const std::string& func) const
  {
    return region + "_" + window + (func == fit.function ? "" : "_" + func);
  }

  int GetMassRebin(size_t iPt) const
  {
    if (massRebin.empty()) {
      return 1;
    }
    if (massRebin.size() == 1) {
      return massRebin[0];
    }
    return iPt < massRebin.size() ? massRebin[iPt] : massRebin.back();
  }
};

/// Where the number of events comes from
struct EventNormSettings {
  std::string source = "eventNormTask"; // "eventNormTask" or "pairTask"
  std::string histEventNormTask = "EventNormalization/hEventCounter";
  std::string labelEventNormTask = "Good Sel8";
  std::string histPairTask = "Event/after/hCollisionCounter";
  std::string labelPairTask = "accepted";
};

struct CorrectionSettings {
  double rapidityMax = 0.9;         // |y| < rapidityMax  -> Delta y = 2 * rapidityMax
  bool applyBranchingRatio = false; // generated histogram counts all decays -> BR already in efficiency
  std::vector<std::string> primaryComponents = {"hs_Primary"};
  std::vector<std::string> secondaryComponents = {"hs_FromWD", "hs_FromHS"};
  std::string ptCenter = "meanFromGen"; // "binCenter" or "meanFromGen" (pT used for the 1/pT of the invariant yield)
  // optional pT-dependent signal-loss correction: ratio histNum/histDen from file (both must be in analysis pT bins or finer)
  bool applySignalLoss = false;
  std::string signalLossFile;
  std::string signalLossNum;   // mesons in selected events
  std::string signalLossDen;   // mesons in all events
  double eventNormFactor = 1.; // e.g. trigger/vertex efficiency to go from "accepted" to INEL / INEL>0
};

struct AnalysisConfig {
  std::string name;
  std::string collisionSystem; // label for plots, e.g. "pp, #sqrt{#it{s}} = 13.6 TeV"
  std::string pairType;        // PCMPCM, PCMDalitzEE, PCMEMC, ...
  std::string pairLabel;       // e.g. "#gamma#gamma" or "ee#gamma"

  std::string fileData;      // AnalysisResults.root of the data
  std::string fileMC;        // AnalysisResults.root of the MC (contains the data task AND the MC task)
  std::string taskData;      // e.g. pi0eta-to-gammagamma-pcmpcm (may carry a Hyperloop suffix like _id12345)
  std::string taskDataInMC;  // same task run on MC (defaults to taskData)
  std::string taskMC;        // e.g. pi0eta-to-gammagamma-mc-pcmpcm
  std::string taskEventNorm; // e.g. event-normalization-task
  std::string histSame = "Pair/same/hs";
  std::string histMixed = "Pair/mix/hs";
  int sparseMassAxis = 0;
  int sparsePtAxis = 1;

  std::string outputDir;

  EventNormSettings eventNorm;
  CorrectionSettings correction;
  std::vector<MesonSettings> mesons;
  std::vector<std::pair<std::string, std::string>> ratios; // {numerator, denominator} for MesonRatio.cxx
  json raw;                                                // full json for bookkeeping (stored in the output files)

  const MesonSettings& GetMeson(const std::string& mesonName) const
  {
    for (const auto& m : mesons) {
      if (m.name == mesonName) {
        return m;
      }
    }
    throw std::runtime_error("Meson '" + mesonName + "' not defined in config '" + name + "'");
  }

  std::string OutputFile(const std::string& step, const std::string& meson, const std::string& tag) const
  {
    return outputDir + "/" + step + "_" + meson + "_" + tag + ".root";
  }
};

// ---------------------------------------------------------------------------------------------
// JSON helpers
// ---------------------------------------------------------------------------------------------
template <typename T>
T GetOr(const json& j, const char* key, T def)
{
  return (j.contains(key) && !j.at(key).is_null()) ? j.at(key).get<T>() : def;
}

inline FitSettings ParseFit(const json& j, const FitSettings& def)
{
  FitSettings f = def;
  f.function = GetOr(j, "function", f.function);
  if (j.contains("range")) {
    f.fitMin = j["range"].at(0).get<double>();
    f.fitMax = j["range"].at(1).get<double>();
  }
  f.massSearch = GetOr(j, "massSearch", f.massSearch);
  if (j.contains("sigma")) { // [init, min, max]
    f.sigmaInit = j["sigma"].at(0).get<double>();
    f.sigmaMin = j["sigma"].at(1).get<double>();
    f.sigmaMax = j["sigma"].at(2).get<double>();
  }
  if (j.contains("lambda")) { // [init, min, max]
    f.lambdaInit = j["lambda"].at(0).get<double>();
    f.lambdaMin = j["lambda"].at(1).get<double>();
    f.lambdaMax = j["lambda"].at(2).get<double>();
  }
  f.fitOption = GetOr(j, "option", f.fitOption);
  f.variations = GetOr(j, "variations", f.variations);
  return f;
}

inline MesonSettings ParseMeson(const std::string& name, const json& j)
{
  MesonSettings m;
  m.name = name;
  m.trueFolder = GetOr<std::string>(j, "trueFolder", name);
  m.latex = GetOr<std::string>(j, "latex", name);
  m.pdgMass = j.at("pdgMass").get<double>();
  m.massMin = j.at("massRange").at(0).get<double>();
  m.massMax = j.at("massRange").at(1).get<double>();
  m.ptBins = j.at("ptBins").get<std::vector<double>>();
  if (j.contains("massRebin")) {
    if (j["massRebin"].is_array()) {
      m.massRebin = j["massRebin"].get<std::vector<int>>();
    } else {
      m.massRebin = {j["massRebin"].get<int>()};
    }
  }
  FitSettings defFit;
  defFit.fitMin = m.massMin;
  defFit.fitMax = m.massMax;
  m.fit = j.contains("fit") ? ParseFit(j["fit"], defFit) : defFit;

  if (j.contains("background")) {
    const auto& jb = j["background"];
    m.background.method = GetOr<std::string>(jb, "method", m.background.method);
    m.background.templateFit = GetOr<std::string>(jb, "templateFit", m.background.templateFit);
    m.background.scaling = GetOr<std::string>(jb, "scaling", m.background.scaling);
    if (jb.contains("normRegions")) {
      // a region is either a list of intervals  [[lo, hi], ...]
      // or an object                              {"intervals": [[lo, hi], ...], "scaling": "pol1"}
      for (const auto& [rname, rdef] : jb["normRegions"].items()) {
        NormRegion r;
        r.name = rname;
        r.scaling = m.background.scaling;
        const json* rint = &rdef;
        if (rdef.is_object()) {
          rint = &rdef.at("intervals");
          r.scaling = GetOr<std::string>(rdef, "scaling", r.scaling);
        }
        for (const auto& iv : *rint) {
          r.intervals.emplace_back(iv.at(0).get<double>(), iv.at(1).get<double>());
        }
        r.ScalingOrder(); // validates the scaling name
        m.background.normRegions.push_back(r);
      }
    }
  }
  if (m.background.normRegions.empty()) {
    throw std::runtime_error("Meson '" + name + "': at least one background.normRegions entry is required");
  }
  // nlohmann::json objects are sorted alphabetically -> allow to define the default explicitly
  if (j.contains("background") && j["background"].contains("defaultNormRegion")) {
    const auto def = j["background"]["defaultNormRegion"].get<std::string>();
    for (size_t i = 0; i < m.background.normRegions.size(); ++i) {
      if (m.background.normRegions[i].name == def) {
        std::swap(m.background.normRegions[0], m.background.normRegions[i]);
      }
    }
  }

  for (const auto& jw : j.at("integration")) {
    IntegrationWindow w;
    w.name = jw.at("name").get<std::string>();
    w.low = jw.at("range").at(0).get<double>();
    w.high = jw.at("range").at(1).get<double>();
    w.inSigma = GetOr(jw, "inSigma", false);
    m.windows.push_back(w);
  }
  if (m.windows.empty()) {
    throw std::runtime_error("Meson '" + name + "': at least one integration window is required");
  }
  m.branchingRatio = GetOr(j, "branchingRatio", 1.);
  return m;
}

inline AnalysisConfig LoadConfig(const std::string& path)
{
  std::ifstream in(path);
  if (!in) {
    throw std::runtime_error("Cannot open config file " + path);
  }
  json j = json::parse(in, nullptr, true, /*ignore_comments=*/true);

  AnalysisConfig c;
  c.raw = j;
  c.name = j.at("name").get<std::string>();
  c.collisionSystem = GetOr<std::string>(j, "collisionSystem", "");
  c.pairType = GetOr<std::string>(j, "pairType", "PCMPCM");
  c.pairLabel = GetOr<std::string>(j, "pairLabel", c.pairType == "PCMDalitzEE" ? "ee#gamma" : "#gamma#gamma");
  c.outputDir = GetOr<std::string>(j, "outputDir", "output/" + c.name);

  const auto& ji = j.at("input");
  c.fileData = GetOr<std::string>(ji, "data", "");
  c.fileMC = GetOr<std::string>(ji, "mc", "");
  c.taskData = ji.at("taskData").get<std::string>();
  c.taskDataInMC = GetOr<std::string>(ji, "taskDataInMC", c.taskData);
  c.taskMC = GetOr<std::string>(ji, "taskMC", "");
  c.taskEventNorm = GetOr<std::string>(ji, "taskEventNorm", "event-normalization-task");
  c.histSame = GetOr<std::string>(ji, "histSame", c.histSame);
  c.histMixed = GetOr<std::string>(ji, "histMixed", c.histMixed);
  c.sparseMassAxis = GetOr(ji, "sparseMassAxis", c.sparseMassAxis);
  c.sparsePtAxis = GetOr(ji, "sparsePtAxis", c.sparsePtAxis);

  if (j.contains("eventNormalization")) {
    const auto& je = j["eventNormalization"];
    c.eventNorm.source = GetOr<std::string>(je, "source", c.eventNorm.source);
    c.eventNorm.histEventNormTask = GetOr<std::string>(je, "histEventNormTask", c.eventNorm.histEventNormTask);
    c.eventNorm.labelEventNormTask = GetOr<std::string>(je, "labelEventNormTask", c.eventNorm.labelEventNormTask);
    c.eventNorm.histPairTask = GetOr<std::string>(je, "histPairTask", c.eventNorm.histPairTask);
    c.eventNorm.labelPairTask = GetOr<std::string>(je, "labelPairTask", c.eventNorm.labelPairTask);
  }

  if (j.contains("correction")) {
    const auto& jc = j["correction"];
    auto& cc = c.correction;
    cc.rapidityMax = GetOr(jc, "rapidityMax", cc.rapidityMax);
    cc.applyBranchingRatio = GetOr(jc, "applyBranchingRatio", cc.applyBranchingRatio);
    cc.primaryComponents = GetOr(jc, "primaryComponents", cc.primaryComponents);
    cc.secondaryComponents = GetOr(jc, "secondaryComponents", cc.secondaryComponents);
    cc.ptCenter = GetOr<std::string>(jc, "ptCenter", cc.ptCenter);
    cc.applySignalLoss = GetOr(jc, "applySignalLoss", cc.applySignalLoss);
    cc.signalLossFile = GetOr<std::string>(jc, "signalLossFile", "");
    cc.signalLossNum = GetOr<std::string>(jc, "signalLossNum", "");
    cc.signalLossDen = GetOr<std::string>(jc, "signalLossDen", "");
    cc.eventNormFactor = GetOr(jc, "eventNormFactor", cc.eventNormFactor);
  }

  const auto& jMesons = j.at("mesons");
  for (const auto& [mname, jm] : jMesons.items()) {
    // "inherit": "<other meson>" takes all settings of the other entry; keys given here override them
    // (objects are merged recursively, arrays such as ptBins are replaced). Used e.g. for the pi0 in the eta binning.
    if (jm.contains("inherit")) {
      const auto base = jm["inherit"].get<std::string>();
      if (!jMesons.contains(base) || jMesons[base].contains("inherit")) {
        throw std::runtime_error("Meson '" + mname + "': cannot inherit from '" + base + "' (missing or itself inheriting)");
      }
      json merged = jMesons[base];
      merged.merge_patch(jm);
      merged.erase("inherit");
      if (!merged.contains("trueFolder")) {
        merged["trueFolder"] = base; // MC histograms of the parent meson
      }
      c.mesons.push_back(ParseMeson(mname, merged));
      c.mesons.back().parent = base;
    } else {
      c.mesons.push_back(ParseMeson(mname, jm));
    }
  }
  // meson ratios: "ratios": [["Eta", "Pi0"], ["EtaPrime", "Eta"]]   (numerator, denominator); default eta/pi0
  if (j.contains("ratios")) {
    for (const auto& r : j["ratios"]) {
      c.ratios.emplace_back(r.at(0).get<std::string>(), r.at(1).get<std::string>());
    }
  } else {
    c.ratios.emplace_back("Eta", "Pi0");
  }
  return c;
}

} // namespace nmfw

#endif
