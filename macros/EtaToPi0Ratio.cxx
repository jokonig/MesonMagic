// EtaToPi0Ratio.cxx
// Kept for backward compatibility: eta/pi0 ratio via the general macros/MesonRatio.cxx
// (same output: <outputDir>/EtaToPi0_results.root, plots/EtaToPi0/EtaToPi0.pdf).
//
// Usage:
//   root -l -b -q 'macros/EtaToPi0Ratio.cxx+("config/myConfig.json")'
//   root -l -b -q 'macros/EtaToPi0Ratio.cxx+("config/myConfig.json", "Eta", "Pi0")'   // force merging of "Pi0"

#include "MesonRatio.cxx"

/// pi0Source: meson entry used for the pi0 ("" = automatic: entry inheriting from Pi0 with the eta binning, else Pi0)
void EtaToPi0Ratio(const char* configPath, const char* etaName = "Eta", const char* pi0Source = "")
{
  MesonRatio(configPath, etaName, "Pi0", pi0Source);
}
