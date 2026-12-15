Neutral-meson framework (pi0, eta; PCM-PCM and PCM-Dalitz) for the O2Physics output of
Pi0EtaToGammaGamma / Pi0EtaToGammaGammaMC (PWGEM/PhotonMeson) obtained on Hyperloop.

==================================================================================================
Quick start
==================================================================================================
Keep this "Master" directory clean and run each analysis in its own directory:

  /home/joshua/PhotonsRun3/Master/scripts/setup_analysis.sh ~/PhotonsRun3/pp136_LHC24_PCMPCM
  cd ~/PhotonsRun3/pp136_LHC24_PCMPCM

  - macros/ include/ scripts/ tests/ Readme.txt are symbolic links to Master -> code changes apply to all analyses
  - config/ contains copies of the templates (analysis specific), input/ is for the Hyperloop files
  - output/, build/ (ACLiC libraries) and test/ (toy) are created in the analysis directory
  - running setup_analysis.sh again on an existing directory adds missing links/configs, nothing is overwritten

Inside an analysis directory (or in Master itself for development):
  scripts/run.sh <config.json> [steps] [mesons]
     steps : extract, correct, plot, ratio, toy (comma separated) or all (= extract,correct,plot)
     mesons: Pi0,Eta (default), Pi0EtaBinning (for the eta/pi0 ratio), ...

  scripts/run.sh config/toy_PCMPCM.json toy,all          # toy input + full chain (validation)
  scripts/run.sh config/template_PCMPCM.json all Pi0     # real analysis (adapt the input block first)

  - If ROOT is not in the PATH, run.sh loads it via "alienv setenv ROOT/latest" (~/alice/sw).
  - The macros are compiled with ACLiC; libraries go to build/.
  - All paths in the config are relative to this directory.
  - A single macro can also be run directly, e.g.
      root -l -b -q 'macros/ExtractSignal.cxx+("config/template_PCMPCM.json", "Pi0", "data")'

==================================================================================================
Layout
==================================================================================================
  config/   template_PCMPCM.json, template_PCMDalitzEE.json, toy_PCMPCM.json (JSON, // comments allowed)
  include/  Config.h            configuration structs + JSON parsing (nlohmann::json)
            Common.h            file access, THnSparse projections, bin-edge checks, event counting
            SignalFitter.h      background normalisation, peak fit, integration
            MesonJetFitting.h   copy of insipiration/MesonJetFitting.h (template fit), see "Notes"
            Plotting_Class2.h   copy of insipiration/Plotting_Class2.h (MyPlot)
  macros/   ExtractSignal.cxx, CorrectSignal.cxx, Plotting.cxx, MesonRatio.cxx (EtaToPi0Ratio.cxx = wrapper)
  tests/    MakeToyInput.cxx    toy AnalysisResults.root with the O2Physics structure and known spectra
  scripts/  run.sh
  output:   <outputDir>/ExtractSignal_<meson>_{data,mc}.root, CorrectSignal_<meson>_results.root, plots/<meson>/*.pdf

==================================================================================================
Plan of the Meson reconstruction (original plan, updated with what is implemented)
==================================================================================================

- Steering of the macros via bash                                                     [done: scripts/run.sh]
- There should be a few main files: ExtractSignal.cxx, CorrectSignal.cxx, Plotting.cxx [done]

Structure of ExtractSignal:
- Should be able to take two root files at once: Data and MC (the MC is needed for template fits later on)
    [done] both files are given in the config; mode "data" or "mc" selects what is extracted
- It should read the input histograms (invariant mass vs. pT of the meson candidates)
    [done] THnSparse Pair/same/hs and Pair/mix/hs (axes: mass, pT) of the data task
- It should be able to select invariant masses relevant for: Pi0 (0-0.35 GeV), Eta (0.3-0.8 GeV) or Eta-Prime (0.8-1.2 GeV).
  Those ranges should be configurable
    [done for Pi0/Eta] mesons.<name>.massRange. EtaPrime: needs a larger mass axis in the task
    (default 0-0.8 GeV/c^2) and MC truth histograms -> future
- It should have an initialize function, where pT binnings, the collision system etc. are set. These settings should be handled via json files
    [done] include/Config.h
- It should loop over all pT bins and:
    - extract the invariant mass distribution for each pT bin for same-event and mixed-event                      [done]
    - Scale the mixed event distribution to the same-event distribution (insipiration/MesonJetFitting.h)
        [done] background.method = "sideband": mixed event scaled with f(m) determined in the normalisation region(s)
               - background.scaling (default for all regions) or per region {"intervals": [...], "scaling": ...}:
                 "const" = integral ratio same/mixed (default), "pol1"/"pol2"/"pol3" = polynomial fitted to the
                 ratio same/mixed in the region's intervals. A warning is printed if a pol scaling is used with
                 intervals on only one side of the peak (extrapolation under the peak).
               - each region (incl. its scaling) is a systematic variation, e.g. "bothPol1" in the templates
               - stored per pT bin: fBackgroundScale_<region>, hRatioSameMixed; plotted in InvMass_*.pdf (middle pad)
               - toy: pol1 scaling with sidebands on both sides removes the low-pT eta bias (closure 1.16 -> 1.05)
               background.method = "template": TempFitMeson (same event = w1 * MC true template + f(m) * mixed event)
    - Subtract the scaled mixed-event from the same-event distribution                                            [done]
    - Fit the remaining signal with a suitable function (gaus+exponential)
        [done] Gaussian + exponential low-mass tail + residual pol1 (GausExpPol1, default); also GausExpPol2, GausExp, GausPol1/2, Gaus
    - Integrate the meson peak in a range around the maximum identified by the fit and thus obtain the raw yield
        [done] histogram integral in [M + low, M + high] minus the residual-background integral
    - Save all the histograms in a root file (also all intermediate steps for debugging)
        [done] Reco/PtBin_<i>_<lo>_<hi>/: hSame, hMixed, hBackground_<region>, hSignal_<region>, fSignal_<region>[_<func>], ...
- Systematic variations: all combinations of normalisation region x fit function x integration window are extracted
    -> Reco/hRawYield_<region>_<window>[_<function>]. The default is defaultNormRegion / fit.function / first window.
- Additional output vs. pT: peak position, sigma, FWHM/2.35, tail lambda, chi2/ndf, fit status, S/B, significance,
  background scale.
- In the case the input is MC, it should also handle the true meson signal (pi0eta-to-gammagamma-mc-pcmpcm/Pair/Pi0/hs_Primary),
  which does not contain any background. Here, the signal should only be fitted and integrated with the same procedure as before.
    [done] True/: hs_Primary is fitted (GausExp); hs_Primary, hs_FromWD, hs_FromHS, hs_FromSameGamma are integrated
    in the same windows around the fitted true peak. The data task run on MC is extracted like data (closure test).
- The raw yield should be normalized per collision.
    [done] Reco/hRawYield*PerEvent. The number of events comes from the event-normalization-task
    (EventNormalization/hEventCounter, bin label set in eventNormalization.labelEventNormTask -> CHECK which label is the
    accepted-event count). Alternatively source = "pairTask" uses Event/after/hCollisionCounter, bin "accepted".

Structure of CorrectSignal:
- It should take two root files from the ExtractSignal output: The data root file, and the MC root file                [done]
- Reconstruction efficiency = true reconstructed primary yield / generated mesons (Generated/<Meson>/hPt of the train output)
    [done] per integration window, binomial errors. It is efficiency x acceptance in |y| < rapidityMax.
- Secondary correction: fraction f_sec = (FromWD + FromHS) / (Primary + FromWD + FromHS) from the MC true yields,
  raw yield is multiplied by (1 - f_sec)                                                                              [done]
- Normalisation: 1/(2 pi pT) 1/N_ev N_raw (1 - f_sec) / (eps * dpT * dy)                                              [done]
    - branching ratio: NOT applied by default. Generated/<Meson>/hPt counts all decays, so the BR is already contained in
      the efficiency (correction.applyBranchingRatio, mesons.<name>.branchingRatio for later use)
    - pT for 1/pT: mean pT of the generated mesons in the bin (correction.ptCenter = "meanFromGen") or bin centre
    - optional pT-dependent signal loss (correction.applySignalLoss, histogram paths in the config) and a global
      factor correction.eventNormFactor (accepted events -> INEL / INEL>0)
- Output: hEfficiency, hSecondaryFraction, hYield, hInvYield, hGeneratedInvYield (MC), hRatioDataToMCGen,
  Variations/hInvYield_<variation>, Systematics/hRatio_<variation> (variation / default),
  Closure/hClosure (MC rec. corrected with the MC efficiency / MC generated)

Structure of Plotting.cxx
- Modes "extract" and "correct", style via MyPlot (Plotting_Class2.h)                                                 [done]
    extract: InvMass_{data,mc}.pdf (one page per pT bin: same event + background, signal + fit + integration window),
             OverviewReco_*.pdf / OverviewTrue_mc.pdf (all pT bins), PeakParameters.pdf (yields, mass, width, S/B, ...)
    correct: Corrections.pdf (efficiency, secondary fraction, spectrum, data/MC, closure, variations)

==================================================================================================
Meson ratios: eta/pi0, eta'/eta, ... (macros/MesonRatio.cxx)
==================================================================================================
  scripts/run.sh config/<cfg>.json all,ratio Pi0,Eta,Pi0EtaBinning[,EtaPrime,EtaEtaPrimeBinning]

- The ratios are listed in the config:  "ratios": [["Eta", "Pi0"], ["EtaPrime", "Eta"]]   ([numerator, denominator];
  default eta/pi0). Single ratio by hand: root -l -b -q 'macros/MesonRatio.cxx+("cfg.json", "EtaPrime", "Eta")'
- Both mesons are needed in the same pT bins. The denominator is taken from a config entry that inherits from the
  denominator and has exactly the numerator's pT bins, e.g.
      "Pi0EtaBinning":      { "inherit": "Pi0", "ptBins": [<eta bins>] }
      "EtaEtaPrimeBinning": { "inherit": "Eta", "ptBins": [<eta' bins>] }
  (found automatically, the name does not matter; it must have been extracted and corrected).
  "inherit" copies all settings of another meson entry; the given keys override them (objects merged, arrays replaced).
- Without such an entry, the corrected denominator yield is merged into the numerator bins
  (only if all numerator bin edges are denominator bin edges; otherwise the macro stops with an explanation).
  A 4th argument forces the denominator entry, e.g. MesonRatio(cfg, "EtaPrime", "Eta", "Eta") = merging.
- The ratio uses 1/N_ev d2N/(dpT dy) (not the invariant yields, whose 1/pT may be evaluated at different mean pT).
  Event normalisation, Delta y and eventNormFactor cancel. Statistical uncertainties are treated as independent.
- Output: <outputDir>/<Num>To<Den>_results.root (h<Num>To<Den>, h<Num>To<Den>MCGen, Variations/, Systematics/ =
  variation / default for variations existing for both mesons), plots in <outputDir>/plots/<Num>To<Den>/
- macros/EtaToPi0Ratio.cxx is kept as a wrapper (same output files as before).
- Toy tests: direct extraction and merging agree within 0.5%; a stand-in ratio (eta in two binnings) gives exactly 1.
- Note for existing analysis directories: configs are copies -> add "ratios" and the binning entries by hand.

==================================================================================================
Validation with the toy (tests/MakeToyInput.cxx)
==================================================================================================
- Full chain runs for Pi0 and Eta. With 100x toy statistics the pi0 MC closure is 1.00 +- 0.01 for 0.4-8 GeV/c
  (sideband and template method).
- Eta at low pT (S/B ~ 5%): the toy contains a curved residual background; pol1 gives a closure of up to 1.16,
  the GausExpPol2 variation moves it by -5 to -8%. -> The background description is the dominant uncertainty for the eta
  at low pT; check the fit-function and normalisation-region variations carefully in data.

==================================================================================================
Notes
==================================================================================================
- Analysis pT bin edges must coincide with the task binning (0.1 GeV/c up to 5, 0.5 up to 10, 1 up to 20 GeV/c);
  the code stops with an error otherwise.
- MesonJetFitting.h (include/ copy): "FitBackTimesPol3" mapped to fmode 6 (= Pol2 variant) in the original; fixed in the copy.
  Added includes so it compiles stand-alone. The original in insipiration/ is unchanged.
- Hyperloop subwagons: put the task name with suffix (e.g. pi0eta-to-gammagamma-pcmpcm_id12345) into input.taskData.

To do / ideas
- Fix the tail parameter (and/or width) of the data fit to the MC true fit (helps at low statistics / high pT)
- Rotation background as alternative (Pair/rotation/hs exists for EMC-EMC; set input.histMixed)
- EtaPrime (task: mass axis, MC truth)
- combination of systematic variations into an uncertainty
- Signal loss from the event-normalisation task once the meson counts per selection step are available there
