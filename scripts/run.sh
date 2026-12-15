#!/usr/bin/env bash
# Steering script of the neutral-meson framework.
#
# Usage:  scripts/run.sh <config.json> [steps] [mesons]
#   steps : comma-separated list of  extract, correct, plot, ratio, toy   or  all (= extract,correct,plot)   [default: all]
#           ratio = meson ratios listed in the config ("ratios", default eta/pi0; macros/MesonRatio.cxx)
#   mesons: comma-separated list, e.g. Pi0,Eta,Pi0EtaBinning                                               [default: Pi0,Eta]
#
# Examples:
#   scripts/run.sh config/toy_PCMPCM.json toy,all          # generate toy input and run the full chain
#   scripts/run.sh config/template_PCMPCM.json extract Pi0 # only the signal extraction of the pi0
#   scripts/run.sh config/template_PCMPCM.json all,ratio Pi0,Eta,Pi0EtaBinning   # incl. eta/pi0 ratio
#
# All relative paths (config, input files, outputDir) are relative to the framework base directory.
# If ROOT is not available, the script re-executes itself inside the alienv ROOT environment
# (package from $NMFW_ROOT_PACKAGE, default ROOT/latest; alibuild work dir from $ALIBUILD_WORK_DIR, default ~/alice/sw).

set -euo pipefail

BASEDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$BASEDIR"

if [[ $# -lt 1 ]]; then
  sed -n '2,17p' "${BASH_SOURCE[0]}"
  exit 1
fi

CONFIG="$1"
STEPS="${2:-all}"
MESONS="${3:-Pi0,Eta}"

# ---- ROOT environment ---------------------------------------------------------------------------
if ! command -v root > /dev/null 2>&1; then
  if [[ -n "${NMFW_IN_ALIENV:-}" ]]; then
    echo "ERROR: ROOT not found even inside alienv" >&2
    exit 1
  fi
  export ALIBUILD_WORK_DIR="${ALIBUILD_WORK_DIR:-$HOME/alice/sw}"
  PKG="${NMFW_ROOT_PACKAGE:-ROOT/latest}"
  echo "[run.sh] ROOT not in PATH -> loading $PKG via alienv"
  export NMFW_IN_ALIENV=1
  exec alienv setenv "$PKG" -c "$BASEDIR/scripts/run.sh" "$@"
fi

[[ -f "$CONFIG" ]] || { echo "ERROR: config $CONFIG not found" >&2; exit 1; }
[[ "$STEPS" == *all* ]] && STEPS="${STEPS//all/extract,correct,plot}"

mkdir -p build
runroot() {
  # compile with ACLiC (+), objects go to build/
  root -l -b -q -e 'gSystem->SetBuildDir("build", true);' "$1"
}

has_step() { [[ ",$STEPS," == *",$1,"* ]]; }

if has_step toy; then
  echo "===== toy input ====="
  runroot 'tests/MakeToyInput.cxx+("test/input")'
fi

IFS=',' read -ra MESONLIST <<< "$MESONS"
for MESON in "${MESONLIST[@]}"; do
  if has_step extract; then
    echo "===== ExtractSignal $MESON data ====="
    runroot "macros/ExtractSignal.cxx+(\"$CONFIG\", \"$MESON\", \"data\")"
    echo "===== ExtractSignal $MESON mc ====="
    runroot "macros/ExtractSignal.cxx+(\"$CONFIG\", \"$MESON\", \"mc\")"
  fi
  if has_step correct; then
    echo "===== CorrectSignal $MESON ====="
    runroot "macros/CorrectSignal.cxx+(\"$CONFIG\", \"$MESON\")"
  fi
  if has_step plot; then
    echo "===== Plotting $MESON ====="
    runroot "macros/Plotting.cxx+(\"$CONFIG\", \"$MESON\", \"extract\")"
    runroot "macros/Plotting.cxx+(\"$CONFIG\", \"$MESON\", \"correct\")"
  fi
done

if has_step ratio; then
  echo "===== meson ratios ====="
  runroot "macros/MesonRatio.cxx+(\"$CONFIG\")"
fi
echo "[run.sh] done"
