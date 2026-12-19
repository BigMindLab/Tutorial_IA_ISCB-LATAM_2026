#!/usr/bin/env bash
# Module M03, immunoinformatics. One command, from nothing to results.
#
# Clone and run, Linux, macOS or Codespaces:
#
#   curl -fsSL https://raw.githubusercontent.com/BigMindLab/Tutorial_IA_ISCB-LATAM_2026/main/modules/M03_immunoinformatics/run.sh | bash
#
# Or, if you already cloned the repository:
#
#   bash modules/M03_immunoinformatics/run.sh
#
# It creates its own virtual environment, so it never touches your system
# Python. Add --full to also run exercises 12, 13 and 14, which train small
# models on CPU and take roughly an hour and a half.
#
# It does NOT install NetMHCpan, NetMHCIIpan, SignalP or DeepTMHMM. Those need
# an academic licence. Verified runs of all four on fhaC ship in
# data/precomputed, so nothing below is blocked.

set -euo pipefail

REPO_URL="https://github.com/BigMindLab/Tutorial_IA_ISCB-LATAM_2026.git"
FULL=0
for arg in "$@"; do
  [ "$arg" = "--full" ] && FULL=1
done

say() { printf '\n\033[36m=== %s ===\033[0m\n' "$1"; }
ok()  { printf '\033[32m    ok\033[0m\n'; }
die() { printf '\033[31m    %s\033[0m\n' "$1" >&2; exit 1; }

# Where is the module? Next to this script if the repository is already here,
# otherwise clone it. Both the piped one liner and a downloaded copy of this
# file on its own end up in the second branch.
MODULE=""
if [ -n "${BASH_SOURCE[0]:-}" ] && [ -f "${BASH_SOURCE[0]}" ]; then
  beside="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
  [ -d "$beside/solutions" ] && MODULE="$beside"
fi
if [ -z "$MODULE" ]; then
  say "Cloning the repository"
  [ -d Tutorial_IA_ISCB-LATAM_2026 ] || git clone --depth 1 "$REPO_URL" || die "git clone failed"
  MODULE="$PWD/Tutorial_IA_ISCB-LATAM_2026/modules/M03_immunoinformatics"
  ok
fi
[ -d "$MODULE/solutions" ] || die "could not find the module"
cd "$MODULE"

say "Python"
# Debian and Ubuntu ship python3 without ensurepip, in a separate
# python3-venv package, so "python3 -m venv" fails with a message about
# apt. Require ensurepip here rather than finding out three steps later.
PY=""
NEEDS_VENV_PKG=""
# 3.11 is the floor, not 3.10: torch no longer publishes a cp310 wheel.
for cand in python3.12 python3.11 python3.13 python3.14 python3 python; do
  command -v "$cand" >/dev/null 2>&1 || continue
  "$cand" -c 'import sys; sys.exit(0 if sys.version_info >= (3,11) else 1)' 2>/dev/null || continue
  if "$cand" -c 'import ensurepip' >/dev/null 2>&1; then
    PY="$cand"; break
  fi
  # right version, but it cannot build a virtual environment
  NEEDS_VENV_PKG="$("$cand" -c 'import sys; print("python%d.%d-venv" % sys.version_info[:2])' 2>/dev/null)"
done

if [ -z "$PY" ] && [ -n "$NEEDS_VENV_PKG" ]; then
  printf '\033[31m\n' >&2
  echo "  Python is here, but it cannot create a virtual environment:" >&2
  echo "  ensurepip is missing, which on Debian and Ubuntu lives in its own" >&2
  echo "  package. Install it and run this again:" >&2
  echo "" >&2
  echo "      sudo apt update && sudo apt install -y $NEEDS_VENV_PKG" >&2
  echo "" >&2
  echo "  On Fedora or RHEL the package is python3-pip instead." >&2
  printf '\033[0m' >&2
  exit 1
fi
[ -n "$PY" ] || die "need Python 3.11 or newer on PATH"
echo "    $("$PY" --version)"
ok

say "Virtual environment"
# bin/ on Linux and macOS, Scripts/ when bash drives a Windows Python, which is
# what happens in Git Bash. Checking both means this script also works there.
venv_python() {
  for p in "$MODULE/venv/bin/python" "$MODULE/venv/Scripts/python.exe"; do
    [ -x "$p" ] && { printf '%s' "$p"; return 0; }
  done
  return 1
}
VPY="$(venv_python || true)"
if [ -z "$VPY" ]; then
  "$PY" -m venv venv
  VPY="$(venv_python)" || die "the virtual environment has no python in it"
fi
echo "    $VPY"
ok

say "Packages, a few minutes"
"$VPY" -m pip install --quiet --upgrade pip
# On Windows and on Linux the default torch wheel drags in the CUDA stack,
# about 2.5 GB for a module that never touches a GPU. macOS already ships a
# CPU only wheel, so leave that one alone.
case "$VPY$(uname -s 2>/dev/null)" in
  *Scripts/python.exe*|*Linux*)
    echo "    taking torch from the CPU index, the CUDA build is not needed here"
    "$VPY" -m pip install --quiet torch --index-url https://download.pytorch.org/whl/cpu
    ;;
esac
"$VPY" -m pip install --quiet -r requirements.txt
ok

say "MHCflurry weights, about 200 MB"
if "$VPY" -c "from mhcflurry import Class1PresentationPredictor as P; P.load()" >/dev/null 2>&1; then
  echo "    already present"
else
  # The console script, not "python -m mhcflurry.downloads": that form exits 0
  # without downloading anything, and the failure only surfaces later as a
  # missing file when the predictor loads.
  fetch="$(dirname "$VPY")/mhcflurry-downloads"
  [ -x "$fetch" ] || fetch="$fetch.exe"
  [ -x "$fetch" ] || die "mhcflurry-downloads is missing from the virtual environment"
  "$fetch" fetch models_class1_presentation
  "$VPY" -c "from mhcflurry import Class1PresentationPredictor as P; P.load()" >/dev/null 2>&1 \
    || die "the weights still will not load; try '$fetch fetch models_class1_presentation' by hand"
fi
ok

say "Public datasets, from UniProt, DeepImmuno and NetTCR"
"$VPY" utils/download_data.py
ok

say "Does MHCflurry actually predict?"
"$VPY" - <<'PYEOF'
from mhcflurry import Class1PresentationPredictor
p = Class1PresentationPredictor.load()
r = p.predict(peptides=["SIINFEKL", "RLFDPAPLV", "LLNSYQITV"],
              alleles=["HLA-A*02:01"], verbose=0)
print(r[["peptide", "presentation_score"]].to_string(index=False))
assert (r.presentation_score > 0).all(), "MHCflurry returned nothing"
PYEOF
ok

say "Exercise 11, where does fhaC go"
"$VPY" solutions/ex11_topology_reference.py --deeptmhmm data/precomputed/deeptmhmm_fhaC.3line
ok

say "Exercise 15, NetMHCpan 4.1 and NetMHCIIpan 4.0 through the IEDB API"
"$VPY" solutions/ex15_netmhcpan_iedb.py
ok

say "Exercise 3, MHCflurry presentation on fhaC"
"$VPY" solutions/ex3_mhcflurry.py data/fhaC.fasta
ok

say "Exercise 16, where the tools agree, and class I against class II"
"$VPY" solutions/ex16_consensus.py
ok

if [ "$FULL" -eq 1 ]; then
  for ex in ex12_immunogenicity ex13_nettcr ex14_prioritization; do
    say "Exercise ${ex%%_*}, slow, trains on CPU"
    "$VPY" "solutions/$ex.py"
    ok
  done
fi

printf '\n\033[32mDone.\033[0m Everything is in %s/results\n' "$MODULE"
if [ "$FULL" -eq 0 ]; then
  printf 'For exercises 12, 13 and 14 as well:  bash run.sh --full\n'
fi
