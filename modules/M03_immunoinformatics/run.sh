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
PY=""
for cand in python3.12 python3.11 python3 python; do
  if command -v "$cand" >/dev/null 2>&1; then
    if "$cand" -c 'import sys; sys.exit(0 if sys.version_info >= (3,10) else 1)'; then
      PY="$cand"; break
    fi
  fi
done
[ -n "$PY" ] || die "need Python 3.10 or newer on PATH"
echo "    $("$PY" --version)"
ok

say "Virtual environment"
[ -x venv/bin/python ] || "$PY" -m venv venv
VPY="$MODULE/venv/bin/python"
ok

say "Packages, a few minutes"
"$VPY" -m pip install --quiet --upgrade pip
"$VPY" -m pip install --quiet -r requirements.txt
ok

say "MHCflurry weights, about 200 MB"
if "$VPY" -c "from mhcflurry import Class1PresentationPredictor as P; P.load()" >/dev/null 2>&1; then
  echo "    already present"
else
  "$VPY" -m mhcflurry.downloads fetch models_class1_presentation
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
