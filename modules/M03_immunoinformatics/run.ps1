# Module M03, immunoinformatics. One command, from nothing to results, Windows.
#
# Clone and run, in PowerShell:
#
#   iwr -useb https://raw.githubusercontent.com/BigMindLab/Tutorial_IA_ISCB-LATAM_2026/main/modules/M03_immunoinformatics/run.ps1 | iex
#
# Or, if you already cloned the repository:
#
#   .\modules\M03_immunoinformatics\run.ps1
#
# It creates its own virtual environment, so it never touches your system
# Python. Add -Full to also run exercises 12, 13 and 14, which train small
# models on CPU and take roughly an hour and a half.
#
# It does NOT install NetMHCpan, NetMHCIIpan, SignalP or DeepTMHMM. Those need
# an academic licence. Verified runs of all four on fhaC ship in
# data/precomputed, so nothing below is blocked.

param([switch]$Full)

$ErrorActionPreference = "Stop"
$RepoUrl = "https://github.com/BigMindLab/Tutorial_IA_ISCB-LATAM_2026.git"

function Say($m) { Write-Host ""; Write-Host "=== $m ===" -ForegroundColor Cyan }
function Ok()     { Write-Host "    ok" -ForegroundColor Green }
function Die($m)  { Write-Host "    $m" -ForegroundColor Red; exit 1 }

# Where is the module? Next to this script if the repository is already here,
# otherwise clone it. Both the piped one liner and a downloaded copy of this
# file on its own end up in the second branch.
$module = $null
if ($PSCommandPath) {
    $beside = Split-Path -Parent $PSCommandPath
    if (Test-Path (Join-Path $beside "solutions")) { $module = $beside }
}
if (-not $module) {
    Say "Cloning the repository"
    if (-not (Test-Path "Tutorial_IA_ISCB-LATAM_2026")) { git clone --depth 1 $RepoUrl }
    if ($LASTEXITCODE -ne 0) { Die "git clone failed, is git installed?" }
    $module = Join-Path (Get-Location) "Tutorial_IA_ISCB-LATAM_2026\modules\M03_immunoinformatics"
    Ok
}
if (-not (Test-Path (Join-Path $module "solutions"))) { Die "could not find the module" }
Set-Location $module

Say "Python"
$py = $null
# 3.11 is the floor, not 3.10: torch no longer publishes a cp310 wheel.
foreach ($cand in @("python", "python3", "py")) {
    $exe = (Get-Command $cand -ErrorAction SilentlyContinue)
    if (-not $exe) { continue }
    & $cand -c "import sys; sys.exit(0 if sys.version_info >= (3,11) else 1)" 2>$null
    if ($LASTEXITCODE -eq 0) { $py = $cand; break }
}
if (-not $py) { Die "need Python 3.11 or newer on PATH, get it from python.org" }
Write-Host "    $(& $py --version)"
Ok

Say "Virtual environment"
$vpy = Join-Path $module "venv\Scripts\python.exe"
if (-not (Test-Path $vpy)) { & $py -m venv (Join-Path $module "venv") }
Ok

Say "Packages, a few minutes"
& $vpy -m pip install --quiet --upgrade pip
# CPU wheel first, so pip does not pull the 2.5 GB CUDA build
& $vpy -m pip install --quiet torch --index-url https://download.pytorch.org/whl/cpu
& $vpy -m pip install --quiet -r requirements.txt
if ($LASTEXITCODE -ne 0) { Die "pip failed" }
Ok

Say "MHCflurry weights, about 200 MB"
$have = & $vpy -c "
try:
    from mhcflurry import Class1PresentationPredictor as P
    P.load(); print('yes')
except Exception:
    print('no')
"
if (($have -join "").Trim() -eq "yes") {
    Write-Host "    already present"
} else {
    # The console script, not "python -m mhcflurry.downloads": that form exits 0
    # without downloading anything, and the failure only surfaces later as a
    # missing file when the predictor loads.
    $fetch = Join-Path (Split-Path -Parent $vpy) "mhcflurry-downloads.exe"
    if (-not (Test-Path $fetch)) { Die "mhcflurry-downloads is missing from the virtual environment" }
    & $fetch fetch models_class1_presentation
    $again = & $vpy -c "
try:
    from mhcflurry import Class1PresentationPredictor as P
    P.load(); print('yes')
except Exception:
    print('no')
"
    if (($again -join "").Trim() -ne "yes") { Die "the weights still will not load; try '$fetch fetch models_class1_presentation' by hand" }
}
Ok

Say "Public datasets, from UniProt, DeepImmuno and NetTCR"
& $vpy utils\download_data.py
Ok

Say "Does MHCflurry actually predict?"
$out = & $vpy -c "
from mhcflurry import Class1PresentationPredictor
p = Class1PresentationPredictor.load()
r = p.predict(peptides=['SIINFEKL','RLFDPAPLV','LLNSYQITV'], alleles=['HLA-A*02:01'], verbose=0)
print(r[['peptide','presentation_score']].to_string(index=False))
assert (r.presentation_score > 0).all()
"
Write-Host ($out -join "`n")
if (($out -join "") -notlike "*RLFDPAPLV*") { Die "MHCflurry returned nothing" }
Ok

Say "Exercise 11, where does fhaC go"
& $vpy solutions\ex11_topology_reference.py --deeptmhmm data\precomputed\deeptmhmm_fhaC.3line
Ok

Say "Exercise 15, NetMHCpan 4.1 and NetMHCIIpan 4.0 through the IEDB API"
& $vpy solutions\ex15_netmhcpan_iedb.py
Ok

Say "Exercise 3, MHCflurry presentation on fhaC"
& $vpy solutions\ex3_mhcflurry.py data\fhaC.fasta
Ok

Say "Exercise 16, where the tools agree, and class I against class II"
& $vpy solutions\ex16_consensus.py
Ok

if ($Full) {
    foreach ($ex in @("ex12_immunogenicity", "ex13_nettcr", "ex14_prioritization")) {
        Say "Exercise $($ex.Split('_')[0]), slow, trains on CPU"
        & $vpy "solutions\$ex.py"
        Ok
    }
}

Write-Host ""
Write-Host "Done. Everything is in $module\results" -ForegroundColor Green
if (-not $Full) {
    Write-Host "For exercises 12, 13 and 14 as well:  .\run.ps1 -Full"
}
