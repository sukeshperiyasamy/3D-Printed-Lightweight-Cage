<#
.SYNOPSIS
    Reproducible Windows setup script for ICAMC 2027 Phase 1 Minimum Viable Stack.
    Creates an isolated conda environment 'icamc' (Python 3.12 + conda-forge CalculiX)
    and installs open-source CAD/meshing/FEA/visualization Python packages via pip.
#>
$ErrorActionPreference = "Stop"

$CondaExe = "$env:USERPROFILE\miniconda3\Scripts\conda.exe"
if (-not (Test-Path $CondaExe)) {
    $cmd = Get-Command conda -ErrorAction SilentlyContinue
    if ($cmd) { $CondaExe = $cmd.Source }
    else { throw "Conda executable not found. Install Miniforge/Miniconda3 first." }
}

Write-Host "[1/4] Checking conda environment 'icamc'..."
$envList = & $CondaExe env list
if ($envList -match "(?m)^icamc\s") {
    Write-Host "Environment 'icamc' already exists."
} else {
    Write-Host "Creating conda environment 'icamc' (Python 3.12 + conda-forge CalculiX)..."
    & $CondaExe create -n icamc -y --override-channels -c conda-forge python=3.12 calculix
}

$EnvPython = "$env:USERPROFILE\miniconda3\envs\icamc\python.exe"
if (-not (Test-Path $EnvPython)) {
    throw "Expected python not found at $EnvPython"
}

Write-Host "[2/4] Upgrading pip inside 'icamc'..."
& $EnvPython -m pip install --upgrade pip

Write-Host "[3/4] Installing Phase 1 Python dependencies from requirements.txt..."
$ReqFile = Join-Path (Split-Path -Parent $PSScriptRoot) "requirements.txt"
& $EnvPython -m pip install -r $ReqFile

Write-Host "[4/4] Running smoke tests..."
$SmokeScript = Join-Path $PSScriptRoot "smoke_test.py"
& $EnvPython $SmokeScript
