#!/usr/bin/env bash
# Reproducible Linux / WSL2 (Ubuntu 24.04) setup script for ICAMC 2027 simulation tools.
# Installs Gmsh, CalculiX (ccx), and a Python virtual environment if running solvers on Linux.
set -euo pipefail

echo "[1/3] Updating apt metadata and installing Gmsh + CalculiX + Python venv..."
sudo apt-get update
sudo apt-get install -y gmsh calculix-ccx python3-venv python3-pip

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(dirname "$SCRIPT_DIR")"

echo "[2/3] Creating Python virtual environment in .venv-linux..."
python3 -m venv "$PROJECT_ROOT/.venv-linux"
source "$PROJECT_ROOT/.venv-linux/bin/activate"
pip install --upgrade pip
pip install -r "$PROJECT_ROOT/requirements.txt"

echo "[3/3] Running smoke tests..."
python "$PROJECT_ROOT/scripts/smoke_test.py"
