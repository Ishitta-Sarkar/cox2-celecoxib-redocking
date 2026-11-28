#!/usr/bin/env bash
# Reproduce the whole redocking experiment end to end.
set -euo pipefail
cd "$(dirname "$0")"

# Python environment
if [ ! -d .venv ]; then
  python3 -m venv .venv
  .venv/bin/pip install -q -r requirements.txt
fi
source .venv/bin/activate

# AutoDock Vina 1.2.5 command-line binary (Linux x86_64) unless one is on PATH
if ! command -v vina >/dev/null && [ ! -x bin/vina ]; then
  mkdir -p bin
  curl -sL -o bin/vina \
    https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.5/vina_1.2.5_linux_x86_64
  chmod +x bin/vina
fi

python scripts/01_prepare.py
bash scripts/02_dock.sh
python scripts/03_analyze.py
python -m pytest -q tests
