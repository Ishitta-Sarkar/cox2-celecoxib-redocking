#!/usr/bin/env bash
# Redock celecoxib with AutoDock Vina 1.2.x. Fixed seed for reproducibility.
set -euo pipefail
cd "$(dirname "$0")/.."
VINA="${VINA:-bin/vina}"
command -v "$VINA" >/dev/null || VINA=vina
read -r CX CY CZ SX SY SZ < <(python - <<'PY'
import json
b = json.load(open("prepared/box.json"))
print(*b["center"], *b["size"])
PY
)
mkdir -p results
"$VINA" --receptor prepared/receptor.pdbqt --ligand prepared/ligand.pdbqt \
  --center_x "$CX" --center_y "$CY" --center_z "$CZ" \
  --size_x "$SX" --size_y "$SY" --size_z "$SZ" \
  --exhaustiveness 32 --num_modes 9 --energy_range 20 --seed 2026 \
  --cpu "$(nproc)" \
  --out results/docked_poses.pdbqt | tee results/vina.log
