#!/usr/bin/env python
"""Selectivity indices, comparison with experiment, and figures."""
import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import selectivity_utils as su  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "selectivity" / "results"
FIG = ROOT / "selectivity" / "figures"
FIG.mkdir(parents=True, exist_ok=True)

# Experimental classification of each compound, from the human whole-blood
# ranking of Warner et al. (1999). This is a qualitative class, not a number:
# absolute selectivity ratios are strongly assay-dependent, so only the
# ordering/class is compared here.
EXPERIMENT = {
    "celecoxib": "COX-2 selective",
    "rofecoxib": "COX-2 selective",
    "diclofenac": "COX-2 preferential",
    "ibuprofen": "non-selective / COX-1-leaning",
    "naproxen": "COX-1 preferential",
    "aspirin": "COX-1 selective (covalent)",
}

scores = json.loads((RES / "raw_scores.json").read_text())
rows = []
for lig in su.PANEL:
    c1 = scores[lig]["COX1"]["best_affinity"]
    c2 = scores[lig]["COX2"]["best_affinity"]
    rows.append({
        "ligand": lig,
        "cox1": c1,
        "cox2": c2,
        "si": su.selectivity_index(c1, c2),
        "experiment": EXPERIMENT[lig],
    })
rows.sort(key=lambda r: r["si"], reverse=True)

with open(RES / "selectivity_summary.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["ligand", "cox1_best_kcal_mol", "cox2_best_kcal_mol",
                "selectivity_index_cox1_minus_cox2", "experimental_class"])
    for r in rows:
        w.writerow([r["ligand"], r["cox1"], r["cox2"], r["si"], r["experiment"]])

docked_order = [r["ligand"] for r in rows]
coxibs = {"celecoxib", "rofecoxib"}
non_sel = {"ibuprofen", "naproxen", "diclofenac", "aspirin"}
coxib_sis = [r["si"] for r in rows if r["ligand"] in coxibs]
other_sis = [r["si"] for r in rows if r["ligand"] in non_sel]
coxibs_separated = min(coxib_sis) > max(other_sis)

summary = {
    "docked_order_most_to_least_cox2_selective": docked_order,
    "selectivity_index": {r["ligand"]: r["si"] for r in rows},
    "coxibs_rank_above_all_non_selective": bool(coxibs_separated),
    "min_coxib_index": min(coxib_sis),
    "max_non_selective_index": max(other_sis),
}
(RES / "selectivity_findings.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))

# Figure 1: grouped COX-1 / COX-2 scores
names = [r["ligand"] for r in rows]
x = np.arange(len(names))
w = 0.38
fig, ax = plt.subplots(figsize=(7.2, 4.2))
ax.bar(x - w / 2, [r["cox1"] for r in rows], w, label="COX-1 (1EQG)", color="#9aa5b1")
ax.bar(x + w / 2, [r["cox2"] for r in rows], w, label="COX-2 (3LN1)", color="#1f4e79")
ax.set_ylabel("Best Vina score (kcal/mol)")
ax.set_title("Docking scores at COX-1 and COX-2")
ax.set_xticks(x)
ax.set_xticklabels(names, rotation=20, ha="right")
ax.axhline(0, color="black", lw=0.8)
ax.legend()
fig.tight_layout()
fig.savefig(FIG / "cox1_cox2_scores.png", dpi=200)
plt.close(fig)

# Figure 2: selectivity index
fig, ax = plt.subplots(figsize=(7.2, 4.2))
colors = ["#1f4e79" if n in coxibs else "#9aa5b1" for n in names]
ax.bar(x, [r["si"] for r in rows], color=colors)
ax.axhline(0, color="black", lw=0.8)
ax.set_ylabel("Selectivity index  (COX-1 − COX-2, kcal/mol)")
ax.set_title("Predicted COX-2 selectivity (positive = COX-2 preferring)")
ax.set_xticks(x)
ax.set_xticklabels(names, rotation=20, ha="right")
ax.text(0.99, 0.95, "dark: clinically COX-2-selective coxibs", transform=ax.transAxes,
        ha="right", va="top", fontsize=8, color="#1f4e79")
fig.tight_layout()
fig.savefig(FIG / "selectivity_index.png", dpi=200)
plt.close(fig)
print("figures written to", FIG)
