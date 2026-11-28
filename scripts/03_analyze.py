#!/usr/bin/env python
"""Affinities, redocking RMSD and figures from the Vina output."""
import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import rdMolAlign
from meeko import PDBQTMolecule, RDKitMolCreate

sys.path.insert(0, str(Path(__file__).parent))
import docking_utils as du  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RES, FIG = ROOT / "results", ROOT / "figures"
FIG.mkdir(exist_ok=True)

text = (RES / "docked_poses.pdbqt").read_text()
poses = du.parse_vina_pdbqt_results(text)

# Cross-check against the table Vina printed to the log (all reported modes).
log_rows = du.parse_vina_log_table((RES / "vina.log").read_text())
assert len(log_rows) == len(poses), (len(log_rows), len(poses))
for a, b in zip(log_rows, poses):
    assert abs(a["affinity"] - b["affinity"]) < 0.01, (a, b)

# Docked poses as RDKit molecules (bond orders restored from the PDBQT SMILES).
pdbqt_mol = PDBQTMolecule(text, is_dlg=False, skip_typing=True)
docked = RDKitMolCreate.from_pdbqt_mol(pdbqt_mol)[0]
docked = Chem.RemoveHs(docked)
crystal = Chem.RemoveHs(Chem.SDMolSupplier(str(ROOT / "prepared/ligand_crystal.sdf"),
                                           removeHs=False)[0])
assert docked.GetNumConformers() == len(poses), (docked.GetNumConformers(), len(poses))

# Heavy-atom RMSD, no superposition (both poses live in the receptor frame),
# symmetry-aware (equivalent atoms such as the CF3 fluorines, sulfonamide
# oxygens and ring carbons may be swapped).
for i, p in enumerate(poses):
    p["rmsd_crystal"] = rdMolAlign.CalcRMS(docked, crystal, prbId=i, refId=0)

with open(RES / "pose_summary.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["pose", "affinity_kcal_mol", "vina_rmsd_lb", "vina_rmsd_ub",
                "heavy_atom_rmsd_to_crystal_A"])
    for p in poses:
        w.writerow([p["pose"], p["affinity"], p["rmsd_lb"], p["rmsd_ub"],
                    f"{p['rmsd_crystal']:.3f}"])

top = poses[0]
best_rmsd_pose = min(poses, key=lambda p: p["rmsd_crystal"])
summary = {
    "n_poses": len(poses),
    "heavy_atoms_compared": docked.GetNumHeavyAtoms(),
    "top_pose_affinity_kcal_mol": top["affinity"],
    "top_pose_heavy_atom_rmsd_A": round(top["rmsd_crystal"], 3),
    "lowest_rmsd_pose": best_rmsd_pose["pose"],
    "lowest_rmsd_A": round(best_rmsd_pose["rmsd_crystal"], 3),
    "poses_within_2A": [p["pose"] for p in poses if p["rmsd_crystal"] <= 2.0],
}
(RES / "summary.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))

# Write docked poses and crystal pose as SDF for viewing.
with Chem.SDWriter(str(RES / "docked_poses.sdf")) as w:
    for i, p in enumerate(poses):
        docked.SetProp("_Name", f"pose{p['pose']}")
        docked.SetProp("vina_affinity", str(p["affinity"]))
        w.write(docked, confId=i)

# Figure 1: affinities
fig, ax = plt.subplots(figsize=(6, 3.8))
x = [p["pose"] for p in poses]
colors = ["#1f4e79" if p["rmsd_crystal"] <= 2.0 else "#9aa5b1" for p in poses]
ax.bar(x, [p["affinity"] for p in poses], color=colors)
ax.set_xlabel("Vina pose rank")
ax.set_ylabel("Predicted affinity (kcal/mol)")
ax.set_title("Celecoxib redocking into COX-2 (3LN1, chain A)")
ax.set_xticks(x)
lo = min(p["affinity"] for p in poses)
hi = max(p["affinity"] for p in poses)
ax.set_ylim(lo * 1.1, max(hi, 0) + 1.5)
ax.axhline(0, color="black", lw=0.8)
ax.text(0.99, 0.03, "dark: RMSD ≤ 2 Å to crystal pose", transform=ax.transAxes,
        ha="right", va="bottom", fontsize=8, color="#1f4e79")
fig.tight_layout()
fig.savefig(FIG / "pose_affinities.png", dpi=200)
plt.close(fig)

# Figure 2: RMSD to the crystal pose per pose
fig, ax = plt.subplots(figsize=(6, 3.8))
ax.bar(x, [p["rmsd_crystal"] for p in poses], color=colors)
ax.axhline(2.0, color="firebrick", ls="--", lw=1)
ax.text(len(x) + 0.4, 2.0, "2 Å", color="firebrick", va="bottom", ha="right", fontsize=8)
ax.set_xlabel("Vina pose rank")
ax.set_ylabel("Heavy-atom RMSD to crystal pose (Å)")
ax.set_title(f"Redocking RMSD (top pose: {top['rmsd_crystal']:.2f} Å)")
ax.set_xticks(x)
fig.tight_layout()
fig.savefig(FIG / "rmsd_summary.png", dpi=200)
plt.close(fig)
print("figures written to", FIG)
