#!/usr/bin/env python
"""Dock the ligand panel into COX-1 (1EQG) and COX-2 (3LN1).

Reuses the box logic and Vina settings from the redocking stage: a 22 A cube
centred on each structure's crystallographic ligand, exhaustiveness 32,
energy_range 20, fixed seed. Receptors are prepared the same way as in stage 1
(rigid, Open Babel, Gasteiger charges). Ligands are built from SMILES with
RDKit and prepared with Meeko.
"""
import json
import subprocess
import sys
import urllib.request
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy

sys.path.insert(0, str(Path(__file__).parent))
import docking_utils as du  # noqa: E402
import selectivity_utils as su  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
PREP = ROOT / "selectivity" / "prepared"
RES = ROOT / "selectivity" / "results"
BOX_SIZE = 22.0
SEED = 2026
EXHAUSTIVENESS = 32
ENERGY_RANGE = 20
for d in (DATA, PREP, RES):
    d.mkdir(parents=True, exist_ok=True)

VINA = ROOT / "bin" / "vina"
vina_cmd = str(VINA) if VINA.exists() else "vina"


def fetch_pdb(pdb_id: str) -> Path:
    path = DATA / f"{pdb_id}.pdb"
    if not path.exists():
        urllib.request.urlretrieve(
            f"https://files.rcsb.org/download/{pdb_id}.pdb", path)
    return path


def prepare_receptor(name: str, spec: dict) -> dict:
    pdb_path = fetch_pdb(spec["pdb"])
    protein, lig = du.split_pdb_records(
        pdb_path.read_text(), spec["chain"], spec["lig_resname"],
        spec["lig_resseq"])
    if not protein or not lig:
        raise RuntimeError(f"{name}: {len(protein)} protein / {len(lig)} ligand atoms")
    prot_pdb = PREP / f"{name}_protein.pdb"
    prot_pdb.write_text("\n".join(protein) + "\nEND\n")
    receptor = PREP / f"{name}_receptor.pdbqt"
    subprocess.run(["obabel", str(prot_pdb), "-xr", "-p", "7.4",
                    "-O", str(receptor)], check=True, stderr=subprocess.DEVNULL)
    box = du.box_from_coords(du.pdb_coords(lig), BOX_SIZE)
    (PREP / f"{name}_box.json").write_text(json.dumps(box, indent=2))
    print(f"{name}: {len(protein)} protein atoms, box centre {box['center']}")
    return {"receptor": receptor, "box": box}


def prepare_ligand(name: str, smiles: str) -> Path:
    out = PREP / f"lig_{name}.pdbqt"
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if AllChem.EmbedMolecule(mol, randomSeed=SEED) != 0:
        AllChem.EmbedMolecule(mol, randomSeed=SEED, useRandomCoords=True)
    AllChem.MMFFOptimizeMolecule(mol)
    prep = MoleculePreparation()
    pdbqt, ok, err = PDBQTWriterLegacy.write_string(prep.prepare(mol)[0])
    if not ok:
        raise RuntimeError(f"{name}: {err}")
    out.write_text(pdbqt)
    return out


def dock(lig_name: str, lig_pdbqt: Path, target: str, rec: dict) -> dict:
    c = rec["box"]["center"]
    s = rec["box"]["size"]
    out = RES / f"{target}_{lig_name}.pdbqt"
    log = RES / f"{target}_{lig_name}.log"
    proc = subprocess.run(
        [vina_cmd, "--receptor", str(rec["receptor"]), "--ligand", str(lig_pdbqt),
         "--center_x", str(c[0]), "--center_y", str(c[1]), "--center_z", str(c[2]),
         "--size_x", str(s[0]), "--size_y", str(s[1]), "--size_z", str(s[2]),
         "--exhaustiveness", str(EXHAUSTIVENESS), "--num_modes", "9",
         "--energy_range", str(ENERGY_RANGE), "--seed", str(SEED),
         "--out", str(out)],
        check=True, capture_output=True, text=True)
    log.write_text(proc.stdout)
    poses = du.parse_vina_pdbqt_results(out.read_text())
    best = min(p["affinity"] for p in poses)
    print(f"  {target} {lig_name}: best {best:.3f} kcal/mol ({len(poses)} poses)")
    return {"best_affinity": best, "n_poses": len(poses)}


def main():
    receptors = {t: prepare_receptor(t, spec) for t, spec in su.TARGETS.items()}
    ligands = {n: prepare_ligand(n, s) for n, s in su.PANEL.items()}
    scores = {}
    for lig_name, lig_pdbqt in ligands.items():
        scores[lig_name] = {}
        for target, rec in receptors.items():
            scores[lig_name][target] = dock(lig_name, lig_pdbqt, target, rec)
    (RES / "raw_scores.json").write_text(json.dumps(scores, indent=2))
    print("wrote", RES / "raw_scores.json")


if __name__ == "__main__":
    main()
