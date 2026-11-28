#!/usr/bin/env python
"""Download 3LN1, split protein / celecoxib, prepare Vina inputs."""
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

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
PREP = ROOT / "prepared"
PDB_ID, CHAIN, LIG, LIG_RESSEQ = "3LN1", "A", "CEL", 682
CELECOXIB_SMILES = "Cc1ccc(cc1)-c1cc(nn1-c1ccc(cc1)S(N)(=O)=O)C(F)(F)F"
BOX_SIZE = 22.0
SEED = 2026

DATA.mkdir(exist_ok=True)
PREP.mkdir(exist_ok=True)

pdb_path = DATA / f"{PDB_ID}.pdb"
if not pdb_path.exists():
    url = f"https://files.rcsb.org/download/{PDB_ID}.pdb"
    print("downloading", url)
    urllib.request.urlretrieve(url, pdb_path)

protein, lig = du.split_pdb_records(pdb_path.read_text(), CHAIN, LIG, LIG_RESSEQ)
print(f"chain {CHAIN}: {len(protein)} protein atoms, {len(lig)} {LIG} atoms")
(PREP / "protein_chainA.pdb").write_text("\n".join(protein) + "\nEND\n")
(PREP / "ligand_crystal.pdb").write_text("\n".join(lig) + "\nEND\n")

# Receptor: rigid, polar H added at pH 7.4, Gasteiger charges, via Open Babel.
subprocess.run(
    ["obabel", str(PREP / "protein_chainA.pdb"), "-xr", "-p", "7.4",
     "-O", str(PREP / "receptor.pdbqt")],
    check=True, stderr=subprocess.DEVNULL)

# Crystal pose with correct bond orders, taken from the SMILES template.
template = Chem.MolFromSmiles(CELECOXIB_SMILES)
crystal = Chem.MolFromPDBBlock("\n".join(lig) + "\nEND\n", removeHs=False)
crystal = AllChem.AssignBondOrdersFromTemplate(template, crystal)
Chem.SanitizeMol(crystal)
with Chem.SDWriter(str(PREP / "ligand_crystal.sdf")) as w:
    w.write(crystal)

# Box centred on the crystallographic ligand.
box = du.box_from_coords(du.pdb_coords(lig), BOX_SIZE)
(PREP / "box.json").write_text(json.dumps(box, indent=2))
print("box:", box)

# Docking input: independent 3D conformer built from SMILES (random seed
# fixed), so the starting geometry does not carry the crystal pose.
mol = Chem.AddHs(Chem.MolFromSmiles(CELECOXIB_SMILES))
AllChem.EmbedMolecule(mol, randomSeed=SEED)
AllChem.MMFFOptimizeMolecule(mol)
with Chem.SDWriter(str(PREP / "ligand_input.sdf")) as w:
    w.write(mol)
prep = MoleculePreparation()
setups = prep.prepare(mol)
pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
if not ok:
    raise RuntimeError(err)
(PREP / "ligand.pdbqt").write_text(pdbqt)
print("wrote prepared/ligand.pdbqt, prepared/receptor.pdbqt")
