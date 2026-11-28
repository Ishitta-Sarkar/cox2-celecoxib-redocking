"""Helpers for the COX-1 / COX-2 selectivity comparison.

Pure-Python logic lives here so it can be unit tested without docking. The
ligand panel and the two target definitions are kept as data.
"""
from typing import Dict, List

# Ligand panel as SMILES. The two coxibs are COX-2 selective in the clinic;
# ibuprofen, naproxen and diclofenac are non-selective; aspirin is included as
# a covalent inhibitor that non-covalent docking cannot model (see README).
PANEL: Dict[str, str] = {
    "celecoxib": "Cc1ccc(cc1)-c1cc(nn1-c1ccc(cc1)S(N)(=O)=O)C(F)(F)F",
    "rofecoxib": "CS(=O)(=O)c1ccc(cc1)C1=C(c2ccccc2)C(=O)OC1",
    "ibuprofen": "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
    "naproxen": "COc1ccc2cc(ccc2c1)C(C)C(=O)O",
    "diclofenac": "OC(=O)Cc1ccccc1Nc1c(Cl)cccc1Cl",
    "aspirin": "CC(=O)Oc1ccccc1C(=O)O",
}

# Each target: PDB id, chain used, and the crystallographic ligand that defines
# the search box (residue name and number).
TARGETS = {
    "COX2": {"pdb": "3LN1", "chain": "A", "lig_resname": "CEL", "lig_resseq": 682},
    "COX1": {"pdb": "1EQG", "chain": "A", "lig_resname": "IBP", "lig_resseq": 701},
}


def selectivity_index(cox1_score: float, cox2_score: float) -> float:
    """COX-1 minus COX-2 docking score.

    Vina scores are negative, so a more negative COX-2 score (tighter predicted
    binding at COX-2) gives a positive index. A positive index is the direction
    expected for a COX-2-selective compound.
    """
    return round(cox1_score - cox2_score, 3)


def rank_by_selectivity(indices: Dict[str, float]) -> List[str]:
    """Ligand names ordered from most to least COX-2 selective by the index."""
    return [k for k, _ in sorted(indices.items(), key=lambda kv: kv[1],
                                 reverse=True)]
