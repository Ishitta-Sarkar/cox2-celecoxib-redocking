"""Helper functions for the COX-2 / celecoxib redocking workflow.

Pure-Python parsing helpers live here so they can be unit tested without
running any docking.
"""
import re
from typing import Iterable, List, Sequence, Tuple

import numpy as np

_RESULT_RE = re.compile(
    r"^REMARK VINA RESULT:\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)"
)


def split_pdb_records(pdb_text: str, chain: str, ligand_resname: str,
                      ligand_resseq: int) -> Tuple[List[str], List[str]]:
    """Return (protein_lines, ligand_lines) for one chain of a PDB file.

    Protein lines are ATOM records of ``chain``. Ligand lines are the HETATM
    records of ``ligand_resname`` with residue number ``ligand_resseq`` in the
    same chain. Alternate locations other than blank/'A' are dropped.
    """
    protein, ligand = [], []
    for line in pdb_text.splitlines():
        rec = line[:6].strip()
        if rec not in ("ATOM", "HETATM") or len(line) < 54:
            continue
        if line[21] != chain:
            continue
        if line[16] not in (" ", "A"):
            continue
        if rec == "ATOM":
            protein.append(line)
        elif (line[17:20].strip() == ligand_resname
              and int(line[22:26]) == ligand_resseq):
            ligand.append(line)
    return protein, ligand


def pdb_coords(lines: Iterable[str]) -> np.ndarray:
    """Cartesian coordinates (N, 3) from PDB ATOM/HETATM lines."""
    return np.array(
        [[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lines]
    )


def box_from_coords(coords: np.ndarray, size: float = 22.0):
    """Cubic Vina search box centred on the geometric centre of ``coords``."""
    centre = coords.mean(axis=0)
    return {
        "center": [round(float(x), 3) for x in centre],
        "size": [float(size)] * 3,
    }


def parse_vina_pdbqt_results(pdbqt_text: str) -> List[dict]:
    """Parse ``REMARK VINA RESULT`` lines of a Vina output PDBQT.

    Returns one dict per pose (in file order, i.e. best first) with keys
    ``pose``, ``affinity``, ``rmsd_lb`` and ``rmsd_ub``. The lb/ub values are
    Vina's own RMSDs relative to the best pose.
    """
    out = []
    for line in pdbqt_text.splitlines():
        m = _RESULT_RE.match(line)
        if m:
            out.append({
                "pose": len(out) + 1,
                "affinity": float(m.group(1)),
                "rmsd_lb": float(m.group(2)),
                "rmsd_ub": float(m.group(3)),
            })
    return out


def split_pdbqt_models(pdbqt_text: str) -> List[str]:
    """Split a multi-model PDBQT into one string per MODEL block."""
    models, cur = [], None
    for line in pdbqt_text.splitlines():
        if line.startswith("MODEL"):
            cur = []
        elif line.startswith("ENDMDL"):
            if cur is not None:
                models.append("\n".join(cur) + "\n")
            cur = None
        elif cur is not None:
            cur.append(line)
    return models


def heavy_atom_rmsd(a: np.ndarray, b: np.ndarray) -> float:
    """Plain RMSD between two matched (N, 3) coordinate sets (no fitting)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.shape != b.shape:
        raise ValueError(f"shape mismatch: {a.shape} vs {b.shape}")
    return float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))


_LOG_ROW_RE = re.compile(r"^\s*(\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s*$")


def parse_vina_log_table(log_text: str) -> List[dict]:
    """Parse the mode/affinity table printed by the Vina command line."""
    rows = []
    for line in log_text.splitlines():
        m = _LOG_ROW_RE.match(line)
        if m:
            rows.append({
                "pose": int(m.group(1)),
                "affinity": float(m.group(2)),
                "rmsd_lb": float(m.group(3)),
                "rmsd_ub": float(m.group(4)),
            })
    return rows
