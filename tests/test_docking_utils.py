import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import docking_utils as du  # noqa: E402

PDB = (
    "ATOM      1  N   ALA A   1      11.000  12.000  13.000  1.00 10.00           N\n"
    "ATOM      2  N   ALA B   1      21.000  22.000  23.000  1.00 10.00           N\n"
    "HETATM    3  C1  CEL A 682      30.000  30.000  30.000  1.00 10.00           C\n"
    "HETATM    4  C2  CEL A 682      32.000  34.000  30.000  1.00 10.00           C\n"
    "HETATM    5  O   HOH A 700       1.000   1.000   1.000  1.00 10.00           O\n"
)

PDBQT = """MODEL 1
REMARK VINA RESULT:     -10.2      0.000      0.000
ATOM      1  C   LIG A   1       0.000   0.000   0.000  1.00  0.00    +0.000 C
ENDMDL
MODEL 2
REMARK VINA RESULT:      -9.5      1.234      2.500
ATOM      1  C   LIG A   1       1.000   0.000   0.000  1.00  0.00    +0.000 C
ENDMDL
"""


def test_split_pdb_records():
    prot, lig = du.split_pdb_records(PDB, "A", "CEL", 682)
    assert len(prot) == 1 and len(lig) == 2


def test_box_centre():
    _, lig = du.split_pdb_records(PDB, "A", "CEL", 682)
    box = du.box_from_coords(du.pdb_coords(lig), 22)
    assert box["center"] == [31.0, 32.0, 30.0]
    assert box["size"] == [22.0] * 3


def test_parse_vina_results():
    res = du.parse_vina_pdbqt_results(PDBQT)
    assert [r["affinity"] for r in res] == [-10.2, -9.5]
    assert res[1]["rmsd_lb"] == 1.234 and res[1]["rmsd_ub"] == 2.5
    assert res[0]["pose"] == 1


def test_split_models():
    assert len(du.split_pdbqt_models(PDBQT)) == 2


def test_rmsd():
    a = np.zeros((2, 3))
    b = np.array([[3.0, 4.0, 0.0], [3.0, 4.0, 0.0]])
    assert du.heavy_atom_rmsd(a, b) == pytest.approx(5.0)
    with pytest.raises(ValueError):
        du.heavy_atom_rmsd(a, b[:1])


LOG = """mode |   affinity | dist from best mode
     | (kcal/mol) | rmsd l.b.| rmsd u.b.
-----+------------+----------+----------
   1       -12.26          0          0
   2       -10.97      4.986      6.405
   9        6.749      12.38      14.53
"""


def test_parse_log_table():
    rows = du.parse_vina_log_table(LOG)
    assert [r["pose"] for r in rows] == [1, 2, 9]
    assert rows[0]["affinity"] == -12.26
    assert rows[2]["affinity"] == 6.749
