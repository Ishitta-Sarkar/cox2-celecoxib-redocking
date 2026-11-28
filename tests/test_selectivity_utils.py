import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import selectivity_utils as su  # noqa: E402


def test_panel_and_targets():
    assert set(su.PANEL) == {
        "celecoxib", "rofecoxib", "ibuprofen", "naproxen", "diclofenac", "aspirin"}
    assert su.TARGETS["COX2"]["pdb"] == "3LN1"
    assert su.TARGETS["COX1"]["pdb"] == "1EQG"
    assert su.TARGETS["COX1"]["lig_resname"] == "IBP"


def test_selectivity_index_sign():
    # tighter (more negative) at COX-2 -> positive index
    assert su.selectivity_index(-6.0, -12.0) == 6.0
    # tighter at COX-1 -> negative index
    assert su.selectivity_index(-9.0, -8.0) == -1.0
    assert su.selectivity_index(-7.0, -7.0) == 0.0


def test_ranking_order():
    idx = {"a": 5.9, "b": 3.2, "c": -0.5, "d": 0.1}
    assert su.rank_by_selectivity(idx) == ["a", "b", "d", "c"]
