"""Toy tests for the core-column scope of make compare (D6) and the Part 2 result table (D11, D13)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import compare as compare_mod  # noqa: E402
import part2_table as part2  # noqa: E402

# ---- core columns (D6) --------------------------------------------------------------------------

# five JASPAR columns, information content falling from column 1 to column 5
EXP = np.array([[100, 0, 0, 0],       # col 1: certain A
                [0, 90, 10, 0],       # col 2
                [40, 40, 10, 10],     # col 3
                [30, 30, 20, 20],     # col 4
                [25, 25, 25, 25]],    # col 5: flat
               dtype=float)
MAPPED = [{"window_pos": p, "jaspar_col": p - 2, "strand": "ref", "contacted": p <= 5} for p in range(3, 8)]


def test_core_scope_is_absent_while_d6_is_pending():
    assert compare_mod.core_pairs(None, "X_A", EXP, MAPPED, 0.25) is None


def test_top_ic_rule_picks_the_highest_ic_columns_from_jaspar_only():
    core = compare_mod.core_pairs("top_ic", "X_A", EXP, MAPPED, 0.25, core_n=3)
    assert [p["jaspar_col"] for p in core] == [1, 2, 3]
    assert [p["window_pos"] for p in core] == [3, 4, 5]


def test_top_ic_ties_go_to_the_lower_column():
    flat = np.full((5, 4), 25.0)
    core = compare_mod.core_pairs("top_ic", "X_A", flat, MAPPED, 0.25, core_n=2)
    assert [p["jaspar_col"] for p in core] == [1, 2]


def test_explicit_core_columns_per_protein():
    core = compare_mod.core_pairs({"X_A": [4, 2]}, "X_A", EXP, MAPPED, 0.25)
    assert [p["jaspar_col"] for p in core] == [2, 4]
    with pytest.raises(KeyError):
        compare_mod.core_pairs({"Y_A": [1]}, "X_A", EXP, MAPPED, 0.25)
    with pytest.raises(ValueError):
        compare_mod.core_pairs({"X_A": [9]}, "X_A", EXP, MAPPED, 0.25)     # column outside the window
    with pytest.raises(ValueError):
        compare_mod.core_pairs("best", "X_A", EXP, MAPPED, 0.25)


def test_core_pool_includes_mapped_but_uncontacted_positions():
    pmap = pd.DataFrame([
        {"pdb": "X", "protein_chain": "A", "window_pos": 1, "jaspar_col": "", "motif_strand": "ref",
         "contacted": True, "comparable": False},
        {"pdb": "X", "protein_chain": "A", "window_pos": 2, "jaspar_col": 3.0, "motif_strand": "ref",
         "contacted": True, "comparable": True},
        {"pdb": "X", "protein_chain": "A", "window_pos": 3, "jaspar_col": 4.0, "motif_strand": "ref",
         "contacted": False, "comparable": False},
    ])
    assert [p["window_pos"] for p in compare_mod.register_pairs(pmap, "X", "A")] == [2]
    assert [p["window_pos"] for p in compare_mod.register_pairs(pmap, "X", "A", comparable_only=False)] == [2, 3]


# ---- primary metric: per-protein change and which positions improved (assumption 2) --------------

def toy_summary():
    rows = []
    for protein, base, hb in (("P1_A", 1.0, 0.6), ("P2_A", 0.5, 0.7)):
        for model, akl in (("baseline", base), ("baseline_hbond", hb), ("flat", 2.0)):
            rows.append({"protein": protein, "model": model, "scope": "aligned", "n_columns": 6,
                         "akl_symmetric": akl, "akl_jaspar_vs_predicted": akl, "n_correct": 3,
                         "mean_pcc_ic": 0.3})
    return pd.DataFrame(rows)


def test_model_deltas_reports_the_h_bond_change_per_protein():
    d = compare_mod.model_deltas(toy_summary()).set_index("protein")
    assert d.loc["P1_A", "delta_akl_symmetric"] == pytest.approx(-0.4)
    assert bool(d.loc["P1_A", "closer_to_jaspar"]) is True
    assert d.loc["P2_A", "delta_akl_symmetric"] == pytest.approx(0.2)
    assert bool(d.loc["P2_A", "closer_to_jaspar"]) is False
    assert "flat" not in "".join(d.columns)          # the scale bar is not a model being compared


def test_position_deltas_marks_improved_positions():
    rows = []
    for pos, base, hb in ((1, 0.5, 0.2), (2, 0.3, 0.3), (3, 0.1, 0.4)):
        for model, kl in (("baseline", base), ("baseline_hbond", hb)):
            rows.append({"protein": "P1_A", "model": model, "scope": "aligned", "window_pos": pos,
                         "jaspar_col": pos + 2, "contacted": pos < 3, "kl_symmetric": kl, "pcc_ic": 0.0})
    d = compare_mod.position_deltas(pd.DataFrame(rows)).set_index("window_pos")
    assert d["improved"].to_dict() == {1: True, 2: False, 3: False}
    assert d.loc[3, "delta_kl_symmetric"] == pytest.approx(0.3)


# ---- Part 2 (assumption 3; D11, D13) ------------------------------------------------------------

def test_part2_uses_base_hbonds_and_baseline_only():
    hb = pd.DataFrame([dict(build_id="x", status="ok", hb_base=-2, hb_total=-9)])
    base = pd.DataFrame([dict(build_id="x", status="ok", base_total=-4)])
    assert part2.components(hb, base, ["x"]).loc["x"].to_dict() == {"base_total": -4, "hb_base": -2}
    with pytest.raises(ValueError):
        part2.components(hb, base, ["missing"])


def test_part2_tables_use_same_terms_for_frozen_relaxed_and_decoy_builds(tmp_path, monkeypatch):
    states = [f"T_A_{s}" for s in part2.STATES]
    ids = states + ["T_A_decoy_F5", "T_A_decoy_F5_meth"]
    cfg = {"_root": str(tmp_path), "_hash": "test",
           "scoring": {"out": "hb", "baseline": {"out": "baseline"}},
           "paths": {"manifest": "manifest.csv"},
           "methylation": {"reference": {"full_vs_unmeth": {"ddG": -0.81}}}}
    monkeypatch.setattr(part2, "load_config", lambda _: cfg)
    monkeypatch.setattr(part2, "structures", lambda _: [{"part": "part2_primary", "pdb_id": "T", "chain": "A"}])
    pd.DataFrame({"build_id": ids}).to_csv(tmp_path / "manifest.csv", index=False)
    for relaxed in [False, True]:
        arm = "relaxed" if relaxed else ""
        for directory, term in [("baseline", "base_total"), ("hb", "hb_base")]:
            dest = tmp_path / directory / arm
            dest.mkdir(parents=True, exist_ok=True)
            values = [0, 1, 2, -3, 5, 6] if relaxed else [4] * 6
            pd.DataFrame({"build_id": ids, "status": "ok", term: values, "hb_total": 99}).to_csv(
                dest / "scores.csv", index=False)
        part2.main("unused", relaxed)
        out = tmp_path / "results/part2" / arm
        summary = pd.read_csv(out / "part2_table.csv").set_index("meth_state")
        expected = -3 if relaxed else 0
        assert summary.loc["full", ["base_total", "hb_base"]].tolist() == [expected, expected]
        assert summary.loc["full", "yin_full_ddG_kcal_mol"] == -0.81
        assert "hb_total" not in summary and len(summary) == 4
        decoys = pd.read_csv(out / "part2_decoys.csv")
        assert decoys.hb_base.tolist() == ([1] if relaxed else [0])


def test_paired_normalization_matches_part1_combination_and_handles_flat_term():
    import part2_normalize as norm
    from hdmotif import matrix
    window = {"positions": [dict(position=i, ref_base="A") for i in range(1, 9)]}
    rows = [dict(build_id="native", is_native=True, position=None, base=None, base_total=0, hb_base=0)]
    for i in range(1, 9):
        for j, base in enumerate("CGT", start=1):
            rows.append(dict(build_id=f"{i}{base}", is_native=False, position=i, base=base,
                             base_total=i*j, hb_base=-j))
    panel = pd.DataFrame(rows)
    weights = {"baseline": 1.0, "hbond": 1.0}
    matrices = {t: matrix.term_matrix(panel, window, col, normalize="eq5_minmax")[0]
                for t, col in norm.TERMS.items()}
    total = matrix.combine(matrices, weights)
    delta = pd.DataFrame([{"base_total": 9, "hb_base": -3}])
    assert norm.score_delta(delta, norm.spans(panel, window), weights).iloc[0] == pytest.approx(
        total.loc["T", 3] - total.loc["A", 3])
    assert norm.score_delta(delta, {"baseline": 3, "hbond": 0}, weights).iloc[0] == 3
