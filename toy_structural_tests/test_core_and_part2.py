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


# ---- Part 2 table (D11, D13) --------------------------------------------------------------------

REFERENCE = {"full_vs_unmeth": {"ddG": -0.81},
             "strands": {"units": "kT", "hemiTop": -0.8, "hemiBot": 0.1},
             "compare": "sign_and_rank"}


def scores_for(template, methyl, hb=-30.0, status="ok"):
    return pd.DataFrame([{"build_id": f"{template}_{state}", "meth_state": state, "methyl_score": value,
                          "methyl_contact": -value, "methyl_clash": 0.0, "hb_total": hb, "status": status}
                         for state, value in methyl.items()])


def test_frozen_5ef6_numbers_give_sign_match_and_rank_mismatch():
    """The committed 5EF6 scores: full -4.88 (helps, as Yin), but bottom -3.88 beats top -1.00 (unlike Zuo)."""
    states = part2.state_scores(scores_for("5EF6_A", {"unmeth": 0.0, "hemiTop": -1.0, "hemiBot": -3.8831,
                                                      "full": -4.8831}), "5EF6_A")
    row = part2.compare_template(states, REFERENCE)
    assert row["sign_match_full"] is True
    assert row["predicted_more_favorable_strand"] == "bottom"
    assert row["measured_more_favorable_strand"] == "top"
    assert row["rank_match_strands"] is False
    assert row["additivity_gap"] == pytest.approx(0.0)
    assert row["dHB_max"] == 0.0


def test_a_term_that_favors_the_top_strand_matches_both():
    states = part2.state_scores(scores_for("T_A", {"unmeth": 0.0, "hemiTop": -2.0, "hemiBot": -0.5,
                                                   "full": -2.5}), "T_A")
    row = part2.compare_template(states, REFERENCE)
    assert row["sign_match_full"] and row["rank_match_strands"]


def test_no_change_is_not_a_sign_match():
    states = part2.state_scores(scores_for("T_A", dict.fromkeys(part2.STATES, 0.0)), "T_A")
    row = part2.compare_template(states, REFERENCE)
    assert not row["sign_match_full"] and not row["rank_match_strands"]
    assert row["predicted_more_favorable_strand"] == "tie"


def test_missing_or_unscored_states_are_errors():
    with pytest.raises(ValueError):
        part2.state_scores(scores_for("T_A", {"unmeth": 0.0, "full": -1.0}), "T_A")
    with pytest.raises(ValueError):
        part2.state_scores(scores_for("T_A", dict.fromkeys(part2.STATES, 0.0), status="failed"), "T_A")


def test_decoy_summary_reports_missing_decoys_then_their_scores():
    assert part2.decoy_summary(scores_for("T_A", dict.fromkeys(part2.STATES, 0.0)))["n_decoys"] == 0
    decoys = pd.DataFrame([{"build_id": "5EF6_A_decoy1", "methyl_score": -0.2},
                           {"build_id": "5EF6_A_decoy2", "methyl_score": 0.0}])
    out = part2.decoy_summary(decoys)
    assert out["n_decoys"] == 2 and out["max_abs_methyl_score"] == pytest.approx(0.2)
