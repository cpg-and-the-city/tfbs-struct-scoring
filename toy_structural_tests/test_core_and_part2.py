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

REFERENCE = {"full_vs_unmeth": {"ddG": -0.81}, "compare": "sign",
             "deferred_strands": {"units": "kT", "hemiTop": -0.8, "hemiBot": 0.1}}
SITES = {"top": ["F", 7], "bot": ["C", 11]}


def scores_for(template, methyl, hb=-30.0, status="ok"):
    return pd.DataFrame([{"build_id": f"{template}_{state}", "meth_state": state, "methyl_score": value,
                          "methyl_contact": -value, "methyl_clash": 0.0, "hb_total": hb, "status": status}
                         for state, value in methyl.items()])


FROZEN_5EF6 = {"unmeth": 0.0, "hemiTop": -1.0, "hemiBot": -3.8831, "full": -4.8831}


def test_frozen_5ef6_direction_matches_yin_and_other_terms_see_nothing():
    states = part2.state_scores(scores_for("5EF6_A", FROZEN_5EF6), "5EF6_A")
    baseline = dict.fromkeys(part2.STATES, -20.8348)
    row = part2.compare_template(states, REFERENCE, baseline)
    assert row["sign_match"] is True
    assert row["predicted_direction"] == row["measured_direction"] == "stronger"
    assert row["dS_full_methyl_term"] == pytest.approx(-4.8831)
    assert row["dS_full_baseline"] == 0.0 and row["dS_full_hbond"] == 0.0
    assert row["additivity_gap"] == pytest.approx(0.0)


def test_part2_does_not_use_the_deferred_strand_panel():
    row = part2.compare_template(part2.state_scores(scores_for("T_A", FROZEN_5EF6), "T_A"), REFERENCE)
    assert not any("zuo" in k or "strand" in k or "rank" in k for k in row)


def test_weaker_or_no_change_is_not_a_match():
    weaker = part2.compare_template(part2.state_scores(scores_for("T_A", {**FROZEN_5EF6, "full": 1.0}), "T_A"),
                                    REFERENCE)
    assert weaker["predicted_direction"] == "weaker" and not weaker["sign_match"]
    flat = part2.compare_template(part2.state_scores(scores_for("T_A", dict.fromkeys(part2.STATES, 0.0)), "T_A"),
                                  REFERENCE)
    assert flat["predicted_direction"] == "no change" and not flat["sign_match"]


def test_missing_or_unscored_states_are_errors():
    with pytest.raises(ValueError):
        part2.state_scores(scores_for("T_A", {"unmeth": 0.0, "full": -1.0}), "T_A")
    with pytest.raises(ValueError):
        part2.state_scores(scores_for("T_A", dict.fromkeys(part2.STATES, 0.0), status="failed"), "T_A")


def test_contact_rows_label_each_5mc_by_strand():
    contacts = pd.DataFrame([
        {"build_id": "5EF6_A_full", "dna_chain": "F", "dna_resnum": 7, "window_position": 3,
         "contact": 1.0, "clash": 0.0, "score": -1.0, "partners": "VAL269.CG2 3.60"},
        {"build_id": "5EF6_A_full", "dna_chain": "C", "dna_resnum": 11, "window_position": 4,
         "contact": 3.88, "clash": 0.0, "score": -3.88, "partners": "ILE262.CG1 3.60"},
        {"build_id": "5EF6_A_hemiTop", "dna_chain": "F", "dna_resnum": 7, "window_position": 3,
         "contact": 1.0, "clash": 0.0, "score": -1.0, "partners": "VAL269.CG2 3.60"},
    ])
    rows = part2.contact_rows(contacts, "5EF6_A", SITES)
    assert [(r["site"], r["dna"]) for r in rows] == [("top", "F7"), ("bot", "C11")]
    assert "ILE262" in rows[1]["partners"]


def test_decoy_summary_reports_missing_decoys_then_their_scores():
    assert part2.decoy_summary(scores_for("T_A", dict.fromkeys(part2.STATES, 0.0)))["n_decoys"] == 0
    decoys = pd.DataFrame([{"build_id": "5EF6_A_decoy1", "methyl_score": -0.2},
                           {"build_id": "5EF6_A_decoy2", "methyl_score": 0.0}])
    out = part2.decoy_summary(decoys)
    assert out["n_decoys"] == 2 and out["max_abs_methyl_score"] == pytest.approx(0.2)
