"""Toy tests for the settings fixed in docs/DECISIONS.md: Eq. 5 normalization, alpha selection,
the fixed-register comparison, the pseudocounted KL, and the lock check that guards make compare.

All matrices are written by hand so the expected answer is known before the code runs.
"""
import itertools
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from hdmotif import BASES, WINDOW_SIZE, build as build_mod, matrix as matrix_mod, motif as motif_mod

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import compare as compare_mod  # noqa: E402
import motif_compare as mc  # noqa: E402

from test_motif import dummy_scores, dummy_window  # noqa: E402


# ---- D2: Farrel Eq. 5 over all 65,536 sequences -------------------------------------------------

def brute_force_eq5(matrix):
    """E_N for every sequence by enumeration, straight from Eq. 5 (best = 1, worst = 0)."""
    arr = matrix.to_numpy().T  # (8, 4)
    energies = np.array([sum(arr[i, b] for i, b in enumerate(seq))
                         for seq in itertools.product(range(4), repeat=WINDOW_SIZE)])
    return (energies - energies.max()) / (energies.min() - energies.max()), energies


def test_eq5_cells_sum_to_one_minus_farrel_en_for_every_sequence():
    scores = dummy_scores(delta=lambda position, base: (position * 1.7 + BASES.index(base) * 0.9) % 3 - 1)
    raw, _ = matrix_mod.term_matrix(scores, dummy_window(), value_column="base_total", normalize="none")
    normed, _ = matrix_mod.term_matrix(scores, dummy_window(), value_column="base_total", normalize="eq5_minmax")
    en, _ = brute_force_eq5(raw)
    sequences, ours = motif_mod.enumerate_scores(normed)
    assert len(sequences) == 4 ** WINDOW_SIZE
    assert np.allclose(ours, 1 - en)
    assert math.isclose(ours.min(), 0.0, abs_tol=1e-12) and math.isclose(ours.max(), 1.0)


def test_eq5_preserves_ranking_of_a_single_term():
    scores = dummy_scores(delta=lambda position, base: position - BASES.index(base))
    raw, _ = matrix_mod.term_matrix(scores, dummy_window(), value_column="base_total", normalize="none")
    normed, _ = matrix_mod.term_matrix(scores, dummy_window(), value_column="base_total", normalize="eq5_minmax")
    _, raw_e = motif_mod.enumerate_scores(raw)
    _, norm_e = motif_mod.enumerate_scores(normed)
    # an increasing affine map of the raw energies, so the order of sequences (and the kept set) is unchanged
    assert np.allclose(norm_e, (raw_e - raw_e.min()) / (raw_e.max() - raw_e.min()))


def test_eq5_flat_term_contributes_nothing():
    scores = dummy_scores(delta=lambda position, base: 0.0)
    normed, _ = matrix_mod.term_matrix(scores, dummy_window(), value_column="base_total", normalize="eq5_minmax")
    assert (normed.to_numpy() == 0).all()


def test_eq5_puts_terms_of_different_size_on_one_scale():
    """A term ten times larger in kcal/mol must not dominate after normalization (1:1 weights)."""
    small = dummy_scores(delta=lambda position, base: 1.0 if position == 1 else 0.0)
    big = dummy_scores(delta=lambda position, base: 10.0 if position == 2 else 0.0)
    a, _ = matrix_mod.term_matrix(small, dummy_window(), value_column="base_total", normalize="eq5_minmax")
    b, _ = matrix_mod.term_matrix(big, dummy_window(), value_column="base_total", normalize="eq5_minmax")
    assert a.max().max() == pytest.approx(1.0) and b.max().max() == pytest.approx(1.0)


def test_unknown_normalization_is_rejected():
    with pytest.raises(KeyError):
        matrix_mod.term_matrix(dummy_scores(), dummy_window(), value_column="base_total", normalize="zscore")


# ---- D3: alpha = 0.01 / contacted nucleotides ---------------------------------------------------

def test_alpha_selection_uses_contacted_nucleotides():
    opts = build_mod.settings({"motif": {}})
    assert opts["selection"] == "alpha" and opts["normalize"] == "eq5_minmax"
    assert build_mod.kept_fraction(opts, dummy_window(alpha_nucleotides=7)) == pytest.approx(0.01 / 7)
    opts["alpha_reading"] = "base_pairs"
    assert build_mod.kept_fraction(opts, dummy_window(alpha_bp=5)) == pytest.approx(0.01 / 5)


def test_alpha_selection_requests_the_expected_number_of_sequences():
    scores = dummy_scores(delta=lambda position, base: position + 0.1 * BASES.index(base))
    built, _ = matrix_mod.term_matrix(scores, dummy_window(), value_column="base_total", normalize="eq5_minmax")
    fraction = build_mod.kept_fraction(build_mod.settings({"motif": {}}), dummy_window(alpha_nucleotides=7))
    _, _, info = motif_mod.build_motif(built, top_fraction=fraction)
    assert info["n_requested"] == round(65536 * 0.01 / 7) == 94


def test_fraction_selection_still_available_for_sensitivity():
    opts = build_mod.settings({"motif": {"selection": "fraction", "top_fraction": 0.05}})
    assert build_mod.kept_fraction(opts, dummy_window()) == 0.05
    with pytest.raises(KeyError):
        build_mod.kept_fraction({**opts, "selection": "best"}, dummy_window())


# ---- D4 / C1 / C2: fixed-register comparison ----------------------------------------------------

def test_pseudocount_is_added_to_counts_before_normalizing():
    freqs = mc.counts_to_freqs([[4, 0, 0, 0]], pseudocount=0.25)
    assert np.allclose(freqs, [[4.25 / 5, 0.25 / 5, 0.25 / 5, 0.25 / 5]])


def test_symmetric_kl_is_symmetric_zero_on_identity_and_finite_with_zeros():
    p, q = mc.counts_to_freqs([[9, 1, 0, 0], [0, 0, 0, 10]])
    assert mc.symmetric_kl_column(p, p) == pytest.approx(0.0)
    assert mc.symmetric_kl_column(p, q) == pytest.approx(mc.symmetric_kl_column(q, p))
    assert np.isfinite(mc.symmetric_kl_column(p, q))
    with pytest.raises(ValueError):
        mc.kl_column([1, 0, 0, 0], [0.25] * 4)


def test_compare_fixed_scores_only_the_registered_columns():
    exp = np.array([[10, 0, 0, 0], [0, 10, 0, 0], [0, 0, 10, 0], [0, 0, 0, 10]], dtype=float)  # ACGT
    pred = np.ones((8, 4))
    pred[2] = [0, 0, 10, 0]   # window pos 3 = G, matches jaspar col 3
    pred[3] = [0, 0, 0, 10]   # window pos 4 = T, matches jaspar col 4
    pairs = [{"window_pos": 3, "jaspar_col": 3, "strand": "ref"},
             {"window_pos": 4, "jaspar_col": 4, "strand": "ref"}]
    rows, summary = mc.compare_fixed(exp, pred, pairs)
    assert summary["n_columns"] == 2 and summary["n_correct"] == 2
    assert all(r["pcc_ic"] > 0.25 for r in rows)
    # shift the register by one: the same prediction is now wrong at both columns
    shifted = [{**p, "jaspar_col": p["jaspar_col"] - 1} for p in pairs]
    _, bad = mc.compare_fixed(exp, pred, shifted)
    assert bad["n_correct"] == 0 and bad["akl_symmetric"] > summary["akl_symmetric"]


def test_comp_strand_register_complements_the_predicted_column():
    exp = np.array([[10, 0, 0, 0]], dtype=float)          # jaspar column reads A
    pred = np.ones((8, 4))
    pred[0] = [0, 0, 0, 10]                               # ref strand reads T, so the comp strand reads A
    rows, _ = mc.compare_fixed(exp, pred, [{"window_pos": 1, "jaspar_col": 1, "strand": "comp"}])
    assert rows[0]["correct"]


def test_ic_matches_the_position_map_definition_after_pseudocount():
    """C2: one IC. build_position_map.info_content(counts, 0.25) == ic(counts_to_freqs(counts, 0.25))."""
    pytest.importorskip("pyjaspar")
    import build_position_map as bpm
    counts = {"A": 7.0, "C": 1.0, "G": 0.0, "T": 2.0}
    freqs = mc.counts_to_freqs([[counts[b] for b in "ACGT"]], 0.25)[0]
    assert mc.ic(freqs) == pytest.approx(bpm.info_content(counts, pseudo=0.25))


def test_register_pairs_keeps_only_comparable_rows():
    pmap = pd.DataFrame([
        {"pdb": "X", "protein_chain": "A", "window_pos": 1, "jaspar_col": "", "motif_strand": "ref",
         "contacted": False, "comparable": False},
        {"pdb": "X", "protein_chain": "A", "window_pos": 2, "jaspar_col": 5.0, "motif_strand": "ref",
         "contacted": True, "comparable": True},
        {"pdb": "Y", "protein_chain": "A", "window_pos": 2, "jaspar_col": 1.0, "motif_strand": "ref",
         "contacted": True, "comparable": True},
    ])
    assert compare_mod.register_pairs(pmap, "X", "A") == [
        {"window_pos": 2, "jaspar_col": 5, "strand": "ref", "contacted": True}]


# ---- lock-before-look ---------------------------------------------------------------------------

def git(repo, *args):
    subprocess.run(["git", *args], cwd=repo, check=True, capture_output=True,
                   env={"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t", "GIT_COMMITTER_NAME": "t",
                        "GIT_COMMITTER_EMAIL": "t@t", "PATH": "/usr/bin:/bin:/usr/local/bin:/opt/homebrew/bin"})


def test_lock_status_requires_the_tag_to_be_an_ancestor_of_head(tmp_path):
    git(tmp_path, "init", "-q")
    git(tmp_path, "commit", "-q", "--allow-empty", "-m", "a")
    ok, _, _ = compare_mod.lock_status(tmp_path, "design-lock-v1")
    assert not ok                                        # no tag yet
    git(tmp_path, "tag", "design-lock-v1")
    git(tmp_path, "commit", "-q", "--allow-empty", "-m", "b")
    ok, _, commit = compare_mod.lock_status(tmp_path, "design-lock-v1")
    assert ok and commit                                 # tag is behind HEAD: allowed
    git(tmp_path, "checkout", "-q", "--orphan", "other")
    git(tmp_path, "commit", "-q", "--allow-empty", "-m", "c")
    ok, _, _ = compare_mod.lock_status(tmp_path, "design-lock-v1")
    assert not ok                                        # HEAD does not contain the tag


# ---- C3: the IC ceiling and the flat reference ---------------------------------------------------

def test_pcc_ic_ceiling_is_ic_over_two_and_a_perfect_match_reaches_it():
    """C3: pcc_ic = r * ic/2, so a perfectly shaped prediction scores exactly ic/2."""
    exp = np.array([[96.0, 1.0, 1.0, 1.0]])
    rows, _ = mc.compare_fixed(exp, exp.copy(), [{"window_pos": 1, "jaspar_col": 1}])
    r = rows[0]
    assert r["pcc_ic"] == pytest.approx(r["pcc_ic_ceiling"])
    assert r["pcc_ic_fraction_of_max"] == pytest.approx(1.0)
    assert r["pcc_ic_ceiling"] == pytest.approx(r["ic_jaspar"] / 2.0)


def test_a_flat_prediction_scores_zero_and_is_never_correct():
    """C3: a flat predicted column has zero variance, so pcc_ic is 0 by construction, not by luck."""
    exp = np.array([[96.0, 1.0, 1.0, 1.0]])
    flat = np.ones((1, 4))
    rows, stats = mc.compare_fixed(exp, flat, [{"window_pos": 1, "jaspar_col": 1}])
    assert rows[0]["pcc_ic"] == 0.0
    assert not rows[0]["correct"]
    assert stats["n_correct"] == 0
