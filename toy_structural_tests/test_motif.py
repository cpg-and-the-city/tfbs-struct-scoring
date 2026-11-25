"""Task 4.3 asks for the motif-building function to be tested on dummy scores. This is that test.

Nothing here reads a structure or a real score table: the matrices are written by hand so the
expected motif is known in advance.
"""
import numpy as np
import pandas as pd
import pytest

from hdmotif import BASES, WINDOW_SIZE, matrix as matrix_mod, motif as motif_mod

NATIVE_SEQ = "ACGTACGT"
OTHER_BASES = {base: [b for b in BASES if b != base] for base in BASES}


def dummy_window(alpha_nucleotides=7, alpha_bp=5):
    positions = []
    for i, base in enumerate(NATIVE_SEQ, start=1):
        complement = {"A": "T", "C": "G", "G": "C", "T": "A"}[base]
        positions.append({"position": i, "ref_chain": "D", "ref_resnum": 17 + i, "ref_resname": f"D{base}",
                          "ref_base": base, "comp_chain": "C", "comp_resnum": 16 - i,
                          "comp_resname": f"D{complement}", "comp_base": complement,
                          "contacted": i <= alpha_bp})
    return {"pdb_id": "TEST", "chain": "B", "window_seq": NATIVE_SEQ, "positions": positions,
            "n_contacted_nucleotides": alpha_nucleotides, "n_contacted_bp_in_window": alpha_bp}


def dummy_scores(delta=lambda position, base: 1.0, clash_cells=(), native_total=-20.0):
    """25 builds: one native plus three alternatives at each of eight positions."""
    rows = [{"build_id": "TEST_B_native", "pdb_id": "TEST", "chain": "B", "position": np.nan, "base": "",
             "is_native": True, "build_status": "ok", "status": "ok",
             "base_total": native_total, "hb_base": native_total, "hb_base_minus_native": 0.0}]
    for position, native in enumerate(NATIVE_SEQ, start=1):
        for base in OTHER_BASES[native]:
            d = delta(position, base)
            rows.append({"build_id": f"TEST_B_pos{position:02d}_{base}", "pdb_id": "TEST", "chain": "B",
                         "position": position, "base": base, "is_native": False,
                         "build_status": "clash" if (position, base) in clash_cells else "ok",
                         "status": "ok", "base_total": native_total + d,
                         "hb_base": native_total + d, "hb_base_minus_native": d})
    return pd.DataFrame(rows)


def test_dummy_set_has_25_builds_not_32():
    """1 + 8*3 = 25. The plan's '32 structures per protein' counts the native eight times over."""
    assert len(dummy_scores()) == 25


def test_native_cells_are_zero_and_matrix_is_4x8():
    built, excluded = matrix_mod.term_matrix(dummy_scores(), dummy_window(), value_column="base_total")
    assert built.shape == (4, WINDOW_SIZE)
    assert not excluded
    for position, native in enumerate(NATIVE_SEQ, start=1):
        assert built.loc[native, position] == 0.0
    assert not built.isna().any().any()


def test_values_are_differences_from_native():
    scores = dummy_scores(delta=lambda position, base: position + BASES.index(base))
    built, _ = matrix_mod.term_matrix(scores, dummy_window(), value_column="base_total")
    assert built.loc["T", 1] == pytest.approx(1 + 3)
    assert built.loc["G", 5] == pytest.approx(5 + 2)


def test_precomputed_difference_column_matches_subtraction():
    scores = dummy_scores(delta=lambda position, base: 0.5 * position)
    by_subtraction, _ = matrix_mod.term_matrix(scores, dummy_window(), value_column="base_total")
    by_column, _ = matrix_mod.term_matrix(scores, dummy_window(), value_column="hb_base",
                                          native_column="hb_base_minus_native")
    pd.testing.assert_frame_equal(by_subtraction, by_column)


def test_clash_policy_cap_clips_only_flagged_builds():
    scores = dummy_scores(delta=lambda position, base: 100.0, clash_cells={(3, "T")})
    built, _ = matrix_mod.term_matrix(scores, dummy_window(), value_column="base_total",
                                      clash_policy="cap", cap=10.0)
    assert built.loc["T", 3] == pytest.approx(10.0)
    assert built.loc["A", 3] == pytest.approx(100.0)


def test_clash_policy_exclude_removes_the_cell_and_its_sequences():
    scores = dummy_scores(delta=lambda position, base: 1.0, clash_cells={(3, "T")})
    built, excluded = matrix_mod.term_matrix(scores, dummy_window(), value_column="base_total",
                                             clash_policy="exclude")
    assert excluded == {(3, "T")}
    assert np.isnan(built.loc["T", 3])
    sequences, _ = motif_mod.enumerate_scores(built, excluded)
    assert len(sequences) == 3 * 4 ** (WINDOW_SIZE - 1)
    assert not (sequences[:, 2] == BASES.index("T")).any()


def test_normalize_per_alpha_divides_by_the_contacted_base_count():
    scores = dummy_scores(delta=lambda position, base: 7.0)
    plain, _ = matrix_mod.term_matrix(scores, dummy_window(), value_column="base_total")
    scaled, _ = matrix_mod.term_matrix(scores, dummy_window(), value_column="base_total",
                                       normalize="per_alpha", alpha_reading="nucleotides")
    assert scaled.loc["T", 1] == pytest.approx(plain.loc["T", 1] / 7)
    by_pairs, _ = matrix_mod.term_matrix(scores, dummy_window(), value_column="base_total",
                                         normalize="per_alpha", alpha_reading="base_pairs")
    assert by_pairs.loc["T", 1] == pytest.approx(plain.loc["T", 1] / 5)


def test_combine_applies_weights():
    scores = dummy_scores(delta=lambda position, base: 2.0)
    built, _ = matrix_mod.term_matrix(scores, dummy_window(), value_column="base_total")
    combined = matrix_mod.combine({"baseline": built, "hbond": built}, {"baseline": 1.0, "hbond": 0.5})
    assert combined.loc["T", 1] == pytest.approx(3.0)


def test_informative_positions_ignores_flat_columns():
    """The real as-built hydrogen-bond term is flat at most positions; this is how that is reported."""
    built, _ = matrix_mod.term_matrix(
        dummy_scores(delta=lambda position, base: 1.0 if position in (2, 5) else 0.0),
        dummy_window(), value_column="base_total")
    assert matrix_mod.informative_positions(built) == [2, 5]


def test_enumeration_covers_every_sequence():
    built, _ = matrix_mod.term_matrix(dummy_scores(), dummy_window(), value_column="base_total")
    sequences, energies = motif_mod.enumerate_scores(built)
    assert len(sequences) == 4 ** WINDOW_SIZE == 65536
    assert len(energies) == 65536


def test_energy_is_the_sum_of_its_positions():
    scores = dummy_scores(delta=lambda position, base: float(position))
    built, _ = matrix_mod.term_matrix(scores, dummy_window(), value_column="base_total")
    sequences, energies = motif_mod.enumerate_scores(built)
    array = motif_mod.matrix_to_array(built)
    for index in (0, 1234, 65535):
        expected = sum(array[p, sequences[index][p]] for p in range(WINDOW_SIZE))
        assert energies[index] == pytest.approx(expected)


def test_consensus_is_the_best_base_at_each_position():
    favoured = "CGTACGTA"   # one clearly best base per position, none of them the native

    def delta(position, base):
        return -5.0 if base == favoured[position - 1] else 2.0

    built, _ = matrix_mod.term_matrix(dummy_scores(delta=delta), dummy_window(), value_column="base_total")
    pfm, ppm, info = motif_mod.build_motif(built, top_fraction=0.01)
    assert info["consensus"] == favoured
    assert info["n_scored"] == 65536
    assert info["n_requested"] == 655
    assert info["n_kept"] >= 655          # ties at the cutoff are kept whole
    assert info["best_energy"] == pytest.approx(-5.0 * WINDOW_SIZE)


def test_flat_matrix_gives_a_uniform_motif():
    """If a term cannot tell bases apart, its motif must be flat -- the null case for the comparison."""
    built, _ = matrix_mod.term_matrix(dummy_scores(delta=lambda position, base: 0.0),
                                      dummy_window(), value_column="base_total")
    _, ppm, info = motif_mod.build_motif(built, top_fraction=0.01)
    assert info["n_kept"] == 65536        # every sequence ties, so every sequence is kept
    assert np.allclose(ppm.to_numpy(), 0.25)


def test_consensus_marks_flat_positions_as_N():
    """A term that cannot distinguish bases must not look like it predicted A."""
    built, _ = matrix_mod.term_matrix(dummy_scores(delta=lambda position, base: 0.0),
                                      dummy_window(), value_column="base_total")
    _, _, info = motif_mod.build_motif(built, top_fraction=0.01)
    assert info["consensus"] == "N" * WINDOW_SIZE


def test_ppm_columns_sum_to_one():
    built, _ = matrix_mod.term_matrix(dummy_scores(delta=lambda position, base: float(position)),
                                      dummy_window(), value_column="base_total")
    _, ppm, _ = motif_mod.build_motif(built, top_fraction=0.05)
    assert np.allclose(ppm.sum(axis=0).to_numpy(), 1.0)


def test_pfm_counts_total_the_kept_sequences():
    built, _ = matrix_mod.term_matrix(dummy_scores(delta=lambda position, base: float(position)),
                                      dummy_window(), value_column="base_total")
    pfm, _, info = motif_mod.build_motif(built, top_fraction=0.02)
    assert (pfm.sum(axis=0) == info["n_kept"]).all()


def test_write_jaspar_round_trips(tmp_path):
    built, _ = matrix_mod.term_matrix(dummy_scores(delta=lambda position, base: 1.0),
                                      dummy_window(), value_column="base_total")
    _, ppm, _ = motif_mod.build_motif(built, top_fraction=0.01)
    path = motif_mod.write_jaspar(ppm, tmp_path / "test.jaspar", "TEST_B_baseline")
    lines = open(path).read().strip().split("\n")
    assert lines[0] == ">TEST_B_baseline"
    assert len(lines) == 5
    for line, base in zip(lines[1:], BASES):
        assert line.startswith(f"{base} [ ") and line.endswith(" ]")
        assert len(line.split("[")[1].split("]")[0].split()) == WINDOW_SIZE


def test_substituting_the_native_base_is_rejected():
    scores = dummy_scores()
    scores.loc[1, "base"] = NATIVE_SEQ[int(scores.loc[1, "position"]) - 1]
    with pytest.raises(ValueError, match="native base"):
        matrix_mod.term_matrix(scores, dummy_window(), value_column="base_total")


def test_unknown_policies_are_rejected():
    scores, window = dummy_scores(), dummy_window()
    with pytest.raises(KeyError):
        matrix_mod.term_matrix(scores, window, value_column="base_total", clash_policy="guess")
    with pytest.raises(KeyError):
        matrix_mod.term_matrix(scores, window, value_column="base_total", normalize="softmax")
    with pytest.raises(KeyError):
        matrix_mod.term_matrix(scores, window, value_column="base_total",
                               normalize="per_alpha", alpha_reading="codons")
