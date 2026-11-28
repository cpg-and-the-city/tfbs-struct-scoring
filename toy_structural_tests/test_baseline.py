"""Unit tests for the stand-in contact score that do not need a structure file."""
import pytest

from hdmotif.baseline import (EXCLUDED_DNA_ATOMS, NONPOLAR, POLAR, BaselineParams, pair_weight, switch)


def test_switch_is_one_inside_r_on_and_zero_past_r_off():
    assert switch(3.0, 3.9, 5.0) == 1.0
    assert switch(3.9, 3.9, 5.0) == 1.0
    assert switch(5.0, 3.9, 5.0) == 0.0
    assert switch(6.0, 3.9, 5.0) == 0.0


def test_switch_tapers_monotonically():
    values = [switch(r / 10, 3.9, 5.0) for r in range(39, 51)]
    assert values == sorted(values, reverse=True)
    assert 0.0 < values[len(values) // 2] < 1.0


def test_complementary_polar_pairs_are_favourable():
    p = BaselineParams()
    assert pair_weight(POLAR, True, False, POLAR, False, True, p) == p.w_complementary
    assert pair_weight(POLAR, False, True, POLAR, True, False, p) == p.w_complementary


def test_like_polar_pairs_are_unfavourable():
    p = BaselineParams()
    assert pair_weight(POLAR, True, False, POLAR, True, False, p) == p.w_like_polar
    assert pair_weight(POLAR, False, True, POLAR, False, True, p) == p.w_like_polar


def test_nonpolar_and_mixed_pairs():
    p = BaselineParams()
    assert pair_weight(NONPOLAR, False, False, NONPOLAR, False, False, p) == p.w_nonpolar
    assert pair_weight(POLAR, True, False, NONPOLAR, False, False, p) == p.w_mixed


def test_methyl_carbon_is_excluded_so_part2_cannot_double_count():
    """Question 4 of docs/member3_handoff_checklist.md."""
    assert "C5A" in EXCLUDED_DNA_ATOMS


def test_params_from_config_rejects_typos_but_allows_out():
    assert BaselineParams.from_config({"scoring": {"baseline": {"out": "results/member4/baseline",
                                                                "r_on": 4.0}}}).r_on == 4.0
    with pytest.raises(KeyError):
        BaselineParams.from_config({"scoring": {"baseline": {"r_onn": 4.0}}})


def test_defaults_match_the_contact_definition():
    assert BaselineParams().r_on == 3.9   # Farrel et al. 3.9 A contact cutoff
