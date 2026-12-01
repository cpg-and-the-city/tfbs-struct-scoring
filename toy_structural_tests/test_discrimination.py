"""four_base_spread: the native is the fourth base at every position (see discrimination.py)."""
import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "scripts"))
import discrimination as D


def test_native_is_counted_as_the_fourth_base():
    # all three substitutions sit ~1.2 below the native and close to each other: the spread among
    # them is small, but every one of them differs from the native.
    with_native, subs_only = D.four_base_spread([-1.19, -1.25, -1.52])
    assert subs_only == pytest.approx(0.33, abs=1e-9)
    assert with_native == pytest.approx(1.52, abs=1e-9)


def test_substitutions_straddling_the_native_are_unchanged():
    # when the substitutions bracket 0 the native adds nothing, so the two definitions agree
    with_native, subs_only = D.four_base_spread([-2.0, 0.5, 1.5])
    assert with_native == pytest.approx(3.5) and subs_only == pytest.approx(3.5)


def test_all_substitutions_above_the_native():
    with_native, subs_only = D.four_base_spread([0.8, 1.0, 1.1])
    assert subs_only == pytest.approx(0.3) and with_native == pytest.approx(1.1)


def test_identical_substitutions_still_register_against_the_native():
    # the 1IC8 pos5 shape: zero spread among substitutions, real offset from the native
    with_native, subs_only = D.four_base_spread([-1.4, -1.4, -1.4])
    assert subs_only == pytest.approx(0.0) and with_native == pytest.approx(1.4)


def test_a_dead_position_stays_dead():
    with_native, subs_only = D.four_base_spread([0.0, 0.0, 0.0])
    assert with_native == pytest.approx(0.0) and subs_only == pytest.approx(0.0)
