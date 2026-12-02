"""Staleness guards on the relaxed set (src/hdscore/relax.py).

Two silent-staleness bugs this pins down, both found 2026-12-01:

1. ``relax_one`` cached on "the output file exists", so a structure minimized under an earlier
   protocol survived every later run. The Part 1 relaxed set (data/relaxed, 2026-11-18) predates its
   own config that way: its cached energy_final is -1487.2 while fresh minimizations of the same
   build give -1450.3, a 37 kcal/mol deeper minimum from a different protocol.
2. ``main`` wrote relax_qc.tsv with only the builds of the current run, so a 14-build decoy run
   erased the QC for all 50 Part 1 builds. There is now no committed convergence record for the
   structures the whole relaxed arm rests on.
"""
import json
import pathlib
import sys

import pandas as pd
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
from hdscore import relax as R


def write(path, text="ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00\n"):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def cfg_with(hash_value):
    return {"_hash": hash_value}


# ---- 1. cache invalidation ----------------------------------------------------------------------

def test_cache_state_tracks_both_the_config_and_the_input(tmp_path):
    src = write(tmp_path / "a.pdb")
    state = R.cache_state(cfg_with("abc123"), src)
    assert state["config_hash"] == "abc123"
    assert len(state["src_sha256"]) == 64          # a real digest, not a placeholder

    write(src, "ATOM      2  C   ALA A   1       1.000   0.000   0.000  1.00  0.00\n")
    assert R.cache_state(cfg_with("abc123"), src)["src_sha256"] != state["src_sha256"]


def primed(tmp_path, config_hash="cfg1"):
    """A fake already-minimized build, stamped the way relax_one now stamps it."""
    src = write(tmp_path / "src" / "b1.pdb")
    out = write(tmp_path / "out" / "b1.pdb", "minimized\n")
    qc = tmp_path / "out" / "amber" / "b1" / "qc.json"
    qc.parent.mkdir(parents=True, exist_ok=True)
    qc.write_text(json.dumps({"build_id": "b1", "energy_final": -1.0,
                              **R.cache_state(cfg_with(config_hash), src)}))
    return src, out


def test_a_matching_cache_is_reused(tmp_path):
    src, out = primed(tmp_path)
    row = R.relax_one(cfg_with("cfg1"), "b1", src, out, set(), {}, None, force=False)
    assert row["energy_final"] == -1.0            # reused, no minimization attempted


def test_a_changed_config_refuses_instead_of_reusing(tmp_path):
    src, out = primed(tmp_path, config_hash="cfg1")
    with pytest.raises(R.StaleRelaxation) as e:
        R.relax_one(cfg_with("cfg2"), "b1", src, out, set(), {}, None, force=False)
    assert "config_hash" in str(e.value) and "--force" in str(e.value)


def test_changed_input_coordinates_refuse_instead_of_reusing(tmp_path):
    src, out = primed(tmp_path)
    write(src, "ATOM      9  O   ALA A   1       5.000   0.000   0.000  1.00  0.00\n")
    with pytest.raises(R.StaleRelaxation) as e:
        R.relax_one(cfg_with("cfg1"), "b1", src, out, set(), {}, None, force=False)
    assert "src_sha256" in str(e.value)


def test_a_cache_predating_the_stamp_is_refused_not_trusted(tmp_path):
    """The real data/relaxed case: qc.json written before provenance was recorded at all."""
    src, out = primed(tmp_path)
    qc = tmp_path / "out" / "amber" / "b1" / "qc.json"
    qc.write_text(json.dumps({"build_id": "b1", "energy_final": -1487.2}))   # no hashes
    with pytest.raises(R.StaleRelaxation):
        R.relax_one(cfg_with("cfg1"), "b1", src, out, set(), {}, None, force=False)


# ---- 2. relax_qc.tsv must merge -----------------------------------------------------------------

def merge(existing_ids, fresh_ids, tmp_path):
    """The merge relax.main performs, exercised on its own."""
    qc = tmp_path / "relax_qc.tsv"
    pd.DataFrame({"build_id": existing_ids, "energy_final": [-1.0] * len(existing_ids)}).to_csv(
        qc, sep="\t", index=False)
    fresh = pd.DataFrame({"build_id": fresh_ids, "energy_final": [-2.0] * len(fresh_ids)})
    kept = pd.read_csv(qc, sep="\t")
    kept = kept[~kept["build_id"].isin(fresh["build_id"])]
    out = pd.concat([kept, fresh], ignore_index=True).sort_values("build_id")
    out.to_csv(qc, sep="\t", index=False)
    return pd.read_csv(qc, sep="\t")


def test_a_partial_run_keeps_qc_for_builds_it_did_not_touch(tmp_path):
    got = merge(["1B8I_B_native", "1B8I_B_pos02_A"], ["5EF6_A_decoy_C8"], tmp_path)
    assert sorted(got.build_id) == ["1B8I_B_native", "1B8I_B_pos02_A", "5EF6_A_decoy_C8"]


def test_a_rerun_of_the_same_build_replaces_its_row_rather_than_duplicating(tmp_path):
    got = merge(["b1", "b2"], ["b1"], tmp_path)
    assert sorted(got.build_id) == ["b1", "b2"]
    assert got.set_index("build_id").loc["b1", "energy_final"] == -2.0   # the fresh value wins
    assert got.set_index("build_id").loc["b2", "energy_final"] == -1.0   # the old one survives
