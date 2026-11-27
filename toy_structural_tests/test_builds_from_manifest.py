import pandas as pd

from hdscore.score import builds_from_manifest


def row(build_id, position, base, meth_state, is_native):
    return {"build_id": build_id, "pdb_id": build_id[:4], "chain": build_id[5], "position": position,
            "base": base, "meth_state": meth_state, "is_native": is_native, "build_status": "ok"}


def test_part1_native_and_part2_states_all_read():
    # Part 2 rows are non-native but have no substitution: position/base must come back blank, not crash
    df = pd.DataFrame([
        row("1IC8_A_native", 1, "C", pd.NA, True),   # natives list the native base per position
        row("1IC8_A_native", 2, "T", pd.NA, True),
        row("1IC8_A_pos03_T", 3, "T", pd.NA, False),
        row("5EF6_A_hemiTop", pd.NA, pd.NA, "hemiTop", False),
        row("5EF6_A_full", pd.NA, pd.NA, "full", True),
    ]).astype({"position": "Int64"})
    builds = {b["build_id"]: b for b in builds_from_manifest(df)}

    assert (builds["1IC8_A_pos03_T"]["position"], builds["1IC8_A_pos03_T"]["base"]) == (3, "T")
    for bid in ["1IC8_A_native", "5EF6_A_hemiTop", "5EF6_A_full"]:
        assert builds[bid]["position"] is None and builds[bid]["base"] is None
    assert builds["5EF6_A_hemiTop"]["meth_state"] == "hemiTop"
    assert builds["5EF6_A_hemiTop"]["is_native"] is False
