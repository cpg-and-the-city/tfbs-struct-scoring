# task 1.6: build the hoxb13 four-state measurement table from geo gse102703
# Source: https://www.science.org/doi/10.1126/sciadv.aao1799
# usage: python make_hoxb13_measurement_table.py GSE102703_HOXB13_processed.xlsx out_dir

import sys, os
import pandas as pd

xlsx, out_dir = sys.argv[1], sys.argv[2]
os.makedirs(out_dir, exist_ok=True)

# geo labels -> short state codes used by the team
STATES = {"unmethylated": "UN", "top Hemimethylated": "tH",
          "bottom Hemimethylated": "bH", "duplex Methylated": "dM"}
METH_C = {"UN": "none", "tH": "top strand C at position 2",
          "bH": "bottom strand C opposite G at position 3", "dM": "both"}

# read both replicate sheets; energy column is -ln(bound/unbound) in kT
reps = []
for rep, sheet in [(1, "HOXB13 (Sample 1)"), (2, "HOXB13 (Sample 2)")]:
    d = pd.read_excel(xlsx, sheet_name=sheet)
    # select geo header names
    d.columns = [str(c).strip() for c in d.columns]
    cols = {"Sequence": "seq", "Property": "prop", "Bound": "bound", "Unbound": "unbound",
            "Bound/Unbound ratio": "ratio", "Relative binding energy/kT": "E"}
    missing = [c for c in cols if c not in d.columns]
    assert not missing, f"sheet '{sheet}' is missing geo columns {missing}; found {list(d.columns)}"
    d = d[list(cols)].rename(columns=cols).dropna(subset=["seq"])
    d["state"] = d["prop"].str.strip().map(STATES)
    d["rep"] = rep
    reps.append(d)
long = pd.concat(reps)

bad = long[long["state"].isna()]
assert bad.empty, "rows with an unknown methylation label (was the file edited?):\n" + \
    bad[["rep", "seq", "prop"]].to_string()
# each replicate must hold the 100 geo variants: 64 UN, 16 tH, 16 bH, 4 dM
counts = long.groupby(["rep", "state"]).size().unstack()
assert (counts[["UN", "tH", "bH", "dM"]].values == [64, 16, 16, 4]).all(), \
    f"unexpected variant counts, file may be edited:\n{counts}"

# re-reference each replicate: unmethylated TCGTAAA = 0 (Zuo reference)
ref = long[(long.seq == "TCGTAAA") & (long.state == "UN")].set_index("rep")["E"]
long["E_ref"] = long["E"] - long["rep"].map(ref)
w = long.pivot_table(index=["seq", "state"], columns="rep", values="E_ref")

full = w.reset_index()
full.columns = ["sequence_top_5to3", "state", "E_rep1_kT", "E_rep2_kT"]
full["E_mean_kT"] = (full.E_rep1_kT + full.E_rep2_kT) / 2
full.round(3).to_csv(os.path.join(out_dir, "hoxb13_all_100_variants.csv"), index=False)

# four-state table
# NCG sites exist in all four states; TCG is the 5EF6 site
rows = []
for s3 in ["TCG", "ACG", "CCG", "GCG"]:
    seq = s3 + "TAAA"
    u1, u2 = w.loc[(seq, "UN"), 1], w.loc[(seq, "UN"), 2]
    for st in ["UN", "tH", "bH", "dM"]:
        e1, e2 = w.loc[(seq, st), 1], w.loc[(seq, st), 2]
        d1, d2 = e1 - u1, e2 - u2  # methylated minus unmethylated, same replicate
        meth = st != "UN"
        rows.append(dict(
            pair_id=f"HOXB13_{s3}_{st}", sequence_top_5to3=seq, state=st,
            methylated_C=METH_C[st],
            assay="Methyl-Spec-seq (GSE102703), mouse HOXB13 202-286",
            E_rep1_kT=e1, E_rep2_kT=e2, E_mean_kT=(e1 + e2) / 2,
            dE_meth_minus_unmeth_rep1_kT=d1 if meth else None,
            dE_meth_minus_unmeth_rep2_kT=d2 if meth else None,
            dE_mean_kT=(d1 + d2) / 2 if meth else None,
            dE_half_range_kT=abs(d1 - d2) / 2 if meth else None,
            units="kT; energy = -ln(bound/unbound), referenced to unmethylated TCGTAAA = 0 "
                  "within each replicate; lower = stronger binding",
            matches_5EF6="yes: exact 7-mer match (5EF6 is crystallised as dM)" if s3 == "TCG"
                         else "no: differs from 5EF6 at position 1",
            use="primary" if s3 == "TCG" else "supplementary",
            exclusion_reason=""))
pd.DataFrame(rows).round(3).to_csv(
    os.path.join(out_dir, "hoxb13_four_state_measurements.csv"), index=False)
print("wrote", out_dir)