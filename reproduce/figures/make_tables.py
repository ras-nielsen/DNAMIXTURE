"""Figure tables: the per-set ../results/<set>/results.tsv (L1 rows, metadata columns) joined with the
statistics in ../tables/procedures_v7.tsv.
usage (from this folder): python3 make_tables.py  -> tab/<set>/results.tsv
Added columns (natural log, profiled over the U model unless _pop/_ind): L0_0, LS_0, LU_0, LUg_0 (gated L_U),
L0_pop_0, L0_ind_0, LU_pop_0, LU_ind_0, LU_<t>, LS_<t>, LUg_<t> for theta t in 0.01, 0.03, 0.1."""
import os, re
import pandas as pd

v = pd.read_csv("../tables/procedures_v7.tsv", sep="\t", low_memory=False)
keep = [c for c in v.columns if re.match(r"(L0|LS|LU|LUg)(_pop|_ind)?_[0-9.]+$", c)]
for s in ["contam_models", "family", "error", "ld", "chi", "contam_ancestry", "depth_snps", "populations"]:
    df = pd.read_csv(f"../results/{s}/results.tsv", sep="\t", low_memory=False)
    df = df[df.test == "L1"].copy()
    if s == "contam_models":
        df = df[df.model_type == "population"].copy()
    p = df.filepath.str.replace(f"results/{s}/likelihoods/", "", regex=False)
    p = p.str.replace(r"\.L1(\.(individual|population))?\.txt$", "", regex=True).str.replace("/", "__")
    df["rel"] = p
    m = df.merge(v.loc[v.set == s, ["rel", "truth", "cond1", "cond2"] + keep], on="rel", how="left")
    assert len(m) == len(df) and m.LU_0.notna().all(), s
    os.makedirs(f"tab/{s}", exist_ok=True)
    m.to_csv(f"tab/{s}/results.tsv", sep="\t", index=False)
    print(s, len(m))
