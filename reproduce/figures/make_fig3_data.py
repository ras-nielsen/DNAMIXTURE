"""Figure 3 data: relationship classes, theta 0, profiled over the U model.
L_0, L_S, L_U from ../tables/procedures_v7.tsv (family set).
L_P (L3) and L_{C_k} (L4, k = 1-3) from ../results_fixed/family_models/<suspect>.<L3|L4kK>.<pop|ind>.txt:
L_X = max_m ll(Q | m) - max_m ll(X | m).
Bound check: L_X,m <= L_0,m per U model m and profiled L_X <= L_0 (tolerance 1e-3).
usage (from this folder): python3 make_fig3_data.py -> fig3_data.tsv"""
import re, glob, os
import pandas as pd

v = pd.read_csv("../tables/procedures_v7.tsv", sep="\t", low_memory=False)
v = v[v.set == "family"].set_index("Q")
rows, bad = [], []
for f in sorted(glob.glob("../results_fixed/family_models/*.txt")):
    s, t, m = re.match(r".*/(.+)\.(L3|L4k\d)\.(pop|ind)\.txt$", f).groups()
    x = open(f).read()
    g = lambda p: float(re.search(p, x).group(1))
    rows.append(dict(suspect=s, test=t, m=m, lr=g(r"Log likelihood ratio: (\S+)"),
                     n=g(r"Model 1 .*?log_likelihood = (\S+),"), d=g(r"Model 2 .*?log_likelihood = (\S+),")))
r = pd.DataFrame(rows)
# numerator per (suspect, m) must be identical across the L3/L4 runs
spread = r.groupby(["suspect", "m"]).n.agg(lambda z: z.max() - z.min()).max()
print(f"runs read: {len(r)} / 272; max numerator spread across tests: {spread:.2e}")
out = []
for (s, t), g in r.groupby(["suspect", "test"]):
    if set(g.m) != {"pop", "ind"}:
        continue
    gp, gi = g[g.m == "pop"].iloc[0], g[g.m == "ind"].iloc[0]
    L = max(gp.n, gi.n) - max(gp.d, gi.d)
    q = v.loc[s]
    for mm, gg in (("pop", gp), ("ind", gi)):
        if gg.lr > q[f"L0_{mm}_0"] + 1e-3:
            bad.append((s, t, mm, gg.lr, q[f"L0_{mm}_0"]))
    if L > q.L0_0 + 1e-3:
        bad.append((s, t, "profiled", L, q.L0_0))
    out.append(dict(suspect=s, test=t, value=L))
for s, q in v.iterrows():
    for t, c in (("L0", "L0_0"), ("LS", "LS_0"), ("LU", "LU_0")):
        out.append(dict(suspect=s, test=t, value=q[c]))
o = pd.DataFrame(out)
o.to_csv("fig3_data.tsv", sep="\t", index=False)
print("rows per test:", o.groupby("test").size().to_dict())
print("bound violations (L_X > L_0 + 1e-3):", len(bad))
for b in bad:
    print("  ", b)
