"""Table of all statistics, one row per analysis (procedures_v7.tsv).

usage (from reproduce/): python3 tables/build_table.py . results_fixed results/l2t_fixed tables
Reads results/<set>/results.tsv and the outputs of ../analysis/make_tasks.py, plus metadata from
ext/forensic-mixture-simulations/metadata.

Notation: L_0 = Q vs no alternative contributor (program L1), L_S = Q vs sibling (L2), L_U = Q vs unrelated (L5).
All statistics are natural-log, profiled over the model m for the unknown contributor U (population or single
individual):  L_X = max_m max_f ll(Q | m) - max_m max_f ll(X | m).
Theta 0: numerator per m = Model 1 log likelihood of the L_U run + (L_0,m in results_fixed/ - L_0,m in
  results/<set>/results.tsv); the correction is zero when both come from the same binary.
Theta > 0: numerator per m = max of the numerators found in the L_U and L_S runs at that theta.
Sibling requirement (positive L_U only): LUg_t = L_U if L_U <= 0 or L_S > thr else 0; thr = 0 (LUg_t) and ln 10 (LUg10_0).
"""
import math, re, sys, os
import pandas as pd

H = os.path.dirname(os.path.abspath(__file__))
ROOT = sys.argv[1]
RES = f"{ROOT}/results"
EXT = f"{ROOT}/ext/forensic-mixture-simulations"
FIX = sys.argv[2] if len(sys.argv) > 2 else f"{ROOT}/results_fixed"
L2F = sys.argv[3] if len(sys.argv) > 3 else f"{RES}/l2t_fixed"
OUT = sys.argv[4] if len(sys.argv) > 4 else H
LN10 = math.log(10)
NAN = math.nan
UTHETAS = ["0", "0.01", "0.03", "0.05", "0.1"]


def rd(path):
    """(log LR, Model 1 ll, Model 2 ll) from a dnamixture output; NaNs if absent."""
    try:
        s = open(path).read()
    except FileNotFoundError:
        return (NAN,) * 3
    f = lambda pat: float(re.search(pat, s).group(1)) if re.search(pat, s) else NAN
    return (f(r"Log likelihood ratio: (\S+)"), f(r"Model 1 .*?log_likelihood = (\S+),"),
            f(r"Model 2 .*?log_likelihood = (\S+),"))


def rd_lambda(path):
    """L_0 pop, L_0 ind, L_S pop, L_S ind from a lambda block; NaNs if absent."""
    try:
        v = [float(x) for x in re.findall(r"log L[12] \([^)]*\):\s+(\S+)", open(path).read())]
    except FileNotFoundError:
        return (NAN,) * 4
    return tuple(v) if len(v) == 4 else (NAN,) * 4


def l5_path(s, rel, model, theta):
    if s == "family" and model == "pop" and theta == "0":
        return f"{RES}/family/likelihoods_models/{rel}.L5.txt"
    if s == "contam_models" and theta == "0":
        return (f"{RES}/contam_models/likelihoods/{rel.replace('__', '/')}"
                f".L5.{'population' if model == 'pop' else 'individual'}.txt")
    if s == "populations":
        m = "population" if model == "pop" else "single_individual"
        return f"{RES}/l5_populations/likelihoods/{rel}.L5.{m}.theta{theta}.txt"
    return f"{RES}/l5/{s}/{rel}.{model}.theta{theta}.txt"


def rel_of(s, fp):
    p = fp[fp.index(f"{s}/likelihoods/") + len(f"{s}/likelihoods/"):]
    p = re.sub(r"\.L1(\.(individual|population))?\.txt$", "", p)
    return p.replace("/", "__")


def prof(n, d):
    """profiled statistic from per-model numerators n=(n_pop,n_ind) and denominators d."""
    if any(math.isnan(x) for x in (*n, *d)):
        return NAN
    return max(n) - max(d)


def gate(lu, ls, thr):
    if math.isnan(lu):
        return NAN
    if lu <= 0:
        return lu
    if math.isnan(ls):
        return NAN
    return lu if ls > thr else 0.0


rel_tab = pd.read_csv(f"{EXT}/metadata/relationships.csv")
relation = dict(zip(rel_tab.suspect, rel_tab.relation))
meta = pd.read_csv(f"{EXT}/metadata/1000g.metadata.tsv", sep="\t")
superpop = dict(zip(meta["Sample name"], meta["Superpopulation code"]))

rows = []
for s in ["contam_models", "family", "error", "ld", "chi", "contam_ancestry", "depth_snps", "populations"]:
    df = pd.read_csv(f"{RES}/{s}/results.tsv", sep="\t", low_memory=False)
    if s == "contam_models":   # long format: one row per test x U model
        key = ["contam_type", "rep", "killer_contribution"]
        w = df.pivot_table(index=key, columns=["test", "model_type"], values="log_likelihood_ratio").reset_index()
        w.columns = ["_".join(c).strip("_") if isinstance(c, tuple) else c for c in w.columns]
        base = df[(df.test == "L1") & (df.model_type == "population")][key + ["filepath"]]
        df = base.merge(w, on=key)
        df["l1_pop"], df["l1_ind"] = df["L1_population"], df["L1_individual"]
    else:
        df = df[df.test == "L1"].copy()
    for _, r in df.iterrows():
        rel = rel_of(s, r["filepath"])
        o = dict(set=s, rel=rel)
        # conditions and truth (as in l5_procedures.py)
        if s == "contam_models":
            o.update(cond1=r.contam_type, cond2=r.killer_contribution, Q="HG00100",
                     truth="present" if r.killer_contribution > 0 else "absent")
        elif s == "family":
            rl = relation.get(r.suspect, "Unrelated")
            o.update(cond1=rl, Q=r.suspect, truth="present" if rl == "Self" else ("unrelated" if rl == "Unrelated" else "relative"))
        elif s == "error":
            o.update(cond1=r.error, Q=r.suspect, truth="present" if r.suspect == "HG00100" else "absent")
        elif s == "ld":
            o.update(cond1=r.vcf_type, cond2=r.window, Q=r.suspect, truth="present" if r.suspect == "HG00100" else "absent")
        elif s == "chi":
            o.update(Q=r.suspect, truth="absent")
        elif s == "contam_ancestry":
            o.update(cond1=r.source, cond2=r.killer_contribution, Q=r.suspect,
                     truth="present" if r.role == "contributor" else "absent")
        elif s == "depth_snps":
            o.update(cond1=f"{r.coverage}x_{r.n_snps}", cond2=r.k, Q=r.suspect,
                     truth="present" if (r.suspect == "HG00100" and r.k > 0) else "absent")
        elif s == "populations":
            o.update(cond1=r.af, cond2=superpop.get(r.suspect, "?"), cond3="pass" if abs(r.z_score) < 2 else "fail",
                     Q=r.suspect, truth="present" if r.suspect == r.killer else "absent")

        # ---- theta 0: L_0, L_S from results_fixed; L_U with corrected numerator
        L0p, L0i, LSp, LSi = rd_lambda(f"{FIX}/{s}/{rel}.lambda.txt")
        _, a1, a2 = rd(l5_path(s, rel, "pop", "0"))
        _, b1, b2 = rd(l5_path(s, rel, "ind", "0"))
        old_p, old_i = r.get("l1_pop", NAN), r.get("l1_ind", NAN)
        dp = L0p - old_p if not math.isnan(old_p) else 0.0
        di = L0i - old_i if not math.isnan(old_i) else 0.0
        n = (a1 + dp, b1 + di)
        o.update(L0_pop_0=L0p, L0_ind_0=L0i, LS_pop_0=LSp, LS_ind_0=LSi,
                 LU_pop_0=n[0] - a2, LU_ind_0=n[1] - b2, dnum_pop_0=dp, dnum_ind_0=di,
                 L0_0=prof(n, (n[0] - L0p, n[1] - L0i)), LS_0=prof(n, (n[0] - LSp, n[1] - LSi)),
                 LU_0=prof(n, (a2, b2)))
        o["LUg_0"] = gate(o["LU_0"], o["LS_0"], 0.0)
        o["LUg10_0"] = gate(o["LU_0"], o["LS_0"], LN10)
        o["L0g_0"] = gate(o["L0_0"], o["LS_0"], 0.0)
        o["minLULS_0"] = min(o["LU_0"], o["LS_0"])

        # ---- theta > 0
        for t in UTHETAS[1:]:
            _, a1, a2 = rd(l5_path(s, rel, "pop", t))
            _, b1, b2 = rd(l5_path(s, rel, "ind", t))
            _, s1p, s2p = rd(f"{L2F}/{s}/{rel}.pop.theta{t}.txt")
            _, s1i, s2i = rd(f"{L2F}/{s}/{rel}.ind.theta{t}.txt")
            nn = [a1, b1]
            for k, x in ((0, s1p), (1, s1i)):          # best numerator found by either run
                if not math.isnan(x):
                    nn[k] = x if math.isnan(nn[k]) else max(nn[k], x)
            dS = (s2p, s2i)
            if s == "populations":                     # theta sweep: lambda block only
                Lp, Li, Sp, Si = rd_lambda(f"{FIX}/theta_sweep/populations.{rel}.theta{t}.lambda.txt")
                if not math.isnan(Sp):
                    dS = (nn[0] - Sp, nn[1] - Si)
                    o[f"L0_{t}"] = prof(nn, (nn[0] - Lp, nn[1] - Li))
            o[f"LU_{t}"] = prof(nn, (a2, b2))
            o[f"LS_{t}"] = prof(nn, dS)
            o[f"LUg_{t}"] = gate(o[f"LU_{t}"], o[f"LS_{t}"], 0.0)
        rows.append(o)
    print(s, len(df), file=sys.stderr, flush=True)

out = pd.DataFrame(rows)
out.to_csv(f"{OUT}/procedures_v7.tsv", sep="\t", index=False)
print("written", len(out), file=sys.stderr)

# ---- coverage and bound report
T = 1.355
print("\nnon-missing values per set:")
cols = [c for c in out.columns if re.match(r"(L0|LS|LU|LUg)_[0-9.]+$", c)]
print(out.groupby("set")[cols].apply(lambda d: d.notna().sum()).T.to_string())
print("\nbound check (excess > 1e-3):")
for m in ("pop", "ind"):
    print(f"  L_S,{m} > L_0,{m}: {(out[f'LS_{m}_0'] > out[f'L0_{m}_0'] + 1e-3).sum()};"
          f"  L_U,{m} > L_0,{m}: {(out[f'LU_{m}_0'] > out[f'L0_{m}_0'] + 1e-3).sum()};"
          f"  L_0,{m} < 0: {(out[f'L0_{m}_0'] < -1e-3).sum()}")
print(f"  profiled L_U > L_0: {(out.LU_0 > out.L0_0 + 1e-3).sum()};  L_S > L_0: {(out.LS_0 > out.L0_0 + 1e-3).sum()}")
print(f"  numerator corrected (|delta| > 1e-3): {((out.dnum_pop_0.abs() > 1e-3) | (out.dnum_ind_0.abs() > 1e-3)).sum()}")
