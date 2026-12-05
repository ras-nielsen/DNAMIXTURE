"""List every DNAMIXTURE analysis behind the manuscript's tables and figures.

usage: python3 make_tasks.py [results_dir] > tasks.txt
One line per analysis: <output file> <DNAMIXTURE arguments>. Run with run_tasks.sh.
Inputs are the marker sets (results/<set>/jsons/**.json) written by the workflows in ../workflows.
L_0, L_S at theta 0 (lambda block, both models for U) and L_U at theta 0 for contam_models and for family
(population model) are written by the workflows themselves and are not listed here except as noted.
"""
import glob, sys

R = sys.argv[1] if len(sys.argv) > 1 else "results"
SETS = ["contam_models", "family", "error", "ld", "chi", "contam_ancestry", "depth_snps", "populations"]
M = {"pop": "population", "ind": "single_individual"}


def jsons(s):
    base = f"{R}/{s}/jsons/"
    for j in sorted(glob.glob(base + "**/*.json", recursive=True)):
        if not j.endswith(".all.json"):
            yield j[len(base):-len(".json")].replace("/", "__"), j


def task(out, args):
    print(out, args)


for s in SETS:
    for rel, j in jsons(s):
        # L_0 and L_S, both models for U, theta 0 (lambda block)
        task(f"results_fixed/{s}/{rel}.lambda.txt", f"-i {j} -c population")
        if s == "populations":
            for t in ["0.01", "0.03", "0.05", "0.1"]:
                task(f"results_fixed/theta_sweep/populations.{rel}.theta{t}.lambda.txt", f"-i {j} -c population -t {t}")
            for t in ["0", "0.01", "0.03", "0.05", "0.1"]:
                for m in M.values():
                    task(f"{R}/l5_populations/likelihoods/{rel}.L5.{m}.theta{t}.txt", f"-i {j} -l L5 -c {m} --no-lambda -t {t}")
        else:
            for t in ["0", "0.01", "0.03", "0.1"]:
                for k, m in M.items():
                    if t == "0" and (s == "contam_models" or (s == "family" and k == "pop")):
                        continue                    # written by the workflow
                    task(f"{R}/l5/{s}/{rel}.{k}.theta{t}.txt", f"-i {j} -l L5 -c {m} --no-lambda -t {t}")
        # L_S at theta > 0
        for t in (["0.01", "0.03", "0.1"] if s == "depth_snps" else ["0.01"]):
            for k, m in M.items():
                task(f"{R}/l2t_fixed/{s}/{rel}.{k}.theta{t}.txt", f"-i {j} -l L2 -c {m} --no-lambda -t {t}")
        # L_P and L_{C_k}, family set
        if s == "family":
            for lr, kk, tag in [("L3", 1, "L3"), ("L4", 1, "L4k1"), ("L4", 2, "L4k2"), ("L4", 3, "L4k3")]:
                for k, m in M.items():
                    task(f"results_fixed/family_models/{rel}.{tag}.{k}.txt", f"-i {j} -l {lr} -k {kk} -c {m} --no-lambda -t 0")
