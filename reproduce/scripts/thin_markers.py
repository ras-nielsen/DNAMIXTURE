"""Keep a seeded random subset of the markers DNAMIXTURE selected.

This is a simulation-design step, not part of the selection scheme: it exists
only so that marker number can be an axis of a figure (Fig 8) or be held fixed
while window size varies (Fig 9). It runs on the JSON that DNAMIXTURE writes
with --write-json; the thinned JSON is then analysed with -i.

Background SNPs (random_positions, used by the population-match test) are
thinned in the same proportion, so the test keeps its calibration.

usage: thin_markers.py --json in.json --out out.json --n 1000 --seed 42
"""
import argparse
import json
import random


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--json", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n", type=int, required=True, help="markers to keep")
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--keep-background", action="store_true",
                    help="keep all background SNPs instead of thinning them")
    args = ap.parse_args()

    d = json.load(open(args.json))
    reads, freqs = d["position_reads"], d["population_freqs"]
    keys = list(reads)
    rng = random.Random(args.seed)

    if len(keys) > args.n:
        keep = set(rng.sample(keys, args.n))
        keys = [k for k in keys if k in keep]   # genomic order preserved
    d["position_reads"] = {k: reads[k] for k in keys}
    d["population_freqs"] = {k: freqs[k] for k in keys if k in freqs}

    bg = d.get("random_positions", {})
    if bg and not args.keep_background and len(reads) > args.n:
        n_bg = max(1, round(len(bg) * args.n / len(reads)))
        if len(bg) > n_bg:
            bk = set(rng.sample(list(bg), n_bg))
            d["random_positions"] = {k: v for k, v in bg.items() if k in bk}

    with open(args.out, "w") as fh:
        json.dump(d, fh)
    print(f"thinned {len(reads)} -> {len(d['position_reads'])} markers, "
          f"{len(bg)} -> {len(d.get('random_positions', {}))} background SNPs")


if __name__ == "__main__":
    main()
