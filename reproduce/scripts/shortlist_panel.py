"""Keep, per window, the N panel sites closest to allele frequency 0.5.

Reads are simulated only at the shortlist, which makes a genome-wide pool
affordable. The selection scheme is unchanged: DNAMIXTURE still picks the
covered site closest to 0.5 in each window. The shortlist only changes the
answer in a window where every one of its N sites is uncovered while some
site outside it is covered; with N = 20 and >= 1x coverage that is vanishingly
rare, and scripts/validate_shortlist.sh measures it directly.

usage: shortlist_panel.py --panel in.vcf.gz --out out.vcf.gz
                          [--af-field EUR_AF] [--window-size 100000]
                          [--per-window 20] [--min-maf 0.05]
"""
import argparse
import gzip
import subprocess
import sys


def af_of(info, field):
    for item in info.split(";"):
        if item.startswith(field + "="):
            try:
                return float(item[len(field) + 1:].split(",")[0])
            except ValueError:
                return None
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--panel", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--af-field", default="EUR_AF")
    ap.add_argument("--window-size", type=int, default=100_000)
    ap.add_argument("--per-window", type=int, default=20)
    ap.add_argument("--min-maf", type=float, default=0.05)
    args = ap.parse_args()

    opener = gzip.open if args.panel.endswith(".gz") else open
    out = subprocess.Popen(["bgzip", "-c"], stdin=subprocess.PIPE,
                           stdout=open(args.out, "wb"))
    w = out.stdin

    window = []          # (|af-0.5|, order, line) of the current window
    key = None
    kept = total = 0

    def flush():
        # closest to 0.5 wins a place in the window, but the lines are written
        # back in position order so the output stays a sorted, indexable VCF
        nonlocal kept
        for _, line in sorted((o, l) for _, o, l in
                              sorted(window)[:args.per_window]):
            w.write(line)
            kept += 1
        window.clear()

    with opener(args.panel, "rb") as fh:
        for raw in fh:
            if raw.startswith(b"#"):
                w.write(raw)
                continue
            f = raw.split(b"\t", 8)
            if len(f) < 8:
                continue
            af = af_of(f[7].decode(), args.af_field)
            if af is None or not (args.min_maf < af < 1.0 - args.min_maf):
                continue
            total += 1
            k = (f[0], int(f[1]) // args.window_size)
            if k != key:
                flush()
                key = k
            window.append((abs(af - 0.5), len(window), raw))
    flush()
    w.close()
    out.wait()
    subprocess.run(["bcftools", "index", "-t", args.out], check=True)
    print(f"shortlist: kept {kept} of {total} sites with MAF > {args.min_maf} "
          f"({args.per_window} per {args.window_size} bp window)", file=sys.stderr)


if __name__ == "__main__":
    main()
