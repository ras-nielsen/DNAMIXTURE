#!/bin/sh
# Runs DNAMIXTURE on the two example mixtures and compares the output with the
# expected output. Numbers must agree within 0.001 (log likelihoods and log
# likelihood ratios) or 0.01 (fractions f1, f2).
#     sh example/run_test.sh [path to DNAMIXTURE]
BIN=${1:-./DNAMIXTURE}
DIR=$(dirname "$0")
fail=0
for x in contributor noncontributor; do
    "$BIN" -i "$DIR/$x.json" 2>/dev/null > "$DIR/$x.out" || { echo "FAIL $x: DNAMIXTURE did not run"; fail=1; continue; }
    if awk '
        FNR == 1 { file++; k = 0 }
        /^Input:/ { next }
        { n = split($0, t, /[ \t]+/)
          for (i = 1; i <= n; i++) if (t[i] ~ /^-?[0-9]+\.[0-9]+$/) { k++; v[file, k] = t[i] }
          if (file == 1) k1 = k; else k2 = k }
        END {
          if (k1 != k2) exit 1
          for (i = 1; i <= k1; i++) {
            a = v[1, i]; b = v[2, i]; d = a - b; if (d < 0) d = -d
            tol = (a < 1 && a > -1) ? 0.01 : 0.001
            if (d > tol) exit 1
          }
        }' "$DIR/expected_$x.txt" "$DIR/$x.out"
    then echo "ok   $x"; rm -f "$DIR/$x.out"
    else echo "FAIL $x: compare $DIR/$x.out with $DIR/expected_$x.txt"; fail=1
    fi
done
exit $fail
