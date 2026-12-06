#!/bin/bash
# Run lines <first>..<last> of a task file from make_tasks.py (line: <output> <DNAMIXTURE arguments>).
# Existing outputs are skipped; each output is written to a temporary file and renamed on success.
# usage: run_tasks.sh <taskfile> <first> <last>    (from the reproduce/ directory)
# DNAMIXTURE binary: $DNAMIXTURE (default: the build of commit 940788e made by run_all.sh)
BIN=${DNAMIXTURE:-ext/dnamixture-940788e/DNAMIXTURE}
sed -n "${2},${3}p" "$1" | while read -r out args; do
    [ -s "$out" ] && continue
    mkdir -p "$(dirname "$out")"
    if $BIN $args > "$out.tmp.$$" 2>/dev/null; then mv "$out.tmp.$$" "$out"
    else echo "FAILED $out" >&2; rm -f "$out.tmp.$$"; fi
done
