#!/bin/bash
# Simulates every marker set of the paper from public data (step 1 of README.md).
#
#   ./run_all.sh --prepare     build inputs (downloads 1000 Genomes Phase 3)
#   ./run_all.sh --small       chr21-22, few replicates: a quick end-to-end check
#   ./run_all.sh               the full run (days of cluster time)
#   PED_SIM=<ped-sim checkout> is needed for the family workflow.
#
# Requires: bcftools, samtools, plink, ped-sim, snakemake, python3 (pandas),
# R (see environment.yml), and git. DNAMIXTURE is built from commit
# DNAMIXTURE_COMMIT of this repository, the version the manuscript's results
# were computed with (later versions changed the output format).
# Simulation tooling is taken from Abigail Ramsoe's pipeline repository,
# pinned to the commit in EXT_COMMIT below; this script does not depend on
# anything else from it.
set -uo pipefail
cd "$(dirname "$0")"

EXT_REPO=https://github.com/GeoGenetics/forensic-mixture-simulations
EXT_COMMIT=${EXT_COMMIT:-644f20ef1c1e3d542d9070ba0874389e58f07c6d}   # the commit the figures were made with
EXT=ext/forensic-mixture-simulations
DNAMIXTURE_COMMIT=940788e                                        # the version the results were computed with
DNAMIXTURE=${DNAMIXTURE:-ext/dnamixture-$DNAMIXTURE_COMMIT/DNAMIXTURE}

MODE=${1:-full}
case "$MODE" in
  --small) CFG="data=data_small out=results_small reps=2 chi_reps=20 ld_markers=500"; CHROMS=21,22 ;;
  --prepare|full|"") CFG="" ; CHROMS=${CHROMS:-} ;;
  *) echo "usage: $0 [--prepare|--small]"; exit 2 ;;
esac

if [ ! -x "$DNAMIXTURE" ] && [ "$DNAMIXTURE" = "ext/dnamixture-$DNAMIXTURE_COMMIT/DNAMIXTURE" ]; then
    echo "== building DNAMIXTURE at commit $DNAMIXTURE_COMMIT"
    mkdir -p "ext/dnamixture-$DNAMIXTURE_COMMIT"
    git -C .. archive "$DNAMIXTURE_COMMIT" | tar -x -C "ext/dnamixture-$DNAMIXTURE_COMMIT" &&
        make -C "ext/dnamixture-$DNAMIXTURE_COMMIT" >/dev/null
fi
[ -x "$DNAMIXTURE" ] || { echo "No DNAMIXTURE binary at $DNAMIXTURE (set DNAMIXTURE=<path> to a build of commit $DNAMIXTURE_COMMIT)"; exit 1; }

if [ ! -d "$EXT" ]; then
    echo "== cloning simulation tooling"
    git clone -q "$EXT_REPO" "$EXT"
    git -C "$EXT" checkout -q "$EXT_COMMIT"
    # contaminant ancestry (contam_ancestry.smk) needs --contam-af-field
    git -C "$EXT" apply "$PWD/patches/generate_pileup_contam_af.patch"
fi
echo "== simulation tooling at $(git -C "$EXT" rev-parse --short HEAD)"

OUTDIR=$(echo "$CFG" | tr ' ' '\n' | sed -n 's/^data=//p'); OUTDIR=${OUTDIR:-data}
if [ "$MODE" = "--prepare" ] || [ ! -f "$OUTDIR/shortlist.vcf.gz" ]; then
    echo "== building inputs into $OUTDIR"
    snakemake -s scripts/build_panel.smk --cores "${CORES:-8}" \
        --config outdir="$OUTDIR" ${CHROMS:+chroms=$CHROMS} --rerun-incomplete || exit 1
    [ "$MODE" = "--prepare" ] && exit 0
fi

status=0
for wf in contam_models chi error populations depth_snps ld family contam_ancestry; do
    echo "== $(date) $wf"
    snakemake -s "workflows/$wf.smk" --cores "${CORES:-8}" \
        --resources mem_mb="${MEM_MB:-120000}" \
        --config ext="$EXT" dnamixture="$DNAMIXTURE" ${PED_SIM:+ped_sim=$PED_SIM} $CFG \
        --rerun-incomplete --keep-going --latency-wait 60 || { echo "== $wf FAILED"; status=1; }
done
echo "== $(date) done (exit $status)"
exit $status
