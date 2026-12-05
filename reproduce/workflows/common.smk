# Shared configuration and helpers for the figure workflows.
#
# Every workflow follows the same three steps:
#   1. helpers/generate_pileup.py (from the pinned clone in ext/) simulates
#      reads at the shortlist panel, in genomic order;
#   2. DNAMIXTURE --mpileup ... --write-json --select-only applies the selection
#      scheme once and materialises the chosen markers;
#   3. every analysis of that dataset runs on the JSON from step 2, so all of
#      them use exactly the same markers.
#
# Paths can be overridden with --config, e.g. --config data=data_small reps=3.

import os

EXT         = config.get("ext", "ext/forensic-mixture-simulations")
DATA        = config.get("data", "data")
OUT         = config.get("out", "results")
DNAMIXTURE  = os.path.abspath(config.get("dnamixture", "../DNAMIXTURE"))
SCRIPTS     = os.path.abspath(config.get("scripts", "scripts"))

PANEL       = f"{DATA}/panel.vcf.gz"            # every biallelic SNV with an AF
SHORTLIST   = f"{DATA}/shortlist.vcf.gz"        # per-window candidates (reads here)
GENOTYPES   = f"{DATA}/genotypes.vcf.gz"        # study-sample genotypes

# The selection scheme. These are the only knobs it has; they are the
# documented defaults of DNAMIXTURE and are passed explicitly for the record.
MIN_MAF     = float(config.get("min_maf", 0.05))
WINDOW      = int(config.get("window", 100_000))
MAF_FIELD   = config.get("maf_field", "EUR_AF")

# Simulation settings shared by most figures (unchanged from the published runs)
COVERAGE    = int(config.get("coverage", 10))
ERROR_RATE  = float(config.get("error_rate", 0.0002))
REPS        = list(range(1, int(config.get("reps", 10)) + 1))

VICTIM      = "HG00110"
KILLER      = "HG00100"
RANDOM_GUY  = "HG00260"

PILEUP      = f"python {{EXT}}/helpers/generate_pileup.py"


def dnamixture_select(pileup, json_out, suspect, victim=VICTIM, panel=None,
                      maf_field=None, window=None, seed=0, genotypes=None):
    """Selection only: write the markers this dataset contributes.

    `genotypes` overrides the genotype VCF, for the pedigree figures where the
    individuals are simulated rather than 1000 Genomes samples.
    """
    panel = panel or SHORTLIST
    gt = genotypes or GENOTYPES
    victim_args = (f"--victim-vcf {gt} --victim {victim}"
                   if victim else "--no-victim")
    return (
        f"{DNAMIXTURE} --mpileup {pileup} --panel {panel} "
        f"--af-field {maf_field or MAF_FIELD} --min-maf {MIN_MAF} "
        f"--window-size {window or WINDOW} --seed {seed} "
        f"--suspect-vcf {gt} --suspect {suspect} {victim_args} "
        f"--write-json {json_out} --select-only -o /dev/null"
    )


# The workflows and the result tables say "individual"; DNAMIXTURE's -c flag
# spells the same model "single_individual".
CONTAM_FLAG = {"individual": "single_individual", "population": "population"}


def dnamixture_run(json_in, out, lr=None, contam=None, extra=""):
    """Analyse an already-selected marker set."""
    args = f"-i {json_in} -o {out}"
    if lr:
        args += f" -l {lr}"
    if contam:
        args += f" -c {CONTAM_FLAG.get(contam, contam)}"
    return f"{DNAMIXTURE} {args} {extra}"


def parse_rule(output, pairs):
    """Body shared by every parse rule: one tsv row per likelihood output.

    `pairs` is a list of (path, metadata dict). Paths and metadata are built
    together by the caller so they cannot drift apart.
    """
    import sys
    sys.path.insert(0, os.path.abspath(EXT))
    from helpers.parse_likelihood import parse_likelihood_file
    import pandas as pd
    # filepath records which likelihood file each row came from; depth_snps.R
    # reads it, and it is the provenance of the row either way.
    rows = [{**meta, "filepath": path, **parse_likelihood_file(path)}
            for path, meta in pairs]
    pd.DataFrame(rows).to_csv(output, sep="\t", index=False)
