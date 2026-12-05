# Builds every input the figure workflows need, from the public 1000 Genomes
# Phase 3 release (20130502, GRCh37). Run once:
#
#     snakemake -s scripts/build_panel.smk --cores 8
#
# Outputs (in data/):
#   panel.vcf.gz        sites only, biallelic SNVs with a called AF; carries the
#                       INFO fields AF, EUR_AF, AFR_AF, AMR_AF, EAS_AF, SAS_AF.
#                       No minor-allele-frequency filter is applied here: the
#                       MAF threshold belongs to the selection scheme and is
#                       applied by DNAMIXTURE (--min-maf, default 0.05).
#   genotypes.vcf.gz    the same sites, with genotypes for metadata/study_samples.txt
#   gbr_founders.vcf.gz phased GBR samples, the ped-sim founder pool
#   samples.panel       the 1000 Genomes sample/population table
#
# CHROMS can be overridden for a small-scale run:
#     snakemake -s scripts/build_panel.smk --config chroms=21,22 --cores 4

import os

BASE = "http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502"
VCF_NAME = "ALL.chr{chrom}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
PANEL_URL = f"{BASE}/integrated_call_samples_v3.20130502.ALL.panel"

CHROMS = str(config.get("chroms", ",".join(str(c) for c in range(1, 23)))).split(",")
AF_FIELDS = ["AF", "EUR_AF", "AFR_AF", "AMR_AF", "EAS_AF", "SAS_AF"]
OUT = config.get("outdir", "data")


rule all:
    input:
        f"{OUT}/panel.vcf.gz",
        f"{OUT}/shortlist.vcf.gz",
        f"{OUT}/genotypes.vcf.gz",
        f"{OUT}/gbr_founders.vcf.gz",
        f"{OUT}/samples.panel"


# Candidate sites for read simulation: the N sites closest to AF 0.5 in each
# window, among those passing the MAF threshold. Selection itself is unchanged;
# this only bounds how many sites reads have to be simulated at.
#
# Built from the genotype VCF, not the sites-only panel: read simulation needs
# the contributors' genotypes. The two carry the same sites and the same INFO
# allele frequencies, so the shortlist is the same either way.
rule shortlist:
    input:
        f"{OUT}/genotypes.vcf.gz"
    output:
        f"{OUT}/shortlist.vcf.gz"
    params:
        af_field = config.get("maf_field", "EUR_AF"),
        window = config.get("window", 100_000),
        per_window = config.get("per_window", 20),
        min_maf = config.get("min_maf", 0.05),
    resources:
        mem_mb = 8000
    shell:
        """
        python scripts/shortlist_panel.py --panel {input} --out {output} \
            --af-field {params.af_field} --window-size {params.window} \
            --per-window {params.per_window} --min-maf {params.min_maf}
        """


rule sample_table:
    output:
        f"{OUT}/samples.panel"
    shell:
        "curl -sL --retry 5 -o {output} {PANEL_URL}"


rule gbr_list:
    input:
        f"{OUT}/samples.panel"
    output:
        f"{OUT}/gbr_samples.txt"
    shell:
        "awk 'NR > 1 && $2 == \"GBR\" {{print $1}}' {input} | sort > {output}"


rule download:
    output:
        temp(f"{OUT}/raw_chr{{chrom}}.vcf.gz")
    resources:
        mem_mb = 2000
    shell:
        "curl -sL --retry 5 -o {output} {BASE}/" + VCF_NAME.replace("{chrom}", "{wildcards.chrom}")


# Biallelic SNVs with a called AF. Everything else (indels, multi-allelic sites,
# sites without frequencies) is dropped here, so the panel contains only sites
# the selection scheme could ever use.
# -m2 -M2 is a per-record test, so a multi-allelic site written as two
# biallelic rows passes it twice and the position ends up in the panel twice.
# The positions are listed here and excluded from all three extractions below:
# the model has no third allele, read simulation would cover such a position
# twice, and DNAMIXTURE requires strictly increasing positions.
rule multiallelic_chrom:
    input:
        f"{OUT}/raw_chr{{chrom}}.vcf.gz"
    output:
        temp(f"{OUT}/multiallelic_chr{{chrom}}.txt")
    resources:
        mem_mb = 4000
    shell:
        """
        bcftools view -m2 -M2 -v snps -G {input} -Ou \
          | bcftools query -f '%CHROM\\t%POS\\n' | uniq -d > {output}
        """


rule sites_chrom:
    input:
        vcf = f"{OUT}/raw_chr{{chrom}}.vcf.gz",
        multi = f"{OUT}/multiallelic_chr{{chrom}}.txt"
    output:
        temp(f"{OUT}/sites_chr{{chrom}}.vcf.gz")
    params:
        keep = ",".join("INFO/" + f for f in AF_FIELDS)
    resources:
        mem_mb = 4000
    shell:
        """
        bcftools view -m2 -M2 -v snps -G -i 'INFO/AF != "."' \
            -T ^{input.multi} {input.vcf} -Ou \
          | bcftools annotate -x '^{params.keep}' -Oz -o {output}
        """


rule genotypes_chrom:
    input:
        vcf = f"{OUT}/raw_chr{{chrom}}.vcf.gz",
        samples = "metadata/study_samples.txt",
        multi = f"{OUT}/multiallelic_chr{{chrom}}.txt"
    output:
        temp(f"{OUT}/gt_chr{{chrom}}.vcf.gz")
    resources:
        mem_mb = 4000
    shell:
        """
        bcftools view -m2 -M2 -v snps -S {input.samples} --force-samples \
            -i 'INFO/AF != "."' -T ^{input.multi} {input.vcf} -Oz -o {output}
        """


rule gbr_chrom:
    input:
        vcf = f"{OUT}/raw_chr{{chrom}}.vcf.gz",
        samples = f"{OUT}/gbr_samples.txt",
        multi = f"{OUT}/multiallelic_chr{{chrom}}.txt"
    output:
        temp(f"{OUT}/gbr_chr{{chrom}}.vcf.gz")
    resources:
        mem_mb = 4000
    shell:
        """
        bcftools view -m2 -M2 -v snps -S {input.samples} \
            -i 'INFO/EUR_AF >= 0.01' -T ^{input.multi} {input.vcf} \
            -Oz -o {output}
        """


def concat(wildcards, prefix):
    return [f"{OUT}/{prefix}_chr{c}.vcf.gz" for c in CHROMS]


rule concat_panel:
    input:
        lambda wc: concat(wc, "sites")
    output:
        f"{OUT}/panel.vcf.gz"
    resources:
        mem_mb = 4000
    shell:
        "bcftools concat {input} -Oz -o {output} && bcftools index -t {output}"


rule concat_genotypes:
    input:
        lambda wc: concat(wc, "gt")
    output:
        f"{OUT}/genotypes.vcf.gz"
    resources:
        mem_mb = 4000
    shell:
        "bcftools concat {input} -Oz -o {output} && bcftools index -t {output}"


rule concat_gbr:
    input:
        lambda wc: concat(wc, "gbr")
    output:
        f"{OUT}/gbr_founders.vcf.gz"
    resources:
        mem_mb = 4000
    shell:
        "bcftools concat {input} -Oz -o {output} && bcftools index -t {output}"
