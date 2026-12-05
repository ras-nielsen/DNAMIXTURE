# Figure 9: marker spacing, with and without LD pruning.
#
# Design change (agreed with Rasmus). The published run selected the best SNP
# per window and then kept the first 2,000 windows in chromosome-name order, so
# for windows up to 100 kb every marker came from the start of chromosome 1,
# and the pruned and unpruned arms covered different stretches of it. Window
# size, genomic region and marker density therefore varied together.
#
# Here selection runs genome-wide at each window size and the result is thinned
# to a fixed number of markers chosen at random, so only marker spacing and LD
# pruning vary along the x-axis.
#
# Reads are simulated at every pool site (not the per-window shortlist), because
# window sizes go down to 1 bp. Window sizes stop at 1 Mb: above that the genome
# holds fewer windows than the target marker count.

include: "common.smk"

import zlib

WINDOWS = [1, 5, 10, 50, 100, 500, 1000, 5000, 10000,
           50000, 100000, 500000, 1000000]
VCF_TYPES = ["original", "nold"]       # unpruned pool, LD-pruned pool
SUSPECTS = [KILLER, RANDOM_GUY]
N_MARKERS = int(config.get("ld_markers", 2000))
PRUNE = "50 5 0.2"                      # plink --indep-pairwise, as published

D = f"{OUT}/ld"
POOL = f"{D}/pool"


wildcard_constraints:
    rep = r"\d+",
    window = "|".join(map(str, WINDOWS)),
    vcf_type = "|".join(VCF_TYPES),
    suspect = "|".join(SUSPECTS)


def pileup_seed(wc):
    return zlib.crc32(f"ld.{wc.rep}.{wc.vcf_type}".encode()) & 0x7FFFFFFF


def thin_seed(wc):
    return zlib.crc32(f"ld.{wc.rep}.{wc.vcf_type}.{wc.window}".encode()) & 0x7FFFFFFF


rule all:
    input:
        f"{D}/results.tsv"


# The pool: every panel site the scheme could select, i.e. MAF above the
# threshold. No per-window shortlist here. Taken from the genotype VCF, which
# carries the same sites and frequencies as the panel plus the genotypes that
# read simulation and the LD pruning both need.
rule pool_original:
    input:
        panel = GENOTYPES
    output:
        vcf = f"{POOL}/original.vcf.gz"
    resources:
        mem_mb = 8000
    shell:
        """
        mkdir -p {POOL}
        bcftools view -i 'INFO/{MAF_FIELD} > {MIN_MAF} && INFO/{MAF_FIELD} < 1-{MIN_MAF}' \
            {input.panel} -Ou \
          | bcftools annotate --set-id '%CHROM:%POS' -Oz -o {POOL}/withdup.vcf.gz
        bcftools index -t {POOL}/withdup.vcf.gz

        # A position carrying two records is one multi-allelic site written as
        # two biallelic rows, and each row passes the biallelic filter on its
        # own. The whole position is dropped, not deduplicated: the model has no
        # third allele, read simulation would cover the position twice, and
        # DNAMIXTURE requires strictly increasing positions. Only the full pool
        # needs this - a repeat has to clear the MAF threshold on both rows, so
        # one position in 6.0M qualifies, and the per-window shortlist has none.
        bcftools query -f '%CHROM\\t%POS\\n' {POOL}/withdup.vcf.gz \
          | uniq -d > {POOL}/multiallelic.txt
        echo "dropping $(wc -l < {POOL}/multiallelic.txt) multi-allelic positions"
        bcftools view -T ^{POOL}/multiallelic.txt {POOL}/withdup.vcf.gz \
            -Oz -o {output.vcf}
        bcftools index -t {output.vcf}
        rm -f {POOL}/withdup.vcf.gz {POOL}/withdup.vcf.gz.tbi
        """


rule prune:
    input:
        pool = f"{POOL}/original.vcf.gz"
    output:
        keep = f"{POOL}/prune.in"
    resources:
        mem_mb = 16000
    shell:
        """
        plink --vcf {input.pool} --double-id --allow-extra-chr \
            --indep-pairwise {PRUNE} --out {POOL}/plink
        mv {POOL}/plink.prune.in {output.keep}
        """


rule pool_pruned:
    input:
        pool = f"{POOL}/original.vcf.gz",
        keep = f"{POOL}/prune.in"
    output:
        vcf = f"{POOL}/nold.vcf.gz"
    resources:
        mem_mb = 8000
    shell:
        """
        bcftools view -i 'ID=@{input.keep}' {input.pool} -Oz -o {output.vcf}
        bcftools index -t {output.vcf}
        """


rule generate_pileup:
    input:
        vcf = f"{POOL}/{{vcf_type}}.vcf.gz"
    output:
        pileup = temp(f"{D}/pileups/{{vcf_type}}/rep_{{rep}}.pileup")
    params:
        seed = pileup_seed
    # the full pool is 6.0M sites, 11x the shortlist: measured over 64 GB and
    # extrapolating to ~90 GB, so this is given room rather than fitted
    resources:
        mem_mb = 128000
    shell:
        """
        python {EXT}/helpers/generate_pileup.py --vcf {input.vcf} \
            -k 0.25 -v 0.50 -c 0.25 --killer {KILLER} --victim {VICTIM} \
            --coverage {COVERAGE} --error-rate {ERROR_RATE} \
            --maf-field {MAF_FIELD} --min-maf {MIN_MAF} \
            --seed {params.seed} -o {output.pileup}
        """


rule select_markers:
    input:
        pileup = f"{D}/pileups/{{vcf_type}}/rep_{{rep}}.pileup",
        panel = f"{POOL}/{{vcf_type}}.vcf.gz",
        gt = GENOTYPES,
        binary = DNAMIXTURE
    output:
        json = temp(f"{D}/jsons/{{vcf_type}}/rep_{{rep}}.{{window}}.{{suspect}}.all.json")
    params:
        seed = pileup_seed
    resources:
        mem_mb = 65536
    run:
        shell(dnamixture_select(input.pileup, output.json, wildcards.suspect,
                                panel=input.panel, window=int(wildcards.window),
                                seed=params.seed))


rule thin:
    input:
        json = f"{D}/jsons/{{vcf_type}}/rep_{{rep}}.{{window}}.{{suspect}}.all.json"
    output:
        json = f"{D}/jsons/{{vcf_type}}/rep_{{rep}}.{{window}}.{{suspect}}.json"
    params:
        seed = thin_seed
    # at a 1 bp window every covered site is its own window, so the JSON this
    # reads holds millions of markers, not the 2,000 it writes
    resources:
        mem_mb = 32000
    shell:
        """
        python {SCRIPTS}/thin_markers.py --json {input.json} --out {output.json} \
            --n {N_MARKERS} --seed {params.seed}
        """


rule likelihood:
    input:
        json = f"{D}/jsons/{{vcf_type}}/rep_{{rep}}.{{window}}.{{suspect}}.json",
        binary = DNAMIXTURE
    output:
        f"{D}/likelihoods/{{vcf_type}}/rep_{{rep}}.{{window}}.{{suspect}}.L1.txt"
    resources:
        mem_mb = 2000
    run:
        shell(dnamixture_run(input.json, output[0], lr="L1"))


RESULT_PAIRS = [
    (f"{D}/likelihoods/{v}/rep_{r}.{w}.{s}.L1.txt",
     dict(vcf_type=v, rep=r, window=w, suspect=s, n_markers=N_MARKERS,
          killer=KILLER, victim=VICTIM, coverage=COVERAGE))
    for v in VCF_TYPES for r in REPS for w in WINDOWS for s in SUSPECTS
]


rule combine:
    input:
        [p for p, _ in RESULT_PAIRS]
    output:
        f"{D}/results.tsv"
    run:
        parse_rule(output[0], RESULT_PAIRS)
