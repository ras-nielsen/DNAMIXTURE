# Figure 8 and Supplementary Figures 4-5: depth and marker number.
#
# Mixtures of HG00100 (0-90%), HG00110 fixed at 10% and population
# contamination, over seven mean depths, 10 replicates, error 0.0002, EUR
# frequencies. Both HG00100 and HG00260 are tested. Design unchanged.
#
# Marker number used to be set by simulating reads at only N sites. That is
# incompatible with the new scheme, which selects one marker per window from
# whatever is covered. Here reads are simulated once per (depth, mixture,
# replicate); selection runs once; and scripts/thin_markers.py then takes a
# seeded random subset of the selected markers for each point on the
# marker-number axis. One pileup now serves all five marker numbers.

include: "common.smk"

import zlib

MARKER_COUNTS = [100, 1000, 5000, 10000, 25000]
COVERAGES = [1, 2, 5, 10, 20, 50, 100]
SUSPECTS = [KILLER, RANDOM_GUY]
STEP = 0.05

# victim fixed at 10%; suspect and contamination split the rest on a 0.05 grid
TRIPLES = []
for i in range(19):
    k = round(i * STEP, 2)
    c = round(1.0 - 0.1 - k, 2)
    if c >= 0:
        TRIPLES.append(f"{k}_0.1_{c}")

D = f"{OUT}/depth_snps"


wildcard_constraints:
    cov = "|".join(map(str, COVERAGES)),
    snp = "|".join(map(str, MARKER_COUNTS)),
    rep = r"\d+",
    suspect = "|".join(SUSPECTS),
    triple = r"\d+(\.\d+)?_\d+(\.\d+)?_\d+(\.\d+)?"


def pileup_seed(wc):
    # marker number no longer affects the reads, so it is not in this seed
    return zlib.crc32(f"{wc.rep}.{wc.cov}.{wc.triple}".encode()) & 0x7FFFFFFF


def thin_seed(wc):
    return zlib.crc32(f"{wc.rep}.{wc.cov}.{wc.snp}.{wc.triple}".encode()) & 0x7FFFFFFF


rule all:
    input:
        f"{D}/results.tsv"


rule generate_pileup:
    input:
        vcf = SHORTLIST
    output:
        pileup = temp(f"{D}/pileups/rep_{{rep}}.{{cov}}.{{triple}}.pileup")
    params:
        seed = pileup_seed,
        k = lambda wc: wc.triple.split("_")[0],
        v = lambda wc: wc.triple.split("_")[1],
        c = lambda wc: wc.triple.split("_")[2],
    # same 8.0 GB peak as chi, and the deeper coverages ran over the old 8 GB
    resources:
        mem_mb = 24000
    shell:
        """
        python {EXT}/helpers/generate_pileup.py --vcf {input.vcf} \
            -k {params.k} -v {params.v} -c {params.c} \
            --killer {KILLER} --victim {VICTIM} \
            --coverage {wildcards.cov} --error-rate {ERROR_RATE} \
            --maf-field {MAF_FIELD} --min-maf {MIN_MAF} \
            --seed {params.seed} -o {output.pileup}
        """


rule select_markers:
    input:
        pileup = f"{D}/pileups/rep_{{rep}}.{{cov}}.{{triple}}.pileup",
        panel = SHORTLIST,
        gt = GENOTYPES,
        binary = DNAMIXTURE
    output:
        json = temp(f"{D}/jsons/rep_{{rep}}.{{cov}}.{{triple}}.{{suspect}}.all.json")
    params:
        seed = pileup_seed
    resources:
        mem_mb = 16000
    run:
        shell(dnamixture_select(input.pileup, output.json, wildcards.suspect,
                                seed=params.seed))


rule thin:
    input:
        json = f"{D}/jsons/rep_{{rep}}.{{cov}}.{{triple}}.{{suspect}}.all.json"
    output:
        json = f"{D}/jsons/rep_{{rep}}.{{cov}}.{{snp}}.{{triple}}.{{suspect}}.json"
    params:
        seed = thin_seed
    resources:
        mem_mb = 4000
    shell:
        """
        python {SCRIPTS}/thin_markers.py --json {input.json} --out {output.json} \
            --n {wildcards.snp} --seed {params.seed}
        """


rule likelihood:
    input:
        json = f"{D}/jsons/rep_{{rep}}.{{cov}}.{{snp}}.{{triple}}.{{suspect}}.json",
        binary = DNAMIXTURE
    output:
        f"{D}/likelihoods/rep_{{rep}}.{{cov}}.{{snp}}.{{triple}}.{{suspect}}.L1.txt"
    resources:
        mem_mb = 2000
    run:
        shell(dnamixture_run(input.json, output[0], lr="L1"))


RESULT_PAIRS = [
    (f"{D}/likelihoods/rep_{r}.{cov}.{n}.{t}.{s}.L1.txt",
     dict(rep=r, coverage=cov, n_snps=n, suspect=s, triple=t,
          k=float(t.split("_")[0]), v=float(t.split("_")[1]),
          c=float(t.split("_")[2]), killer=KILLER, victim=VICTIM))
    for r in REPS for cov in COVERAGES for n in MARKER_COUNTS
    for t in TRIPLES for s in SUSPECTS
]


rule combine:
    input:
        [p for p, _ in RESULT_PAIRS]
    output:
        f"{D}/results.tsv"
    run:
        parse_rule(output[0], RESULT_PAIRS)
