# Figure 7: robustness to sequencing error.
#
# 25% HG00100, 50% HG00110, 25% population contamination at 10x. The true
# per-base error rate is varied while the reported quality stays Q37, so the
# experiment measures robustness to a mis-stated quality score. Both the true
# contributor and a non-contributor (HG00260) are tested. Design unchanged;
# only SNP selection differs.

include: "common.smk"

ERROR_RATES = [0.31623, 0.1, 0.03162, 0.01, 0.00316, 0.001, 0.000316,
               0.0002, 0.0001, 0]
SUSPECTS = [KILLER, RANDOM_GUY]
D = f"{OUT}/error"


wildcard_constraints:
    rep = r"\d+",
    error = r"[0-9.]+",
    suspect = "|".join(SUSPECTS)


def run_seed(wc):
    return 1000 * int(wc.rep) + ERROR_RATES.index(float(wc.error)) + 1


rule all:
    input:
        f"{D}/results.tsv"


rule generate_pileup:
    input:
        vcf = SHORTLIST
    output:
        pileup = temp(f"{D}/pileups/rep_{{rep}}/{{error}}.pileup")
    params:
        seed = run_seed
    resources:
        mem_mb = 8000
    shell:
        """
        python {EXT}/helpers/generate_pileup.py --vcf {input.vcf} \
            -k 0.25 -v 0.50 -c 0.25 --killer {KILLER} --victim {VICTIM} \
            --coverage {COVERAGE} --error-rate {wildcards.error} \
            --maf-field {MAF_FIELD} --min-maf {MIN_MAF} \
            --seed {params.seed} -o {output.pileup}
        """


rule select_markers:
    input:
        pileup = f"{D}/pileups/rep_{{rep}}/{{error}}.pileup",
        panel = SHORTLIST,
        gt = GENOTYPES,
        binary = DNAMIXTURE
    output:
        json = f"{D}/jsons/rep_{{rep}}/{{suspect}}.{{error}}.json"
    params:
        seed = run_seed
    resources:
        mem_mb = 4000
    run:
        shell(dnamixture_select(input.pileup, output.json, wildcards.suspect,
                                seed=params.seed))


rule likelihood:
    input:
        json = f"{D}/jsons/rep_{{rep}}/{{suspect}}.{{error}}.json",
        binary = DNAMIXTURE
    output:
        f"{D}/likelihoods/rep_{{rep}}/{{suspect}}.{{error}}.L1.txt"
    resources:
        mem_mb = 2000
    run:
        shell(dnamixture_run(input.json, output[0], lr="L1"))


RESULT_PAIRS = [
    (f"{D}/likelihoods/rep_{r}/{s}.{e}.L1.txt",
     dict(rep=r, suspect=s, error=e, victim=VICTIM, killer=KILLER,
          coverage=COVERAGE))
    for r in REPS for s in SUSPECTS for e in ERROR_RATES
]


rule combine:
    input:
        [p for p, _ in RESULT_PAIRS]
    output:
        f"{D}/results.tsv"
    run:
        parse_rule(output[0], RESULT_PAIRS)
