# Supplementary Figure 1: null calibration of L1.
#
# The tested individual (HG00260) is absent: the mixture is 50% victim
# (HG00110) and 50% population contamination, 10x, error 0.0002, EUR
# frequencies. Design unchanged from the published run; only SNP selection
# differs. 2 log L1 should follow a 50:50 mixture of chi2_0 and chi2_1.

include: "common.smk"

NREPS = int(config.get("chi_reps", 1000))
CHI_REPS = list(range(1, NREPS + 1))
D = f"{OUT}/chi"


wildcard_constraints:
    rep = r"\d+"


rule all:
    input:
        f"{D}/results.tsv"


rule generate_pileup:
    input:
        vcf = SHORTLIST
    output:
        pileup = temp(f"{D}/pileups/rep_{{rep}}.pileup")
    # read simulation over the 537k-site shortlist peaks at 8.0 GB measured;
    # the 8 GB limit it used to have clipped a quarter of the replicates
    resources:
        mem_mb = 24000
    shell:
        """
        python {EXT}/helpers/generate_pileup.py --vcf {input.vcf} \
            -k 0.0 -v 0.5 -c 0.5 --killer {KILLER} --victim {VICTIM} \
            --coverage {COVERAGE} --error-rate {ERROR_RATE} --maf-field {MAF_FIELD} \
            --min-maf {MIN_MAF} --seed {wildcards.rep} -o {output.pileup}
        """


rule select_markers:
    input:
        pileup = f"{D}/pileups/rep_{{rep}}.pileup",
        panel = SHORTLIST,
        gt = GENOTYPES,
        binary = DNAMIXTURE
    output:
        json = f"{D}/jsons/rep_{{rep}}.json"
    resources:
        mem_mb = 16000
    run:
        shell(dnamixture_select(input.pileup, output.json, RANDOM_GUY,
                                seed=int(wildcards.rep)))


rule likelihood:
    input:
        json = f"{D}/jsons/rep_{{rep}}.json",
        binary = DNAMIXTURE
    output:
        f"{D}/likelihoods/rep_{{rep}}.L1.txt"
    resources:
        mem_mb = 2000
    run:
        shell(dnamixture_run(input.json, output[0], lr="L1",
                             contam="population", extra="--no-lambda"))


RESULT_PAIRS = [
    (f"{D}/likelihoods/rep_{r}.L1.txt",
     dict(rep=r, suspect=RANDOM_GUY, victim=VICTIM, coverage=COVERAGE,
          suspect_contribution=0.0, victim_contribution=0.5,
          population_contamination=0.5, seed=r))
    for r in CHI_REPS
]


rule combine:
    input:
        [p for p, _ in RESULT_PAIRS]
    output:
        f"{D}/results.tsv"
    run:
        parse_rule(output[0], RESULT_PAIRS)
