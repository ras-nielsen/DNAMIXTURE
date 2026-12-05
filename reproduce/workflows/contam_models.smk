# Figures 2 and 5: contamination model mis-specification.
#
# Design unchanged from the published run (paper_scripts/contam_models.smk in
# the pinned clone): suspect HG00100 at 0-50% of the mixture, victim HG00110
# and the unknown component each taking half of the remainder, 10x, 10
# replicates, per-base error 0.0002, EUR frequencies. The unknown component is
# either the general population or one individual (HG00260). Each dataset is
# analysed under both contamination models.
#
# What changed: SNP selection. Reads are simulated at the shortlist panel and
# DNAMIXTURE applies the scheme (MAF > 5%, covered, genotyped, closest to 0.5
# per 100 kb window). The old random 50,000-site draw is gone.

include: "common.smk"

CONTAM_TYPES = ["individual", "population"]
MODEL_TYPES  = ["individual", "population"]
# L5 is the unrelated alternative; it is included here to measure its behaviour
# under mis-specification of the unknown component, which is what this workflow
# varies. The seeds are unchanged, so the L1-L3 columns reproduce the earlier run.
TESTS        = ["L1", "L2", "L3", "L5"]
CONTRIBUTIONS = [0, 1, 5, 10, 20, 30, 40, 50]

D = f"{OUT}/contam_models"


wildcard_constraints:
    c_type   = "|".join(CONTAM_TYPES),
    model    = "|".join(MODEL_TYPES),
    test     = "|".join(TESTS),
    rep      = r"\d+",
    k        = r"\d+"


def pileup_seed(wc):
    # same seeds as the published run, so the mixtures are the same draws
    base = 1_000_000 if wc.c_type == "individual" else 2_000_000
    return base + int(wc.rep) * 1000 + int(wc.k)


rule all:
    input:
        f"{D}/results.tsv"


rule contam_profile:
    output:
        f"{D}/profiles/{{k}}.csv"
    params:
        kp = lambda wc: float(wc.k) / 100,
        op = lambda wc: (1 - float(wc.k) / 100) / 2,
    shell:
        """
        mkdir -p $(dirname {output})
        echo {KILLER},{params.kp} > {output}
        echo {VICTIM},{params.op} >> {output}
        echo {RANDOM_GUY},{params.op} >> {output}
        """


def pileup_inputs(wc):
    d = {"vcf": SHORTLIST}
    if wc.c_type == "individual":
        d["profile"] = f"{D}/profiles/{wc.k}.csv"
    return d


rule generate_pileup:
    input:
        unpack(pileup_inputs)
    output:
        pileup = temp(f"{D}/pileups/{{c_type}}/rep_{{rep}}/{{k}}.pileup")
    params:
        seed = pileup_seed,
        mixture = lambda wc, input: (
            f"--mixture-csv {input.profile}" if wc.c_type == "individual" else
            f"-k {float(wc.k) / 100} -v {(1 - float(wc.k) / 100) / 2} "
            f"-c {(1 - float(wc.k) / 100) / 2} --killer {KILLER} --victim {VICTIM}"),
    resources:
        mem_mb = 8000
    shell:
        """
        python {EXT}/helpers/generate_pileup.py --vcf {input.vcf} {params.mixture} \
            --coverage {COVERAGE} --error-rate {ERROR_RATE} --maf-field {MAF_FIELD} \
            --min-maf {MIN_MAF} --seed {params.seed} -o {output.pileup}
        """


rule select_markers:
    input:
        pileup = f"{D}/pileups/{{c_type}}/rep_{{rep}}/{{k}}.pileup",
        panel = SHORTLIST,
        gt = GENOTYPES,
        binary = DNAMIXTURE
    output:
        json = f"{D}/jsons/{{c_type}}/rep_{{rep}}/{{k}}.json"
    params:
        seed = pileup_seed
    resources:
        mem_mb = 4000
    run:
        shell(dnamixture_select(input.pileup, output.json, KILLER, seed=params.seed))


rule likelihood:
    input:
        json = f"{D}/jsons/{{c_type}}/rep_{{rep}}/{{k}}.json",
        binary = DNAMIXTURE
    output:
        f"{D}/likelihoods/{{c_type}}/rep_{{rep}}/{{k}}.{{test}}.{{model}}.txt"
    resources:
        mem_mb = 2000
    run:
        # L1 under the population model carries the lambda block (as published);
        # the other runs are single tests
        extra = "" if (wildcards.test == "L1" and wildcards.model == "population") else "--no-lambda"
        shell(dnamixture_run(input.json, output[0], lr=wildcards.test,
                             contam=wildcards.model, extra=extra))


# path and metadata built together, so they cannot drift apart
RESULT_PAIRS = [
    (f"{D}/likelihoods/{c}/rep_{r}/{k}.{t}.{m}.txt",
     dict(contam_type=c, rep=r, killer_contribution=k,
          likelihood_test=t, model_type=m, suspect=KILLER, victim=VICTIM))
    for c in CONTAM_TYPES for r in REPS for k in CONTRIBUTIONS
    for t in TESTS for m in MODEL_TYPES
]


rule combine:
    input:
        [p for p, _ in RESULT_PAIRS]
    output:
        f"{D}/results.tsv"
    run:
        parse_rule(output[0], RESULT_PAIRS)
