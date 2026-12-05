# Supplementary Figure 11: ancestry of the unknown component.
#
# The population-contamination design of contam_models.smk (Figure 2), changing only the allele
# frequencies the unknown component is drawn from: AFR, EAS, AMR or SAS, with
# EUR as the matched control. SNP filtering, selection and analysis stay on EUR
# frequencies throughout, so the EUR arm reproduces the contam_models data
# exactly and the others differ only in the contaminant's alleles.
#
# Each mixture is analysed with the true contributor and with a non-contributor
# (HG00260) as the tested suspect.

include: "common.smk"

SOURCES = {
    "pop_EUR": "EUR_AF",
    "pop_AFR": "AFR_AF",
    "pop_EAS": "EAS_AF",
    "pop_AMR": "AMR_AF",
    "pop_SAS": "SAS_AF",
}
CONTRIBUTIONS = [0, 1, 5, 10, 20, 30, 40, 50]
SUSPECTS = [KILLER, RANDOM_GUY]

D = f"{OUT}/contam_ancestry"


wildcard_constraints:
    src = "|".join(SOURCES),
    rep = r"\d+",
    k = r"\d+",
    suspect = "|".join(SUSPECTS)


def pileup_seed(wc):
    # the population-contamination seeds of contam_models, so the EUR arm is
    # the same draw as Figure 2
    return 2_000_000 + int(wc.rep) * 1000 + int(wc.k)


rule all:
    input:
        f"{D}/results.tsv"


rule generate_pileup:
    input:
        vcf = SHORTLIST
    output:
        pileup = temp(f"{D}/pileups/{{src}}/rep_{{rep}}/{{k}}.pileup")
    params:
        seed = pileup_seed,
        contam_af = lambda wc: SOURCES[wc.src],
        kp = lambda wc: float(wc.k) / 100,
        op = lambda wc: (1 - float(wc.k) / 100) / 2,
    resources:
        mem_mb = 8000
    shell:
        """
        python {EXT}/helpers/generate_pileup.py --vcf {input.vcf} \
            -k {params.kp} -v {params.op} -c {params.op} \
            --killer {KILLER} --victim {VICTIM} \
            --coverage {COVERAGE} --error-rate {ERROR_RATE} \
            --maf-field {MAF_FIELD} --min-maf {MIN_MAF} \
            --contam-af-field {params.contam_af} \
            --seed {params.seed} -o {output.pileup}
        """


rule select_markers:
    input:
        pileup = f"{D}/pileups/{{src}}/rep_{{rep}}/{{k}}.pileup",
        panel = SHORTLIST,
        gt = GENOTYPES,
        binary = DNAMIXTURE
    output:
        json = f"{D}/jsons/{{src}}/rep_{{rep}}/{{suspect}}.{{k}}.json"
    params:
        seed = pileup_seed
    resources:
        mem_mb = 4000
    run:
        shell(dnamixture_select(input.pileup, output.json, wildcards.suspect,
                                seed=params.seed))


rule likelihood:
    input:
        json = f"{D}/jsons/{{src}}/rep_{{rep}}/{{suspect}}.{{k}}.json",
        binary = DNAMIXTURE
    output:
        f"{D}/likelihoods/{{src}}/rep_{{rep}}/{{suspect}}.{{k}}.L1.txt"
    resources:
        mem_mb = 2000
    run:
        shell(dnamixture_run(input.json, output[0], lr="L1"))


RESULT_PAIRS = [
    (f"{D}/likelihoods/{src}/rep_{r}/{s}.{k}.L1.txt",
     dict(source=src, contam_af_field=SOURCES[src], rep=r, killer_contribution=k,
          suspect=s, contaminant="population", killer=KILLER, victim=VICTIM,
          role=("contributor" if s == KILLER and k > 0 else "noncontributor")))
    for src in SOURCES for r in REPS for k in CONTRIBUTIONS for s in SUSPECTS
]


rule combine:
    input:
        [p for p, _ in RESULT_PAIRS]
    output:
        f"{D}/results.tsv"
    run:
        parse_rule(output[0], RESULT_PAIRS)
