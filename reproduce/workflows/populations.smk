# Figure 6 and Supplementary Figure 3: ancestry mismatch between the suspect
# and the allele-frequency panel.
#
# One mixture: 25% NA18561 (CHB), 50% HG00110 (GBR), 25% population
# contamination, 10x, error 0.0002, simulated with EUR frequencies. Forty-two
# candidates from 14 populations are each tested against five frequency panels
# (global and the four superpopulations). Design unchanged; only SNP selection
# differs. Selection uses the same frequency field as the analysis, so each
# panel selects its own markers, as in the published run.

include: "common.smk"

import csv

POP_KILLER = "NA18561"
AF_FIELDS = ["AF", "EAS_AF", "AMR_AF", "AFR_AF", "EUR_AF"]
TESTS = ["L1", "L2", "L3"]
SEED = 42

with open("metadata/1000g_sampled_metadata.tsv") as fh:
    POP_SUSPECTS = [r["Sample_name"] for r in csv.DictReader(fh, delimiter="\t")]

D = f"{OUT}/populations"


wildcard_constraints:
    af = "|".join(AF_FIELDS),
    suspect = "|".join(POP_SUSPECTS),
    test = "|".join(TESTS)


rule all:
    input:
        f"{D}/results.tsv"


rule generate_pileup:
    input:
        vcf = SHORTLIST
    output:
        pileup = temp(f"{D}/pileup.pileup")
    resources:
        mem_mb = 8000
    shell:
        """
        python {EXT}/helpers/generate_pileup.py --vcf {input.vcf} \
            -k 0.25 -v 0.50 -c 0.25 --killer {POP_KILLER} --victim {VICTIM} \
            --coverage {COVERAGE} --error-rate {ERROR_RATE} --maf-field {MAF_FIELD} \
            --min-maf {MIN_MAF} --seed {SEED} -o {output.pileup}
        """


rule select_markers:
    input:
        pileup = f"{D}/pileup.pileup",
        panel = SHORTLIST,
        gt = GENOTYPES,
        binary = DNAMIXTURE
    output:
        json = f"{D}/jsons/{{af}}.{{suspect}}.json"
    resources:
        mem_mb = 4000
    run:
        shell(dnamixture_select(input.pileup, output.json, wildcards.suspect,
                                maf_field=wildcards.af, seed=SEED))


rule likelihood:
    input:
        json = f"{D}/jsons/{{af}}.{{suspect}}.json",
        binary = DNAMIXTURE
    output:
        f"{D}/likelihoods/{{af}}.{{suspect}}.{{test}}.txt"
    resources:
        mem_mb = 2000
    run:
        extra = "" if wildcards.test == "L1" else "--no-lambda"
        shell(dnamixture_run(input.json, output[0], lr=wildcards.test, extra=extra))


RESULT_PAIRS = [
    (f"{D}/likelihoods/{a}.{s}.{t}.txt",
     dict(af=a, suspect=s, victim=VICTIM, killer=POP_KILLER,
          likelihood_test=t, seed=SEED))
    for a in AF_FIELDS for s in POP_SUSPECTS for t in TESTS
]


rule combine:
    input:
        [p for p, _ in RESULT_PAIRS]
    output:
        f"{D}/results.tsv"
    run:
        parse_rule(output[0], RESULT_PAIRS)
