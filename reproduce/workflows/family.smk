# Figures 3 and 4, and Supplementary Figure 2: relatives of the true contributor.
#
# A six-generation pedigree is simulated with ped-sim from GBR founders, giving
# 34 candidates from the true contributor out to second cousins twice removed,
# plus unrelated individuals. The victim comes from a separate two-founder
# pedigree so that it shares no founders with the family. One mixture (25%
# family1_g4-b3-i1, 50% victim, 25% population contamination, 10x, error
# 0.0002) is analysed with every candidate as the tested suspect.
#
# Fig 3 is L1 and Lambda per relationship; Fig 4 (and SI 2) compare L1-L4.
# Design unchanged from the published run; only SNP selection differs.
#
# ped-sim is not on PATH by default: pass --config ped_sim=/path/to/ped-sim
# (a checkout containing the ped-sim binary and interfere/nu_p_campbell.tsv).

include: "common.smk"

PED_SIM = config.get("ped_sim", "ped-sim")
# ped-sim requires the VCF to contain every chromosome of the genetic map, in
# order, so a chromosome-subset run needs the matching subset of the map.
SIMMAP  = config.get("simmap", f"{EXT}/metadata/refined_mf.simmap")
# the crossover-interference file must list the same chromosomes, in the same
# order, as the genetic map
INTF    = config.get("intf", f"{PED_SIM}/interfere/nu_p_campbell.tsv")
PEDSIM_SEED = 42
FAM_VICTIM = "victims1_g2-b1-i1"
FAM_KILLER = "family1_g4-b3-i1"
SEED = 4242
# L5 is the comparison against an unrelated alternative contributor that
# Reviewer 1 asked for; it is the k -> infinity limit of the L4 series
TESTS = ["L1", "L2", "L3", "L5"]
COUSIN_K = [1, 2, 3]

D = f"{OUT}/family"
SIM = f"{D}/sim"


wildcard_constraints:
    suspect = r"[A-Za-z0-9_.-]+",
    test = "|".join(TESTS),
    k = r"\d+"


rule all:
    input:
        f"{D}/results.tsv",
        f"{D}/results_models.tsv"


# --- pedigree simulation ----------------------------------------------------

rule killer_family:
    input:
        simmap = SIMMAP,
        pedigree = f"{EXT}/metadata/family.def",
        vcf = f"{DATA}/gbr_founders.vcf.gz"
    output:
        vcf = f"{SIM}/simulated_family.vcf.gz",
        ids = f"{SIM}/simulated_family.ids"
    resources:
        mem_mb = 16000
    shell:
        """
        mkdir -p {SIM}
        {PED_SIM}/ped-sim -d {input.pedigree} -m {input.simmap} -o {SIM}/simulated_family \
            --intf {INTF} -i {input.vcf} --dry_run
        {PED_SIM}/ped-sim -d {input.pedigree} -m {input.simmap} -o {SIM}/simulated_family \
            --intf {INTF} -i {input.vcf} \
            --founder_ids --nogz --seed {PEDSIM_SEED} --err_rate 0 --miss_rate 0
        bgzip -f {SIM}/simulated_family.vcf
        bcftools index -t -f {output.vcf}
        bcftools query -l {output.vcf} | grep family > {output.ids}
        """


# the victim must not share founders with the family
rule victim_founders:
    input:
        fam = f"{SIM}/simulated_family.ids",
        vcf = f"{DATA}/gbr_founders.vcf.gz"
    output:
        vcf = f"{SIM}/victim_founders.vcf.gz"
    resources:
        mem_mb = 8000
    shell:
        """
        bcftools query -l {input.vcf} > {SIM}/gbr_all.txt
        grep -o -f <(sed 's/.*/&/' {input.fam}) {SIM}/gbr_all.txt 2>/dev/null | sort -u > {SIM}/used.txt || true
        grep -v -x -f {SIM}/used.txt {SIM}/gbr_all.txt > {SIM}/victim_pool.txt || cp {SIM}/gbr_all.txt {SIM}/victim_pool.txt
        bcftools view -S {SIM}/victim_pool.txt {input.vcf} -Oz -o {output.vcf}
        bcftools index -t -f {output.vcf}
        """


rule victim_family:
    input:
        simmap = SIMMAP,
        pedigree = f"{EXT}/metadata/victims.def",
        vcf = f"{SIM}/victim_founders.vcf.gz"
    output:
        vcf = f"{SIM}/simulated_victims.vcf.gz"
    resources:
        mem_mb = 16000
    shell:
        """
        {PED_SIM}/ped-sim -d {input.pedigree} -m {input.simmap} -o {SIM}/simulated_victims \
            --intf {INTF} -i {input.vcf} --dry_run
        {PED_SIM}/ped-sim -d {input.pedigree} -m {input.simmap} -o {SIM}/simulated_victims \
            --intf {INTF} -i {input.vcf} \
            --founder_ids --nogz --seed {PEDSIM_SEED} --err_rate 0 --miss_rate 0
        bgzip -f {SIM}/simulated_victims.vcf
        bcftools index -t -f {output.vcf}
        """


rule merge_sim:
    input:
        fam = f"{SIM}/simulated_family.vcf.gz",
        vic = f"{SIM}/simulated_victims.vcf.gz"
    output:
        vcf = f"{SIM}/simulated_merged.vcf.gz"
    resources:
        mem_mb = 16000
    shell:
        """
        bcftools merge {input.fam} {input.vic} -Oz -o {output.vcf}
        bcftools index -t -f {output.vcf}
        """


# Reads are simulated at the shortlist positions, carrying the simulated
# genotypes; allele frequencies come from the panel as everywhere else.
rule sim_at_shortlist:
    input:
        merged = f"{SIM}/simulated_merged.vcf.gz",
        shortlist = SHORTLIST,
        panel = PANEL
    output:
        vcf = f"{SIM}/merged_shortlist.vcf.gz"
    resources:
        mem_mb = 8000
    shell:
        """
        bcftools query -f '%CHROM\\t%POS\\n' {input.shortlist} > {SIM}/shortlist_pos.txt
        bcftools view -R {SIM}/shortlist_pos.txt {input.merged} -Oz -o {SIM}/sub.vcf.gz
        bcftools index -t -f {SIM}/sub.vcf.gz
        bcftools annotate -a {input.panel} \
            -c 'INFO/AF,INFO/EUR_AF,INFO/AFR_AF,INFO/AMR_AF,INFO/EAS_AF,INFO/SAS_AF' \
            {SIM}/sub.vcf.gz -Oz -o {output.vcf}
        rm -f {SIM}/sub.vcf.gz {SIM}/sub.vcf.gz.tbi
        bcftools index -t -f {output.vcf}
        """


# --- mixture and analysis ---------------------------------------------------

rule generate_pileup:
    input:
        vcf = f"{SIM}/merged_shortlist.vcf.gz"
    output:
        pileup = temp(f"{D}/mixture.pileup")
    resources:
        mem_mb = 8000
    shell:
        """
        python {EXT}/helpers/generate_pileup.py --vcf {input.vcf} \
            -k 0.25 -v 0.50 -c 0.25 --killer {FAM_KILLER} --victim {FAM_VICTIM} \
            --coverage {COVERAGE} --error-rate {ERROR_RATE} --maf-field {MAF_FIELD} \
            --min-maf {MIN_MAF} --seed {SEED} -o {output.pileup}
        """


rule select_markers:
    input:
        pileup = f"{D}/mixture.pileup",
        panel = SHORTLIST,
        gt = f"{SIM}/simulated_merged.vcf.gz",
        binary = DNAMIXTURE
    output:
        json = f"{D}/jsons/{{suspect}}.json"
    resources:
        mem_mb = 4000
    run:
        shell(dnamixture_select(input.pileup, output.json, wildcards.suspect,
                                victim=FAM_VICTIM, genotypes=input.gt, seed=SEED))


rule likelihood_l1:
    input:
        json = f"{D}/jsons/{{suspect}}.json",
        binary = DNAMIXTURE
    output:
        f"{D}/likelihoods/{{suspect}}.L1.txt"
    resources:
        mem_mb = 2000
    run:
        shell(dnamixture_run(input.json, output[0], lr="L1"))


rule likelihood_test:
    input:
        json = f"{D}/jsons/{{suspect}}.json",
        binary = DNAMIXTURE
    output:
        f"{D}/likelihoods_models/{{suspect}}.{{test}}.txt"
    resources:
        mem_mb = 2000
    run:
        shell(dnamixture_run(input.json, output[0], lr=wildcards.test,
                             extra="--no-lambda"))


rule likelihood_cousin:
    input:
        json = f"{D}/jsons/{{suspect}}.json",
        binary = DNAMIXTURE
    output:
        f"{D}/likelihoods_models/{{suspect}}.L4k{{k}}.txt"
    resources:
        mem_mb = 2000
    run:
        shell(dnamixture_run(input.json, output[0], lr="L4",
                             extra=f"-k {wildcards.k} --no-lambda"))


# The candidate list is produced by the pedigree simulation, so it is only
# known once that has run; checkpoint lets the DAG be completed afterwards.
checkpoint candidates:
    input:
        f"{SIM}/simulated_family.ids"
    output:
        f"{D}/candidates.txt"
    shell:
        "cp {input} {output}"


def candidate_list(wildcards):
    with open(checkpoints.candidates.get().output[0]) as fh:
        return [l.strip() for l in fh if l.strip()]


rule combine:
    input:
        lambda wc: [f"{D}/likelihoods/{s}.L1.txt" for s in candidate_list(wc)]
    output:
        f"{D}/results.tsv"
    run:
        pairs = [(f"{D}/likelihoods/{s}.L1.txt",
                  dict(suspect=s, killer=FAM_KILLER, victim=FAM_VICTIM,
                       likelihood_test="L1", seed=SEED))
                 for s in candidate_list(None)]
        parse_rule(output[0], pairs)


rule combine_models:
    input:
        lambda wc: ([f"{D}/likelihoods_models/{s}.{t}.txt"
                     for s in candidate_list(wc) for t in TESTS] +
                    [f"{D}/likelihoods_models/{s}.L4k{k}.txt"
                     for s in candidate_list(wc) for k in COUSIN_K])
    output:
        f"{D}/results_models.tsv"
    run:
        cands = candidate_list(None)
        pairs = ([(f"{D}/likelihoods_models/{s}.{t}.txt",
                   dict(suspect=s, model=t, k="", killer=FAM_KILLER, victim=FAM_VICTIM))
                  for s in cands for t in TESTS] +
                 [(f"{D}/likelihoods_models/{s}.L4k{k}.txt",
                   dict(suspect=s, model="L4", k=k, killer=FAM_KILLER, victim=FAM_VICTIM))
                  for s in cands for k in COUSIN_K])
        parse_rule(output[0], pairs)
