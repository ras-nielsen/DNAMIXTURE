# DNAMIXTURE

Likelihood ratios for whether a queried individual, Q, contributed DNA to a mixture, from shotgun sequencing reads at SNPs. The mixture may also contain DNA from a known contributor, K, whose genotype is available, and DNA from unknown contributors, U. The methods are described in Nielsen et al., *Forensic likelihood ratios for shotgun sequencing data from DNA mixtures* (see Citation).

Website with a short guide: https://ras-nielsen.github.io/DNAMIXTURE/

## Quick start

```bash
make                                   # build DNAMIXTURE
make test                              # run the two examples and check the output
./DNAMIXTURE -i example/contributor.json
```

The examples are simulated mixtures of 1000 Genomes genomes (chromosomes 21 and 22, 663 SNPs, mean depth 10×). Each contains 25% DNA from HG00100, 50% from K (HG00110) and 25% unknown DNA sampled from European allele frequencies. In `example/contributor.json`, Q is HG00100, who contributed DNA. In `example/noncontributor.json`, Q is HG00260, who did not. Each example runs in about 5 seconds.

## What the program computes

DNAMIXTURE compares the hypothesis that Q contributed DNA with alternatives in which Q contributed no DNA:

| Likelihood ratio | Alternative to a contribution from Q | `-l` |
|---|---|---|
| L<sub>U</sub> | an individual unrelated to Q contributed instead | `LU` |
| L<sub>S</sub> | a sibling of Q contributed instead | `LS` |
| L<sub>0</sub> | no other individual contributed in place of Q | `L0` |
| L<sub>P</sub> | a parent or child of Q contributed instead | `LP` |
| L<sub>C<sub>k</sub></sub> | a k-th cousin of Q contributed instead (`-k`) | `LC` |

Under every hypothesis the mixture has at most three components:
- Q or the alternative contributor, with fraction f1;
- K, with fraction f2;
- U, with the remaining fraction 1 − f1 − f2.

Without a known contributor (`--no-k`), f2 is fixed at 0. Without unknown DNA (`--no-contamination`), the fraction from U is fixed at 0, so f2 = 1 − f1 (and f1 = 1 with `--no-k`; L<sub>0</sub> is then undefined). The fractions are estimated by maximum likelihood separately under each hypothesis.

U is modeled in two ways:
- as a population component, in which reads from U are drawn independently from the population allele frequencies, representing many contributors;
- as DNA from a single unknown individual.

By default each likelihood ratio is profiled over the two models: the model for U is chosen separately in the numerator and the denominator:

log L<sub>X</sub> = max over models of log likelihood (Q contributed) − max over models of log likelihood (X contributed).

`-u population` or `-u individual` uses one model instead.

### Recommended use

Without `-l`, the program reports L<sub>U</sub> and L<sub>S</sub>, the two likelihood ratios recommended in the manuscript:
- **L<sub>U</sub>** is the usual forensic comparison of Q with an unrelated individual.
- **L<sub>S</sub>** asks whether the data favor Q over a sibling of Q.

## Output

Output of `./DNAMIXTURE -i example/contributor.json`:

```
DNAMIXTURE 1.1: likelihood ratios for a contribution of DNA from Q
Input: example/contributor.json (663 SNPs, 6624 reads); K present; theta = 0

Natural-log likelihood ratios, each profiled over the model for U:
  log L_U  (Q vs. an individual unrelated to Q)           106.9677
  log L_S  (Q vs. a sibling of Q)                          29.5210
Positive values favor a contribution from Q.

Details. f1: fraction of DNA from Q or the alternative contributor; f2: from K;
1 - f1 - f2: from U.
  Hypothesis               Model for U           log likelihood         f1         f2
  Q contributed            population              -3855.506476   0.266520   0.512546
  Q contributed            single individual       -3870.008985   0.285286   0.530689
  Unrelated individual     population              -3962.474135   0.272964   0.536231
  Unrelated individual     single individual       -3967.766196   0.220821   0.558332
  Sibling of Q             population              -3885.027459   0.309636   0.516895
  Sibling of Q             single individual       -3898.791637   0.322351   0.545043
log L_X = max over models (Q contributed) - max over models (alternative X)
```

- **Header:** the input, the number of SNPs and reads used, whether K is included, and θ.
- **Summary:** the natural log of each likelihood ratio. Here log L<sub>U</sub> = 107.0, so the data are e<sup>107</sup> times more probable if Q contributed than if an unrelated individual did. log L<sub>S</sub> = 29.5 favors Q over a sibling of Q.
- **Details:** the maximized log likelihood and the estimated fractions for each hypothesis and model for U. The true fractions in this example are f1 = 0.25 and f2 = 0.50. A dash means the fraction is fixed at 0. Each likelihood ratio in the summary is computed from these rows.

For `example/noncontributor.json`, log L<sub>U</sub> = −18.7 and log L<sub>S</sub> = −8.7: the data favor an unrelated individual over Q.

Progress messages go to stderr; the results go to stdout or the file given with `-o`.

## Usage

```bash
./DNAMIXTURE -i input.json [options]
./DNAMIXTURE --mpileup mixture.pileup --panel panel.vcf --af-field EUR_AF \
    --q-vcf Q.vcf --k-vcf K.vcf [options]
```

More examples:

```bash
./DNAMIXTURE -i input.json -l LU,LS,L0             # three likelihood ratios
./DNAMIXTURE -i input.json -l LC -k 2              # Q vs. a second cousin of Q
./DNAMIXTURE -i input.json -u population           # population model for U only
./DNAMIXTURE -i input.json --no-k                  # no known contributor
./DNAMIXTURE -i input.json -e 0.001                # with additional sequencing error
./DNAMIXTURE -i input.json --no-contamination      # no unknown DNA
./DNAMIXTURE --bam mix.bam --panel panel.vcf.gz \
    --q-bam Q.bam --k-vcf K.vcf.gz --k-gl          # genotype likelihoods for Q and K
```

### Options

| Option | Description | Default |
|---|---|---|
| `-i, --infile <file>` | Input JSON | |
| `-o, --outfile <file>` | Output file | stdout |
| `-l, --lr <list>` | Likelihood ratios to report, comma-separated: `LU`, `LS`, `L0`, `LP`, `LC` | `LU,LS` |
| `-u, --unknown <model>` | One model for U, `population` or `individual`, instead of profiling over both | both |
| `-k, --cousin-k <int>` | Degree k of the cousin for `LC` | 1 |
| `-t, --theta <value>` | Balding–Nichols coancestry coefficient θ between Q and the unknown individuals, 0 ≤ θ < 1 | 0 |
| `--no-k` | No known contributor: f2 fixed at 0, genotypes of K ignored | |
| `--no-contamination` | No unknown DNA: fraction from U fixed at 0 (one model for U is then irrelevant and one row per hypothesis is printed) | |
| `--gl-prior <hwe\|uniform>` | Prior of the genotypes of Q and K where genotype likelihoods are used (see below) | hwe |
| `--gl-prior-f <value>` | Inbreeding coefficient F of the `hwe` prior | θ (`-t`) |
| `--prior-n <value>` | Number of chromosomes n behind the panel frequencies, for the `hwe` prior (unless `--an-field` or JSON `panel_an` gives it) | 100 |
| `-e, --error-adj <value>` | Additional error e, p'(x\|nt) = (p(x\|nt) + e)/(1 + 4e) | 0 |
| `-f1 <value>`, `-f2 <value>` | Starting values of the optimizer | 0.2, 0.5 |
| `-h, --help` | Usage message | |

Direct input, instead of `-i`:

| Option | Description | Default |
|---|---|---|
| `--bam <file>` | Reads of the mixture, BAM (htslib build only) | |
| `--mpileup <file>` | Reads of the mixture, `samtools mpileup` output | |
| `--panel <file>` | Allele-frequency panel VCF | |
| `--af-field <name>` | INFO field with the allele frequency | AF |
| `--an-field <name>` | INFO field with the number of chromosomes behind that frequency (e.g. `AN`), for the `hwe` prior | none: `--prior-n` |
| `--q-vcf <file>`, `--q-id <id>` | Genotypes of Q, and the sample in that VCF | its only sample |
| `--k-vcf <file>`, `--k-id <id>` | Genotypes of K, and the sample in that VCF | its only sample |
| `--q-gl`, `--k-gl` | Use the genotype likelihoods (FORMAT `GL`, else `PL`) of the VCF of Q / K instead of the called genotypes | |
| `--q-bam`, `--k-bam <file>` | Reads of Q / K instead of a VCF; genotype likelihoods computed from them (htslib build only) | |
| `--q-mpileup`, `--k-mpileup <file>` | The same from `samtools mpileup` output | |
| `--window-size <int>` | Window size (bp); one SNP per window | 100000 |
| `--min-maf <value>` | Panel sites with minor allele frequency > value are eligible | 0.05 |
| `--min-bq <int>`, `--min-mq <int>` | Minimum base and mapping quality | 13, 30 |
| `--max-depth <int>` | Downsample sites deeper than this | 500 |
| `--seed <int>` | Seed for downsampling | 42 |
| `--write-json <file>` | Also write the assembled input as JSON | |
| `--select-only` | With `--write-json`: write the JSON and exit | |

## Input

### Direct input from reads and VCFs

DNAMIXTURE can read the mixture as a BAM file (with htslib) or as `samtools mpileup` output, together with three VCFs:
- an allele-frequency panel;
- the genotypes of Q;
- the genotypes of K.

It then selects the SNPs itself. A panel site is eligible if:
- it is a biallelic SNP;
- its minor allele frequency exceeds `--min-maf`;
- the genotypes of Q (and of K, unless `--no-k`) are present;
- at least one read passes the quality filters.

In each window of `--window-size` bp, the eligible site with allele frequency closest to 0.5 is used. Without htslib, make the pileup with, for example:

```bash
samtools mpileup -B -q 30 -Q 13 -d 8000 mixture.bam > mixture.pileup
```

`--write-json` saves the selected SNPs as a JSON file, which can be rerun with `-i`.

### JSON

```json
{
  "position_reads": {
    "21:14598835": {"reads": [["A", 37], ["G", 37], ["G", 37]], "q_gt": ["G", "G"], "k_gt": ["G", "A"]}
  },
  "population_freqs": {
    "21:14598835": {"A": 0.25, "C": 0.0, "G": 0.75, "T": 0.0}
  }
}
```

- `position_reads`: one entry per SNP, with the reads as [base, Phred base quality], the genotype of Q (`q_gt`) and the genotype of K (`k_gt`, not needed with `--no-k`).
- `population_freqs`: the panel allele frequencies at each SNP.
- Optionally `q_gl` / `k_gl` instead of `q_gt` / `k_gt`: genotype likelihoods, log<sub>10</sub> Pr(reads of the individual | genotype), for example `"q_gl": {"GG": -0.08, "GA": -5.47, "AA": -44.6}`. Genotypes not listed have likelihood 0. If both are given, the likelihoods are used. Optionally `panel_an`: the number of chromosomes behind the panel frequencies, for the genotype prior (else `--prior-n`).

SNPs without reads, genotypes or allele frequencies are skipped with a warning.

### Genotype likelihoods for Q and K

If the genotypes of Q or K are uncertain (for example from low-coverage sequencing), genotype likelihoods can be used instead of called genotypes. They can come from:
- a VCF with FORMAT `GL` or `PL`: `--q-vcf Q.vcf --q-gl` (and `--k-vcf K.vcf --k-gl`);
- the individual's own reads: `--q-bam` / `--k-bam` or `--q-mpileup` / `--k-mpileup` (computed from base qualities; sites without reads of the individual are skipped);
- a JSON input with `q_gl` / `k_gl`.

The genotypes then need a prior, set with `--gl-prior`:
- `hwe` (default): Hardy–Weinberg proportions at the panel frequencies, with inbreeding coefficient `--gl-prior-f` (default θ). The frequencies are adjusted to (n p + 1)/(n + 2) at a biallelic SNP, where n is the number of chromosomes in the panel: `--prior-n` (default 100), or per site from a panel INFO field given with `--an-field` (e.g. `AN`; it must count the same samples as the frequency field).
- `uniform`: all genotypes equally likely.

`-e` also applies to the reads of Q and K. Called genotypes give the same results as without genotype likelihoods.

## Using the program correctly

- **Reference panel.** The allele frequencies should represent the ancestry of Q.
- **SNPs.** The likelihood treats SNPs as independent. Use approximately independent SNPs, for example one SNP per 100 kb as the direct input does by default.
- **Genotypes of Q and K.** Called genotypes are assumed to be known without error. Use genotypes from reliable, high-coverage data, or genotype likelihoods when they are uncertain.
- **Base qualities.** Read errors are modeled from the base qualities, so these should be calibrated. Remove PCR duplicates before analysis. `-e` shows how the results change if errors are more frequent than the base qualities state.
- **Reference build.** The reads, the panel and the genotype VCFs must use the same reference build and the same contig names. With a BAM file, the direct input stops if contig lengths in the BAM and the panel differ.

## Files

- `dnamixture.c`: likelihoods, optimization and main program.
- `json_parser.c/.h`: JSON input.
- `direct_input.c/.h`: BAM, pileup and VCF input.
- `neldermead.c/.h`: the optimizer.
- `example/`: the example inputs, their expected output and the test script.

The workflow that reproduces the manuscript's simulations, analyses and figures is in [`reproduce/`](reproduce/README.md). It uses DNAMIXTURE at commit `940788e`, the version the results were computed with. Version 1.1 adds `--no-contamination` and genotype likelihoods for Q and K; these are not part of the manuscript.

## Citation

Nielsen, R., Ramsøe, A. D., Sikora, M., Willerslev, E. and Korneliussen, T. S. (2026). Forensic likelihood ratios for shotgun sequencing data from DNA mixtures. bioRxiv (revised version). doi:10.64898/2026.09.28.755155
https://www.biorxiv.org/content/10.64898/2026.09.28.755155

## License

Copyright (c) 2026 Rasmus Nielsen, Abigail Daisy Ramsøe and Thorfinn Korneliussen. CC BY-NC-SA 4.0; see LICENSE.

## Disclaimer

Provided "as is", without warranty of any kind. Research software, not certified for forensic casework; its output should not be the sole basis for any legal or investigative decision.

## Contact

Rasmus Nielsen <rasmus_nielsen@berkeley.edu>
