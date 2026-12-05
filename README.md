# DNAMIXTURE

Likelihood ratios for whether a queried individual contributed DNA to a mixture, from shotgun sequencing reads at SNPs.

## Build

```bash
make            # with htslib if found by pkg-config (or make HTSLIB_DIR=<prefix>)
make NOHTS=1    # without htslib: no --bam, VCFs must be uncompressed
```

Produces the executable `DNAMIXTURE`.

## Usage

```bash
./DNAMIXTURE -i input.json [options]
./DNAMIXTURE --bam stain.bam --panel panel.vcf.gz --af-field EUR_AF \
    --suspect-vcf q.vcf.gz --victim-vcf k.vcf.gz [options]
```

Examples:

```bash
./DNAMIXTURE -i data.json -l L5 -c population --no-lambda
./DNAMIXTURE -i data.json -l L5 -c single_individual --no-lambda -t 0.03
./DNAMIXTURE -i data.json -l L4 -k 2 --no-lambda
```

## Notation

| Program | Manuscript |
|---|---|
| suspect | $Q$, queried individual |
| victim | $K$, known contributor |
| contaminant | $U$, unknown contributor |
| `-c population` / `-c single_individual` | population / single-individual model for $U$ |
| f1, f2, 1 − f1 − f2 | fractions of DNA from $Q$ (or the alternative contributor), $K$, $U$ |
| L1 | $L_0$: $Q$ vs. no alternative contributor |
| L2 | $L_S$: $Q$ vs. a sibling of $Q$ |
| L3 | $L_P$: $Q$ vs. a parent of $Q$ |
| L4 (`-k` k) | $L_{C_k}$: $Q$ vs. a k-th cousin of $Q$ |
| L5 | $L_U$: $Q$ vs. an individual unrelated to $Q$ |
| `-t` | $\theta$, Balding–Nichols coancestry coefficient |

Each run evaluates one model for $U$. The manuscript's statistics are profiled over the two models: run with both `-c` values and compute
log L_X = max(Model 1 log likelihood) − max(Model 2 log likelihood), each maximum taken over the two runs.

## Options

Analysis:

| Option | Description | Default |
|---|---|---|
| `-i, --infile <file>` | Input JSON | |
| `-o, --outfile <file>` | Output file | stdout |
| `-l, --lr <L1..L5>` | Likelihood ratio to compute | none (lambda only) |
| `-c, --contaminant <model>` | `population` or `single_individual` | population |
| `-k, --cousin_k <int>` | Cousin degree for L4 | 1 |
| `-t, --theta <value>` | θ between $Q$ and the unknown individuals (U, the alternative contributor, non-IBD alleles of relatives), 0 ≤ θ < 1 | 0 |
| `--no-victim` | No $K$: f2 fixed at 0, victim genotypes ignored | |
| `-e, --error_adj <value>` | Error adjustment e: p'(x\|nt) = (p(x\|nt) + e)/(1 + 4e) | 0 |
| `-f1 <value>`, `-f2 <value>` | Starting values for the optimizer | 0.2, 0.5 |
| `--no-lambda` | Do not compute the lambda score (requires `-l`) | |
| `-C, --lambda-threshold <value>` | Threshold C of the lambda score, LR scale | 10 |
| `-h, --help` | Usage message | |

Direct input (instead of `-i`):

| Option | Description | Default |
|---|---|---|
| `--bam <file>` | Mixture reads, BAM (htslib build only) | |
| `--mpileup <file>` | Mixture reads, `samtools mpileup` output | |
| `--panel <file>` | Allele-frequency panel VCF | |
| `--af-field <name>` | INFO field with the allele frequency | AF |
| `--suspect-vcf <file>`, `--suspect <id>` | Genotypes of $Q$ | sole sample |
| `--victim-vcf <file>`, `--victim <id>` | Genotypes of $K$ | sole sample |
| `--window-size <int>` | Window size (bp); one SNP per window | 100000 |
| `--min-maf <value>` | Panel sites with MAF > value are eligible | 0.05 |
| `--min-bq <int>`, `--min-mq <int>` | Minimum base and mapping quality | 13, 30 |
| `--max-depth <int>` | Downsample sites deeper than this | 500 |
| `--background-limit <int>` | Maximum number of background SNPs | none |
| `--seed <int>` | Seed for random choices and downsampling | 42 |
| `--write-json <file>` | Also write the assembled input as JSON | |
| `--select-only` | With `--write-json`: write the JSON and exit | |

Site selection (direct input): a panel site is eligible if MAF > `--min-maf`, at least one read passes the quality filters, and genotypes of $Q$ (and $K$, unless `--no-victim`) are present. In each window the eligible site with allele frequency closest to 0.5 is used (ties: lowest position); one random eligible site per window is a background SNP. Without htslib, produce the pileup with e.g. `samtools mpileup -B -q 30 -Q 13 -d 8000 stain.bam`.

## Output

```
Coancestry theta = 0.01

Likelihood Ratio L5: Suspect vs. Unrelated (Single Individual Contaminant)
Log likelihood ratio: 239.962762

Model 1 (Suspect): log_likelihood = -533.420771, Parameter estimates: f1 = 0.841806, f2 = 0.091731
Model 2 (Unrelated): log_likelihood = -773.383533, Parameter estimates: f1 = 0.845139, f2 = 0.089523

Population match test Z-score: 0.80
```

- Log likelihood ratio: natural log; Model 1 log likelihood minus Model 2 log likelihood, each maximized over f1 and f2.
- Model 1: $Q$, $K$ and $U$. Model 2: the alternative hypothesis (no alternative contributor for L1; otherwise the relative or unrelated individual in place of $Q$).
- Lambda score (printed unless `--no-lambda`): log L1 and log L2 under both models for $U$; log Lambda = min(log L1) if max(log L2) > log C, else 0.
- Population match test: Z-score of t = Σ (f_i − g_i)² over the background SNPs (f_i: major-allele frequency, g_i ∈ {0, 0.5, 1}: genotype of $Q$), against 1,000 genotypes simulated under Hardy–Weinberg equilibrium. A warning is printed if |Z| > 2.

## Models

- Alternative contributors: sibling P(IBD = 0, 1, 2) = (1/4, 1/2, 1/4); parent IBD = 1; k-th cousin P(IBD = 1) = (1/2)^(2k); unrelated IBD = 0. Each alternative contributor is a single individual (likelihood summed over its genotypes). With `-c single_individual`, $U$ is a further individual, distinct from the alternative contributor.
- θ: allele probabilities of unknown individuals conditional on the genotype of $Q$: p(v) = (n_v θ + (1 − θ) q_v) / (1 + (n − 1) θ), with n_v of the n alleles already sampled of type v and q_v the panel frequency.
- Read error: p = 10^(−Q/10) from the base quality (0–60).
- Optimization: Nelder–Mead over (f1, f2) with f1, f2 ≥ 0, f1 + f2 ≤ 1, plus explicit evaluation of the f1 = 0 boundary.

## Input JSON

```json
{
  "position_reads": {
    "10:1978952": {"reads": [["A", 37], ["G", 37]], "suspect_gt": ["A", "G"], "victim_gt": ["G", "G"]}
  },
  "population_freqs": {
    "10:1978952": {"A": 0.25, "C": 0.0, "G": 0.75, "T": 0.0}
  },
  "random_positions": {
    "3:123456": {"A": 0.4, "C": 0.0, "G": 0.6, "T": 0.0, "suspect_gt": ["A", "G"]}
  }
}
```

- `position_reads`: analysis SNPs; reads as [base, Phred quality]; genotypes of $Q$ (`suspect_gt`) and $K$ (`victim_gt`).
- `population_freqs`: panel allele frequencies for each analysis SNP.
- `random_positions`: background SNPs, used only by the population match test (optional).

Positions without reads, genotypes or frequencies are skipped with a warning.

## Files

`dnamixture.c` (likelihoods, optimization, main), `json_parser.c/.h`, `neldermead.c/.h`, `direct_input.c/.h` (BAM/pileup/VCF input), `Makefile`.

The workflow that reproduces the simulations, analyses and figures of the manuscript is in [`reproduce/`](reproduce/README.md).

## Citation

Nielsen, R., Ramsøe, A. D., Sikora, M., Willerslev, E. and Korneliussen, T. S. Forensic likelihood ratios for shotgun sequencing data from DNA mixtures. Manuscript in review.

## License

Copyright (c) 2026 Rasmus Nielsen, Abigail Daisy Ramsøe and Thorfinn Korneliussen. CC BY-NC-SA 4.0; see LICENSE.

## Disclaimer

Provided "as is", without warranty of any kind. Research software, not certified for forensic casework; its output should not be the sole basis for any legal or investigative decision.

## Contact

Rasmus Nielsen <rasmus_nielsen@berkeley.edu>
