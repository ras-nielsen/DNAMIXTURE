#include<stdio.h>
#include<stdlib.h>
#include<ctype.h>
#include<math.h>
#include<string.h>
#include<strings.h>
#include"neldermead.h"
#include"json_parser.h"
#include"direct_input.h"
// Nucleotide encoding: A=0, C=1, G=2, T=3
#define NUC_A 0
#define NUC_C 1
#define NUC_G 2
#define NUC_T 3

// Global variables used by json_parser module
MultiSNPData *global_snp_data = NULL;
Options global_opts;

// Likelihood ratio types
typedef enum {
    LR_L1,           // L_0: Q vs. no alternative contributor
    LR_L2,           // L_S: Q vs. a sibling of Q
    LR_L3,           // L_P: Q vs. a parent or child of Q
    LR_L4,           // L_C: Q vs. a k-th cousin of Q
    LR_L5            // L_U: Q vs. an individual unrelated to Q
} LikelihoodRatioType;

// Models for the unknown DNA U
typedef enum {
    CONTAM_POPULATION,       // U: reads drawn independently from the population
    CONTAM_SINGLE_INDIV      // U: DNA from a single unknown individual
} ContaminantModel;

// Hypothesis type - determines which likelihood function to use
typedef enum {
    HYPO_SUSPECT,
    HYPO_NOSUSPECT,
    HYPO_SIBLING,
    HYPO_PARENT,
    HYPO_COUSIN,
    HYPO_UNRELATED
} HypothesisType;

// Analysis parameters - passed to likelihood functions
typedef struct {
    double error_adj;      // Error adjustment parameter (Equation 14)
    int cousin_k;          // Cousin degree for L4 calculations
} AnalysisParams;

// Optimization context - single static variable for amoeba callbacks
typedef struct {
    MultiSNPData *data;       // Pointer to SNP data
    AnalysisParams params;    // Analysis parameters (error_adj, cousin_k)
    double f1_init;           // Initial f1 value
    double f2_init;           // Initial f2 value
    HypothesisType hypo_type; // Which hypothesis to optimize
    ContaminantModel model;   // Population or single individual contaminant
} OptimizationContext;

// Static optimization context (required for amoeba callback compatibility)
static OptimizationContext *opt_context = NULL;

// ============================================================================
// MEMORY MANAGEMENT FUNCTIONS
// ============================================================================

// Allocate multi-SNP data structure
MultiSNPData* allocate_multisnp_data(int numsnps)
{
        MultiSNPData *data = (MultiSNPData*)malloc(sizeof(MultiSNPData));
        if (!data) {
                fprintf(stderr, "Error: Failed to allocate MultiSNPData\n");
                exit(1);
        }
        data->numsnps = numsnps;
        data->snps = (SNPData*)calloc(numsnps, sizeof(SNPData));
        if (!data->snps) {
                fprintf(stderr, "Error: Failed to allocate SNP array\n");
                exit(1);
        }
        // Initialize genotypes to -1 (missing) so we can detect unset values
        for (int i = 0; i < numsnps; i++) {
                data->snps[i].suspect_genotype[0] = -1;
                data->snps[i].suspect_genotype[1] = -1;
                data->snps[i].victim_genotype[0] = -1;
                data->snps[i].victim_genotype[1] = -1;
        }
        return data;
}

// Allocate reads array for a specific SNP
void allocate_snp_reads(SNPData *snp, int numreads)
{
        snp->numreads = numreads;
        snp->reads = (Read*)malloc(numreads * sizeof(Read));
        if (!snp->reads) {
                fprintf(stderr, "Error: Failed to allocate reads array\n");
                exit(1);
        }
}

// Free multi-SNP data structure
void free_multisnp_data(MultiSNPData *data)
{
        if (!data) return;
        if (data->snps) {
                for (int i = 0; i < data->numsnps; i++) {
                        if (data->snps[i].reads) {
                                free(data->snps[i].reads);
                        }
                        if (data->snps[i].cache) {
                                free(data->snps[i].cache);
                        }
                        if (data->snps[i].npairs > 1) {
                                for (int p = 0; p < data->snps[i].npairs; p++)
                                        free(data->snps[i].pair_cache[p]);
                                free(data->snps[i].pair_cache);
                                free(data->snps[i].pair_g);
                                free(data->snps[i].pair_lw);
                        }
                }
                free(data->snps);
        }
        free(data);
}

// Set a single read at a SNP
void set_snp_read(SNPData *snp, int read_idx, int nucleotide, double quality)
{
        if (read_idx < 0 || read_idx >= snp->numreads) {
                fprintf(stderr, "Error: Read index out of bounds\n");
                exit(1);
        }
        snp->reads[read_idx].nucleotide = nucleotide;
        snp->reads[read_idx].quality = quality;
}

// Set allele frequencies for a SNP
void set_snp_af(SNPData *snp, double af[4])
{
        for (int i = 0; i < 4; i++) {
                snp->AF[i] = af[i];
        }
}

// Set genotypes for a SNP
void set_snp_genotypes(SNPData *snp, int victim_g1, int victim_g2, int suspect_g1, int suspect_g2)
{
        snp->victim_genotype[0] = victim_g1;
        snp->victim_genotype[1] = victim_g2;
        snp->suspect_genotype[0] = suspect_g1;
        snp->suspect_genotype[1] = suspect_g2;
}

// Index of the unordered genotype {a1, a2} among AA, AC, AG, AT, CC, CG, CT, GG, GT, TT
static const int GT_A1[10] = {0, 0, 0, 0, 1, 1, 1, 2, 2, 3};
static const int GT_A2[10] = {0, 1, 2, 3, 1, 2, 3, 2, 3, 3};
int genotype_index(int a1, int a2)
{
        if (a1 > a2) { int t = a1; a1 = a2; a2 = t; }
        return a1 * 4 - a1 * (a1 - 1) / 2 + (a2 - a1);
}

// Genotype likelihoods of Q (is_k = 0) or K (is_k = 1), natural log
void set_snp_gl(SNPData *snp, int is_k, const double log_gl[10])
{
        double *d = is_k ? snp->kgl : snp->qgl;
        for (int g = 0; g < 10; g++) d[g] = log_gl[g];
        if (is_k) snp->k_has_gl = 1; else snp->q_has_gl = 1;
}

// ============================================================================
// QUALITY SCORE CONVERSION FUNCTIONS
// ============================================================================

// Convert phred quality score to error probability
// quality: phred-scaled quality score (typically 0-60)
// Uses standard Phred+33 encoding: P_error = 10^(-Q/10)
double quality_to_error_prob(double quality)
{
        static double memo_quality = -1.0;
        static double memo_p = 0.0;
        if (quality == memo_quality)
                return memo_p;
        // Validate reasonable range
        if (quality < 0) {
                fprintf(stderr, "Error: Quality score %.2f is negative. Valid range is 0-60.\n", quality);
                fprintf(stderr, "This may indicate incorrect quality score encoding or data corruption.\n");
                exit(1);
        }
        if (quality > 60) {
                fprintf(stderr, "Error: Quality score %.2f exceeds maximum of 60. Valid range is 0-60.\n", quality);
                fprintf(stderr, "This may indicate incorrect quality score encoding or data corruption.\n");
                exit(1);
        }

        memo_quality = quality;
        memo_p = pow(10.0, -quality / 10.0);
        return memo_p;
}

// Probability of observing 'observed' nucleotide given true nucleotide and quality
// observed: observed nucleotide (0-3)
// true_nt: true nucleotide (0-3)
// quality: phred quality score
// error_adj: error adjustment parameter for Equation 14
// Returns: p(observed | true_nt, quality)
// If error_adj > 0, applies Equation 14: p'(x|nt) = (p(x|nt) + e) / (1 + 4e)
// Note: denominator is 1+4e because e is added to all 4 nucleotides for proper normalization
double read_likelihood_from_quality(int observed, int true_nt, double quality, double error_adj)
{
        double p_error = quality_to_error_prob(quality);
        double p_read;

        if (observed == true_nt) {
                // Correct observation
                p_read = 1.0 - p_error;
        } else {
                // Error - uniform over 3 other bases
                p_read = p_error / 3.0;
        }

        // Apply Equation 14 if error_adj > 0
        // Corrected denominator: 1 + 4e (since e is added to all 4 nucleotides)
        if (error_adj > 0.0) {
                p_read = (p_read + error_adj) / (1.0 + 4.0 * error_adj);
        }

        return p_read;
}

// Read likelihood given diploid genotype and quality score
// read: the Read structure (nucleotide + quality)
// genotype: diploid genotype [allele1, allele2]
// error_adj: error adjustment parameter
// Returns: p(read | genotype) = average of p(read|allele1) and p(read|allele2)
double read_likelihood_given_genotype_q(Read read, int genotype[2], double error_adj)
{
        double p1 = read_likelihood_from_quality(read.nucleotide, genotype[0], read.quality, error_adj);
        double p2 = read_likelihood_from_quality(read.nucleotide, genotype[1], read.quality, error_adj);
        return (p1 + p2) / 2.0;
}

// Read likelihood given single allele and quality score
double read_likelihood_given_allele_q(Read read, int allele, double error_adj)
{
        return read_likelihood_from_quality(read.nucleotide, allele, read.quality, error_adj);
}


// Log-sum-exp trick for numerical stability
// Computes log(sum(exp(log_values[i]))) without overflow/underflow
double log_sum_exp(double* log_values, int n)
{
        if (n == 0) return -INFINITY;
        if (n == 1) return log_values[0];

        // Find maximum value
        double max_val = log_values[0];
        int i;
        for (i = 1; i < n; i++) {
                if (log_values[i] > max_val)
                        max_val = log_values[i];
        }

        // If max is -infinity, all values are -infinity
        if (isinf(max_val) && max_val < 0)
                return -INFINITY;

        // Compute sum of exp(log_values[i] - max_val)
        double sum = 0.0;
        for (i = 0; i < n; i++)
                sum += exp(log_values[i] - max_val);

        return max_val + log(sum);
}

// ============================================================================
// MULTI-SNP LIKELIHOOD FUNCTIONS
// ============================================================================
// These functions work with MultiSNPData and sum log-likelihoods across SNPs

// PARAMETER TRANSFORMATIONS for constrained optimization
// Softmax transformation: ensures f1>=0, f2>=0, f1+f2<=1
void transform_params_2d(const double params[], double *f1_out, double *f2_out)
{
        double a = params[0];
        double b = params[1];
        double denom = 1.0 + exp(a) + exp(b);
        *f1_out = exp(a) / denom;
        *f2_out = exp(b) / denom;
}

// Logit transformation for 1D optimization: ensures 0 <= f2 <= 1
void transform_params_1d(const double params[], double *f2_out)
{
        double b = params[0];
        *f2_out = exp(b) / (1.0 + exp(b));
}

// Inverse transformation (for initialization)
void inverse_transform_2d(double f1, double f2, double params[])
{
        // Given f1, f2, find a, b such that:
        // f1 = exp(a) / (1 + exp(a) + exp(b))
        // f2 = exp(b) / (1 + exp(a) + exp(b))
        // Solution: a = log(f1/(1-f1-f2)), b = log(f2/(1-f1-f2))
        double f3 = 1.0 - f1 - f2;
        if (f3 <= 0) f3 = 0.01;  // Safety check
        if (f1 <= 0) f1 = 0.01;
        if (f2 <= 0) f2 = 0.01;
        params[0] = log(f1 / f3);
        params[1] = log(f2 / f3);
}

// ============================================================================
// CORE MULTI-SNP LIKELIHOOD FUNCTIONS
// ============================================================================

// Log of the fraction of DNA from U, 1 - f1 - f2; exactly -infinity with
// --no-contamination (f2 = 1 - f1 there, and 1 - f1 - f2 can round below 0)
static double log_fu(double f1, double f2)
{
        return global_opts.no_contam ? -INFINITY : log(1.0 - f1 - f2);
}

// Contaminant likelihood at a single SNP: p(read | contaminant, AF)
// Sums over all possible alleles weighted by allele frequency
double log_read_given_contaminant(Read read, double AF[4], double error_adj)
{
        double log_values[4];
        int i;
        for (i = 0; i < 4; i++) {
                log_values[i] = log(read_likelihood_given_allele_q(read, i, error_adj)) + log(AF[i]);
        }
        return log_sum_exp(log_values, 4);
}

double log_genotype_probability_hwe(int allele1, int allele2, double AF[4]);

#define CACHE_STRIDE 21
// Per-SNP header of genotype/allele log-probabilities for unknown individuals,
// conditional on the suspect genotype under the Balding-Nichols coancestry
// model (theta); with theta = 0 these are the HWE / allele-frequency terms.
#define HDR_G   0     // log P(g | suspect), 10 genotypes
#define HDR_V   10    // log P(v | suspect), 4 alleles
#define HDR_GV  14    // log P(g | suspect, v), 4 x 10
#define HDR_GG  54    // log P(gc | suspect, gr), 10 x 10
#define CACHE_HDR 154
#define CACHE_READ(snp, i) ((snp)->cache + CACHE_HDR + (i) * CACHE_STRIDE)

// Balding-Nichols: log probability that the next allele sampled from the
// subpopulation is a, given counts[] of the n alleles already sampled there
double bn_allele_logprob(int a, const int counts[4], int n, double AF[4], double theta)
{
        return log(counts[a] * theta + (1.0 - theta) * AF[a]) - log(1.0 + (n - 1) * theta);
}

// Log probability of the unordered genotype {a1,a2} sampled after counts[];
// falls back to HWE when theta = 0. counts[] is unchanged on return.
double bn_genotype_logprob(int a1, int a2, int counts[4], int n, double AF[4], double theta)
{
        double lp;
        if (theta == 0.0) return log_genotype_probability_hwe(a1, a2, AF);
        lp = bn_allele_logprob(a1, counts, n, AF, theta);
        counts[a1]++;
        lp += bn_allele_logprob(a2, counts, n + 1, AF, theta);
        counts[a1]--;
        return (a1 == a2) ? lp : lp + log(2.0);
}

// Precompute per-SNP read-level log-likelihood terms that do not depend on f1/f2.
void build_snp_cache(SNPData *snp, double error_adj)
{
        int i, g1, g2, k, v, idx, gr;
        int counts[4] = {0, 0, 0, 0}, n = 0;
        int gl1[10], gl2[10];
        double theta = global_opts.theta;
        double AFQ[4];
        snp->cache = (double *)malloc((CACHE_HDR + (size_t)snp->numreads * CACHE_STRIDE) * sizeof(double));
        if (!snp->cache) {
                fprintf(stderr, "Error: Failed to allocate SNP cache\n");
                exit(1);
        }
        // Suspect alleles condition all unknown alleles (Balding-Nichols)
        for (k = 0; k < 2; k++)
                if (snp->suspect_genotype[k] >= 0) { counts[snp->suspect_genotype[k]]++; n++; }
        idx = 0;
        for (g1 = 0; g1 < 4; g1++)
                for (g2 = g1; g2 < 4; g2++) {
                        gl1[idx] = g1; gl2[idx] = g2;
                        snp->cache[HDR_G + idx++] = bn_genotype_logprob(g1, g2, counts, n, snp->AF, theta);
                }
        for (v = 0; v < 4; v++) {
                snp->cache[HDR_V + v] = (theta == 0.0) ? log(snp->AF[v])
                                                       : bn_allele_logprob(v, counts, n, snp->AF, theta);
                AFQ[v] = (theta == 0.0) ? snp->AF[v] : exp(snp->cache[HDR_V + v]);
                // Contaminant genotype given the suspect and the relative's non-IBD allele v
                counts[v]++;
                for (idx = 0; idx < 10; idx++)
                        snp->cache[HDR_GV + v * 10 + idx] = bn_genotype_logprob(gl1[idx], gl2[idx], counts, n + 1, snp->AF, theta);
                counts[v]--;
        }
        // Contaminant genotype given the suspect and an unrelated relative's genotype gr
        for (gr = 0; gr < 10; gr++) {
                counts[gl1[gr]]++; counts[gl2[gr]]++;
                for (idx = 0; idx < 10; idx++)
                        snp->cache[HDR_GG + gr * 10 + idx] = bn_genotype_logprob(gl1[idx], gl2[idx], counts, n + 2, snp->AF, theta);
                counts[gl1[gr]]--; counts[gl2[gr]]--;
        }
        for (i = 0; i < snp->numreads; i++) {
                Read read = snp->reads[i];
                double *c = CACHE_READ(snp, i);
                idx = 0;
                for (g1 = 0; g1 < 4; g1++) {
                        for (g2 = g1; g2 < 4; g2++) {
                                int gt[2] = {g1, g2};
                                c[idx++] = log(read_likelihood_given_genotype_q(read, gt, error_adj));
                        }
                }
                for (k = 0; k < 2; k++) {
                        int suspect_allele = snp->suspect_genotype[k];
                        for (v = 0; v < 4; v++) {
                                double p1 = read_likelihood_from_quality(read.nucleotide, suspect_allele, read.quality, error_adj);
                                double p2 = read_likelihood_from_quality(read.nucleotide, v, read.quality, error_adj);
                                c[10 + k * 4 + v] = log((p1 + p2) / 2.0);
                        }
                }
                c[18] = log(read_likelihood_given_genotype_q(read, snp->suspect_genotype, error_adj));
                c[19] = log(read_likelihood_given_genotype_q(read, snp->victim_genotype, error_adj));
                c[20] = log_read_given_contaminant(read, AFQ, error_adj);
        }
}

// Suspect likelihood for all reads at a single SNP
// p(reads_at_snp | suspect_genotype, victim_genotype, f1, f2, AF)
double log_suspect_likelihood_single_snp(SNPData *snp, double f1_val, double f2_val, double error_adj)
{
        double log_lik = 0.0;
        int i;
        double lf1 = log(f1_val), lf2 = log(f2_val), lf3 = log_fu(f1_val, f2_val);

        if (!snp->cache) build_snp_cache(snp, error_adj);
        for (i = 0; i < snp->numreads; i++) {
                double *c = CACHE_READ(snp, i);
                double log_values[3];

                log_values[0] = c[18] + lf1;
                log_values[1] = c[19] + lf2;
                log_values[2] = c[20] + lf3;

                log_lik += log_sum_exp(log_values, 3);
        }

        return log_lik;
}

// No-suspect likelihood for all reads at a single SNP (f1=0)
double log_nosuspect_likelihood_single_snp(SNPData *snp, double f2_val, double error_adj)
{
        double log_lik = 0.0;
        int i;
        double lf2 = log(f2_val), lfc = log_fu(0.0, f2_val);

        if (!snp->cache) build_snp_cache(snp, error_adj);
        for (i = 0; i < snp->numreads; i++) {
                double *c = CACHE_READ(snp, i);
                double log_values[2];

                log_values[0] = c[19] + lf2;
                log_values[1] = c[20] + lfc;

                log_lik += log_sum_exp(log_values, 2);
        }

        return log_lik;
}

// Parent likelihood for all reads at a single SNP
// One allele from suspect, one from population
double log_parent_likelihood_single_snp(SNPData *snp, double f1_val, double f2_val, double error_adj)
{
        double log_sum_products[8];  // 2 suspect alleles * 4 population alleles
        int idx = 0;
        int k, v, i;
        double lf1 = log(f1_val), lf2 = log(f2_val), lf3 = log_fu(f1_val, f2_val);

        if (!snp->cache) build_snp_cache(snp, error_adj);
        for (k = 0; k < 2; k++) {  // Loop over suspect's two alleles
                for (v = 0; v < 4; v++) {  // Loop over population alleles
                        double log_product = 0.0;

                        for (i = 0; i < snp->numreads; i++) {
                                double *c = CACHE_READ(snp, i);
                                double log_values[3];

                                log_values[0] = c[10 + k * 4 + v] + lf1;
                                log_values[1] = c[19] + lf2;
                                log_values[2] = c[20] + lf3;

                                log_product += log_sum_exp(log_values, 3);
                        }

                        // Weight by allele probability given the suspect
                        log_sum_products[idx++] = log_product + snp->cache[HDR_V + v];
                }
        }

        // Average over suspect's two alleles (factor of 1/2)
        return log_sum_exp(log_sum_products, 8) + log(0.5);
}

// Forward declaration (defined in the single-individual contaminant section below)
double log_genotype_probability_hwe(int allele1, int allele2, double AF[4]);

// Unrelated-individual likelihood for all reads at a single SNP
// (population contaminant model)
// Used for the IBD=0 state of the sibling/cousin likelihoods: the relative is a
// single unknown individual contributing fraction f1, so we sum over their
// genotype (drawn once from HWE) rather than treating their reads as
// independent draws from the population.
double log_unrelated_likelihood_single_snp(SNPData *snp, double f1_val, double f2_val, double error_adj)
{
        double log_genotype_terms[10];
        int idx = 0;
        int g;
        double lf1 = log(f1_val), lf2 = log(f2_val), lf3 = log_fu(f1_val, f2_val);

        if (!snp->cache) build_snp_cache(snp, error_adj);
        for (g = 0; g < 10; g++) {
                double log_term = snp->cache[g];

                int i;
                for (i = 0; i < snp->numreads; i++) {
                        double *c = CACHE_READ(snp, i);
                        double log_values[3];

                        log_values[0] = c[g] + lf1;
                        log_values[1] = c[19] + lf2;
                        log_values[2] = c[20] + lf3;

                        log_term += log_sum_exp(log_values, 3);
                }

                log_genotype_terms[idx++] = log_term;
        }

        return log_sum_exp(log_genotype_terms, 10);
}

// Sibling likelihood for all reads at a single SNP
// Simplified by reusing functions for each IBD state
double log_sibling_likelihood_single_snp(SNPData *snp, double f1_val, double f2_val, double error_adj)
{
        double log_components[3];

        // IBD=1 (prob 0.50): Sibling shares one allele - same as parent likelihood
        // But need to add the 0.5 IBD probability weight
        log_components[0] = log_parent_likelihood_single_snp(snp, f1_val, f2_val, error_adj) + log(0.5);

        // IBD=2 (prob 0.25): Sibling identical to suspect
        log_components[1] = log_suspect_likelihood_single_snp(snp, f1_val, f2_val, error_adj) + log(0.25);

        // IBD=0 (prob 0.25): Sibling is an unrelated single individual
        log_components[2] = log_unrelated_likelihood_single_snp(snp, f1_val, f2_val, error_adj) + log(0.25);

        return log_sum_exp(log_components, 3);
}

// Kth cousin likelihood for all reads at a single SNP
// For kth cousins:
//   IBD=0 with probability 1-(1/2)^(2k): unrelated
//   IBD=1 with probability (1/2)^(2k): share one allele
// k=1: first cousins, k=2: second cousins, etc.
// cousin_k: degree of cousinship
double log_cousin_likelihood_single_snp(SNPData *snp, double f1_val, double f2_val, double error_adj, int cousin_k)
{
        double log_components[2];
        double prob_ibd1 = pow(0.5, 2*cousin_k);  // Probability of IBD=1
        double prob_ibd0 = 1.0 - prob_ibd1;       // Probability of IBD=0

        // IBD=1: Cousin shares one allele - same as parent likelihood
        log_components[0] = log_parent_likelihood_single_snp(snp, f1_val, f2_val, error_adj) + log(prob_ibd1);

        // IBD=0: Cousin is an unrelated single individual
        log_components[1] = log_unrelated_likelihood_single_snp(snp, f1_val, f2_val, error_adj) + log(prob_ibd0);

        return log_sum_exp(log_components, 2);
}

// ============================================================================
// SINGLE INDIVIDUAL CONTAMINANT MODEL (Equation 4 from paper)
// ============================================================================
// These functions assume contamination comes from a single individual
// rather than the general population. We sum over all possible genotypes
// of the contaminant individual.

// Helper: compute HWE genotype probability in log-space (UNORDERED)
double log_genotype_probability_hwe(int allele1, int allele2, double AF[4])
{
        if (allele1 == allele2) {
                // Homozygous: p(AA) = q_A^2
                return 2.0 * log(AF[allele1]);
        } else {
                // Heterozygous: p(AC) = 2*q_A*q_C
                return log(2.0) + log(AF[allele1]) + log(AF[allele2]);
        }
}

// Suspect likelihood with SINGLE INDIVIDUAL contaminant at a single SNP
// Implements Equation 4: p(x|f1,f2) = Σ_{g∈G} p(genotype=g) × Π_{reads} [...]
double log_suspect_likelihood_single_indiv_contam_single_snp(SNPData *snp, double f1_val, double f2_val, double error_adj)
{
        double log_genotype_terms[10];  // 10 possible genotypes (4 homozygous + 6 heterozygous)
        int idx = 0;
        int g;
        double lf1 = log(f1_val), lf2 = log(f2_val), lf3 = log_fu(f1_val, f2_val);

        if (!snp->cache) build_snp_cache(snp, error_adj);
        // Sum over all possible contaminant genotypes
        for (g = 0; g < 10; g++) {
                double log_term = snp->cache[g];

                int i;
                for (i = 0; i < snp->numreads; i++) {
                        double *c = CACHE_READ(snp, i);
                        double log_values[3];

                        log_values[0] = c[18] + lf1;
                        log_values[1] = c[g] + lf3;
                        log_values[2] = c[19] + lf2;

                        log_term += log_sum_exp(log_values, 3);
                }

                log_genotype_terms[idx++] = log_term;
        }

        return log_sum_exp(log_genotype_terms, 10);
}

// No-suspect likelihood with SINGLE INDIVIDUAL contaminant (f1=0)
double log_nosuspect_likelihood_single_indiv_contam_single_snp(SNPData *snp, double f2_val, double error_adj)
{
        double log_genotype_terms[10];
        int idx = 0;
        int g;
        double lf2 = log(f2_val), lfc = log_fu(0.0, f2_val);

        if (!snp->cache) build_snp_cache(snp, error_adj);
        for (g = 0; g < 10; g++) {
                double log_term = snp->cache[g];

                int i;
                for (i = 0; i < snp->numreads; i++) {
                        double *c = CACHE_READ(snp, i);
                        double log_values[2];

                        log_values[0] = c[g] + lfc;
                        log_values[1] = c[19] + lf2;

                        log_term += log_sum_exp(log_values, 2);
                }

                log_genotype_terms[idx++] = log_term;
        }

        return log_sum_exp(log_genotype_terms, 10);
}

// Parent likelihood with SINGLE INDIVIDUAL contaminant
double log_parent_likelihood_single_indiv_contam_single_snp(SNPData *snp, double f1_val, double f2_val, double error_adj)
{
        double log_parent_genotype_terms[8];  // 2 suspect alleles * 4 population alleles
        int parent_idx = 0;
        int k, v;
        double lf1 = log(f1_val), lf2 = log(f2_val), lf3 = log_fu(f1_val, f2_val);

        if (!snp->cache) build_snp_cache(snp, error_adj);
        // Sum over possible parent genotypes
        for (k = 0; k < 2; k++) {
                for (v = 0; v < 4; v++) {
                        double log_parent_prob = log(0.5) + snp->cache[HDR_V + v];

                        // Sum over contaminant genotypes in log space (log_sum_exp)
                        // to avoid underflow when per-genotype log terms are very negative
                        double log_contam_terms[10];
                        int contam_idx = 0;
                        int g;

                        for (g = 0; g < 10; g++) {
                                double log_term = snp->cache[HDR_GV + v * 10 + g];

                                int i;
                                for (i = 0; i < snp->numreads; i++) {
                                        double *c = CACHE_READ(snp, i);
                                        double log_values[3];

                                        log_values[0] = c[10 + k * 4 + v] + lf1;
                                        log_values[1] = c[g] + lf3;
                                        log_values[2] = c[19] + lf2;

                                        log_term += log_sum_exp(log_values, 3);
                                }

                                log_contam_terms[contam_idx++] = log_term;
                        }

                        // log( p(parent genotype) * sum over contaminant genotypes )
                        double log_parent_term = log_parent_prob + log_sum_exp(log_contam_terms, 10);
                        log_parent_genotype_terms[parent_idx++] = log_parent_term;
                }
        }

        return log_sum_exp(log_parent_genotype_terms, 8);
}

// Unrelated-individual likelihood with SINGLE INDIVIDUAL contaminant
// Used for the IBD=0 state of the sibling/cousin likelihoods: the relative
// (fraction f1) and the contaminant (fraction 1-f1-f2) are two DISTINCT
// unknown individuals, so we sum over both genotypes (10 x 10 combinations).
double log_unrelated_likelihood_single_indiv_contam_single_snp(SNPData *snp, double f1_val, double f2_val, double error_adj)
{
        double log_genotype_terms[100];
        int idx = 0;
        int gr, gc;
        double lf1 = log(f1_val), lf2 = log(f2_val), lf3 = log_fu(f1_val, f2_val);

        if (!snp->cache) build_snp_cache(snp, error_adj);
        for (gr = 0; gr < 10; gr++) {
                double log_rel_prob = snp->cache[gr];

                for (gc = 0; gc < 10; gc++) {
                        double log_term = log_rel_prob + snp->cache[HDR_GG + gr * 10 + gc];

                        int i;
                        for (i = 0; i < snp->numreads; i++) {
                                double *c = CACHE_READ(snp, i);
                                double log_values[3];

                                log_values[0] = c[gr] + lf1;
                                log_values[1] = c[gc] + lf3;
                                log_values[2] = c[19] + lf2;

                                log_term += log_sum_exp(log_values, 3);
                        }

                        log_genotype_terms[idx++] = log_term;
                }
        }

        return log_sum_exp(log_genotype_terms, 100);
}

// Sibling likelihood with SINGLE INDIVIDUAL contaminant
// Simplified by reusing verified functions for each IBD state
double log_sibling_likelihood_single_indiv_contam_single_snp(SNPData *snp, double f1_val, double f2_val, double error_adj)
{
        double log_components[3];

        // IBD=2 (prob 0.25): Sibling identical to suspect
        log_components[0] = log_suspect_likelihood_single_indiv_contam_single_snp(snp, f1_val, f2_val, error_adj) + log(0.25);

        // IBD=1 (prob 0.50): Sibling shares one allele - same as parent likelihood
        log_components[1] = log_parent_likelihood_single_indiv_contam_single_snp(snp, f1_val, f2_val, error_adj) + log(0.5);

        // IBD=0 (prob 0.25): Sibling and contaminant are two distinct unrelated individuals
        log_components[2] = log_unrelated_likelihood_single_indiv_contam_single_snp(snp, f1_val, f2_val, error_adj) + log(0.25);

        return log_sum_exp(log_components, 3);
}

// Kth cousin likelihood with SINGLE INDIVIDUAL contaminant
// For kth cousins:
//   IBD=0 with probability 1-(1/2)^(2k): unrelated
//   IBD=1 with probability (1/2)^(2k): share one allele
// k=1: first cousins, k=2: second cousins, etc.
// cousin_k: degree of cousinship
double log_cousin_likelihood_single_indiv_contam_single_snp(SNPData *snp, double f1_val, double f2_val, double error_adj, int cousin_k)
{
        double log_components[2];
        double prob_ibd1 = pow(0.5, 2*cousin_k);  // Probability of IBD=1
        double prob_ibd0 = 1.0 - prob_ibd1;           // Probability of IBD=0

        // IBD=1: Cousin shares one allele - same as parent likelihood
        log_components[0] = log_parent_likelihood_single_indiv_contam_single_snp(snp, f1_val, f2_val, error_adj) + log(prob_ibd1);

        // IBD=0: Cousin and contaminant are two distinct unrelated individuals
        log_components[1] = log_unrelated_likelihood_single_indiv_contam_single_snp(snp, f1_val, f2_val, error_adj) + log(prob_ibd0);

        return log_sum_exp(log_components, 2);
}

// ============================================================================
// MULTI-SNP LIKELIHOOD FUNCTIONS (sum across all SNPs)
// ============================================================================

// Function pointer types for single-SNP likelihood functions
typedef double (*likelihood_func_3param_t)(SNPData*, double, double, double);
typedef double (*likelihood_func_2param_t)(SNPData*, double, double);
typedef double (*likelihood_func_4param_t)(SNPData*, double, double, double, int);

// ----------------------------------------------------------------------------
// Genotype uncertainty of Q and K. With genotype likelihoods GL_Q, GL_K and a
// prior pi of the genotypes, the program uses at a SNP
//     sum over gQ, gK of w_Q(gQ) w_K(gK) Pr(mixture reads | gQ, gK, f1, f2, H),
//     w_J(g) = pi(g) GL_J(g) / sum over g' of pi(g') GL_J(g'),
// i.e. Pr(mixture reads | reads of Q and K, H). It differs from the joint
// likelihood of all reads by sum pi GL_Q x sum pi GL_K, common to all hypotheses.
// A called genotype is the case of a single genotype with weight 1, and is
// computed exactly as without genotype likelihoods.
// ----------------------------------------------------------------------------

// Log prior of the 10 genotypes of Q or K at a SNP. Uniform: a constant (0 here,
// as the weights are scaled to sum to 1). Hardy-Weinberg with inbreeding F:
// pi(aa) = F p_a + (1 - F) p_a^2, pi(ab) = 2 (1 - F) p_a p_b, with the panel
// frequencies p_a adjusted to (n p_a + 1)/(n + m): n chromosomes in the panel
// (AN, else --prior-n), m alleles at the SNP (those with frequency > 0 and those
// in a genotype with a genotype likelihood > 0; m = 2 at a biallelic SNP).
static void genotype_log_prior(const SNPData *snp, int use_kgl, double lp[10])
{
        int in[4] = {0, 0, 0, 0}, m = 0, g, a;
        double psum = 0.0, p[4];
        for (g = 0; g < 10; g++) lp[g] = 0.0;
        if (global_opts.gl_prior_uniform) return;
        for (a = 0; a < 4; a++) if (snp->AF[a] > 0.0) in[a] = 1;
        for (g = 0; g < 10; g++) {
                if ((snp->q_has_gl && snp->qgl[g] > -INFINITY) || (use_kgl && snp->kgl[g] > -INFINITY))
                        in[GT_A1[g]] = in[GT_A2[g]] = 1;
        }
        for (a = 0; a < 4; a++) if (in[a]) { m++; if (snp->AF[a] > 0.0) psum += snp->AF[a]; }
        double n = snp->prior_n > 0.0 ? snp->prior_n : global_opts.prior_n;
        for (a = 0; a < 4; a++) {
                double pa = (psum > 0.0 && snp->AF[a] > 0.0) ? snp->AF[a] / psum : 0.0;
                p[a] = in[a] ? (n * pa + 1.0) / (n + m) : 0.0;
        }
        double F = global_opts.gl_prior_f < 0.0 ? global_opts.theta : global_opts.gl_prior_f;
        for (g = 0; g < 10; g++) {
                int a1 = GT_A1[g], a2 = GT_A2[g];
                double pr = a1 == a2 ? F * p[a1] + (1.0 - F) * p[a1] * p[a1]
                                     : 2.0 * (1.0 - F) * p[a1] * p[a2];
                lp[g] = pr > 0.0 ? log(pr) : -INFINITY;
        }
}

// Genotypes of one individual with their log weights, prior x GL scaled to sum to 1
static int genotype_weights(const double *gl, const double *lprior, int has_gl, const int called[2],
                            int g_out[10], double lw_out[10], int snp_number, const char *who)
{
        int n = 0;
        if (!has_gl) {
                g_out[0] = genotype_index(called[0], called[1]);
                lw_out[0] = 0.0;
                return 1;
        }
        for (int g = 0; g < 10; g++)
                if (gl[g] > -INFINITY && lprior[g] > -INFINITY) { g_out[n] = g; lw_out[n] = gl[g] + lprior[g]; n++; }
        if (n == 0) {
                fprintf(stderr, "Error: genotype likelihood x prior of %s is zero for every genotype at SNP %d "
                        "(in input order)\n", who, snp_number);
                exit(1);
        }
        double tot = log_sum_exp(lw_out, n);
        for (int i = 0; i < n; i++) lw_out[i] -= tot;
        return n;
}

// Pairs (gQ, gK) of a SNP and their log weights
static void prepare_genotype_pairs(SNPData *snp)
{
        int gq[10], gk[10], nq, nk;
        double wq[10], wk[10];
        double lp[10];
        int use_kgl = snp->k_has_gl && !global_opts.no_victim;
        genotype_log_prior(snp, use_kgl, lp);
        int num = global_snp_data ? (int)(snp - global_snp_data->snps) + 1 : 0;
        nq = genotype_weights(snp->qgl, lp, snp->q_has_gl, snp->suspect_genotype, gq, wq, num, "Q");
        nk = genotype_weights(snp->kgl, lp, use_kgl, snp->victim_genotype, gk, wk, num, "K");
        if (nq * nk == 1) {
                // a single genotype each: keep the genotypes as given (v1.0 computation)
                if (snp->q_has_gl) { snp->suspect_genotype[0] = GT_A1[gq[0]]; snp->suspect_genotype[1] = GT_A2[gq[0]]; }
                if (use_kgl) { snp->victim_genotype[0] = GT_A1[gk[0]]; snp->victim_genotype[1] = GT_A2[gk[0]]; }
                snp->npairs = 1;
                return;
        }
        snp->npairs = nq * nk;
        snp->pair_g = malloc(2 * snp->npairs * sizeof(int));
        snp->pair_lw = malloc(snp->npairs * sizeof(double));
        snp->pair_cache = calloc(snp->npairs, sizeof(double *));
        if (!snp->pair_g || !snp->pair_lw || !snp->pair_cache) {
                fprintf(stderr, "Error: Failed to allocate genotype pairs\n");
                exit(1);
        }
        for (int i = 0; i < nq; i++)
                for (int j = 0; j < nk; j++) {
                        int p = i * nk + j;
                        snp->pair_g[2 * p] = gq[i];
                        snp->pair_g[2 * p + 1] = gk[j];
                        snp->pair_lw[p] = wq[i] + wk[j];
                }
        if (snp->cache) { free(snp->cache); snp->cache = NULL; }
}

// Select pair p: genotypes and cache of the likelihood functions
static void use_pair(SNPData *snp, int p)
{
        snp->suspect_genotype[0] = GT_A1[snp->pair_g[2 * p]];
        snp->suspect_genotype[1] = GT_A2[snp->pair_g[2 * p]];
        snp->victim_genotype[0] = GT_A1[snp->pair_g[2 * p + 1]];
        snp->victim_genotype[1] = GT_A2[snp->pair_g[2 * p + 1]];
        snp->cache = snp->pair_cache[p];
}

// Keep the cache built for pair p (built on first use by the likelihood functions)
static void keep_pair(SNPData *snp, int p)
{
        snp->pair_cache[p] = snp->cache;
        snp->cache = NULL;
}

// Generic function to sum log-likelihood across all SNPs (for functions with f1, f2, error_adj)
double sum_log_likelihood_3param(MultiSNPData *data, double f1_val, double f2_val, double error_adj,
                                  likelihood_func_3param_t single_snp_func)
{
        double total_log_lik = 0.0, v[100];
        int s, p;
        for (s = 0; s < data->numsnps; s++) {
                SNPData *snp = &data->snps[s];
                if (snp->numreads == 0) continue;  // skip unpopulated SNP slots
                if (snp->npairs == 0) prepare_genotype_pairs(snp);
                if (snp->npairs == 1) {
                        total_log_lik += single_snp_func(snp, f1_val, f2_val, error_adj);
                        continue;
                }
                for (p = 0; p < snp->npairs; p++) {
                        use_pair(snp, p);
                        v[p] = snp->pair_lw[p] + single_snp_func(snp, f1_val, f2_val, error_adj);
                        keep_pair(snp, p);
                }
                total_log_lik += log_sum_exp(v, snp->npairs);
        }
        return total_log_lik;
}

// Generic function to sum log-likelihood across all SNPs (for no-suspect functions with f2, error_adj)
double sum_log_likelihood_2param(MultiSNPData *data, double f2_val, double error_adj,
                                  likelihood_func_2param_t single_snp_func)
{
        double total_log_lik = 0.0, v[100];
        int s, p;
        for (s = 0; s < data->numsnps; s++) {
                SNPData *snp = &data->snps[s];
                if (snp->numreads == 0) continue;  // skip unpopulated SNP slots
                if (snp->npairs == 0) prepare_genotype_pairs(snp);
                if (snp->npairs == 1) {
                        total_log_lik += single_snp_func(snp, f2_val, error_adj);
                        continue;
                }
                for (p = 0; p < snp->npairs; p++) {
                        use_pair(snp, p);
                        v[p] = snp->pair_lw[p] + single_snp_func(snp, f2_val, error_adj);
                        keep_pair(snp, p);
                }
                total_log_lik += log_sum_exp(v, snp->npairs);
        }
        return total_log_lik;
}

// Generic function to sum log-likelihood across all SNPs (for cousin functions with f1, f2, error_adj, cousin_k)
double sum_log_likelihood_4param(MultiSNPData *data, double f1_val, double f2_val, double error_adj, int cousin_k,
                                  likelihood_func_4param_t single_snp_func)
{
        double total_log_lik = 0.0, v[100];
        int s, p;
        for (s = 0; s < data->numsnps; s++) {
                SNPData *snp = &data->snps[s];
                if (snp->numreads == 0) continue;  // skip unpopulated SNP slots
                if (snp->npairs == 0) prepare_genotype_pairs(snp);
                if (snp->npairs == 1) {
                        total_log_lik += single_snp_func(snp, f1_val, f2_val, error_adj, cousin_k);
                        continue;
                }
                for (p = 0; p < snp->npairs; p++) {
                        use_pair(snp, p);
                        v[p] = snp->pair_lw[p] + single_snp_func(snp, f1_val, f2_val, error_adj, cousin_k);
                        keep_pair(snp, p);
                }
                total_log_lik += log_sum_exp(v, snp->npairs);
        }
        return total_log_lik;
}

// ============================================================================
// UNIFIED OBJECTIVE FUNCTIONS FOR OPTIMIZATION
// ============================================================================
// These functions use the static opt_context to access data and parameters
// and select the appropriate likelihood function based on hypothesis type and model

// Negative log-likelihood at (f1, f2) for the context's hypothesis and model
static double neg_loglik_at(double f1_opt, double f2_opt)
{
        double loglik;

        // Select appropriate likelihood function based on hypothesis type and model
        if (opt_context->model == CONTAM_POPULATION) {
                switch (opt_context->hypo_type) {
                        case HYPO_SUSPECT:
                                loglik = sum_log_likelihood_3param(opt_context->data, f1_opt, f2_opt, opt_context->params.error_adj,
                                                                   log_suspect_likelihood_single_snp);
                                break;
                        case HYPO_SIBLING:
                                loglik = sum_log_likelihood_3param(opt_context->data, f1_opt, f2_opt, opt_context->params.error_adj,
                                                                   log_sibling_likelihood_single_snp);
                                break;
                        case HYPO_PARENT:
                                loglik = sum_log_likelihood_3param(opt_context->data, f1_opt, f2_opt, opt_context->params.error_adj,
                                                                   log_parent_likelihood_single_snp);
                                break;
                        case HYPO_COUSIN:
                                loglik = sum_log_likelihood_4param(opt_context->data, f1_opt, f2_opt, opt_context->params.error_adj,
                                                                   opt_context->params.cousin_k, log_cousin_likelihood_single_snp);
                                break;
                        case HYPO_UNRELATED:
                                loglik = sum_log_likelihood_3param(opt_context->data, f1_opt, f2_opt, opt_context->params.error_adj,
                                                                   log_unrelated_likelihood_single_snp);
                                break;
                        default:
                                fprintf(stderr, "Error: Invalid hypothesis type for 2D optimization\n");
                                exit(1);
                }
        } else {  // CONTAM_SINGLE_INDIV
                switch (opt_context->hypo_type) {
                        case HYPO_SUSPECT:
                                loglik = sum_log_likelihood_3param(opt_context->data, f1_opt, f2_opt, opt_context->params.error_adj,
                                                                   log_suspect_likelihood_single_indiv_contam_single_snp);
                                break;
                        case HYPO_SIBLING:
                                loglik = sum_log_likelihood_3param(opt_context->data, f1_opt, f2_opt, opt_context->params.error_adj,
                                                                   log_sibling_likelihood_single_indiv_contam_single_snp);
                                break;
                        case HYPO_PARENT:
                                loglik = sum_log_likelihood_3param(opt_context->data, f1_opt, f2_opt, opt_context->params.error_adj,
                                                                   log_parent_likelihood_single_indiv_contam_single_snp);
                                break;
                        case HYPO_COUSIN:
                                loglik = sum_log_likelihood_4param(opt_context->data, f1_opt, f2_opt, opt_context->params.error_adj,
                                                                   opt_context->params.cousin_k, log_cousin_likelihood_single_indiv_contam_single_snp);
                                break;
                        case HYPO_UNRELATED:
                                loglik = sum_log_likelihood_3param(opt_context->data, f1_opt, f2_opt, opt_context->params.error_adj,
                                                                   log_unrelated_likelihood_single_indiv_contam_single_snp);
                                break;
                        default:
                                fprintf(stderr, "Error: Invalid hypothesis type for 2D optimization\n");
                                exit(1);
                }
        }

        return -loglik;  // Negative for minimization
}

// Unified objective function for 2D optimization (f1, f2)
double objective_2d(const double params[])
{
        double f1_opt, f2_opt;
        transform_params_2d(params, &f1_opt, &f2_opt);
        return neg_loglik_at(f1_opt, f2_opt);
}

// Unified objective function for 1D optimization of f1 with f2 = 0 (no-victim mode)
double objective_1d_f1(const double params[])
{
        double f1_opt;
        transform_params_1d(params, &f1_opt);
        return neg_loglik_at(f1_opt, 0.0);
}

// Objective for 1D optimization of f1 with f2 = 1 - f1 (--no-contamination with K)
// f1 = 1/(1 + e^-b), f2 = 1 - f1 = 1/(1 + e^b): finite for every b
static void transform_nocontam(const double params[], double *f1, double *f2)
{
        *f1 = 1.0 / (1.0 + exp(-params[0]));
        *f2 = 1.0 / (1.0 + exp(params[0]));
}

double objective_1d_nocontam(const double params[])
{
        double f1_opt, f2_opt;
        transform_nocontam(params, &f1_opt, &f2_opt);
        return neg_loglik_at(f1_opt, f2_opt);
}

// Unified objective function for 1D optimization (f2 only, for no-suspect)
double objective_1d(const double params[])
{
        double f2_opt;
        transform_params_1d(params, &f2_opt);
        double loglik;

        if (opt_context->model == CONTAM_POPULATION) {
                loglik = sum_log_likelihood_2param(opt_context->data, f2_opt, opt_context->params.error_adj,
                                                   log_nosuspect_likelihood_single_snp);
        } else {  // CONTAM_SINGLE_INDIV
                loglik = sum_log_likelihood_2param(opt_context->data, f2_opt, opt_context->params.error_adj,
                                                   log_nosuspect_likelihood_single_indiv_contam_single_snp);
        }

        return -loglik;
}

// ============================================================================
// GENERIC OPTIMIZATION HELPERS
// ============================================================================

// Generic 2D optimizer: optimize f1 and f2
// Uses opt_context to determine which hypothesis and model to optimize
double optimize_f2_only(double *f2_hat);   // defined below; used for the f1 = 0 boundary

double optimize_f1_f2(double *f1_hat, double *f2_hat)
{
        double x[2], fmin, best_fmin;
        double starts[4][2] = {{opt_context->f1_init, opt_context->f2_init},
                               {0.05, 0.05}, {0.7, 0.1}, {0.05, 0.6}};
        int s;
        double f2_boundary, loglik_boundary;

        // Nelder-Mead with parameter transformation
        // step 0.5, ftol 1e-10 (tight tolerance), max 5000 evaluations
        best_fmin = INFINITY;
        for (s = 0; s < 4; s++) {
                inverse_transform_2d(starts[s][0], starts[s][1], x);
                nelder_mead(x, 2, 0.5, 1e-10, 5000, objective_2d, &fmin);
                if (fmin < best_fmin) {
                        best_fmin = fmin;
                        transform_params_2d(x, f1_hat, f2_hat);
                }
        }

        // f1 = 0 boundary. Every contributor hypothesis (suspect, sibling, parent,
        // cousin, unrelated) reduces to the no-contributor model when f1 = 0, so the
        // no-contributor maximum is a lower bound on this optimization. The interior
        // search uses a softmax transform in which f1 = 0 lies at -infinity, so
        // Nelder-Mead can stop short of it; evaluating the boundary explicitly
        // guarantees that every alternative-contributor likelihood ratio is <= L1.
        loglik_boundary = optimize_f2_only(&f2_boundary);
        if (-loglik_boundary < best_fmin) {
                best_fmin = -loglik_boundary;
                *f1_hat = 0.0;
                *f2_hat = f2_boundary;
        }

        return -best_fmin;
}

// Generic 1D optimizer: optimize f2 only (for no-suspect)
// Uses opt_context to determine which model to optimize
double optimize_f2_only(double *f2_hat)
{
        double x[1], fmin;

        // Nelder-Mead with parameter transformation
        // step 0.5, ftol 1e-10 (tight tolerance), max 5000 evaluations
        double best_fmin = INFINITY;
        double starts[3] = {opt_context->f2_init, 0.05, 0.7};
        int s;
        for (s = 0; s < 3; s++) {
                double f2_start = starts[s];
                if (f2_start <= 0.0) f2_start = 0.01;   // clamp away from boundaries, matching inverse_transform_2d
                if (f2_start >= 1.0) f2_start = 0.99;
                x[0] = log(f2_start / (1.0 - f2_start));
                nelder_mead(x, 1, 0.5, 1e-10, 5000, objective_1d, &fmin);
                if (fmin < best_fmin) {
                        best_fmin = fmin;
                        transform_params_1d(x, f2_hat);
                }
        }

        return -best_fmin;
}

double nosuspect_loglik_novictim(void);   // defined below; used for the f1 = 0 boundary

// Generic 1D optimizer: optimize f1 with f2 fixed at 0 (no-victim mode)
double optimize_f1_only(double *f1_hat)
{
        double x[1], fmin;

        double best_fmin = INFINITY;
        double starts[3] = {opt_context->f1_init, 0.05, 0.7};
        int s;
        for (s = 0; s < 3; s++) {
                double f1_start = starts[s];
                if (f1_start <= 0.0) f1_start = 0.01;   // clamp away from boundaries, matching inverse_transform_2d
                if (f1_start >= 1.0) f1_start = 0.99;
                x[0] = log(f1_start / (1.0 - f1_start));
                nelder_mead(x, 1, 0.5, 1e-10, 5000, objective_1d_f1, &fmin);
                if (fmin < best_fmin) {
                        best_fmin = fmin;
                        transform_params_1d(x, f1_hat);
                }
        }

        // f1 = 0 boundary (logit transform puts it at -infinity): every contributor
        // hypothesis reduces to the no-suspect model, as in optimize_f1_f2
        fmin = -nosuspect_loglik_novictim();
        if (fmin < best_fmin) {
                best_fmin = fmin;
                *f1_hat = 0.0;
        }

        return -best_fmin;
}

// No-suspect null in no-victim mode: pure contamination, no free parameters
double nosuspect_loglik_novictim(void)
{
        if (opt_context->model == CONTAM_POPULATION)
                return sum_log_likelihood_2param(opt_context->data, 0.0, opt_context->params.error_adj,
                                                 log_nosuspect_likelihood_single_snp);
        return sum_log_likelihood_2param(opt_context->data, 0.0, opt_context->params.error_adj,
                                         log_nosuspect_likelihood_single_indiv_contam_single_snp);
}

// --no-contamination with K: optimize f1 with f2 = 1 - f1. The logit transform
// puts both ends of [0, 1] at infinity, so the ends are evaluated explicitly:
// f1 = 0 (all DNA from K; every contributor hypothesis then equals the
// no-contributor model, so every likelihood ratio stays <= L_0) and f1 = 1
// (all DNA from Q or the alternative contributor).
double optimize_f1_nocontam(double *f1_hat, double *f2_hat)
{
        double x[1], fmin, best_fmin = INFINITY;
        double starts[3] = {opt_context->f1_init, 0.05, 0.7};
        double ends[2] = {0.0, 1.0};
        int s;
        for (s = 0; s < 3; s++) {
                double f1_start = starts[s];
                if (f1_start <= 0.0) f1_start = 0.01;
                if (f1_start >= 1.0) f1_start = 0.99;
                x[0] = log(f1_start / (1.0 - f1_start));
                nelder_mead(x, 1, 0.5, 1e-10, 5000, objective_1d_nocontam, &fmin);
                if (fmin < best_fmin) {
                        best_fmin = fmin;
                        transform_nocontam(x, f1_hat, f2_hat);
                }
        }
        for (s = 0; s < 2; s++) {
                fmin = neg_loglik_at(ends[s], 1.0 - ends[s]);
                if (fmin < best_fmin) {
                        best_fmin = fmin;
                        *f1_hat = ends[s];
                        *f2_hat = 1.0 - ends[s];
                }
        }
        return -best_fmin;
}

// ============================================================================
// UNIFIED LIKELIHOOD RATIO FUNCTIONS
// ============================================================================
// NOTE: These functions assume opt_context is already set by the caller
// They use the unified objective functions and set hypothesis types as needed

// Generic likelihood ratio calculator
// Computes LR for suspect vs. alternative hypothesis
// Also returns individual log-likelihoods via output parameters
double compute_likelihood_ratio(HypothesisType alt_hypothesis,
                                 double *f1_hat_suspect, double *f2_hat_suspect,
                                 double *f1_hat_alt, double *f2_hat_alt,
                                 double *loglik_suspect_out, double *loglik_alt_out)
{
        double loglik_suspect, loglik_alt;

        // Optimize suspect hypothesis
        opt_context->hypo_type = HYPO_SUSPECT;
        if (global_opts.no_victim) {
                loglik_suspect = optimize_f1_only(f1_hat_suspect);
                *f2_hat_suspect = 0.0;
        } else {
                loglik_suspect = optimize_f1_f2(f1_hat_suspect, f2_hat_suspect);
        }

        // Optimize alternative hypothesis
        if (alt_hypothesis == HYPO_NOSUSPECT) {
                opt_context->hypo_type = HYPO_NOSUSPECT;
                if (global_opts.no_victim) {
                        loglik_alt = nosuspect_loglik_novictim();  // no free parameters
                        *f2_hat_alt = 0.0;
                } else {
                        loglik_alt = optimize_f2_only(f2_hat_alt);
                }
                *f1_hat_alt = 0.0;  // No suspect means f1=0
        } else {
                opt_context->hypo_type = alt_hypothesis;
                if (global_opts.no_victim) {
                        loglik_alt = optimize_f1_only(f1_hat_alt);
                        *f2_hat_alt = 0.0;
                } else {
                        loglik_alt = optimize_f1_f2(f1_hat_alt, f2_hat_alt);
                }
        }

        // Return individual log-likelihoods if requested
        if (loglik_suspect_out) *loglik_suspect_out = loglik_suspect;
        if (loglik_alt_out) *loglik_alt_out = loglik_alt;

        return loglik_suspect - loglik_alt;
}

// ============================================================================
// COMMAND-LINE ARGUMENT PARSING
// ============================================================================

#define DNAMIXTURE_VERSION "1.1"

// Likelihood ratios, in the order in which they are reported (bit i of lr_mask)
enum { LRB_U, LRB_S, LRB_0, LRB_P, LRB_C, N_LRB };

typedef struct {
        const char *code;       // name in the output, as in the manuscript
        const char *label;      // alternative to Q
        const char *row;        // row label in the details table
        HypothesisType hypo;
} LRDef;

static const LRDef LR_DEFS[N_LRB] = {
        {"L_U", "Q vs. an individual unrelated to Q", "Unrelated individual",  HYPO_UNRELATED},
        {"L_S", "Q vs. a sibling of Q",               "Sibling of Q",          HYPO_SIBLING},
        {"L_0", "Q vs. no alternative contributor",   "No alternative contr.", HYPO_NOSUSPECT},
        {"L_P", "Q vs. a parent or child of Q",       "Parent or child of Q",  HYPO_PARENT},
        {"L_C", "Q vs. a k-th cousin of Q",           "k-th cousin of Q",      HYPO_COUSIN},
};

// Name of a likelihood ratio on the command line -> bit, or -1.
// Manuscript names (LU, LS, L0, LP, LC) and the earlier program names (L1-L5).
static int lr_bit(const char *s)
{
        static const char *names[][3] = {
                {"LU", "L_U", "L5"}, {"LS", "L_S", "L2"}, {"L0", "L_0", "L1"},
                {"LP", "L_P", "L3"}, {"LC", "L_C", "L4"}};
        for (int b = 0; b < N_LRB; b++)
                for (int j = 0; j < 3; j++)
                        if (strcasecmp(s, names[b][j]) == 0) return b;
        return -1;
}

void print_usage(const char *progname)
{
        fprintf(stderr,
"DNAMIXTURE %s: likelihood ratios for a contribution of DNA from a queried\n"
"individual Q to a mixture that may also contain DNA from a known contributor K\n"
"and from unknown contributors U, from sequencing reads at SNPs.\n\n"
"Usage: %s -i <input.json> [options]\n"
"       %s --mpileup <mixture.pileup> | --bam <mixture.bam> --panel <panel.vcf>\n"
"            --q-vcf <Q.vcf> --k-vcf <K.vcf> [options]\n\n"
"Analysis:\n"
"  -i, --infile <path>       Input JSON\n"
"  -o, --outfile <path>      Output file (default: stdout)\n"
"  -l, --lr <list>           Likelihood ratios to report, comma-separated\n"
"                            (default: LU,LS):\n"
"                              LU  Q vs. an individual unrelated to Q\n"
"                              LS  Q vs. a sibling of Q\n"
"                              L0  Q vs. no alternative contributor\n"
"                              LP  Q vs. a parent or child of Q\n"
"                              LC  Q vs. a k-th cousin of Q (see -k)\n"
"  -u, --unknown <model>     Use one model for U: population or individual\n"
"                            (default: both, each likelihood ratio profiled\n"
"                            over the two models)\n"
"  -k, --cousin-k <int>      Degree k of the cousin for LC (default: 1)\n"
"  -t, --theta <value>       Balding-Nichols coancestry coefficient between Q and\n"
"                            the unknown individuals (default: 0)\n"
"  --no-k                    No known contributor: fraction of DNA from K fixed\n"
"                            at 0 (genotypes of K in the input are ignored)\n"
"  --no-contamination        No unknown DNA: fraction of DNA from U fixed at 0\n"
"                            (f2 = 1 - f1; with --no-k, f1 = 1)\n"
"  -e, --error-adj <value>   Additional error e: p'(x|nt) = (p(x|nt) + e)/(1 + 4e)\n"
"                            (default: 0)\n"
"  --gl-prior <hwe|uniform>  Prior of the genotypes of Q and K where genotype\n"
"                            likelihoods are used (default: hwe)\n"
"  --gl-prior-f <value>      Inbreeding coefficient F of the hwe prior\n"
"                            (default: theta)\n"
"  --prior-n <value>         Chromosomes n in the panel: the hwe prior uses the\n"
"                            frequencies (n p + 1)/(n + 2); used unless n is given\n"
"                            by --an-field or by panel_an in JSON input\n"
"                            (default: 100)\n"
"  -f1, -f2 <value>          Starting values of the optimizer for the fractions\n"
"                            of DNA from Q and K (default: 0.2, 0.5)\n"
"  -h, --help                Show this message\n\n"
"Direct input (instead of -i):\n"
"  --bam <path>              Reads of the mixture, BAM (needs a build with htslib)\n"
"  --mpileup <path>          Reads of the mixture, samtools mpileup output\n"
"  --panel <path>            Allele-frequency panel VCF\n"
"  --af-field <name>         INFO field holding the allele frequency (default: AF)\n"
"  --an-field <name>         INFO field holding the number of chromosomes n behind\n"
"                            that frequency (e.g. AN), for --gl-prior hwe\n"
"                            (default: none, n = --prior-n)\n"
"  --q-vcf <path>            Genotypes of Q\n"
"  --q-id <id>               Sample of Q in that VCF (default: its only sample)\n"
"  --k-vcf <path>            Genotypes of K (omit with --no-k)\n"
"  --k-id <id>               Sample of K in that VCF (default: its only sample)\n"
"  --q-gl, --k-gl            Use the genotype likelihoods of the VCF of Q / K\n"
"                            (FORMAT GL, or PL) instead of the called genotypes\n"
"  --q-bam, --k-bam <path>   Reads of Q / K, instead of their VCF: genotype\n"
"                            likelihoods computed from base qualities (htslib)\n"
"  --q-mpileup, --k-mpileup <path>  The same from samtools mpileup output\n"
"  --window-size <int>       One SNP per window of this size, bp (default: 100000)\n"
"  --min-maf <value>         Minimum minor allele frequency in the panel\n"
"                            (default: 0.05)\n"
"  --min-bq <int>            Minimum base quality (default: 13)\n"
"  --min-mq <int>            Minimum mapping quality (default: 30)\n"
"  --max-depth <int>         Downsample sites deeper than this (default: 500)\n"
"  --seed <int>              Seed for downsampling (default: 42)\n"
"  --write-json <path>       Also write the assembled input as JSON\n"
"  --select-only             With --write-json: write the JSON and exit\n",
                DNAMIXTURE_VERSION, progname, progname);
}

// Value of an option, or exit if it is missing
static char *option_value(int argc, char *argv[], int *i)
{
        if (*i + 1 >= argc) {
                fprintf(stderr, "Error: %s requires an argument\n", argv[*i]);
                exit(1);
        }
        return argv[++(*i)];
}

static int is_opt(const char *a, const char *x, const char *y, const char *z)
{
        return strcmp(a, x) == 0 || (y && strcmp(a, y) == 0) || (z && strcmp(a, z) == 0);
}

Options parse_arguments(int argc, char *argv[])
{
        Options opts;
        // Set defaults
        opts.infile = NULL;
        opts.outfile = NULL;
        opts.lr_mask = (1 << LRB_U) | (1 << LRB_S);
        opts.contam_model = CONTAM_POPULATION;
        opts.model_given = 0;
        opts.f1_init = 0.2;
        opts.f2_init = 0.5;
        opts.cousin_k = 1;
        opts.error_adj = 0.0;
        opts.no_victim = 0;
        opts.theta = 0.0;
        opts.no_contam = 0;
        opts.gl_prior_uniform = 0;
        opts.gl_prior_f = -1.0;          // = theta
        opts.prior_n = 100.0;
        opts.an_field = NULL;            // n from --prior-n unless --an-field is given
        opts.bam = opts.mpileup = opts.panel = NULL;
        opts.af_field = "AF";
        opts.suspect_vcf = opts.suspect_id = opts.victim_vcf = opts.victim_id = NULL;
        opts.q_gl = opts.k_gl = 0;
        opts.q_bam = opts.q_mpileup = opts.k_bam = opts.k_mpileup = NULL;
        opts.write_json = NULL;
        opts.select_only = 0;
        opts.window_size = 100000;
        opts.min_maf = 0.05;
        opts.min_bq = 13;
        opts.min_mq = 30;
        opts.max_depth = 500;
        opts.seed = 42;

        // Old option names (suspect, victim, contaminant) are accepted as aliases
        for (int i = 1; i < argc; i++) {
                char *a = argv[i];
                if (is_opt(a, "-i", "--infile", NULL)) {
                        opts.infile = option_value(argc, argv, &i);
                } else if (is_opt(a, "-o", "--outfile", NULL)) {
                        opts.outfile = option_value(argc, argv, &i);
                } else if (is_opt(a, "-l", "--lr", NULL)) {
                        char *list = strdup(option_value(argc, argv, &i)), *tok, *save = NULL;
                        opts.lr_mask = 0;
                        for (tok = strtok_r(list, ",", &save); tok; tok = strtok_r(NULL, ",", &save)) {
                                int b = lr_bit(tok);
                                if (b < 0) {
                                        fprintf(stderr, "Error: unknown likelihood ratio '%s' (use LU, LS, L0, LP or LC)\n", tok);
                                        exit(1);
                                }
                                opts.lr_mask |= 1 << b;
                        }
                        free(list);
                        if (!opts.lr_mask) {
                                fprintf(stderr, "Error: -l/--lr needs at least one likelihood ratio\n");
                                exit(1);
                        }
                } else if (is_opt(a, "-u", "--unknown", "-c") || strcmp(a, "--contaminant") == 0) {
                        char *v = option_value(argc, argv, &i);
                        opts.model_given = 1;
                        if (strcmp(v, "population") == 0) {
                                opts.contam_model = CONTAM_POPULATION;
                        } else if (strcmp(v, "individual") == 0 || strcmp(v, "single_individual") == 0) {
                                opts.contam_model = CONTAM_SINGLE_INDIV;
                        } else {
                                fprintf(stderr, "Error: unknown model for U '%s' (use population or individual)\n", v);
                                exit(1);
                        }
                } else if (strcmp(a, "-f1") == 0) {
                        opts.f1_init = atof(option_value(argc, argv, &i));
                } else if (strcmp(a, "-f2") == 0) {
                        opts.f2_init = atof(option_value(argc, argv, &i));
                } else if (is_opt(a, "-k", "--cousin-k", "--cousin_k")) {
                        opts.cousin_k = atoi(option_value(argc, argv, &i));
                        if (opts.cousin_k < 1) {
                                fprintf(stderr, "Error: -k/--cousin-k must be an integer >= 1\n");
                                exit(1);
                        }
                } else if (is_opt(a, "-e", "--error-adj", "--error_adj")) {
                        opts.error_adj = atof(option_value(argc, argv, &i));
                        if (opts.error_adj < 0.0) {
                                fprintf(stderr, "Error: -e/--error-adj must be >= 0\n");
                                exit(1);
                        }
                } else if (is_opt(a, "-t", "--theta", NULL)) {
                        opts.theta = atof(option_value(argc, argv, &i));
                        if (opts.theta < 0.0 || opts.theta >= 1.0) {
                                fprintf(stderr, "Error: -t/--theta must be in [0, 1)\n");
                                exit(1);
                        }
                } else if (is_opt(a, "--no-k", "--no-victim", NULL)) {
                        opts.no_victim = 1;
                } else if (is_opt(a, "--no-contamination", "--no-u", NULL)) {
                        opts.no_contam = 1;
                } else if (strcmp(a, "--bam") == 0) {
                        opts.bam = option_value(argc, argv, &i);
                } else if (strcmp(a, "--mpileup") == 0) {
                        opts.mpileup = option_value(argc, argv, &i);
                } else if (strcmp(a, "--panel") == 0) {
                        opts.panel = option_value(argc, argv, &i);
                } else if (strcmp(a, "--af-field") == 0) {
                        opts.af_field = option_value(argc, argv, &i);
                } else if (strcmp(a, "--an-field") == 0) {
                        opts.an_field = option_value(argc, argv, &i);
                } else if (strcmp(a, "--gl-prior") == 0) {
                        char *v = option_value(argc, argv, &i);
                        if (strcmp(v, "hwe") == 0) opts.gl_prior_uniform = 0;
                        else if (strcmp(v, "uniform") == 0) opts.gl_prior_uniform = 1;
                        else {
                                fprintf(stderr, "Error: --gl-prior must be hwe or uniform\n");
                                exit(1);
                        }
                } else if (strcmp(a, "--gl-prior-f") == 0) {
                        opts.gl_prior_f = atof(option_value(argc, argv, &i));
                        if (opts.gl_prior_f < 0.0 || opts.gl_prior_f > 1.0) {
                                fprintf(stderr, "Error: --gl-prior-f must be in [0, 1]\n");
                                exit(1);
                        }
                } else if (strcmp(a, "--prior-n") == 0) {
                        opts.prior_n = atof(option_value(argc, argv, &i));
                        if (!(opts.prior_n > 0.0)) {
                                fprintf(stderr, "Error: --prior-n must be > 0\n");
                                exit(1);
                        }
                } else if (is_opt(a, "--q-vcf", "--suspect-vcf", NULL)) {
                        opts.suspect_vcf = option_value(argc, argv, &i);
                } else if (is_opt(a, "--q-id", "--suspect", NULL)) {
                        opts.suspect_id = option_value(argc, argv, &i);
                } else if (is_opt(a, "--k-vcf", "--victim-vcf", NULL)) {
                        opts.victim_vcf = option_value(argc, argv, &i);
                } else if (is_opt(a, "--k-id", "--victim", NULL)) {
                        opts.victim_id = option_value(argc, argv, &i);
                } else if (strcmp(a, "--q-gl") == 0) {
                        opts.q_gl = 1;
                } else if (strcmp(a, "--k-gl") == 0) {
                        opts.k_gl = 1;
                } else if (strcmp(a, "--q-bam") == 0) {
                        opts.q_bam = option_value(argc, argv, &i);
                } else if (strcmp(a, "--q-mpileup") == 0) {
                        opts.q_mpileup = option_value(argc, argv, &i);
                } else if (strcmp(a, "--k-bam") == 0) {
                        opts.k_bam = option_value(argc, argv, &i);
                } else if (strcmp(a, "--k-mpileup") == 0) {
                        opts.k_mpileup = option_value(argc, argv, &i);
                } else if (strcmp(a, "--write-json") == 0) {
                        opts.write_json = option_value(argc, argv, &i);
                } else if (strcmp(a, "--select-only") == 0) {
                        opts.select_only = 1;
                } else if (strcmp(a, "--window-size") == 0) {
                        opts.window_size = atol(option_value(argc, argv, &i));
                } else if (strcmp(a, "--min-maf") == 0) {
                        opts.min_maf = atof(option_value(argc, argv, &i));
                } else if (strcmp(a, "--min-bq") == 0) {
                        opts.min_bq = atoi(option_value(argc, argv, &i));
                } else if (strcmp(a, "--min-mq") == 0) {
                        opts.min_mq = atoi(option_value(argc, argv, &i));
                } else if (strcmp(a, "--max-depth") == 0) {
                        opts.max_depth = atoi(option_value(argc, argv, &i));
                } else if (strcmp(a, "--seed") == 0) {
                        opts.seed = atol(option_value(argc, argv, &i));
                } else if (is_opt(a, "-h", "--help", NULL)) {
                        print_usage(argv[0]);
                        exit(0);
                } else {
                        fprintf(stderr, "Error: unknown option '%s' (see %s --help)\n", a, argv[0]);
                        exit(1);
                }
        }

        if (opts.gl_prior_uniform && opts.gl_prior_f >= 0.0)
                fprintf(stderr, "Note: --gl-prior-f is ignored with --gl-prior uniform\n");

        // Validate required arguments
        int direct = (opts.bam != NULL) + (opts.mpileup != NULL);
        if (direct > 1 || (direct && opts.infile)) {
                fprintf(stderr, "Error: use only one of -i/--infile, --bam and --mpileup\n");
                exit(1);
        }
        int nq = (opts.suspect_vcf != NULL) + (opts.q_bam != NULL) + (opts.q_mpileup != NULL);
        int nk = (opts.victim_vcf != NULL) + (opts.k_bam != NULL) + (opts.k_mpileup != NULL);
        if (!direct && (nq || nk || opts.q_gl || opts.k_gl)) {
                fprintf(stderr, "Error: --q-vcf/--q-bam/--q-mpileup/--q-gl and the K options need --bam or --mpileup\n");
                exit(1);
        }
        if (direct) {
                if (!opts.panel || nq != 1) {
                        fprintf(stderr, "Error: --bam/--mpileup need --panel and one of --q-vcf, --q-bam, --q-mpileup\n");
                        exit(1);
                }
                if (nk > 1) {
                        fprintf(stderr, "Error: use only one of --k-vcf, --k-bam, --k-mpileup\n");
                        exit(1);
                }
                if ((opts.q_gl && !opts.suspect_vcf) || (opts.k_gl && !opts.victim_vcf)) {
                        fprintf(stderr, "Error: --q-gl needs --q-vcf and --k-gl needs --k-vcf\n");
                        exit(1);
                }
                if (!nk && !opts.no_victim) {
                        fprintf(stderr, "Error: no genotypes of K given (--k-vcf, --k-bam or --k-mpileup); "
                                "add --no-k to analyze without a known contributor\n");
                        exit(1);
                }
                if (opts.window_size < 1 || opts.max_depth < 1 || opts.min_maf < 0.0 || opts.min_maf >= 0.5) {
                        fprintf(stderr, "Error: invalid --window-size, --max-depth or --min-maf\n");
                        exit(1);
                }
        } else if (opts.infile == NULL) {
                fprintf(stderr, "Error: an input is required: -i <input.json>, or --bam/--mpileup (see %s --help)\n", argv[0]);
                exit(1);
        }
        if (opts.write_json && !direct) {
                fprintf(stderr, "Error: --write-json needs --bam or --mpileup\n");
                exit(1);
        }
        if (opts.no_contam && opts.no_victim && (opts.lr_mask & (1 << LRB_0))) {
                fprintf(stderr, "Error: L0 is undefined with both --no-k and --no-contamination "
                        "(no DNA would remain under the alternative)\n");
                exit(1);
        }
        if (opts.select_only && !opts.write_json) {
                fprintf(stderr, "Error: --select-only needs --write-json\n");
                exit(1);
        }

        return opts;
}

// Helper function: convert nucleotide character to integer
// Skips leading/trailing whitespace
int nucleotide_to_int(char nuc)
{
        switch(nuc) {
                case 'A': case 'a': return NUC_A;
                case 'C': case 'c': return NUC_C;
                case 'G': case 'g': return NUC_G;
                case 'T': case 't': return NUC_T;
                case ' ': case '\t': case '\n': case '\r':
                        return -1;  // Whitespace - caller should skip
                default:
                        fprintf(stderr, "Error: Invalid nucleotide '%c' (ASCII %d)\n", nuc, (int)nuc);
                        exit(1);
        }
}

// ============================================================================
// LIKELIHOOD RATIOS
// ============================================================================

// Maximum likelihood under one hypothesis and one model for U.
// f1: fraction of DNA from Q or the alternative contributor; f2: from K.
static double fit_hypothesis(HypothesisType h, ContaminantModel m, double *f1, double *f2)
{
        opt_context->model = m;
        opt_context->hypo_type = h;
        if (global_opts.no_contam) {
                if (h == HYPO_NOSUSPECT) {         // all DNA from K; no free parameters
                        *f1 = 0.0;
                        *f2 = 1.0;
                        if (m == CONTAM_POPULATION)
                                return sum_log_likelihood_2param(opt_context->data, 1.0, opt_context->params.error_adj,
                                                                 log_nosuspect_likelihood_single_snp);
                        return sum_log_likelihood_2param(opt_context->data, 1.0, opt_context->params.error_adj,
                                                         log_nosuspect_likelihood_single_indiv_contam_single_snp);
                }
                if (global_opts.no_victim) {       // all DNA from Q or the alternative; no free parameters
                        *f1 = 1.0;
                        *f2 = 0.0;
                        return -neg_loglik_at(1.0, 0.0);
                }
                return optimize_f1_nocontam(f1, f2);
        }
        if (h == HYPO_NOSUSPECT) {
                *f1 = 0.0;
                if (global_opts.no_victim) {
                        *f2 = 0.0;
                        return nosuspect_loglik_novictim();   // no free parameters
                }
                return optimize_f2_only(f2);
        }
        if (global_opts.no_victim) {
                *f2 = 0.0;
                return optimize_f1_only(f1);
        }
        return optimize_f1_f2(f1, f2);
}

static void print_row(FILE *fp, const char *hyp, ContaminantModel m, double ll, double f1, double f2, int f1_free)
{
        char s1[32], s2[32];
        if (f1_free) snprintf(s1, sizeof s1, "%.6f", f1); else snprintf(s1, sizeof s1, "-");
        if (!global_opts.no_victim) snprintf(s2, sizeof s2, "%.6f", f2); else snprintf(s2, sizeof s2, "-");
        fprintf(fp, "  %-24s %-19s %16.6f %10s %10s\n", hyp,
                global_opts.no_contam ? "none (no U)" :
                m == CONTAM_POPULATION ? "population" : "single individual", ll, s1, s2);
}

int calculate_likelihood_ratios(void)
{
        FILE *outfp = stdout;
        if (global_opts.outfile) {
                outfp = fopen(global_opts.outfile, "w");
                if (!outfp) {
                        fprintf(stderr, "Error: Could not open output file %s\n", global_opts.outfile);
                        return 1;
                }
        }

        OptimizationContext context;
        context.data = global_snp_data;
        context.params.error_adj = global_opts.error_adj;
        context.params.cousin_k = global_opts.cousin_k;
        context.f1_init = global_opts.f1_init;
        context.f2_init = global_opts.f2_init;
        context.model = global_opts.contam_model;
        opt_context = &context;

        ContaminantModel models[2] = {CONTAM_POPULATION, CONTAM_SINGLE_INDIV};
        int nm = 2;
        if (global_opts.no_contam) {      // without U the two models for U coincide
                if (global_opts.model_given)
                        fprintf(stderr, "Note: -u is ignored with --no-contamination\n");
                models[0] = CONTAM_POPULATION;
                nm = 1;
        } else if (global_opts.model_given) {
                models[0] = global_opts.contam_model;
                nm = 1;
        }

        // Fit Q, then each requested alternative, under each model for U
        double llq[2], f1q[2], f2q[2];
        double lla[N_LRB][2], f1a[N_LRB][2], f2a[N_LRB][2], loglr[N_LRB];
        fprintf(stderr, "\nFitting the hypotheses...\n");
        for (int j = 0; j < nm; j++)
                llq[j] = fit_hypothesis(HYPO_SUSPECT, models[j], &f1q[j], &f2q[j]);
        double maxq = llq[0];
        for (int j = 1; j < nm; j++) if (llq[j] > maxq) maxq = llq[j];
        for (int b = 0; b < N_LRB; b++) {
                if (!(global_opts.lr_mask & (1 << b))) continue;
                double maxa = -INFINITY;
                for (int j = 0; j < nm; j++) {
                        lla[b][j] = fit_hypothesis(LR_DEFS[b].hypo, models[j], &f1a[b][j], &f2a[b][j]);
                        if (lla[b][j] > maxa) maxa = lla[b][j];
                }
                loglr[b] = maxq - maxa;
        }

        // Header
        long nreads = 0;
        for (int i = 0; i < global_snp_data->numsnps; i++) nreads += global_snp_data->snps[i].numreads;
        const char *src = global_opts.infile ? global_opts.infile
                        : (global_opts.bam ? global_opts.bam : global_opts.mpileup);
        fprintf(outfp, "DNAMIXTURE %s: likelihood ratios for a contribution of DNA from Q\n", DNAMIXTURE_VERSION);
        fprintf(outfp, "Input: %s (%d SNPs, %ld reads); %s; %stheta = %g\n", src,
                global_snp_data->numsnps, nreads,
                global_opts.no_victim ? "no K (fraction of DNA from K fixed at 0)" : "K present",
                global_opts.no_contam ? "no U (fraction of DNA from U fixed at 0); " : "",
                global_opts.theta);
        int nqgl = 0, nkgl = 0, n_an = 0;
        for (int i = 0; i < global_snp_data->numsnps; i++) {
                SNPData *snp = &global_snp_data->snps[i];
                if (snp->numreads == 0) continue;
                int q = snp->q_has_gl, k = snp->k_has_gl && !global_opts.no_victim;
                nqgl += q;
                nkgl += k;
                n_an += (q || k) && snp->prior_n > 0.0;
        }
        if (nqgl || nkgl) {
                fprintf(outfp, "Genotype likelihoods used for Q at %d SNPs and for K at %d SNPs; called genotypes elsewhere\n",
                        nqgl, nkgl);
                if (global_opts.gl_prior_uniform)
                        fprintf(outfp, "Genotype prior: uniform\n");
                else if (n_an == 0)
                        fprintf(outfp, "Genotype prior: Hardy-Weinberg, F = %g; panel frequencies p as "
                                "(n p + 1)/(n + 2) at a biallelic SNP, n = %g\n",
                                global_opts.gl_prior_f < 0.0 ? global_opts.theta : global_opts.gl_prior_f,
                                global_opts.prior_n);
                else
                        fprintf(outfp, "Genotype prior: Hardy-Weinberg, F = %g; panel frequencies p as "
                                "(n p + 1)/(n + 2) at a biallelic SNP, n from the panel at %d SNPs, else n = %g\n",
                                global_opts.gl_prior_f < 0.0 ? global_opts.theta : global_opts.gl_prior_f,
                                n_an, global_opts.prior_n);
        }
        fprintf(outfp, "\n");

        // Summary
        if (global_opts.no_contam)
                fprintf(outfp, "Natural-log likelihood ratios, no unknown DNA:\n");
        else if (nm == 2)
                fprintf(outfp, "Natural-log likelihood ratios, each profiled over the model for U:\n");
        else
                fprintf(outfp, "Natural-log likelihood ratios, %s model for U:\n",
                        models[0] == CONTAM_POPULATION ? "population" : "single-individual");
        for (int b = 0; b < N_LRB; b++) {
                if (!(global_opts.lr_mask & (1 << b))) continue;
                char lab[64];
                if (b == LRB_C) snprintf(lab, sizeof lab, "(Q vs. a cousin of Q, k = %d)", global_opts.cousin_k);
                else snprintf(lab, sizeof lab, "(%s)", LR_DEFS[b].label);
                fprintf(outfp, "  log %-4s %-40s %14.4f\n", LR_DEFS[b].code, lab, loglr[b]);
        }
        fprintf(outfp, "Positive values favor a contribution from Q.\n\n");

        // Details
        if (global_opts.no_contam)
                fprintf(outfp, "Details. f1: fraction of DNA from Q or the alternative contributor; f2: from K;\n"
                               "no DNA from U (f2 = 1 - f1).\n");
        else
                fprintf(outfp, "Details. f1: fraction of DNA from Q or the alternative contributor; f2: from K;\n"
                               "1 - f1 - f2: from U.\n");
        fprintf(outfp, "  %-24s %-19s %16s %10s %10s\n", "Hypothesis", "Model for U", "log likelihood", "f1", "f2");
        for (int j = 0; j < nm; j++)
                print_row(outfp, "Q contributed", models[j], llq[j], f1q[j], f2q[j], 1);
        for (int b = 0; b < N_LRB; b++) {
                if (!(global_opts.lr_mask & (1 << b))) continue;
                char row[32];
                if (b == LRB_C) snprintf(row, sizeof row, "Cousin of Q (k = %d)", global_opts.cousin_k);
                else snprintf(row, sizeof row, "%s", LR_DEFS[b].row);
                for (int j = 0; j < nm; j++)
                        print_row(outfp, row, models[j], lla[b][j], f1a[b][j], f2a[b][j], b != LRB_0);
        }
        if (nm == 2)
                fprintf(outfp, "log L_X = max over models (Q contributed) - max over models (alternative X)\n");
        else
                fprintf(outfp, "log L_X = log likelihood (Q contributed) - log likelihood (alternative X)\n");

        if (outfp != stdout) {
                fclose(outfp);
                fprintf(stderr, "Results written to %s\n", global_opts.outfile);
        }
        return 0;
}

int main(int argc, char *argv[])
{
        global_opts = parse_arguments(argc, argv);

        fprintf(stderr, "DNAMIXTURE %s\n", DNAMIXTURE_VERSION);
        if (global_opts.bam || global_opts.mpileup) {
                load_direct_input();
                if (global_opts.write_json) write_json_input(global_opts.write_json);
                if (global_opts.select_only) {
                        fprintf(stderr, "Marker selection written; exiting (--select-only)\n");
                        return 0;
                }
        } else {
                parse_data();
        }

        int rc = calculate_likelihood_ratios();

        if (global_snp_data) free_multisnp_data(global_snp_data);
        return rc;
}
