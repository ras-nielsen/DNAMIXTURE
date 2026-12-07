#ifndef JSON_PARSER_H
#define JSON_PARSER_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Nucleotide encoding
#define NUC_A 0
#define NUC_C 1
#define NUC_G 2
#define NUC_T 3

// Forward declarations of types defined in testfunc.c
typedef struct {
    int nucleotide;      // observed nucleotide: 0=A, 1=C, 2=G, 3=T
    double quality;      // phred quality score (0-60 typical range)
} Read;

typedef struct {
    int victim_genotype[2];    // genotype of K at this SNP
    int suspect_genotype[2];   // genotype of Q at this SNP
    Read *reads;               // array of reads at this SNP
    int numreads;              // number of reads at this SNP
    double AF[4];              // allele frequencies [A, C, G, T]
    double *cache;             // precomputed f-independent log-likelihood terms
    // Genotype likelihoods (GLs): natural-log Pr(reads of Q | g) and Pr(reads of K | g)
    // over the 10 unordered genotypes (AA, AC, AG, AT, CC, CG, CT, GG, GT, TT);
    // -infinity = genotype excluded. Used instead of the genotypes when has_gl is set.
    double qgl[10], kgl[10];
    int q_has_gl, k_has_gl;
    double prior_n;            // chromosomes in the panel (AN) for the genotype prior; 0 = --prior-n
    // Genotype pairs (Q, K) summed over, prepared on first use (npairs = 0: not yet)
    int npairs;
    int *pair_g;               // pair p: genotype index of Q = pair_g[2p], of K = pair_g[2p+1]
    double *pair_lw;           // log weight of the pair: prior x GL of Q and of K, scaled to sum to 1
    double **pair_cache;       // cache of each pair
} SNPData;

typedef struct {
    SNPData *snps;       // array of SNP data
    int numsnps;         // total number of SNPs
} MultiSNPData;

typedef struct {
    char *infile;                     // Input JSON file path
    char *outfile;                    // Output file path (NULL = stdout)
    int lr_mask;                      // likelihood ratios to report (bit i = LR type i)
    int contam_model;                 // model for U when model_given
    int model_given;                  // 1 = -u given: one model for U; 0 = profile over both
    double f1_init;                   // Initial f1 value
    double f2_init;                   // Initial f2 value
    int cousin_k;                     // Cousin degree (for L4)
    double error_adj;                 // Error adjustment parameter
    int no_victim;                    // 1 = no K (--no-k): f2 fixed at 0, 1D optimization of f1
    double theta;                     // coancestry theta between Q and unknown alleles (default 0)
    int no_contam;                    // 1 = --no-contamination: fraction of DNA from U fixed at 0
    // Prior of the genotypes of Q and K when genotype likelihoods are used
    int gl_prior_uniform;             // 1 = uniform; 0 = Hardy-Weinberg with inbreeding F (default)
    double gl_prior_f;                // F; negative = theta (default)
    double prior_n;                   // chromosomes n in (n p + 1)/(n + 2) when the panel has no AN
    char *an_field;                   // INFO field holding n (default AN; NULL = not read)
    // Direct input (instead of -i): reads, genotype VCFs and an allele-frequency panel
    char *bam;                        // BAM of the mixture (htslib build)
    char *mpileup;                    // samtools mpileup text of the mixture
    char *panel;                      // allele-frequency panel VCF
    char *af_field;                   // INFO field holding the allele frequency
    char *suspect_vcf, *suspect_id;   // genotypes of Q (sample id optional)
    char *victim_vcf, *victim_id;     // genotypes of K (optional)
    int q_gl, k_gl;                   // use genotype likelihoods (GL/PL) of the VCF of Q / K
    char *q_bam, *q_mpileup;          // reads of Q: genotype likelihoods computed from them
    char *k_bam, *k_mpileup;          // reads of K: genotype likelihoods computed from them
    char *write_json;                 // write the assembled input as JSON
    int select_only;                  // write the JSON and exit, no analysis
    long window_size;                 // one analysis SNP per window
    double min_maf;                   // minimum minor allele frequency of a panel site (strict)
    int min_bq, min_mq, max_depth;    // base/mapping quality, per-site depth cap
    long seed;                        // seed for random choices among tied sites and downsampling
} Options;

// Hash table for fast allele frequency lookup
typedef struct PopFreqNode {
        char *position_key;           // e.g., "10:1978952"
        double AF[4];                 // Allele frequencies [A, C, G, T]
        struct PopFreqNode *next;     // For chaining
} PopFreqNode;

typedef struct {
        PopFreqNode **buckets;
        int size;                     // Number of buckets
        int count;                    // Number of entries
} PopFreqHashTable;


// External global variables
extern PopFreqHashTable *global_popfreq_table;
extern MultiSNPData *global_snp_data;
extern Options global_opts;

// External functions from testfunc.c needed by parser
extern MultiSNPData* allocate_multisnp_data(int numsnps);
extern void allocate_snp_reads(SNPData *snp, int numreads);
extern void set_snp_read(SNPData *snp, int read_idx, int nucleotide, double quality);
extern void set_snp_af(SNPData *snp, double af[4]);
extern void set_snp_genotypes(SNPData *snp, int victim_g1, int victim_g2, int suspect_g1, int suspect_g2);
extern void set_snp_gl(SNPData *snp, int is_k, const double log_gl[10]);
extern int genotype_index(int a1, int a2);
extern int nucleotide_to_int(char nuc);

// File loading
char* load_file(const char *filename, size_t *file_size);

// JSON parsing helper functions
char* find_string(char *haystack, const char *needle);
char* skip_whitespace(char *p);
char* parse_quoted_string(char **p);
double parse_number(char **p);
char* skip_json_value(char *p);
int string_to_nucleotide(const char *str);

// Hash table functions
unsigned int hash_position_key(const char *key, int table_size);
PopFreqHashTable* create_popfreq_table(int size);
void insert_popfreq(PopFreqHashTable *table, const char *position_key, double AF[4]);
int lookup_popfreq(PopFreqHashTable *table, const char *position_key, double AF[4]);
void free_popfreq_table(PopFreqHashTable *table);

// JSON parsing functions
void parse_population_freqs(char *json_start);
int lookup_population_freqs(char *json_start, const char *position_key, double AF[4]);
int count_positions(char *json_start);
char* parse_position_entry(char *p, int snp_idx, char *json_start);
int parse_data(void);

#endif // JSON_PARSER_H
