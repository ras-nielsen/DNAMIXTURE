#ifndef DIRECT_INPUT_H
#define DIRECT_INPUT_H

// Direct input: builds the same SNP data as the JSON parser from a BAM (htslib
// build) or a samtools mpileup text file, genotype VCFs and an allele-frequency
// panel VCF. Mirrors tools/dnamixture_prep.py of forensic-mixture-simulations.

// Fills global_snp_data and global_random_snps from global_opts
int load_direct_input(void);

// Writes the loaded data in DNAMIXTURE's JSON input format
void write_json_input(const char *path);

#endif // DIRECT_INPUT_H
