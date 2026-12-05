// Direct input from BAM / mpileup text, genotype VCFs and an allele-frequency
// panel VCF. One analysis SNP per window: among panel SNPs with the required
// genotypes and at least one read, the one with panel AF closest to 0.5 (the
// selection of helpers/selector.py in forensic-mixture-simulations, applied to
// all panel SNPs). One random panel SNP per window is used for the population
// match test. Reads are piled up as by `samtools mpileup -B -q MQ -Q BQ -d 8000`.
// The result fills the same structures as the JSON parser.

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include "json_parser.h"
#include "direct_input.h"

#ifdef HAVE_HTSLIB
#include <htslib/hts.h>
#include <htslib/vcf.h>
#include <htslib/sam.h>
#endif

// ============================================================================
// Small utilities
// ============================================================================

static void die(const char *msg, const char *arg)
{
        if (arg) fprintf(stderr, "Error: %s %s\n", msg, arg);
        else fprintf(stderr, "Error: %s\n", msg);
        exit(1);
}

static void *xrealloc(void *p, size_t n)
{
        p = realloc(p, n);
        if (!p && n) die("out of memory", NULL);
        return p;
}

static int nuc_index(char c)
{
        switch (c) {
                case 'A': return NUC_A;
                case 'C': return NUC_C;
                case 'G': return NUC_G;
                case 'T': return NUC_T;
                default: return -1;
        }
}

static const char NUC_CHARS[4] = {'A', 'C', 'G', 'T'};

// Own random stream (splitmix64), so the population match test's generator
// is not disturbed and a run from the written JSON reproduces this run.
static uint64_t rng_state;

static void rng_seed(long seed)
{
        rng_state = (uint64_t)seed * 0x9E3779B97F4A7C15ULL + 0x632BE59BD9B4E019ULL;
}

static uint64_t rng_next(void)
{
        uint64_t z = (rng_state += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
}

static size_t rng_below(size_t n)
{
        return (size_t)(rng_next() % n);
}

// Contig names, in panel order
typedef struct {
        char **names;
        long *lengths;     // 0 = unknown
        int n, cap;
} NameList;

static int names_find(NameList *l, const char *name)
{
        for (int i = 0; i < l->n; i++)
                if (strcmp(l->names[i], name) == 0) return i;
        return -1;
}

static int names_add(NameList *l, const char *name, long length)
{
        int i = names_find(l, name);
        if (i >= 0) return i;
        if (l->n == l->cap) {
                l->cap = l->cap ? 2 * l->cap : 64;
                l->names = xrealloc(l->names, l->cap * sizeof(char *));
                l->lengths = xrealloc(l->lengths, l->cap * sizeof(long));
        }
        l->names[l->n] = strdup(name);
        l->lengths[l->n] = length;
        return l->n++;
}

// ============================================================================
// Sites and a (contig, position) hash map
// ============================================================================

typedef struct {
        int contig;          // index into panel contig list
        long pos;            // 1-based
        char ref, alt;
        double af;           // panel AF (single precision, as stored in VCF)
        int sgt[2], vgt[2];  // genotypes as nucleotide indices, -1 = missing
        int s_seen, v_seen;  // first VCF record at this position handled
} Site;

typedef struct {
        Site *s;
        int n, cap;
} SiteList;

static void sites_push(SiteList *l, Site s)
{
        if (l->n == l->cap) {
                l->cap = l->cap ? 2 * l->cap : 1024;
                l->s = xrealloc(l->s, l->cap * sizeof(Site));
        }
        l->s[l->n++] = s;
}

typedef struct {
        int64_t *keys;
        int *vals;
        size_t cap;
} SiteMap;

static int64_t site_key(int contig, long pos)
{
        return ((int64_t)contig << 32) | (int64_t)pos;
}

static size_t key_hash(int64_t k, size_t cap)
{
        uint64_t z = (uint64_t)k * 0x9E3779B97F4A7C15ULL;
        return (size_t)(z ^ (z >> 29)) & (cap - 1);
}

static void map_build(SiteMap *m, SiteList *l)
{
        m->cap = 16;
        while (m->cap < 2 * (size_t)l->n + 16) m->cap <<= 1;
        m->keys = malloc(m->cap * sizeof(int64_t));
        m->vals = malloc(m->cap * sizeof(int));
        for (size_t i = 0; i < m->cap; i++) m->vals[i] = -1;
        for (int i = 0; i < l->n; i++) {
                int64_t k = site_key(l->s[i].contig, l->s[i].pos);
                size_t h = key_hash(k, m->cap);
                while (m->vals[h] >= 0) h = (h + 1) & (m->cap - 1);
                m->keys[h] = k;
                m->vals[h] = i;
        }
}

static int map_get(SiteMap *m, int contig, long pos)
{
        if (contig < 0 || !m->cap) return -1;
        int64_t k = site_key(contig, pos);
        size_t h = key_hash(k, m->cap);
        while (m->vals[h] >= 0) {
                if (m->keys[h] == k) return m->vals[h];
                h = (h + 1) & (m->cap - 1);
        }
        return -1;
}

static void map_free(SiteMap *m)
{
        free(m->keys);
        free(m->vals);
        m->keys = NULL;
        m->vals = NULL;
        m->cap = 0;
}

// ============================================================================
// Candidate sites from the panel, grouped in windows; one random background
// SNP per window
// ============================================================================

static NameList panel_contigs;
static SiteList analysis, background;  // analysis: all candidate sites
static SiteList window;              // candidates of the current window
static int win_contig = -1;
static long win_index = -1, last_pos = -1;

static void flush_window(void)
{
        if (window.n == 0) return;
        for (int i = 0; i < window.n; i++) sites_push(&analysis, window.s[i]);
        sites_push(&background, window.s[rng_below(window.n)]);
        window.n = 0;
}

// One panel record; allowed[] marks contigs shared with the reads
static void panel_record(int contig, const int *allowed, long pos, const char *ref,
                         const char *alt, int n_alt, int af_found, double af)
{
        if (!allowed[contig]) return;
        if (contig == win_contig && pos < last_pos)
                die("panel VCF is not sorted by position on contig", panel_contigs.names[contig]);
        if (n_alt != 1 || strlen(ref) != 1 || strlen(alt) != 1) return;
        if (nuc_index(ref[0]) < 0 || nuc_index(alt[0]) < 0) return;
        if (!af_found) return;
        if (!(af > global_opts.min_maf && af < 1.0 - global_opts.min_maf)) return;

        long w = pos / global_opts.window_size;
        if (contig != win_contig || w != win_index) {
                flush_window();
                win_contig = contig;
                win_index = w;
        }
        last_pos = pos;
        Site s;
        memset(&s, 0, sizeof(s));
        s.contig = contig;
        s.pos = pos;
        s.ref = ref[0];
        s.alt = alt[0];
        s.af = af;
        s.sgt[0] = s.sgt[1] = s.vgt[0] = s.vgt[1] = -1;
        sites_push(&window, s);
}

// Random subset of a site list
static void limit_sites(SiteList *l, int limit)
{
        if (limit < 0 || l->n <= limit) return;
        for (int i = 0; i < limit; i++) {
                int j = i + (int)rng_below(l->n - i);
                Site t = l->s[i];
                l->s[i] = l->s[j];
                l->s[j] = t;
        }
        l->n = limit;
}

// ============================================================================
// Plain-text VCF reading (always available)
// ============================================================================

static char *next_field(char **p, char sep)
{
        char *start = *p;
        if (!start) return NULL;
        char *e = strchr(start, sep);
        if (e) {
                *e = '\0';
                *p = e + 1;
        } else {
                *p = NULL;
        }
        return start;
}

static void chomp(char *s)
{
        size_t n = strlen(s);
        while (n && (s[n - 1] == '\n' || s[n - 1] == '\r')) s[--n] = '\0';
}

static FILE *open_text(const char *path)
{
        size_t n = strlen(path);
        if (n > 3 && strcmp(path + n - 3, ".gz") == 0)
                die("compressed input needs a build with htslib; decompress it first:", path);
        FILE *fp = fopen(path, "r");
        if (!fp) die("cannot open", path);
        return fp;
}

#ifndef HAVE_HTSLIB   // plain-text VCF readers; the htslib build reads VCFs with htslib
// Value of key in an INFO string, as single precision like htslib/pysam
static int info_float(char *info, const char *key, double *val)
{
        size_t kl = strlen(key);
        char *p = info;
        while (p && *p) {
                char *item = p;
                char *e = strchr(p, ';');
                p = e ? e + 1 : NULL;
                if (strncmp(item, key, kl) == 0 && item[kl] == '=') {
                        char *end;
                        double v = strtod(item + kl + 1, &end);
                        if (end == item + kl + 1) return 0;
                        *val = (double)(float)v;
                        return 1;
                }
        }
        return 0;
}

static void text_panel_contigs(const char *path)
{
        FILE *fp = open_text(path);
        char *line = NULL;
        size_t cap = 0;
        while (getline(&line, &cap, fp) > 0) {
                if (line[0] != '#') break;
                if (strncmp(line, "##contig=<", 10) == 0) {
                        char *id = strstr(line, "ID=");
                        if (!id) continue;
                        id += 3;
                        char name[256];
                        size_t k = 0;
                        while (id[k] && id[k] != ',' && id[k] != '>' && k < sizeof(name) - 1) {
                                name[k] = id[k];
                                k++;
                        }
                        name[k] = '\0';
                        char *len = strstr(line, "length=");
                        names_add(&panel_contigs, name, len ? atol(len + 7) : 0);
                }
        }
        free(line);
        fclose(fp);
}

static void text_select_sites(const char *path, const int *allowed)
{
        FILE *fp = open_text(path);
        char *line = NULL;
        size_t cap = 0;
        while (getline(&line, &cap, fp) > 0) {
                if (line[0] == '#') continue;
                chomp(line);
                char *p = line;
                char *chrom = next_field(&p, '\t');
                char *pos = next_field(&p, '\t');
                next_field(&p, '\t');                  // ID
                char *ref = next_field(&p, '\t');
                char *alt = next_field(&p, '\t');
                next_field(&p, '\t');                  // QUAL
                next_field(&p, '\t');                  // FILTER
                char *info = next_field(&p, '\t');
                if (!info) continue;
                int c = names_find(&panel_contigs, chrom);
                if (c < 0) continue;                   // not declared in the header
                int n_alt = strcmp(alt, ".") == 0 ? 0 : 1;
                for (char *q = alt; *q; q++) if (*q == ',') n_alt++;
                double af = 0.0;
                int found = info_float(info, global_opts.af_field, &af);
                panel_record(c, allowed, atol(pos), ref, alt, n_alt, found, af);
        }
        flush_window();
        free(line);
        fclose(fp);
}

// Genotypes of one sample at the selected sites (first record per position)
static void text_genotypes(const char *path, const char *sample, const char *label,
                           SiteMap *maps[], SiteList *lists[], int nmaps, int which)
{
        FILE *fp = open_text(path);
        char *line = NULL;
        size_t cap = 0;
        int col = -1, nsamples = 0, mismatched = 0;
        while (getline(&line, &cap, fp) > 0) {
                chomp(line);
                if (strncmp(line, "##", 2) == 0) continue;
                if (line[0] == '#') {
                        char *p = line;
                        for (int i = 0; i < 9; i++) next_field(&p, '\t');
                        int idx = 0;
                        char *name;
                        while ((name = next_field(&p, '\t')) != NULL) {
                                if (sample ? strcmp(name, sample) == 0 : idx == 0) col = idx;
                                idx++;
                        }
                        nsamples = idx;
                        if (!sample && nsamples != 1) {
                                fprintf(stderr, "Error: %s VCF has %d samples; use --%s to pick one.\n",
                                        label, nsamples, label);
                                exit(1);
                        }
                        if (col < 0) {
                                fprintf(stderr, "Error: sample %s not found in %s VCF.\n", sample, label);
                                exit(1);
                        }
                        continue;
                }
                if (col < 0) die("no #CHROM header line before the records of", path);
                char *p = line;
                char *chrom = next_field(&p, '\t');
                char *pos_s = next_field(&p, '\t');
                int c = names_find(&panel_contigs, chrom);
                if (c < 0 || !pos_s) continue;
                long pos = atol(pos_s);
                Site *hit[2] = {NULL, NULL};
                int any = 0;
                for (int m = 0; m < nmaps; m++) {
                        int i = map_get(maps[m], c, pos);
                        if (i >= 0) {
                                Site *s = &lists[m]->s[i];
                                int *seen = which ? &s->v_seen : &s->s_seen;
                                if (!*seen) {
                                        hit[m] = s;
                                        any = 1;
                                }
                        }
                }
                if (!any) continue;
                for (int m = 0; m < nmaps; m++) if (hit[m]) *(which ? &hit[m]->v_seen : &hit[m]->s_seen) = 1;
                Site *s = hit[0] ? hit[0] : hit[1];

                next_field(&p, '\t');                  // ID
                char *ref = next_field(&p, '\t');
                char *alt = next_field(&p, '\t');
                next_field(&p, '\t');                  // QUAL
                next_field(&p, '\t');                  // FILTER
                next_field(&p, '\t');                  // INFO
                char *format = next_field(&p, '\t');
                if (!format) continue;

                // alleles must be a subset of the panel's {ref, alt}
                char *alleles[64];
                int na = 0;
                alleles[na++] = ref;
                if (strcmp(alt, ".") != 0) {
                        char *q = alt;
                        char *a;
                        while ((a = next_field(&q, ',')) != NULL && na < 64) alleles[na++] = a;
                }
                int ok = 1;
                for (int i = 0; i < na; i++) {
                        if (strlen(alleles[i]) != 1 || (alleles[i][0] != s->ref && alleles[i][0] != s->alt)) ok = 0;
                }
                if (!ok) {
                        mismatched++;
                        continue;
                }

                int gt_idx = -1, k = 0;
                char *f;
                char *fp2 = format;
                while ((f = next_field(&fp2, ':')) != NULL) {
                        if (strcmp(f, "GT") == 0) gt_idx = k;
                        k++;
                }
                if (gt_idx < 0) continue;
                char *sv = NULL;
                for (int i = 0; i <= col; i++) sv = next_field(&p, '\t');
                if (!sv) continue;
                char *gt = NULL;
                for (int i = 0; i <= gt_idx; i++) gt = next_field(&sv, ':');
                if (!gt) continue;

                int a[2], n = 0, missing = 0;
                char *q = gt;
                while (*q) {
                        if (*q == '/' || *q == '|') {
                                q++;
                                continue;
                        }
                        if (*q == '.') {
                                missing = 1;
                                q++;
                        } else {
                                long v = strtol(q, &q, 10);
                                if (n < 2) a[n] = (int)v;
                        }
                        n++;
                }
                if (n != 2 || missing || a[0] >= na || a[1] >= na) continue;
                int g0 = nuc_index(alleles[a[0]][0]), g1 = nuc_index(alleles[a[1]][0]);
                for (int m = 0; m < nmaps; m++) {
                        if (!hit[m]) continue;
                        int *g = which ? hit[m]->vgt : hit[m]->sgt;
                        g[0] = g0;
                        g[1] = g1;
                }
        }
        if (mismatched) fprintf(stderr, "%s: skipped %d sites whose alleles disagree with the panel\n", label, mismatched);
        free(line);
        fclose(fp);
}

#endif

// ============================================================================
// htslib VCF reading
// ============================================================================

#ifdef HAVE_HTSLIB
static void hts_panel_contigs(const char *path, bcf_hdr_t **hdr_out, htsFile **fp_out)
{
        htsFile *fp = hts_open(path, "r");
        if (!fp) die("cannot open", path);
        bcf_hdr_t *hdr = bcf_hdr_read(fp);
        if (!hdr) die("cannot read the header of", path);
        int n = 0;
        const char **seqs = bcf_hdr_seqnames(hdr, &n);
        for (int i = 0; i < n; i++) {
                int rid = bcf_hdr_name2id(hdr, seqs[i]);
                long len = rid >= 0 ? (long)hdr->id[BCF_DT_CTG][rid].val->info[0] : 0;
                names_add(&panel_contigs, seqs[i], len);
        }
        free(seqs);
        *hdr_out = hdr;
        *fp_out = fp;
}

static void hts_select_sites(htsFile *fp, bcf_hdr_t *hdr, const int *allowed)
{
        bcf1_t *rec = bcf_init();
        float *dst = NULL;
        int ndst = 0;
        while (bcf_read(fp, hdr, rec) == 0) {
                bcf_unpack(rec, BCF_UN_STR | BCF_UN_INFO);
                int c = names_find(&panel_contigs, bcf_seqname(hdr, rec));
                if (c < 0) continue;
                double af = 0.0;
                int found = 0;
                int r = bcf_get_info_float(hdr, rec, global_opts.af_field, &dst, &ndst);
                if (r > 0 && !bcf_float_is_missing(dst[0])) {
                        af = (double)dst[0];
                        found = 1;
                }
                const char *alt = rec->n_allele > 1 ? rec->d.allele[1] : ".";
                panel_record(c, allowed, (long)rec->pos + 1, rec->d.allele[0], alt,
                             rec->n_allele - 1, found, af);
        }
        flush_window();
        free(dst);
        bcf_destroy(rec);
}

static void hts_genotypes(const char *path, const char *sample, const char *label,
                          SiteMap *maps[], SiteList *lists[], int nmaps, int which)
{
        htsFile *fp = hts_open(path, "r");
        if (!fp) die("cannot open", path);
        bcf_hdr_t *hdr = bcf_hdr_read(fp);
        if (!hdr) die("cannot read the header of", path);
        int ns = bcf_hdr_nsamples(hdr), col;
        if (!sample) {
                if (ns != 1) {
                        fprintf(stderr, "Error: %s VCF has %d samples; use --%s to pick one.\n", label, ns, label);
                        exit(1);
                }
                col = 0;
        } else {
                col = bcf_hdr_id2int(hdr, BCF_DT_SAMPLE, sample);
                if (col < 0) {
                        fprintf(stderr, "Error: sample %s not found in %s VCF.\n", sample, label);
                        exit(1);
                }
        }
        bcf1_t *rec = bcf_init();
        int32_t *gt = NULL;
        int ngt = 0, mismatched = 0;
        while (bcf_read(fp, hdr, rec) == 0) {
                int c = names_find(&panel_contigs, bcf_seqname(hdr, rec));
                long pos = (long)rec->pos + 1;
                Site *hit[2] = {NULL, NULL};
                int any = 0;
                for (int m = 0; m < nmaps; m++) {
                        int i = map_get(maps[m], c, pos);
                        if (i >= 0) {
                                Site *s = &lists[m]->s[i];
                                if (!(which ? s->v_seen : s->s_seen)) {
                                        hit[m] = s;
                                        any = 1;
                                }
                        }
                }
                if (!any) continue;
                for (int m = 0; m < nmaps; m++) if (hit[m]) *(which ? &hit[m]->v_seen : &hit[m]->s_seen) = 1;
                Site *s = hit[0] ? hit[0] : hit[1];

                bcf_unpack(rec, BCF_UN_ALL);
                int ok = 1;
                for (int i = 0; i < rec->n_allele; i++) {
                        const char *a = rec->d.allele[i];
                        if (strlen(a) != 1 || (a[0] != s->ref && a[0] != s->alt)) ok = 0;
                }
                if (!ok) {
                        mismatched++;
                        continue;
                }
                int n = bcf_get_genotypes(hdr, rec, &gt, &ngt);
                if (n <= 0) continue;
                int per = n / ns;
                int32_t *g = gt + col * per;
                int ploidy = 0, missing = 0, a[2] = {0, 0};
                for (int i = 0; i < per; i++) {
                        if (g[i] == bcf_int32_vector_end) break;
                        if (bcf_gt_is_missing(g[i])) missing = 1;
                        else if (ploidy < 2) a[ploidy] = bcf_gt_allele(g[i]);
                        ploidy++;
                }
                if (ploidy != 2 || missing || a[0] >= rec->n_allele || a[1] >= rec->n_allele) continue;
                int g0 = nuc_index(rec->d.allele[a[0]][0]), g1 = nuc_index(rec->d.allele[a[1]][0]);
                for (int m = 0; m < nmaps; m++) {
                        if (!hit[m]) continue;
                        int *gg = which ? hit[m]->vgt : hit[m]->sgt;
                        gg[0] = g0;
                        gg[1] = g1;
                }
        }
        if (mismatched) fprintf(stderr, "%s: skipped %d sites whose alleles disagree with the panel\n", label, mismatched);
        free(gt);
        bcf_destroy(rec);
        bcf_hdr_destroy(hdr);
        hts_close(fp);
}
#endif

// ============================================================================
// Reads at the usable sites and the choice of one analysis SNP per window
// ============================================================================

typedef struct {
        int site;            // index into analysis
        int n;
        char *bases;         // nucleotide indices
        int *quals;
} SiteReads;

static SiteReads *site_reads;
static int n_site_reads, cap_site_reads;
static SiteReads pending;            // best covered site of the current window
static int has_pending;
static long n_covered;               // usable sites with at least one read
static int last_contig = -1;         // guards against unsorted read input
static long last_read_pos = -1;

static void commit_pending(void)
{
        if (!has_pending) return;
        int maxd = global_opts.max_depth;
        if (pending.n > maxd) {   // random subset of the reads
                for (int i = 0; i < maxd; i++) {
                        int j = i + (int)rng_below(pending.n - i);
                        char tb = pending.bases[i]; pending.bases[i] = pending.bases[j]; pending.bases[j] = tb;
                        int tq = pending.quals[i]; pending.quals[i] = pending.quals[j]; pending.quals[j] = tq;
                }
                pending.n = maxd;
        }
        if (n_site_reads == cap_site_reads) {
                cap_site_reads = cap_site_reads ? 2 * cap_site_reads : 1024;
                site_reads = xrealloc(site_reads, cap_site_reads * sizeof(SiteReads));
        }
        site_reads[n_site_reads++] = pending;
        has_pending = 0;
}

// Reads at one usable site, in genomic order: keeps, per window, the covered
// site with AF closest to 0.5 (the first one on ties)
static void add_site_reads(int site, char *bases, int *quals, int n)
{
        if (n == 0) {
                free(bases);
                free(quals);
                return;
        }
        n_covered++;
        Site *s = &analysis.s[site];
        // Windows are formed on the fly, so the reads must arrive in genomic
        // order; otherwise a window would be split and selected twice.
        if (s->contig == last_contig && s->pos <= last_read_pos) {
                fprintf(stderr, "Error: read input is not sorted by position (%s:%ld after %ld). "
                        "Sort the pileup/BAM before running.\n",
                        panel_contigs.names[s->contig], s->pos, last_read_pos);
                exit(1);
        }
        last_contig = s->contig;
        last_read_pos = s->pos;
        if (has_pending) {
                Site *b = &analysis.s[pending.site];
                if (b->contig == s->contig &&
                    b->pos / global_opts.window_size == s->pos / global_opts.window_size) {
                        if (fabs(s->af - 0.5) < fabs(b->af - 0.5)) {
                                free(pending.bases);
                                free(pending.quals);
                        } else {
                                free(bases);
                                free(quals);
                                return;
                        }
                } else {
                        commit_pending();
                }
        }
        pending.site = site;
        pending.n = n;
        pending.bases = bases;
        pending.quals = quals;
        has_pending = 1;
}

// Contig names in the order they appear in an mpileup file
static void mpileup_contigs(const char *path, NameList *out)
{
        FILE *fp = open_text(path);
        char *line = NULL;
        size_t cap = 0;
        char last[256] = "";
        while (getline(&line, &cap, fp) > 0) {
                char *tab = strchr(line, '\t');
                if (!tab) continue;
                *tab = '\0';
                if (strcmp(line, last) != 0) {
                        names_add(out, line, 0);
                        snprintf(last, sizeof(last), "%s", line);
                }
        }
        free(line);
        fclose(fp);
}

// Decode one mpileup read string, as parse_pileup_bases() of the Python tool
static int decode_pileup(const char *b, const char *q, char ref, char **bases_out, int **quals_out)
{
        size_t len = strlen(b), qlen = strlen(q);
        char *bases = malloc(qlen + 1);
        int *quals = malloc((qlen + 1) * sizeof(int));
        int n = 0;
        size_t i = 0, qi = 0;
        while (i < len) {
                char c = b[i];
                if (c == '^') { i += 2; continue; }
                if (c == '$') { i += 1; continue; }
                if (c == '+' || c == '-') {
                        i++;
                        long l = 0;
                        while (i < len && b[i] >= '0' && b[i] <= '9') l = 10 * l + (b[i++] - '0');
                        i += l;
                        continue;
                }
                char base = (c == '.' || c == ',') ? ref : (char)((c >= 'a' && c <= 'z') ? c - 32 : c);
                int idx = nuc_index(base);
                if (idx >= 0 && c != '>' && c != '<' && c != '*' && c != '#') {
                        if (qi >= qlen) die("pileup read string does not match its quality string", NULL);
                        bases[n] = (char)idx;
                        quals[n] = q[qi] - 33;
                        n++;
                }
                qi++;
                i++;
        }
        if (qi != qlen) die("pileup read string does not match its quality string", NULL);
        *bases_out = bases;
        *quals_out = quals;
        return n;
}

static void text_pileup(const char *path, SiteMap *usable)
{
        FILE *fp = open_text(path);
        char *line = NULL;
        size_t cap = 0;
        while (getline(&line, &cap, fp) > 0) {
                chomp(line);
                char *p = line;
                char *f[6];
                int k = 0;
                while (k < 6 && (f[k] = next_field(&p, '\t')) != NULL) k++;
                if (k < 6) continue;
                int c = names_find(&panel_contigs, f[0]);
                int i = map_get(usable, c, atol(f[1]));
                if (i < 0) continue;
                char *bases;
                int *quals;
                int n = decode_pileup(f[4], f[5], analysis.s[i].ref, &bases, &quals);
                add_site_reads(i, bases, quals, n);
        }
        free(line);
        fclose(fp);
}

#ifdef HAVE_HTSLIB
typedef struct {
        samFile *fp;
        sam_hdr_t *hdr;
} PlpAux;

// Read filters of samtools mpileup defaults: skip unmapped, secondary,
// QC-fail and duplicate reads, reads below the mapping-quality threshold and
// anomalous read pairs
static int plp_read(void *data, bam1_t *b)
{
        PlpAux *a = data;
        int ret;
        while ((ret = sam_read1(a->fp, a->hdr, b)) >= 0) {
                if (b->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP)) continue;
                if (b->core.tid >= 0 && b->core.qual < global_opts.min_mq) continue;
                if ((b->core.flag & BAM_FPAIRED) && !(b->core.flag & BAM_FPROPER_PAIR)) continue;
                break;
        }
        return ret;
}

static void bam_open_contigs(const char *path, NameList *out)
{
        samFile *fp = sam_open(path, "r");
        if (!fp) die("cannot open", path);
        sam_hdr_t *hdr = sam_hdr_read(fp);
        if (!hdr) die("cannot read the header of", path);
        for (int i = 0; i < sam_hdr_nref(hdr); i++)
                names_add(out, sam_hdr_tid2name(hdr, i), (long)sam_hdr_tid2len(hdr, i));
        sam_hdr_destroy(hdr);
        sam_close(fp);
}

static void bam_pileup(const char *path, SiteMap *usable)
{
        PlpAux aux;
        aux.fp = sam_open(path, "r");
        if (!aux.fp) die("cannot open", path);
        aux.hdr = sam_hdr_read(aux.fp);
        int nref = sam_hdr_nref(aux.hdr);
        int *tid2contig = malloc((nref + 1) * sizeof(int));
        for (int i = 0; i < nref; i++) tid2contig[i] = names_find(&panel_contigs, sam_hdr_tid2name(aux.hdr, i));

        void *data[1] = {&aux};
        bam_mplp_t iter = bam_mplp_init(1, plp_read, data);
        bam_mplp_init_overlaps(iter);
        bam_mplp_set_maxcnt(iter, 8000);
        int tid, pos, n_plp;
        const bam_pileup1_t *plp;
        while (bam_mplp_auto(iter, &tid, &pos, &n_plp, &plp) > 0) {
                if (tid < 0 || tid >= nref) continue;
                int i = map_get(usable, tid2contig[tid], (long)pos + 1);
                if (i < 0) continue;
                char *bases = malloc(n_plp + 1);
                int *quals = malloc((n_plp + 1) * sizeof(int));
                int n = 0;
                for (int j = 0; j < n_plp; j++) {
                        const bam_pileup1_t *p = plp + j;
                        int q = p->qpos < p->b->core.l_qseq ? bam_get_qual(p->b)[p->qpos] : 0;
                        if (q < global_opts.min_bq) continue;
                        if (p->is_del || p->is_refskip) continue;
                        int idx = nuc_index(seq_nt16_str[bam_seqi(bam_get_seq(p->b), p->qpos)]);
                        if (idx < 0) continue;
                        bases[n] = (char)idx;
                        quals[n] = q > 93 ? 93 : q;   // mpileup prints qualities up to 93
                        n++;
                }
                add_site_reads(i, bases, quals, n);
        }
        bam_mplp_destroy(iter);
        free(tid2contig);
        sam_hdr_destroy(aux.hdr);
        sam_close(aux.fp);
}
#endif

// ============================================================================
// Assembly into the program's data structures
// ============================================================================

// Raw (unnormalised) panel frequencies, as the JSON route writes them
static void raw_freqs(const Site *s, double f[4])
{
        for (int i = 0; i < 4; i++) f[i] = 0.0;
        f[nuc_index(s->ref)] = 1.0 - s->af;
        f[nuc_index(s->alt)] = s->af;
}

// Normalisation as in the JSON parser
static void normalised_freqs(const Site *s, double f[4])
{
        raw_freqs(s, f);
        double sum = 0.0;
        for (int i = 0; i < 4; i++) sum += f[i];
        for (int i = 0; i < 4; i++) f[i] /= sum;
}

static int *out_sites;      // analysis index of each loaded SNP
static int *out_reads;      // site_reads index of each loaded SNP
static int n_out;
static int *bg_sites;       // background index of each loaded random SNP
static int n_bg;

int load_direct_input(void)
{
        Options *o = &global_opts;
        rng_seed(o->seed);

        NameList reads_contigs = {0};
#ifdef HAVE_HTSLIB
        bcf_hdr_t *panel_hdr = NULL;
        htsFile *panel_fp = NULL;
        hts_panel_contigs(o->panel, &panel_hdr, &panel_fp);
        if (o->bam) bam_open_contigs(o->bam, &reads_contigs);
#else
        if (o->bam) die("--bam needs a build with htslib; use --mpileup", NULL);
        text_panel_contigs(o->panel);
#endif
        if (o->mpileup) mpileup_contigs(o->mpileup, &reads_contigs);

        // contigs shared by the reads and the panel (lengths must agree)
        int *allowed = calloc(panel_contigs.n + 1, sizeof(int));
        int n_shared = 0;
        for (int i = 0; i < panel_contigs.n; i++) {
                int j = names_find(&reads_contigs, panel_contigs.names[i]);
                if (j < 0) continue;
                if (panel_contigs.lengths[i] && reads_contigs.lengths[j] &&
                    panel_contigs.lengths[i] != reads_contigs.lengths[j]) {
                        fprintf(stderr, "Error: contig %s has length %ld in the panel but %ld in the BAM - reference builds differ.\n",
                                panel_contigs.names[i], panel_contigs.lengths[i], reads_contigs.lengths[j]);
                        exit(1);
                }
                allowed[i] = 1;
                n_shared++;
        }
        if (n_shared == 0) die("no contig names shared between the reads and the panel (check 'chr' prefixes and reference build)", NULL);
        fprintf(stderr, "Reads and panel share %d contigs\n", n_shared);

#ifdef HAVE_HTSLIB
        hts_select_sites(panel_fp, panel_hdr, allowed);
        bcf_hdr_destroy(panel_hdr);
        hts_close(panel_fp);
#else
        text_select_sites(o->panel, allowed);
#endif
        free(allowed);
        limit_sites(&background, o->background_limit);
        fprintf(stderr, "Panel: %d candidate sites in %d windows (%ld bp windows, AF field %s)\n",
               analysis.n, background.n, o->window_size, o->af_field);

        SiteMap amap = {0}, bmap = {0};
        map_build(&amap, &analysis);
        map_build(&bmap, &background);
        SiteMap *maps[2] = {&amap, &bmap};
        SiteList *lists[2] = {&analysis, &background};
#ifdef HAVE_HTSLIB
        hts_genotypes(o->suspect_vcf, o->suspect_id, "suspect", maps, lists, 2, 0);
        if (o->victim_vcf) hts_genotypes(o->victim_vcf, o->victim_id, "victim", maps, lists, 1, 1);
#else
        text_genotypes(o->suspect_vcf, o->suspect_id, "suspect", maps, lists, 2, 0);
        if (o->victim_vcf) text_genotypes(o->victim_vcf, o->victim_id, "victim", maps, lists, 1, 1);
#endif
        if (!o->victim_vcf) fprintf(stderr, "No victim VCF supplied: analyzing with --no-victim\n");

        // reads at candidate sites with the required genotypes
        SiteList usable_list = {0};
        int *usable_idx = NULL;
        for (int i = 0; i < analysis.n; i++) {
                if (analysis.s[i].sgt[0] < 0) continue;
                if (o->victim_vcf && analysis.s[i].vgt[0] < 0) continue;
                sites_push(&usable_list, analysis.s[i]);
                usable_idx = xrealloc(usable_idx, usable_list.n * sizeof(int));
                usable_idx[usable_list.n - 1] = i;
        }
        SiteMap umap = {0};
        map_build(&umap, &usable_list);
        // map lookups return positions in usable_list; translate to analysis
        for (size_t h = 0; h < umap.cap; h++)
                if (umap.vals[h] >= 0) umap.vals[h] = usable_idx[umap.vals[h]];
#ifdef HAVE_HTSLIB
        if (o->bam) bam_pileup(o->bam, &umap);
        else text_pileup(o->mpileup, &umap);
#else
        text_pileup(o->mpileup, &umap);
#endif
        commit_pending();
        fprintf(stderr, "Reads cover %ld of %d usable sites; %d windows have a covered site\n",
               n_covered, usable_list.n, n_site_reads);

        long total = 0;
        for (int i = 0; i < n_site_reads; i++) total += site_reads[i].n;
        fprintf(stderr, "Selected %d analysis sites (mean depth %.2f)\n",
               n_site_reads, n_site_reads ? (double)total / n_site_reads : 0.0);

        // analysis SNPs, in pileup order
        out_sites = malloc((n_site_reads + 1) * sizeof(int));
        out_reads = malloc((n_site_reads + 1) * sizeof(int));
        for (int i = 0; i < n_site_reads; i++) {
                Site *s = &analysis.s[site_reads[i].site];
                if (o->victim_vcf && s->vgt[0] < 0) continue;
                out_sites[n_out] = site_reads[i].site;
                out_reads[n_out] = i;
                n_out++;
        }
        if (n_out == 0) die("no usable positions remain; cannot run analysis", NULL);
        global_snp_data = allocate_multisnp_data(n_out);
        for (int k = 0; k < n_out; k++) {
                Site *s = &analysis.s[out_sites[k]];
                SiteReads *r = &site_reads[out_reads[k]];
                SNPData *snp = &global_snp_data->snps[k];
                double af[4];
                allocate_snp_reads(snp, r->n);
                set_snp_genotypes(snp, o->victim_vcf ? s->vgt[0] : 0, o->victim_vcf ? s->vgt[1] : 0,
                                  s->sgt[0], s->sgt[1]);
                for (int j = 0; j < r->n; j++) set_snp_read(snp, j, r->bases[j], (double)r->quals[j]);
                normalised_freqs(s, af);
                set_snp_af(snp, af);
        }

        // background SNPs for the population match test
        global_random_snps = malloc(sizeof(RandomSNPSet));
        global_random_snps->snps = malloc((background.n + 1) * sizeof(RandomSNP));
        global_random_snps->count = 0;
        bg_sites = malloc((background.n + 1) * sizeof(int));
        for (int i = 0; i < background.n; i++) {
                Site *s = &background.s[i];
                if (s->sgt[0] < 0) continue;
                RandomSNP *r = &global_random_snps->snps[global_random_snps->count++];
                normalised_freqs(s, r->AF);
                r->suspect_gt[0] = s->sgt[0];
                r->suspect_gt[1] = s->sgt[1];
                bg_sites[n_bg++] = i;
        }
        fprintf(stderr, "Loaded %d analysis sites and %d background sites\n", n_out, n_bg);

        map_free(&amap);
        map_free(&bmap);
        map_free(&umap);
        free(usable_list.s);
        free(usable_idx);
        return 0;
}

// ============================================================================
// JSON output, in the layout written by dnamixture_prep.py
// ============================================================================

static void write_freqs(FILE *fp, const Site *s)
{
        double f[4];
        raw_freqs(s, f);
        for (int i = 0; i < 4; i++)
                fprintf(fp, "%s\"%c\": %.17g", i ? ", " : "", NUC_CHARS[i], f[i]);
}

void write_json_input(const char *path)
{
        FILE *fp = fopen(path, "w");
        if (!fp) die("cannot write", path);
        fprintf(fp, "{\"position_reads\": {");
        for (int k = 0; k < n_out; k++) {
                Site *s = &analysis.s[out_sites[k]];
                SNPData *snp = &global_snp_data->snps[k];
                fprintf(fp, "%s\"%s:%ld\": {\"reads\": [", k ? ", " : "", panel_contigs.names[s->contig], s->pos);
                for (int j = 0; j < snp->numreads; j++)
                        fprintf(fp, "%s[\"%c\", %d]", j ? ", " : "", NUC_CHARS[snp->reads[j].nucleotide],
                                (int)snp->reads[j].quality);
                fprintf(fp, "], \"suspect_gt\": [\"%c\", \"%c\"]", NUC_CHARS[s->sgt[0]], NUC_CHARS[s->sgt[1]]);
                if (global_opts.victim_vcf)
                        fprintf(fp, ", \"victim_gt\": [\"%c\", \"%c\"]", NUC_CHARS[s->vgt[0]], NUC_CHARS[s->vgt[1]]);
                fprintf(fp, "}");
        }
        fprintf(fp, "}, \"population_freqs\": {");
        for (int k = 0; k < n_out; k++) {
                Site *s = &analysis.s[out_sites[k]];
                fprintf(fp, "%s\"%s:%ld\": {", k ? ", " : "", panel_contigs.names[s->contig], s->pos);
                write_freqs(fp, s);
                fprintf(fp, "}");
        }
        fprintf(fp, "}, \"random_positions\": {");
        for (int k = 0; k < n_bg; k++) {
                Site *s = &background.s[bg_sites[k]];
                fprintf(fp, "%s\"%s:%ld\": {", k ? ", " : "", panel_contigs.names[s->contig], s->pos);
                write_freqs(fp, s);
                fprintf(fp, ", \"suspect_gt\": [\"%c\", \"%c\"]}", NUC_CHARS[s->sgt[0]], NUC_CHARS[s->sgt[1]]);
        }
        fprintf(fp, "}}");
        fclose(fp);
        fprintf(stderr, "Wrote JSON input to %s\n", path);
}
