// Direct input from BAM / mpileup text, genotype VCFs and an allele-frequency
// panel VCF. One analysis SNP per window: among panel SNPs with the required
// genotypes and at least one read, the one with panel AF closest to 0.5 (the
// selection of helpers/selector.py in forensic-mixture-simulations, applied to
// all panel SNPs). Reads are piled up as by `samtools mpileup -B -q MQ -Q BQ -d 8000`.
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

// Own random stream (splitmix64), used for downsampling deep sites, so that a
// run from the written JSON reproduces this run.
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
        double an;           // chromosomes behind the AF (INFO --an-field), 0 = not given
        int sgt[2], vgt[2];  // genotypes as nucleotide indices, -1 = missing
        int s_seen, v_seen;  // first VCF record at this position handled
        double sgl[3], vgl[3];   // genotype likelihoods (natural log) of ref/ref, ref/alt, alt/alt
        int s_hasgl, v_hasgl;    // GLs set (from a VCF or from the individual's reads)
} Site;

// Q (which = 0) or K (which = 1) has a genotype or genotype likelihoods at the site
static int site_has(const Site *s, int which)
{
        return which ? (s->vgt[0] >= 0 || s->v_hasgl) : (s->sgt[0] >= 0 || s->s_hasgl);
}

// Genotype likelihoods of a VCF record: gl[] holds log10 values in VCF order
// (genotype j/k, j <= k, at k(k+1)/2 + j) for the record's alleles. The panel's
// alt allele may be represented by a symbolic <*> or <NON_REF> allele (gVCF-style
// records at sites where the individual shows no alt allele). Returns 0 if the
// record cannot give the three genotypes of the panel's alleles.
static int site_set_gl(Site *s, int which, char **alleles, int na, const double *gl, int ngl)
{
        int ir = -1, ia = -1, isym = -1;
        for (int i = 0; i < na; i++) {
                const char *a = alleles[i];
                if (strlen(a) == 1 && a[0] == s->ref && ir < 0) ir = i;
                else if (strlen(a) == 1 && a[0] == s->alt && ia < 0) ia = i;
                else if (strcmp(a, "<*>") == 0 || strcmp(a, "<NON_REF>") == 0) isym = i;
        }
        if (ia < 0) ia = isym;
        if (ir < 0 || ia < 0) return 0;
        int lo = ir < ia ? ir : ia, hi = ir < ia ? ia : ir;
        int idx[3] = {ir * (ir + 1) / 2 + ir, hi * (hi + 1) / 2 + lo, ia * (ia + 1) / 2 + ia};
        double *d = which ? s->vgl : s->sgl;
        for (int g = 0; g < 3; g++) {
                if (idx[g] >= ngl || isnan(gl[idx[g]])) return 0;
                d[g] = gl[idx[g]] * log(10.0);
        }
        if (which) s->v_hasgl = 1; else s->s_hasgl = 1;
        return 1;
}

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
// Candidate sites from the panel, grouped in windows
// ============================================================================

static NameList panel_contigs;
static SiteList analysis;            // all candidate sites
static int n_windows;                // windows with at least one candidate site
static SiteList window;              // candidates of the current window
static int win_contig = -1;
static long win_index = -1, last_pos = -1;

static void flush_window(void)
{
        if (window.n == 0) return;
        for (int i = 0; i < window.n; i++) sites_push(&analysis, window.s[i]);
        n_windows++;
        window.n = 0;
}

// One panel record; allowed[] marks contigs shared with the reads
static void panel_record(int contig, const int *allowed, long pos, const char *ref,
                         const char *alt, int n_alt, int af_found, double af, double an)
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
        s.an = an > 0.0 ? an : 0.0;
        s.sgt[0] = s.sgt[1] = s.vgt[0] = s.vgt[1] = -1;
        sites_push(&window, s);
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
                double an = 0.0;
                if (global_opts.an_field && !info_float(info, global_opts.an_field, &an)) an = 0.0;
                panel_record(c, allowed, atol(pos), ref, alt, n_alt, found, af, an);
        }
        flush_window();
        free(line);
        fclose(fp);
}

// Genotypes of one sample at the selected sites (first record per position)
static void text_genotypes(const char *path, const char *sample, const char *label,
                           SiteMap *maps[], SiteList *lists[], int nmaps, int which, int use_gl)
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
                                fprintf(stderr, "Error: VCF of %s has %d samples; use --%s-id to pick one.\n",
                                        label, nsamples, label[0] == 'Q' ? "q" : "k");
                                exit(1);
                        }
                        if (col < 0) {
                                fprintf(stderr, "Error: sample %s not found in the VCF of %s.\n", sample, label);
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
                for (int i = 0; i < na && !use_gl; i++) {
                        if (strlen(alleles[i]) != 1 || (alleles[i][0] != s->ref && alleles[i][0] != s->alt)) ok = 0;
                }
                if (!ok) {
                        mismatched++;
                        continue;
                }

                int gt_idx = -1, gl_idx = -1, pl_idx = -1, k = 0;
                char *f;
                char *fp2 = format;
                while ((f = next_field(&fp2, ':')) != NULL) {
                        if (strcmp(f, "GT") == 0) gt_idx = k;
                        if (strcmp(f, "GL") == 0) gl_idx = k;
                        if (strcmp(f, "PL") == 0) pl_idx = k;
                        k++;
                }
                char *sv = NULL;
                for (int i = 0; i <= col; i++) sv = next_field(&p, '\t');
                if (!sv) continue;
                if (use_gl) {   // GL (log10), else PL (phred-scaled)
                        int fi = gl_idx >= 0 ? gl_idx : pl_idx;
                        if (fi < 0) continue;
                        char *v = NULL;
                        for (int i = 0; i <= fi; i++) v = next_field(&sv, ':');
                        if (!v) continue;
                        double gl[64];
                        int ngl = 0;
                        char *x;
                        while ((x = next_field(&v, ',')) != NULL && ngl < 64) {
                                char *end;
                                double val = strtod(x, &end);
                                if (end == x) val = NAN;               // '.' = missing
                                gl[ngl++] = gl_idx >= 0 ? val : -val / 10.0;
                        }
                        for (int m = 0; m < nmaps; m++)
                                if (hit[m] && !site_set_gl(hit[m], which, alleles, na, gl, ngl)) mismatched++;
                        continue;
                }
                if (gt_idx < 0) continue;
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
        if (mismatched) fprintf(stderr, "%s: skipped %d sites whose alleles disagree with the panel%s\n", label, mismatched,
                                use_gl ? " or that lack genotype likelihoods for the panel's alleles" : "");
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
        int ndst = 0, nian = 0;
        int32_t *ian = NULL;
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
                double an = 0.0;
                if (global_opts.an_field) {
                        if (bcf_get_info_int32(hdr, rec, global_opts.an_field, &ian, &nian) > 0
                            && ian[0] != bcf_int32_missing)
                                an = ian[0];
                        else if (bcf_get_info_float(hdr, rec, global_opts.an_field, &dst, &ndst) > 0
                                 && !bcf_float_is_missing(dst[0]))
                                an = dst[0];
                }
                const char *alt = rec->n_allele > 1 ? rec->d.allele[1] : ".";
                panel_record(c, allowed, (long)rec->pos + 1, rec->d.allele[0], alt,
                             rec->n_allele - 1, found, af, an);
        }
        flush_window();
        free(dst);
        free(ian);
        bcf_destroy(rec);
}

static void hts_genotypes(const char *path, const char *sample, const char *label,
                          SiteMap *maps[], SiteList *lists[], int nmaps, int which, int use_gl)
{
        htsFile *fp = hts_open(path, "r");
        if (!fp) die("cannot open", path);
        bcf_hdr_t *hdr = bcf_hdr_read(fp);
        if (!hdr) die("cannot read the header of", path);
        int ns = bcf_hdr_nsamples(hdr), col;
        if (!sample) {
                if (ns != 1) {
                        fprintf(stderr, "Error: VCF of %s has %d samples; use --%s-id to pick one.\n", label, ns,
                                label[0] == 'Q' ? "q" : "k");
                        exit(1);
                }
                col = 0;
        } else {
                col = bcf_hdr_id2int(hdr, BCF_DT_SAMPLE, sample);
                if (col < 0) {
                        fprintf(stderr, "Error: sample %s not found in the VCF of %s.\n", sample, label);
                        exit(1);
                }
        }
        bcf1_t *rec = bcf_init();
        int32_t *gt = NULL, *pl = NULL;
        float *glf = NULL;
        int ngt = 0, mismatched = 0, nglf = 0, npl = 0;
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
                if (use_gl) {   // GL (log10), else PL (phred-scaled)
                        double gl[64];
                        int ngl = 0, n;
                        if ((n = bcf_get_format_float(hdr, rec, "GL", &glf, &nglf)) > 0) {
                                int per = n / ns;
                                for (int i = 0; i < per && ngl < 64; i++) {
                                        float v = glf[col * per + i];
                                        if (bcf_float_is_vector_end(v)) break;
                                        gl[ngl++] = bcf_float_is_missing(v) ? NAN : (double)v;
                                }
                        } else if ((n = bcf_get_format_int32(hdr, rec, "PL", &pl, &npl)) > 0) {
                                int per = n / ns;
                                for (int i = 0; i < per && ngl < 64; i++) {
                                        int32_t v = pl[col * per + i];
                                        if (v == bcf_int32_vector_end) break;
                                        gl[ngl++] = v == bcf_int32_missing ? NAN : -v / 10.0;
                                }
                        } else {
                                continue;
                        }
                        for (int m = 0; m < nmaps; m++)
                                if (hit[m] && !site_set_gl(hit[m], which, rec->d.allele, rec->n_allele, gl, ngl)) mismatched++;
                        continue;
                }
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
        if (mismatched) fprintf(stderr, "%s: skipped %d sites whose alleles disagree with the panel%s\n", label, mismatched,
                                use_gl ? " or that lack genotype likelihoods for the panel's alleles" : "");
        free(gt);
        free(glf);
        free(pl);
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

typedef void (*site_reads_cb)(int site, char *bases, int *quals, int n);

static void text_pileup(const char *path, SiteMap *usable, site_reads_cb cb)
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
                cb(i, bases, quals, n);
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

static void bam_pileup(const char *path, SiteMap *usable, site_reads_cb cb)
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
                cb(i, bases, quals, n);
        }
        bam_mplp_destroy(iter);
        free(tid2contig);
        sam_hdr_destroy(aux.hdr);
        sam_close(aux.fp);
}
#endif

// ============================================================================
// Genotype likelihoods of Q or K from their own reads
// ============================================================================

extern double read_likelihood_given_genotype_q(Read read, int genotype[2], double error_adj);
static int gl_which;                 // 0 = Q, 1 = K

// GL(a1 a2) = prod over reads of [p(b | a1) + p(b | a2)] / 2, the read model of the
// mixture (base qualities, -e); all reads that pass the filters are used
static void add_gl_reads(int site, char *bases, int *quals, int n)
{
        if (n > 0) {
                Site *s = &analysis.s[site];
                int r = nuc_index(s->ref), a = nuc_index(s->alt);
                int g[3][2] = {{r, r}, {r, a}, {a, a}};
                double *d = gl_which ? s->vgl : s->sgl;
                for (int k = 0; k < 3; k++) {
                        d[k] = 0.0;
                        for (int j = 0; j < n; j++) {
                                Read rd = {bases[j], (double)quals[j]};
                                d[k] += log(read_likelihood_given_genotype_q(rd, g[k], global_opts.error_adj));
                        }
                }
                if (gl_which) s->v_hasgl = 1; else s->s_hasgl = 1;
        }
        free(bases);
        free(quals);
}

static void reads_gl(const char *bam, const char *mpileup, SiteMap *map, int which, const char *label)
{
        long n = 0;
        gl_which = which;
#ifdef HAVE_HTSLIB
        if (bam) bam_pileup(bam, map, add_gl_reads);
        else text_pileup(mpileup, map, add_gl_reads);
#else
        if (bam) die("--q-bam/--k-bam need a build with htslib; use --q-mpileup/--k-mpileup", NULL);
        text_pileup(mpileup, map, add_gl_reads);
#endif
        for (int i = 0; i < analysis.n; i++) n += which ? analysis.s[i].v_hasgl : analysis.s[i].s_hasgl;
        fprintf(stderr, "%s: genotype likelihoods from reads at %ld candidate sites\n", label, n);
}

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
        fprintf(stderr, "Panel: %d candidate sites in %d windows (%ld bp windows, AF field %s)\n",
               analysis.n, n_windows, o->window_size, o->af_field);

        SiteMap amap = {0};
        map_build(&amap, &analysis);
        SiteMap *maps[1] = {&amap};
        SiteList *lists[1] = {&analysis};
        int has_k = o->victim_vcf || o->k_bam || o->k_mpileup;
#ifdef HAVE_HTSLIB
        if (o->suspect_vcf) hts_genotypes(o->suspect_vcf, o->suspect_id, "Q", maps, lists, 1, 0, o->q_gl);
        if (o->victim_vcf) hts_genotypes(o->victim_vcf, o->victim_id, "K", maps, lists, 1, 1, o->k_gl);
#else
        if (o->suspect_vcf) text_genotypes(o->suspect_vcf, o->suspect_id, "Q", maps, lists, 1, 0, o->q_gl);
        if (o->victim_vcf) text_genotypes(o->victim_vcf, o->victim_id, "K", maps, lists, 1, 1, o->k_gl);
#endif
        if (o->q_bam || o->q_mpileup) reads_gl(o->q_bam, o->q_mpileup, &amap, 0, "Q");
        if (o->k_bam || o->k_mpileup) reads_gl(o->k_bam, o->k_mpileup, &amap, 1, "K");
        if (!has_k) fprintf(stderr, "No genotypes of K supplied: analyzing without K (--no-k)\n");

        // reads at candidate sites with the required genotypes
        SiteList usable_list = {0};
        int *usable_idx = NULL;
        for (int i = 0; i < analysis.n; i++) {
                if (!site_has(&analysis.s[i], 0)) continue;
                if (has_k && !site_has(&analysis.s[i], 1)) continue;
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
        if (o->bam) bam_pileup(o->bam, &umap, add_site_reads);
        else text_pileup(o->mpileup, &umap, add_site_reads);
#else
        text_pileup(o->mpileup, &umap, add_site_reads);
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
                if (has_k && !site_has(s, 1)) continue;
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
                // with genotype likelihoods the genotype is a placeholder (ref/ref)
                int rf = nuc_index(s->ref), al = nuc_index(s->alt);
                int q0 = s->s_hasgl ? rf : s->sgt[0], q1 = s->s_hasgl ? rf : s->sgt[1];
                int k0 = !has_k ? 0 : s->v_hasgl ? rf : s->vgt[0], k1 = !has_k ? 0 : s->v_hasgl ? rf : s->vgt[1];
                set_snp_genotypes(snp, k0, k1, q0, q1);
                for (int w = 0; w < 2; w++) {
                        if (!(w ? s->v_hasgl : s->s_hasgl) || (w && !has_k)) continue;
                        const double *g3 = w ? s->vgl : s->sgl;
                        double gl10[10];
                        for (int g = 0; g < 10; g++) gl10[g] = -INFINITY;
                        gl10[genotype_index(rf, rf)] = g3[0];
                        gl10[genotype_index(rf, al)] = g3[1];
                        gl10[genotype_index(al, al)] = g3[2];
                        set_snp_gl(snp, w, gl10);
                }
                for (int j = 0; j < r->n; j++) set_snp_read(snp, j, r->bases[j], (double)r->quals[j]);
                normalised_freqs(s, af);
                set_snp_af(snp, af);
                snp->prior_n = s->an;
        }

        fprintf(stderr, "Loaded %d analysis sites\n", n_out);

        map_free(&amap);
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
                fprintf(fp, "]");
                for (int w = 0; w < 2; w++) {
                        if (w && !(global_opts.victim_vcf || global_opts.k_bam || global_opts.k_mpileup)) continue;
                        int hasgl = w ? s->v_hasgl : s->s_hasgl;
                        const int *gt = w ? s->vgt : s->sgt;
                        const double *g3 = w ? s->vgl : s->sgl;
                        if (!hasgl) {
                                fprintf(fp, ", \"%c_gt\": [\"%c\", \"%c\"]", w ? 'k' : 'q', NUC_CHARS[gt[0]], NUC_CHARS[gt[1]]);
                                continue;
                        }
                        // log10 genotype likelihoods
                        fprintf(fp, ", \"%c_gl\": {\"%c%c\": %.17g, \"%c%c\": %.17g, \"%c%c\": %.17g}", w ? 'k' : 'q',
                                s->ref, s->ref, g3[0] / log(10.0), s->ref, s->alt, g3[1] / log(10.0),
                                s->alt, s->alt, g3[2] / log(10.0));
                }
                if (s->an > 0.0) fprintf(fp, ", \"panel_an\": %.17g", s->an);
                fprintf(fp, "}");
        }
        fprintf(fp, "}, \"population_freqs\": {");
        for (int k = 0; k < n_out; k++) {
                Site *s = &analysis.s[out_sites[k]];
                fprintf(fp, "%s\"%s:%ld\": {", k ? ", " : "", panel_contigs.names[s->contig], s->pos);
                write_freqs(fp, s);
                fprintf(fp, "}");
        }
        fprintf(fp, "}}");
        fclose(fp);
        fprintf(stderr, "Wrote JSON input to %s\n", path);
}
