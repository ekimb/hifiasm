#define __STDC_LIMIT_MACROS
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <ctype.h>
#include <math.h>
#include <errno.h>

#include "meth.h"

#include <htslib/sam.h>
#include <htslib/hts.h>
#include <htslib/bgzf.h>
#include <htslib/hfile.h>
#include <htslib/kseq.h>
#include <htslib/kstring.h>

/* ====================================================================== */
/*                              meth_db                                   */
/* ====================================================================== */

meth_db_t meth_db = {NULL, 0};

int meth_db_loaded(void) { return meth_db.reads != NULL && meth_db.n_reads > 0; }

void meth_db_init(uint32_t n_reads)
{
    meth_db_destroy();
    if (n_reads == 0) return;
    meth_db.reads = (meth_calls_t*)calloc((size_t)n_reads, sizeof(meth_calls_t));
    meth_db.n_reads = n_reads;
}

void meth_db_destroy(void)
{
    if (meth_db.reads) {
        for (uint32_t i = 0; i < meth_db.n_reads; ++i) free(meth_db.reads[i].a);
        free(meth_db.reads);
    }
    meth_db.reads = NULL;
    meth_db.n_reads = 0;
}

void meth_db_grow_to(uint32_t min_n_reads)
{
    if (min_n_reads <= meth_db.n_reads) return;
    uint32_t new_n = meth_db.n_reads ? meth_db.n_reads : 16;
    while (new_n < min_n_reads) new_n = (new_n <= UINT32_MAX/2) ? (new_n * 2) : min_n_reads;
    meth_db.reads = (meth_calls_t*)realloc(meth_db.reads, (size_t)new_n * sizeof(meth_calls_t));
    for (uint32_t i = meth_db.n_reads; i < new_n; ++i) {
        meth_db.reads[i].a = NULL;
        meth_db.reads[i].n = 0;
        meth_db.reads[i].m = 0;
    }
    meth_db.n_reads = new_n;
}

static void __attribute__((destructor)) meth_db_print_summary(void)
{
    if (!meth_db.reads || meth_db.n_reads == 0) return;
    uint64_t with_calls = 0, total_calls = 0;
    for (uint32_t i = 0; i < meth_db.n_reads; ++i) {
        if (meth_db.reads[i].n > 0) {
            ++with_calls;
            total_calls += meth_db.reads[i].n;
        }
    }
    fprintf(stderr, "[M::meth_db] %u reads, %lu with CpG calls (avg %.1f calls/covered-read)\n",
            meth_db.n_reads, (unsigned long)with_calls,
            with_calls ? (double)total_calls / with_calls : 0.0);
}

void meth_db_reserve_rid(uint32_t rid, uint32_t cap)
{
    if (rid >= meth_db.n_reads) return;
    meth_calls_t *r = &meth_db.reads[rid];
    if (cap <= r->m) return;
    r->m = cap;
    r->a = (meth_call_t*)realloc(r->a, (size_t)cap * sizeof(meth_call_t));
}

void meth_db_set_calls(uint32_t rid, const meth_call_t *src, uint32_t n)
{
    if (rid >= meth_db.n_reads) return;
    meth_calls_t *r = &meth_db.reads[rid];
    if (n > r->m) {
        r->m = n;
        r->a = (meth_call_t*)realloc(r->a, (size_t)n * sizeof(meth_call_t));
    }
    if (n) memcpy(r->a, src, (size_t)n * sizeof(meth_call_t));
    r->n = n;
}

uint32_t meth_bam_count_primary(const char *bam_path)
{
    samFile *fp = sam_open(bam_path, "r");
    if (!fp) return 0;
    sam_hdr_t *hdr = sam_hdr_read(fp);
    if (!hdr) { sam_close(fp); return 0; }
    bam1_t *rec = bam_init1();
    uint32_t n = 0;
    int r;
    while ((r = sam_read1(fp, hdr, rec)) >= 0) {
        if (rec->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) continue;
        if (rec->core.l_qseq <= 0) continue;
        n++;
    }
    bam_destroy1(rec);
    sam_hdr_destroy(hdr);
    sam_close(fp);
    return r < -1 ? 0 : n;
}

/* ====================================================================== */
/*                              pileup                                    */
/* ====================================================================== */

typedef struct {
    uint32_t pos;
    uint8_t  state;
} pileup_entry_t;

typedef struct {
    char           *name;     /* contig name, owned */
    pileup_entry_t *a;        /* sorted by pos, owned */
    uint32_t        n, m;
} pileup_contig_t;

struct meth_pileup_s {
    pileup_contig_t *c;
    uint32_t         n, m;
};

static int pileup_state_from_fraction(double f, double threshold, uint8_t *out)
{
    /* fraction is reported in [0, 100]: normalize */
    double p = f / 100.0;
    if (fabs(p - 0.5) <= threshold) return 0;
    *out = (p > 0.5) ? 1 : 0;
    return 1;
}

static pileup_contig_t *pileup_get_or_create(meth_pileup_t *pl, const char *name)
{
    for (uint32_t i = 0; i < pl->n; ++i)
        if (strcmp(pl->c[i].name, name) == 0) return &pl->c[i];
    if (pl->n == pl->m) {
        pl->m = pl->m ? pl->m * 2 : 64;
        pl->c = (pileup_contig_t*)realloc(pl->c, pl->m * sizeof(pileup_contig_t));
    }
    pileup_contig_t *c = &pl->c[pl->n++];
    c->name = strdup(name);
    c->a = NULL; c->n = c->m = 0;
    return c;
}

static int cmp_pileup(const void *a, const void *b)
{
    uint32_t pa = ((const pileup_entry_t*)a)->pos;
    uint32_t pb = ((const pileup_entry_t*)b)->pos;
    return (pa < pb) ? -1 : (pa > pb);
}

static int parse_pileup_line(char *line, double threshold,
                              char **chrom_out, uint32_t *pos_out, uint8_t *state_out)
{
    /* bedMethyl: chrom start end name score strand thick_start thick_end colour
     *            Nvalid_cov fraction_modified ... */
    if (line[0] == 0 || line[0] == '#') return 0;
    char *toks[16] = {0};
    int n_tok = 0;
    char *p = line;
    while (*p && n_tok < 16) {
        toks[n_tok++] = p;
        while (*p && *p != '\t' && *p != ' ' && *p != '\n' && *p != '\r') ++p;
        if (*p) { *p = 0; ++p; }
    }
    if (n_tok < 11) return -1;
    char *chrom = toks[0];
    char *start_s = toks[1];
    char *strand_s = toks[5];
    char *frac_s = toks[10];
    uint32_t start = (uint32_t)strtoul(start_s, NULL, 10);
    double frac = atof(frac_s);
    uint8_t st;
    if (!pileup_state_from_fraction(frac, threshold, &st)) return 0;
    /* '+' strand entry → C of forward CpG at start, '-' strand entry → G of
     * forward CpG at start, so the C is at start - 1, we normalize both to
     * the forward dyad C position*/
    uint32_t pos;
    if (strand_s[0] == '-') {
        if (start == 0) return 0;
        pos = start - 1;
    } else {
        pos = start;
    }
    *chrom_out = chrom;
    *pos_out = pos;
    *state_out = st;
    return 1;
}

meth_pileup_t *meth_pileup_load(const char *path, float threshold)
{
    hFILE *fp = hopen(path, "r");
    if (!fp) {
        fprintf(stderr, "[E::meth_pileup_load] cannot open %s: %s\n", path, strerror(errno));
        return NULL;
    }
    htsFile *hf = hts_hopen(fp, path, "r");
    if (!hf) {
        fprintf(stderr, "[E::meth_pileup_load] hts_hopen failed: %s\n", path);
        int ignore = hclose(fp); (void)ignore;
        return NULL;
    }

    meth_pileup_t *pl = (meth_pileup_t*)calloc(1, sizeof(meth_pileup_t));
    kstring_t ks = {0,0,NULL};

    pileup_contig_t *cur_c = NULL;
    char *cur_name = NULL;
    uint64_t n_kept = 0, n_total = 0;
    while (hts_getline(hf, KS_SEP_LINE, &ks) > 0) {
        ++n_total;
        char *chrom; uint32_t pos; uint8_t st;
        int r = parse_pileup_line(ks.s, threshold, &chrom, &pos, &st);
        if (r < 0) continue;
        if (r == 0) continue;
        if (!cur_c || !cur_name || strcmp(cur_name, chrom) != 0) {
            cur_c = pileup_get_or_create(pl, chrom);
            cur_name = cur_c->name;
        }
        if (cur_c->n == cur_c->m) {
            cur_c->m = cur_c->m ? cur_c->m * 2 : 1024;
            cur_c->a = (pileup_entry_t*)realloc(cur_c->a, cur_c->m * sizeof(pileup_entry_t));
        }
        cur_c->a[cur_c->n].pos = pos;
        cur_c->a[cur_c->n].state = st;
        ++cur_c->n;
        ++n_kept;
    }
    free(ks.s);
    hts_close(hf);

    /* sort per-contig + dedup (keep first) */
    for (uint32_t i = 0; i < pl->n; ++i) {
        pileup_contig_t *c = &pl->c[i];
        qsort(c->a, c->n, sizeof(pileup_entry_t), cmp_pileup);
        uint32_t k = 0;
        for (uint32_t j = 0; j < c->n; ++j) {
            if (k == 0 || c->a[j].pos != c->a[k-1].pos) c->a[k++] = c->a[j];
        }
        c->n = k;
    }
    fprintf(stderr, "[M::meth_pileup_load] %s: %lu confident CpG entries across %u contigs (%lu lines scanned)\n",
            path, (unsigned long)n_kept, pl->n, (unsigned long)n_total);
    return pl;
}

void meth_pileup_destroy(meth_pileup_t *pl)
{
    if (!pl) return;
    for (uint32_t i = 0; i < pl->n; ++i) {
        free(pl->c[i].name);
        free(pl->c[i].a);
    }
    free(pl->c);
    free(pl);
}

static const pileup_contig_t *pileup_find_contig(const meth_pileup_t *pl, const char *name)
{
    for (uint32_t i = 0; i < pl->n; ++i)
        if (strcmp(pl->c[i].name, name) == 0) return &pl->c[i];
    return NULL;
}

static int pileup_lookup(const pileup_contig_t *c, uint32_t pos, uint8_t *out_state)
{
    /* binary search */
    uint32_t lo = 0, hi = c->n;
    while (lo < hi) {
        uint32_t mid = lo + ((hi - lo) >> 1);
        if (c->a[mid].pos < pos) lo = mid + 1;
        else hi = mid;
    }
    if (lo < c->n && c->a[lo].pos == pos) {
        *out_state = c->a[lo].state;
        return 1;
    }
    return 0;
}

/* ====================================================================== */
/*                          meth_bam_iter_t                               */
/* ====================================================================== */

struct meth_bam_iter_s {
    samFile     *fp;
    sam_hdr_t   *hdr;
    bam1_t      *rec;
    hts_base_mod_state *mod_state;
    float        threshold;
    meth_pileup_t *pileup;          /* may be NULL */

    /* per-record scratch */
    char        *seq_buf;            /* ASCII, length seq_buf_n; capacity seq_buf_m */
    int32_t      seq_buf_m;
    char        *qual_buf;
    int32_t      qual_buf_m;
    meth_call_t *call_buf;
    uint32_t     call_buf_n, call_buf_m;
    int32_t     *r2r;                /* read_to_ref, length seq_len */
    int32_t      r2r_m;
};

static void grow_seq_buf(meth_bam_iter_t *it, int32_t need)
{
    if (need <= it->seq_buf_m) return;
    int32_t m = it->seq_buf_m ? it->seq_buf_m : 1024;
    while (m < need) m <<= 1;
    it->seq_buf = (char*)realloc(it->seq_buf, m + 1);
    it->seq_buf_m = m;
}
static void grow_qual_buf(meth_bam_iter_t *it, int32_t need)
{
    if (need <= it->qual_buf_m) return;
    int32_t m = it->qual_buf_m ? it->qual_buf_m : 1024;
    while (m < need) m <<= 1;
    it->qual_buf = (char*)realloc(it->qual_buf, m + 1);
    it->qual_buf_m = m;
}
static void grow_r2r(meth_bam_iter_t *it, int32_t need)
{
    if (need <= it->r2r_m) return;
    int32_t m = it->r2r_m ? it->r2r_m : 1024;
    while (m < need) m <<= 1;
    it->r2r = (int32_t*)realloc(it->r2r, (size_t)m * sizeof(int32_t));
    it->r2r_m = m;
}
static void grow_calls(meth_bam_iter_t *it, uint32_t need)
{
    if (need <= it->call_buf_m) return;
    uint32_t m = it->call_buf_m ? it->call_buf_m : 64;
    while (m < need) m <<= 1;
    it->call_buf = (meth_call_t*)realloc(it->call_buf, (size_t)m * sizeof(meth_call_t));
    it->call_buf_m = m;
}

meth_bam_iter_t *meth_bam_iter_open(const char *bam_path, const char *pileup_path, float threshold)
{
    samFile *fp = sam_open(bam_path, "r");
    if (!fp) {
        fprintf(stderr, "[E::meth_bam_iter_open] cannot open %s: %s\n", bam_path, strerror(errno));
        return NULL;
    }
    sam_hdr_t *hdr = sam_hdr_read(fp);
    if (!hdr) {
        fprintf(stderr, "[E::meth_bam_iter_open] cannot read header from %s\n", bam_path);
        sam_close(fp);
        return NULL;
    }
    meth_bam_iter_t *it = (meth_bam_iter_t*)calloc(1, sizeof(meth_bam_iter_t));
    it->fp = fp;
    it->hdr = hdr;
    it->rec = bam_init1();
    it->mod_state = hts_base_mod_state_alloc();
    it->threshold = threshold;
    if (pileup_path) {
        it->pileup = meth_pileup_load(pileup_path, threshold);
        if (!it->pileup) {
            fprintf(stderr, "[W::meth_bam_iter_open] pileup load failed; continuing without overrides\n");
        }
    }
    return it;
}

void meth_bam_iter_close(meth_bam_iter_t *it)
{
    if (!it) return;
    if (it->pileup) meth_pileup_destroy(it->pileup);
    if (it->mod_state) hts_base_mod_state_free(it->mod_state);
    if (it->rec) bam_destroy1(it->rec);
    if (it->hdr) sam_hdr_destroy(it->hdr);
    if (it->fp)  sam_close(it->fp);
    free(it->seq_buf);
    free(it->qual_buf);
    free(it->call_buf);
    free(it->r2r);
    free(it);
}

static void decode_seq(const bam1_t *b, char *out)
{
    static const char *nt16 = "=ACMGRSVTWYHKDBN";
    const uint8_t *s = bam_get_seq(b);
    int32_t l = b->core.l_qseq;
    for (int32_t i = 0; i < l; ++i) {
        out[i] = nt16[bam_seqi(s, i)];
    }
    out[l] = 0;
}

static int decode_qual(const bam1_t *b, char *out)
{
    const uint8_t *q = bam_get_qual(b);
    int32_t l = b->core.l_qseq;
    if (l == 0 || q[0] == 0xff) return 0;
    for (int32_t i = 0; i < l; ++i) out[i] = (char)(q[i] + 33);
    out[l] = 0;
    return 1;
}

/* build read→ref map for the current BAM record (BAM-SEQ position → 0-based ref
 * position, or -1 for insertion/clip) */
static int build_r2r(meth_bam_iter_t *it)
{
    bam1_t *b = it->rec;
    int32_t l = b->core.l_qseq;
    grow_r2r(it, l);
    for (int32_t i = 0; i < l; ++i) it->r2r[i] = -1;

    if (b->core.flag & BAM_FUNMAP) return 0;
    int32_t read_pos = 0, ref_pos = b->core.pos;
    const uint32_t *cig = bam_get_cigar(b);
    for (uint32_t i = 0; i < b->core.n_cigar; ++i) {
        uint32_t op = bam_cigar_op(cig[i]);
        uint32_t len = bam_cigar_oplen(cig[i]);
        int consume_q = (bam_cigar_type(op) & 1) != 0;
        int consume_r = (bam_cigar_type(op) & 2) != 0;
        if (consume_q && consume_r) {
            for (uint32_t k = 0; k < len; ++k) {
                if (read_pos + (int32_t)k < l)
                    it->r2r[read_pos + (int32_t)k] = ref_pos + (int32_t)k;
            }
            read_pos += len; ref_pos += len;
        } else if (consume_q) {
            read_pos += len;
        } else if (consume_r) {
            ref_pos += len;
        } else {
            /* H or P: skip both */
        }
    }
    return 1;
}

/* mark positions are returned in
 * original-read orientation, for reverse-aligned
 * records, HTSlib reports the mark at the BAM-SEQ 'G' position: the same
 * physical methylated C in original orientation is at (seq_len - 1 - bam_pos) */
static int extract_calls_from_mm(meth_bam_iter_t *it)
{
    bam1_t *b = it->rec;
    it->call_buf_n = 0;

    if (bam_parse_basemod(b, it->mod_state) < 0) {
        /* No MM tag is fine — just no calls. */
        return 0;
    }
    hts_base_mod mods[4];
    int pos;
    int is_reverse = (b->core.flag & BAM_FREVERSE) != 0;
    int32_t l = b->core.l_qseq;
    while (1) {
        int n = bam_next_basemod(b, it->mod_state, mods, 4, &pos);
        if (n <= 0) break;
        for (int i = 0; i < n; ++i) {
            /* Only 5mC for now, modified_base is the modification ASCII code */
            int code = mods[i].modified_base;
            int canonical = mods[i].canonical_base;
            if (code != 'm' || canonical != 'C') continue;
            if (mods[i].qual < 0) continue;   /* unknown / unchecked */
            double prob = ((double)mods[i].qual + 0.5) / 256.0;
            if (fabs(prob - 0.5) <= it->threshold) continue;
            uint8_t state = (prob > 0.5) ? 1 : 0;

            int32_t orig_pos;
            if (is_reverse) {
                orig_pos = l - 1 - pos;
            } else {
                orig_pos = pos;
            }
            if (orig_pos < 0 || orig_pos >= l) continue;

            grow_calls(it, it->call_buf_n + 1);
            it->call_buf[it->call_buf_n].position = (uint32_t)orig_pos;
            it->call_buf[it->call_buf_n].state = state;
            it->call_buf_n++;
        }
    }
    return 0;
}

static inline char meth_comp_base(char c)
{
    switch (c) {
        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'T': return 'A';
        case 'a': return 't';
        case 'c': return 'g';
        case 'g': return 'c';
        case 't': return 'a';
        default:  return 'N';
    }
}

static void rc_ascii_inplace(char *s, int32_t l)
{
    for (int32_t a = 0, b = l - 1; a < b; ++a, --b) {
        char ca = meth_comp_base(s[a]);
        char cb = meth_comp_base(s[b]);
        s[a] = cb; s[b] = ca;
    }
    if (l & 1) {
        int32_t m = l / 2;
        s[m] = meth_comp_base(s[m]);
    }
}

static void rev_qual_inplace(char *q, int32_t l)
{
    for (int32_t a = 0, b = l - 1; a < b; ++a, --b) {
        char tmp = q[a]; q[a] = q[b]; q[b] = tmp;
    }
}

static int call_pos_cmp(const void *a, const void *b)
{
    uint32_t pa = ((const meth_call_t*)a)->position;
    uint32_t pb = ((const meth_call_t*)b)->position;
    return (pa < pb) ? -1 : (pa > pb);
}

/* apply pileup overrides: for reverse-aligned
 * records the BAM position of the dyad's C lies at (seq_len - 2 - orig_p),
 * because in BAM orientation the original C maps to a G and the BAM-side C is
 * one base earlier in BAM coordinates */
static void apply_pileup_override(meth_bam_iter_t *it)
{
    if (!it->pileup) return;
    bam1_t *b = it->rec;
    if (b->core.flag & BAM_FUNMAP) return;
    if (b->core.tid < 0) return;
    const char *ctg = sam_hdr_tid2name(it->hdr, b->core.tid);
    if (!ctg) return;
    const pileup_contig_t *pc = pileup_find_contig(it->pileup, ctg);
    if (!pc) return;

    if (!build_r2r(it)) return;

    if (it->call_buf_n > 1 && it->call_buf)
        qsort(it->call_buf, it->call_buf_n, sizeof(meth_call_t), call_pos_cmp);

    const int is_reverse = (b->core.flag & BAM_FREVERSE) != 0;
    const char *seq = it->seq_buf;
    int32_t l = b->core.l_qseq;
    for (int32_t i = 0; i + 1 < l; ++i) {
        if ((seq[i] != 'C' && seq[i] != 'c') ||
            (seq[i+1] != 'G' && seq[i+1] != 'g')) continue;
        int32_t bam_dyad_c;
        if (is_reverse) {
            bam_dyad_c = l - 2 - i;
            if (bam_dyad_c < 0) continue;
        } else {
            bam_dyad_c = i;
        }
        int32_t ref_pos = it->r2r[bam_dyad_c];
        if (ref_pos < 0) continue;
        uint8_t st;
        if (!pileup_lookup(pc, (uint32_t)ref_pos, &st)) continue;

        /* if an existing confident MM call sits at this position keep it */
        uint32_t lo = 0, hi = it->call_buf_n;
        while (lo < hi) {
            uint32_t mid = lo + ((hi - lo) >> 1);
            if (it->call_buf[mid].position < (uint32_t)i) lo = mid + 1;
            else hi = mid;
        }
        if (lo < it->call_buf_n && it->call_buf[lo].position == (uint32_t)i) {
            it->call_buf[lo].state = st;
            continue;
        }
        grow_calls(it, it->call_buf_n + 1);
        memmove(&it->call_buf[lo + 1], &it->call_buf[lo],
                (size_t)(it->call_buf_n - lo) * sizeof(meth_call_t));
        it->call_buf[lo].position = (uint32_t)i;
        it->call_buf[lo].state = st;
        it->call_buf_n++;
    }
}

int meth_bam_iter_next(meth_bam_iter_t *it,
                        const char **name, int *name_len,
                        const char **seq,  int *seq_len,
                        const char **qual,
                        const meth_call_t **calls, uint32_t *n_calls)
{
    while (1) {
        int r = sam_read1(it->fp, it->hdr, it->rec);
        if (r < -1) {
            fprintf(stderr, "[E::meth_bam_iter_next] sam_read1 failed\n");
            return -1;
        }
        if (r == -1) return 0;  /* EOF */
        bam1_t *b = it->rec;
        if (b->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) continue;
        if (b->core.l_qseq <= 0) continue;

        int32_t l = b->core.l_qseq;
        grow_seq_buf(it, l + 1);
        grow_qual_buf(it, l + 1);
        decode_seq(b, it->seq_buf);
        int has_qual = decode_qual(b, it->qual_buf);

        const int is_reverse = (b->core.flag & BAM_FREVERSE) != 0;

        /* restore the sequence to original sequencer orientation */
        if (is_reverse) {
            rc_ascii_inplace(it->seq_buf, l);
            if (has_qual) rev_qual_inplace(it->qual_buf, l);
        }

        extract_calls_from_mm(it);

        apply_pileup_override(it);
        if (it->call_buf_n > 1 && it->call_buf)
            qsort(it->call_buf, it->call_buf_n, sizeof(meth_call_t), call_pos_cmp);

        if (name)     *name     = bam_get_qname(b);
        if (name_len) *name_len = (int)b->core.l_qname - 1;  /* minus the null */
        if (seq)      *seq      = it->seq_buf;
        if (seq_len)  *seq_len  = l;
        if (qual)     *qual     = has_qual ? it->qual_buf : NULL;
        if (calls)    *calls    = it->call_buf;
        if (n_calls)  *n_calls  = it->call_buf_n;
        return 1;
    }
}
