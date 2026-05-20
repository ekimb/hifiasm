#ifndef __HA_METH_H__
#define __HA_METH_H__

#include <stdint.h>
#include <stdio.h>


#define HA_RID_NO_METH ((uint32_t)0xFFFFFFFFu)

#ifdef __cplusplus
extern "C" {
#endif

/* ---- per-read confident CpG methylation calls ---- */

/*   single per-read methylation call, in current R_INF read-coordinate space
 *   position: index into the read sequence stored in R_INF
 *   state:    0 = unmethylated 1 = methylated
 *
 * uncertain MM/ML calls are dropped at load time and not stored: the sketch
 * layer treats any CpG dinucleotide in scope without a stored mark as
 * unmethylated (a confident methylated call would have produced an
 * entry). only confident calls are persisted */
typedef struct {
    uint32_t position;
    uint8_t  state;
} meth_call_t;

typedef struct {
    meth_call_t *a;
    uint32_t n;
    uint32_t m;
} meth_calls_t;

typedef struct {
    meth_calls_t *reads;   /* length = n_reads, indexed by rid */
    uint32_t      n_reads;
} meth_db_t;

extern meth_db_t meth_db;

int  meth_db_loaded(void);
void meth_db_init(uint32_t n_reads);
void meth_db_destroy(void);
void meth_db_grow_to(uint32_t min_n_reads);
void meth_db_reserve_rid(uint32_t rid, uint32_t cap);
void meth_db_set_calls(uint32_t rid, const meth_call_t *src, uint32_t n);


uint32_t meth_bam_count_primary(const char *bam_path);

/* per-mark contribution to the methylation-aware k-mer hash: folds
 * (offset, state) into a u64 symmetric under XOR,
 * `state` is 0=unmeth or 1=meth. */
static inline uint64_t meth_mark_mix(uint32_t offset, uint8_t state)
{
    uint64_t x = ((uint64_t)offset << 2) | (state & 3u);
    x = (x + 0x9E3779B97F4A7C15ULL) * 0xBF58476D1CE4E5B9ULL;
    x ^= x >> 30;
    x *= 0x94D049BB133111EBULL;
    x ^= x >> 27;
    return x;
}

/* ---- pileup ---- */

/* bedMethyl pileup: per-contig sorted array of (position, state) at forward
 * dyad-C positions */
typedef struct meth_pileup_s meth_pileup_t;

meth_pileup_t *meth_pileup_load(const char *path, float threshold);
void           meth_pileup_destroy(meth_pileup_t *p);

/* ---- BAM iterator ---- */

typedef struct meth_bam_iter_s meth_bam_iter_t;

meth_bam_iter_t *meth_bam_iter_open(const char *bam_path,
                                     const char *pileup_path,
                                     float threshold);
void meth_bam_iter_close(meth_bam_iter_t *it);

/* reads the next primary alignment, applies pileup overrides
 * returns 1 on success
 */
int meth_bam_iter_next(meth_bam_iter_t *it,
                        const char **name, int *name_len,
                        const char **seq,  int *seq_len,
                        const char **qual,
                        const meth_call_t **calls, uint32_t *n_calls);

#ifdef __cplusplus
}
#endif

#endif
