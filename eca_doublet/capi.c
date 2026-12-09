/* libeca_doublet.so: eca_doublet.scrublet in C (eca_doublet.h). prep.h does the steps the Python package already does
 * in C; this file does the rest, which the package does with numpy, pandas, scikit-learn and scikit-image, with their
 * arithmetic in their order:
 *   the median of the row sums (numpy), the seurat HVG cutoffs (pandas' cut and groupby mean / std), the doublet
 *   pairs (numpy's legacy RandomState and scikit-learn's sample_without_replacement), the z-scores and the axes
 *   (numpy), Scrublet's score, and the threshold (skimage's threshold_minimum: numpy's histogram, scipy's
 *   uniform_filter1d).
 * Compile as prep.h says: -ffp-contract=off, no -ffast-math. */
#include "eca_doublet.h"

#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <string.h>

#include "prep.h"

#ifndef ED_VERSION
#define ED_VERSION "unknown"
#endif

#define EXPECTED_DOUBLET_RATE 0.05
#define SIM_DOUBLET_RATIO 2.0

int ed_abi(void) { return ED_ABI; }
const char *ed_version(void) { return ED_VERSION; }

static int ed_fail(char *err, int errlen, int rc, const char *fmt, ...) {
    if (err && errlen > 0) {
        va_list ap;
        va_start(ap, fmt);
        vsnprintf(err, (size_t)errlen, fmt, ap);
        va_end(ap);
    }
    return rc;
}

/* ---- numpy ---- */

/* np.linspace(a, b, n) (endpoint): i * step + a, the last exactly b. */
static void ed_linspace(double a, double b, int n, double *y) {
    const double div = n - 1, delta = b - a, step = delta / div;
    for (int i = 0; i < n; i++) y[i] = step == 0 ? (i / div) * delta + a : i * step + a;
    y[n - 1] = b;
}

static int ed_cmp_f32(const void *a, const void *b) {
    float x = *(const float *)a, y = *(const float *)b;
    return (x > y) - (x < y);
}

/* np.median of the positive values of v (float32): the middle value, or the float32 mean of the two middle ones.
 * NaN when there are none. Returns -1 when out of memory, else 0. */
static int ed_median_pos(const float *v, int64_t n, float *med) {
    float *p = malloc((size_t)(n ? n : 1) * sizeof(float));
    int64_t m = 0;
    if (!p) return -1;
    for (int64_t i = 0; i < n; i++)
        if (v[i] > 0) p[m++] = v[i];
    float r = NAN;
    if (m) {
        qsort(p, (size_t)m, sizeof(float), ed_cmp_f32);
        r = m % 2 ? p[m / 2] : (p[m / 2 - 1] + p[m / 2]) / 2.0f;
    }
    free(p);
    *med = r;
    return 0;
}

/* ---- pandas: the seurat cutoffs of eca_doublet._hvg_mask ---- */

/* pd.cut(mean, 20, labels=False), the dispersions' mean (Kahan, as pandas' group_mean) and std (Welford, ddof 1, as
 * group_var) per bin, a bin without a std taking (0, its mean), then
 * (mean > 0.0125) & (mean < 3) & (nan_to_num((disp - bin mean) / bin std) > 0.5).
 * Returns 0; -1 when two bin edges coincide (pandas raises); -3 when a gene falls in no bin: a NaN mean, or a range so
 * narrow that lowering the first edge rounds back to the minimum (pandas labels it NaN, and the package's indexing by
 * the labels raises). */
static int ed_hvg_mask(int32_t ng, const double *mean, const double *disp, uint8_t *hvg) {
    enum { NB = 20 };
    double mn = mean[0], mx = mean[0], edges[NB + 1];
    for (int32_t g = 1; g < ng; g++) {
        if (mean[g] < mn) mn = mean[g];
        if (mean[g] > mx) mx = mean[g];
    }
    if (mn == mx) {
        mn -= mn != 0 ? 0.001 * fabs(mn) : 0.001;
        mx += mx != 0 ? 0.001 * fabs(mx) : 0.001;
        ed_linspace(mn, mx, NB + 1, edges);
    } else {
        ed_linspace(mn, mx, NB + 1, edges);
        edges[0] -= (mx - mn) * 0.001;
    }
    for (int i = 0; i < NB; i++)
        if (edges[i] == edges[i + 1]) return -1;
    int32_t *bin = malloc((size_t)ng * sizeof(int32_t));
    if (!bin) return -2;
    double sum[NB] = {0}, comp[NB] = {0}, wm[NB] = {0}, m2[NB] = {0}, bm[NB], bs[NB];
    int64_t nobs[NB] = {0};
    for (int32_t g = 0; g < ng; g++) {
        int lo = 0, hi = NB + 1; /* searchsorted(edges, mean, 'left') - 1 */
        while (lo < hi) {
            int m = (lo + hi) / 2;
            if (edges[m] < mean[g]) lo = m + 1;
            else hi = m;
        }
        int b = bin[g] = lo - 1;
        if (b < 0 || b >= NB) {
            free(bin);
            return -3;
        }
        double v = disp[g];
        if (v != v) continue;
        nobs[b]++;
        double y = v - comp[b], t = sum[b] + y;
        comp[b] = t - sum[b] - y;
        if (comp[b] != comp[b]) comp[b] = 0;
        sum[b] = t;
        double old = wm[b];
        wm[b] += (v - old) / (double)nobs[b];
        m2[b] += (v - wm[b]) * (v - old);
    }
    for (int b = 0; b < NB; b++) {
        bm[b] = nobs[b] ? sum[b] / (double)nobs[b] : NAN;
        bs[b] = nobs[b] > 1 ? sqrt(m2[b] / ((double)nobs[b] - 1)) : NAN;
        if (bs[b] != bs[b]) {
            bs[b] = bm[b];
            bm[b] = 0;
        }
    }
    for (int32_t g = 0; g < ng; g++) {
        double z = (disp[g] - bm[bin[g]]) / bs[bin[g]];
        if (z != z) z = 0;
        else if (z == INFINITY) z = 1.7976931348623157e308;
        else if (z == -INFINITY) z = -1.7976931348623157e308;
        hvg[g] = mean[g] > 0.0125 && mean[g] < 3 && z > 0.5;
    }
    free(bin);
    return 0;
}

/* numpy's pairwise sum of a[i]^2 (float64), as (pcs**2).sum(axis=0) adds one contiguous column: 0 plus the sum, in
 * blocks of 8 below 128 values, halves above. With two or more columns the reduction goes row by row instead. */
static double ed_pairwise_sq(const double *a, int64_t n) {
    if (n < 8) {
        double r = 0.;
        for (int64_t i = 0; i < n; i++) r += a[i] * a[i];
        return r;
    }
    if (n <= 128) {
        double r[8];
        int64_t i;
        for (int j = 0; j < 8; j++) r[j] = a[j] * a[j];
        for (i = 8; i < n - (n % 8); i += 8)
            for (int j = 0; j < 8; j++) r[j] += a[i + j] * a[i + j];
        double res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        for (; i < n; i++) res += a[i] * a[i];
        return res;
    }
    int64_t n2 = n / 2;
    n2 -= n2 % 8;
    return ed_pairwise_sq(a, n2) + ed_pairwise_sq(a + n2, n - n2);
}

/* ---- the doublet pairs: numpy's legacy RandomState (MT19937) ---- */

typedef struct {
    uint32_t key[624];
    int pos;
} ed_mt;

static void ed_mt_seed(ed_mt *s, uint32_t seed) {
    for (int i = 0; i < 624; i++) {
        s->key[i] = seed;
        seed = 1812433253u * (seed ^ (seed >> 30)) + (uint32_t)i + 1;
    }
    s->pos = 624;
}

static uint32_t ed_mt32(ed_mt *s) {
    if (s->pos == 624) {
        uint32_t *k = s->key, y;
        int i;
        for (i = 0; i < 624 - 397; i++) {
            y = (k[i] & 0x80000000u) | (k[i + 1] & 0x7fffffffu);
            k[i] = k[i + 397] ^ (y >> 1) ^ (-(y & 1) & 0x9908b0dfu);
        }
        for (; i < 623; i++) {
            y = (k[i] & 0x80000000u) | (k[i + 1] & 0x7fffffffu);
            k[i] = k[i + 397 - 624] ^ (y >> 1) ^ (-(y & 1) & 0x9908b0dfu);
        }
        y = (k[623] & 0x80000000u) | (k[0] & 0x7fffffffu);
        k[623] = k[396] ^ (y >> 1) ^ (-(y & 1) & 0x9908b0dfu);
        s->pos = 0;
    }
    uint32_t y = s->key[s->pos++];
    y ^= y >> 11;
    y ^= (y << 7) & 0x9d2c5680u;
    y ^= (y << 15) & 0xefc60000u;
    return y ^ (y >> 18);
}

/* A value in [0, max], as numpy's masked bounded draws and random_interval take it: the smallest mask >= max, 32-bit
 * draws while max fits in 32 bits, 64-bit ones (high word first) beyond. */
static uint64_t ed_mt_bounded(ed_mt *s, uint64_t max) {
    uint64_t mask = max, v;
    if (max == 0) return 0;
    for (int sh = 1; sh <= 32; sh *= 2) mask |= mask >> sh;
    if (max <= 0xffffffffu) {
        if (max == 0xffffffffu) return ed_mt32(s);
        while ((v = ed_mt32(s) & mask) > max) {
        }
    } else
        do {
            uint64_t high = ed_mt32(s); /* numpy's mt19937_next64: the first draw is the high word */
            v = (high << 32 | ed_mt32(s)) & mask;
        } while (v > max);
    return v;
}

/* eca_doublet._pairs: the first and second cells of the n_sim pairs drawn from the n_obs^2 by
 * sample_without_replacement(n_obs^2, n_sim, RandomState(seed)). Three of its paths occur: the first n_sim distinct
 * draws of randint(n_obs^2) (numpy's batch in _pairs, or scikit-learn's tracking selection); the start of
 * permutation(n_obs^2); all of them (n_sim = n_obs^2). Returns -1 when out of memory. */
static int ed_pairs(int64_t n_obs, int64_t n_sim, uint32_t seed, int64_t *pa, int64_t *pb) {
    const int64_t n_pop = n_obs * n_obs;
    const double ratio = (double)n_sim / (double)n_pop;
    ed_mt mt;
    ed_mt_seed(&mt, seed);
    if (ratio < 0.01 || (!(ratio > 0.01 && ratio < 0.99) && ratio < 0.2)) {
        /* open addressing on draw + 1 (0: empty), at most half full */
        uint64_t cap = 1;
        while (cap < 2 * (uint64_t)n_sim) cap <<= 1;
        uint64_t *set = calloc(cap, sizeof(uint64_t));
        if (!set) return -1;
        for (int64_t got = 0; got < n_sim;) {
            uint64_t d = ed_mt_bounded(&mt, (uint64_t)n_pop - 1), h = (d * 0x9e3779b97f4a7c15ull) & (cap - 1);
            while (set[h] && set[h] != d + 1) h = (h + 1) & (cap - 1);
            if (set[h]) continue;
            set[h] = d + 1;
            pa[got] = (int64_t)d / n_obs;
            pb[got++] = (int64_t)d % n_obs;
        }
        free(set);
    } else if (ratio > 0.01 && ratio < 0.99) {
        int64_t *p = malloc((size_t)n_pop * sizeof(int64_t));
        if (!p) return -1;
        for (int64_t i = 0; i < n_pop; i++) p[i] = i;
        for (int64_t i = n_pop - 1; i > 0; i--) {
            int64_t j = (int64_t)ed_mt_bounded(&mt, (uint64_t)i), t = p[i];
            p[i] = p[j];
            p[j] = t;
        }
        for (int64_t i = 0; i < n_sim; i++) {
            pa[i] = p[i] / n_obs;
            pb[i] = p[i] % n_obs;
        }
        free(p);
    } else /* reservoir sampling with n_sim = n_pop (n_obs 2): every pair, in order */
        for (int64_t i = 0; i < n_sim; i++) {
            pa[i] = i / n_obs;
            pb[i] = i % n_obs;
        }
    return 0;
}

/* ---- skimage's threshold_minimum ---- */

/* scipy.ndimage.uniform_filter1d(h, 3) (mode reflect) in place: a running sum in double (plus the entering value
 * minus the leaving one), each output that sum / 3 rounded to float32. */
static void ed_uniform3(float *h, int n) {
    double b[258];
    b[0] = h[0];
    for (int i = 0; i < n; i++) b[i + 1] = h[i];
    b[n + 1] = h[n - 1];
    double t = 0;
    for (int i = 0; i < 3; i++) t += b[i];
    h[0] = (float)(t / 3.0);
    for (int i = 1; i < n; i++) {
        t += b[i + 2] - b[i - 1];
        h[i] = (float)(t / 3.0);
    }
}

/* threshold_minimum(v) (256 bins); NaN where it raises. */
static double ed_threshold(const double *v, int64_t n) {
    enum { NB = 256 };
    double lo = v[0], hi = v[0], edges[NB + 1];
    for (int64_t i = 0; i < n; i++) {
        if (v[i] != v[i]) return NAN; /* numpy's min is NaN: histogram refuses the range */
        if (v[i] < lo) lo = v[i];
        if (v[i] > hi) hi = v[i];
    }
    if (!isfinite(lo) || !isfinite(hi)) return NAN;
    if (lo == hi) {
        lo -= 0.5;
        hi += 0.5;
    }
    ed_linspace(lo, hi, NB + 1, edges);
    for (int i = 0; i < NB; i++)
        if (edges[i] >= edges[i + 1]) return NAN;
    int64_t cnt[NB] = {0};
    const double denom = hi - lo;
    for (int64_t i = 0; i < n; i++) {
        int64_t b = (int64_t)(((v[i] - lo) / denom) * NB);
        if (b == NB) b--;
        if (v[i] < edges[b]) b--;
        if (v[i] >= edges[b + 1] && b != NB - 1) b++;
        cnt[b]++;
    }
    float h[NB];
    for (int i = 0; i < NB; i++) h[i] = (float)cnt[i];
    int nmax = 0, m0 = 0, m1 = 0, it;
    for (it = 0;; it++) {
        ed_uniform3(h, NB);
        int up = 1;
        nmax = 0;
        for (int i = 0; i < NB - 1; i++) {
            if (up > 0) {
                if (h[i + 1] < h[i]) {
                    up = -1;
                    if (nmax == 0) m0 = i;
                    else if (nmax == 1) m1 = i;
                    nmax++;
                }
            } else if (h[i + 1] > h[i])
                up = 1;
        }
        if (nmax < 3 || it == 9999) break;
    }
    if (nmax != 2 || it == 9999) return NAN;
    int at = m0;
    for (int i = m0 + 1; i <= m1; i++)
        if (h[i] < h[at]) at = i;
    return (edges[at] + edges[at + 1]) / 2.0;
}

/* ---- Scrublet ---- */

static int64_t *ed_offsets(const int64_t *len, int64_t n) {
    int64_t *o = malloc((size_t)(n + 1) * sizeof(int64_t));
    if (!o) return NULL;
    o[0] = 0;
    for (int64_t i = 0; i < n; i++) o[i + 1] = o[i] + len[i];
    return o;
}

int ed_scrublet(int64_t n_rows, int32_t n_cols, const int64_t *ip0, const int32_t *ix0, const void *x0, int kind,
                const int64_t *rows, int64_t n_sel, int n_prin_comps, uint32_t seed, int threads, ed_pca_fn pca,
                void *pca_ctx, ed_count_fn count, void *count_ctx, double *score, uint8_t *predicted,
                double *score_sim, ed_info *info, char *err, int errlen) {
    int rc = ED_RUNTIME, warn = 0;
    if (err && errlen > 0) err[0] = 0;
    if (threads < 1) threads = 1;
    if (!rows) n_sel = n_rows;
    if (kind < 0 || kind > 3 || n_sel < 0 || n_cols < 0) return ed_fail(err, errlen, ED_VALUE, "bad arguments");
    for (int64_t i = 0; rows && i < n_sel; i++)
        if (rows[i] < 0 || rows[i] >= n_rows || (i && rows[i] <= rows[i - 1]))
            return ed_fail(err, errlen, ED_VALUE, "rows must be strictly increasing, within 0..%lld",
                           (long long)n_rows - 1);
    memset(info, 0, sizeof(*info));
    info->threshold = NAN;
    for (int64_t i = 0; i < n_sel; i++) {
        score[i] = NAN;
        predicted[i] = 0;
    }

    int32_t *gid = malloc(((size_t)n_cols + 1) * sizeof(int32_t));
    int64_t *len = malloc(((size_t)n_sel + 1) * sizeof(int64_t)), *npos = malloc(((size_t)n_cols + 1) * sizeof(int64_t));
    int64_t *kept = NULL, *abs_rows = NULL, *ip = NULL, *cw = NULL, *cwh = NULL, *hp = NULL, *pa = NULL, *pb = NULL, *sp = NULL;
    int32_t *ix = NULL, *hid = NULL, *hi = NULL, *si = NULL, *cnts = NULL;
    float *x = NULL, *sums = NULL, *scale = NULL, *hraw = NULL, *pcs = NULL, *man = NULL;
    double *s = NULL, *ss = NULL, *lmean = NULL, *ldisp = NULL, *obs6 = NULL, *sim6 = NULL, *mean = NULL, *m2 = NULL;
    double *sd = NULL, *inv = NULL, *pc64 = NULL, *axes = NULL, *shift = NULL, *w = NULL, *sc = NULL;
    uint8_t *hvg = NULL, *marked = NULL;
    if (!gid || !len || !npos) goto oom;

    /* filter_genes(min_cells=3), filter_cells(min_genes=3); the kept matrix as float32 and its row sums */
    int64_t ng = ep_filter_count_rows(n_sel, rows, n_cols, ip0, ix0, x0, kind, 3, 3, threads, gid, len, npos);
    if (ng == -1) goto oom;
    if (ng == -3) {
        rc = ed_fail(err, errlen, ED_VALUE, "counts: a column index is out of range");
        goto done;
    }
    if (ng == -2) {
        rc = ed_fail(err, errlen, ED_NONCANONICAL, "counts: some row's indices are not strictly increasing");
        goto done;
    }
    int64_t n_obs = 0;
    for (int64_t k = 0; k < n_sel; k++) n_obs += len[k] >= 0;
    kept = malloc(((size_t)n_obs + 1) * sizeof(int64_t));
    abs_rows = malloc(((size_t)n_obs + 1) * sizeof(int64_t));
    if (!kept || !abs_rows) goto oom;
    for (int64_t k = 0, o = 0; k < n_sel; k++)
        if (len[k] >= 0) {
            kept[o] = k;
            abs_rows[o] = rows ? rows[k] : k;
            len[o++] = len[k];
        }
    if (!(ip = ed_offsets(len, n_obs))) goto oom;
    ix = malloc(((size_t)ip[n_obs] + 1) * sizeof(int32_t));
    x = malloc(((size_t)ip[n_obs] + 1) * sizeof(float));
    sums = malloc(((size_t)n_obs + 1) * sizeof(float));
    if (!ix || !x || !sums) goto oom;
    if (n_obs) ep_filter_copy(n_obs, abs_rows, ip0, ix0, x0, kind, gid, ip, ix, x, sums, threads);
    info->n_obs = n_obs;
    if (n_obs < 2 || ip[n_obs] == 0) {
        rc = ed_fail(err, errlen, ED_VALUE, "%lld cells left after scanpy's filters (3 genes in 3 cells): too few for Scrublet",
                     (long long)n_obs);
        goto done;
    }

    /* normalize_total to the median; the HVG statistics of its log1p; seurat's cutoffs */
    float med;
    if (ed_median_pos(sums, n_obs, &med)) goto oom;
    if (!(scale = malloc((size_t)n_obs * sizeof(float)))) goto oom;
    for (int64_t r = 0; r < n_obs; r++) {
        scale[r] = sums[r] / med;
        if (scale[r] == 0) scale[r] += 1;
    }
    const int32_t g_kept = (int32_t)ng;
    if (!(cw = malloc(((size_t)g_kept + 1) * sizeof(int64_t)))) goto oom;
    cw[0] = 0;
    for (int32_t g = 0, o = 0; g < n_cols; g++)
        if (gid[g] >= 0) {
            cw[o + 1] = cw[o] + npos[g];
            o++;
        }
    s = calloc((size_t)g_kept + 1, sizeof(double));
    ss = calloc((size_t)g_kept + 1, sizeof(double));
    lmean = malloc(((size_t)g_kept + 1) * sizeof(double));
    ldisp = malloc(((size_t)g_kept + 1) * sizeof(double));
    hvg = malloc((size_t)g_kept + 1);
    if (!s || !ss || !lmean || !ldisp || !hvg) goto oom;
    if (ep_gene_sums(n_obs, ip, ix, x, scale, g_kept, cw, s, ss, threads)) goto oom;
    ep_disp(g_kept, s, ss, n_obs, lmean, ldisp);
    int hm = g_kept ? ed_hvg_mask(g_kept, lmean, ldisp, hvg) : 0;
    if (hm == -2) goto oom;
    if (hm == -1 || hm == -3) {
        rc = ed_fail(err, errlen, ED_VALUE, hm == -1 ? "the HVG bins' edges are not unique (pandas' cut refuses them)"
                                                     : "a gene's mean falls in none of the HVG bins (pandas' cut gives it none)");
        goto done;
    }
    int64_t n_hvg = 0;
    if (!(hid = malloc(((size_t)g_kept + 1) * sizeof(int32_t)))) goto oom;
    for (int32_t g = 0; g < g_kept; g++) hid[g] = hvg[g] ? (int32_t)n_hvg++ : -1;
    info->n_hvg = n_hvg;
    if (n_hvg < 2) {
        rc = ed_fail(err, errlen, ED_VALUE, "%lld highly variable genes: too few for Scrublet", (long long)n_hvg);
        goto done;
    }

    /* the observed cells' HVG counts: raw (float32) and normalised to 1e6 (double) */
    ep_sub_count(n_obs, ip, ix, hid, len, threads);
    if (!(hp = ed_offsets(len, n_obs))) goto oom;
    hi = malloc(((size_t)hp[n_obs] + 1) * sizeof(int32_t));
    hraw = malloc(((size_t)hp[n_obs] + 1) * sizeof(float));
    obs6 = malloc(((size_t)hp[n_obs] + 1) * sizeof(double));
    if (!hi || !hraw || !obs6) goto oom;
    if (hp[n_obs]) ep_sub_fill(n_obs, ip, ix, x, scale, hid, hp, hi, hraw, obs6, threads);
    free(ix), free(x);
    ix = NULL, x = NULL;

    /* the simulated doublets: sums of two observed cells' raw HVG counts, normalised to 1e6 */
    const int64_t n_sim = (int64_t)((double)n_obs * SIM_DOUBLET_RATIO);
    info->n_sim = n_sim;
    pa = malloc((size_t)n_sim * sizeof(int64_t));
    pb = malloc((size_t)n_sim * sizeof(int64_t));
    int64_t *slen = malloc(((size_t)n_sim + 1) * sizeof(int64_t));
    if (!pa || !pb || !slen || ed_pairs(n_obs, n_sim, seed, pa, pb)) {
        free(slen);
        goto oom;
    }
    int positive = 1;
    for (int64_t e = 0; e < hp[n_obs]; e++) positive &= hraw[e] > 0;
    if (ep_sim(n_sim, pa, pb, hp, hi, hraw, positive, (int32_t)n_hvg, NULL, NULL, NULL, slen, threads)) {
        free(slen);
        goto oom;
    }
    sp = ed_offsets(slen, n_sim);
    free(slen);
    if (!sp) goto oom;
    si = malloc(((size_t)sp[n_sim] + 1) * sizeof(int32_t));
    sim6 = malloc(((size_t)sp[n_sim] + 1) * sizeof(double));
    if (!si || !sim6) goto oom;
    if (ep_sim(n_sim, pa, pb, hp, hi, hraw, positive, (int32_t)n_hvg, sp, si, sim6, NULL, threads)) goto oom;
    free(hraw), free(pa), free(pb);
    hraw = NULL, pa = NULL, pb = NULL;

    /* z-scores from the observed cells (ddof 1, a constant gene keeps 1) */
    mean = calloc((size_t)n_hvg, sizeof(double));
    m2 = calloc((size_t)n_hvg, sizeof(double));
    sd = malloc((size_t)n_hvg * sizeof(double));
    inv = malloc((size_t)n_hvg * sizeof(double));
    w = malloc((size_t)n_hvg * sizeof(double));
    if (!mean || !m2 || !sd || !inv || !w) goto oom;
    if (hp[n_obs]) ep_col_stats(n_obs, hp, hi, obs6, 1.0 / (double)n_obs, mean, m2);
    for (int64_t g = 0; g < n_hvg; g++) {
        sd[g] = sqrt((m2[g] - mean[g] * mean[g]) * (double)n_obs / (double)(n_obs - 1));
        if (sd[g] == 0) sd[g] = 1;
        inv[g] = 1 / sd[g];
        w[g] = mean[g] / sd[g];
    }

    /* the PCA of the observed cells (eca_pca.pcs, scaled), every cell projected onto it */
    int64_t npc = n_prin_comps;
    if (n_obs - 1 < npc) npc = n_obs - 1;
    if (n_hvg - 1 < npc) npc = n_hvg - 1;
    if (npc < 1 || npc > 1024) {
        rc = ed_fail(err, errlen, ED_VALUE, "n_prin_comps=%d: the PCA needs 1 to 1024 components, and has %lld",
                     n_prin_comps, (long long)npc);
        goto done;
    }
    info->n_pcs = (int32_t)npc;
    pcs = malloc((size_t)(n_obs * npc) * sizeof(float));
    if (!pcs) goto oom;
    int prc = pca(pca_ctx, n_obs, n_hvg, hp, hi, obs6, (int)npc, threads, pcs, err, errlen);
    if (prc == ED_WARN) warn = 1;
    else if (prc) {
        rc = ED_RUNTIME;
        goto done;
    }
    pc64 = malloc((size_t)(n_obs * npc) * sizeof(double));
    axes = calloc((size_t)(n_hvg * npc), sizeof(double));
    shift = calloc((size_t)npc, sizeof(double));
    sc = calloc((size_t)npc, sizeof(double));
    if (!pc64 || !axes || !shift || !sc) goto oom;
    for (int64_t i = 0; i < n_obs * npc; i++) pc64[i] = pcs[i];
    if (npc == 1)
        sc[0] = 0. + ed_pairwise_sq(pc64, n_obs);
    else
        for (int64_t r = 0; r < n_obs; r++)
            for (int64_t c = 0; c < npc; c++) sc[c] += pc64[r * npc + c] * pc64[r * npc + c];
    if (!(cwh = malloc(((size_t)n_hvg + 1) * sizeof(int64_t)))) goto oom;
    cwh[0] = 0;
    for (int32_t g = 0, o = 0; g < g_kept; g++) /* the HVGs' weights for splitting them between threads */
        if (hvg[g]) {
            cwh[o + 1] = cwh[o] + (cw[g + 1] - cw[g]);
            o++;
        }
    if (hp[n_obs]) ep_axes(n_obs, hp, hi, obs6, inv, pc64, (int)npc, (int32_t)n_hvg, cwh, axes, threads);
    for (int64_t g = 0; g < n_hvg; g++)
        for (int64_t c = 0; c < npc; c++) axes[g * npc + c] /= sc[c];
    ep_shift((int32_t)n_hvg, w, axes, (int)npc, shift);
    const int64_t n_all = n_obs + n_sim;
    man = malloc((size_t)(n_all * npc) * sizeof(float));
    if (!man) goto oom;
    if (ep_project(n_obs, hp, hi, obs6, inv, axes, shift, (int32_t)n_hvg, (int)npc, man, threads) ||
        ep_project(n_sim, sp, si, sim6, inv, axes, shift, (int32_t)n_hvg, (int)npc, man + n_obs * npc, threads))
        goto oom;

    /* neighbours: the simulated doublets among each point's k_adj - 1 nearest other points (eca_neighbors.knn_counts) */
    const int32_t k = (int32_t)nearbyint(0.5 * sqrt((double)n_obs));
    const int32_t k_adj = (int32_t)nearbyint(k * (1 + (double)n_sim / (double)n_obs));
    info->k = k;
    info->k_adj = k_adj;
    if (k_adj - 1 < 1 || k_adj - 1 >= n_all || n_all > INT32_MAX) {
        rc = ed_fail(err, errlen, ED_VALUE, "k=%d does not fit %lld points", k_adj - 1, (long long)n_all);
        goto done;
    }
    for (int64_t i = 0; i < n_all * npc; i++)
        if (!(fabsf(man[i]) <= 1e15f)) {
            rc = ed_fail(err, errlen, ED_VALUE, "the manifold has NaN or infinite values, or values beyond 1e15");
            goto done;
        }
    marked = malloc((size_t)n_all);
    cnts = malloc((size_t)n_all * sizeof(int32_t));
    if (!marked || !cnts) goto oom;
    for (int64_t i = 0; i < n_all; i++) marked[i] = i >= n_obs;
    char cerr[256] = "";
    if (count(count_ctx, man, n_all, (int)npc, k_adj - 1, marked, threads, cnts, cerr, sizeof cerr)) {
        rc = ed_fail(err, errlen, ED_RUNTIME, "neighbour count: %s", cerr);
        goto done;
    }

    /* Scrublet's score, the threshold on the simulated doublets' scores */
    const double rho = EXPECTED_DOUBLET_RATE, rr = (double)n_sim / (double)n_obs, nn = (double)k_adj;
    for (int64_t i = 0; i < n_all; i++) {
        double q = (double)(cnts[i] + 1) / (nn + 2);
        double v = q * rho / rr / (1 - rho - q * (1 - rho - rho / rr));
        if (i < n_obs) score[kept[i]] = v;
        else score_sim[i - n_obs] = v;
    }
    info->threshold = ed_threshold(score_sim, n_sim);
    if (info->threshold == info->threshold)
        for (int64_t i = 0; i < n_obs; i++) predicted[kept[i]] = score[kept[i]] > info->threshold;
    rc = warn ? ED_WARN : ED_OK;
    goto done;
oom:
    rc = ed_fail(err, errlen, ED_RUNTIME, "eca_doublet: out of memory");
done:
    free(gid), free(len), free(npos), free(kept), free(abs_rows), free(ip), free(cw), free(cwh), free(hp), free(pa), free(pb);
    free(sp), free(ix), free(hid), free(hi), free(si), free(cnts), free(x), free(sums), free(scale), free(hraw);
    free(pcs), free(man), free(s), free(ss), free(lmean), free(ldisp), free(obs6), free(sim6), free(mean), free(m2);
    free(sd), free(inv), free(pc64), free(axes), free(shift), free(w), free(sc), free(hvg), free(marked);
    return rc;
}
