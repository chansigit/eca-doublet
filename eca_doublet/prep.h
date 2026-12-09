/* Scrublet's preprocessing as cellgraph.scrublet computes it with scanpy and scipy, operation for operation, on CSR
 * matrices: the two filters; the normalisations (row sums accumulated in double in stored order, rounded to float);
 * the HVG statistics (sums over the cells in order); the simulated doublets (scipy's merge of two sorted rows); the
 * z-score statistics; the projection on the PCs, in the order scipy's sparse products accumulate.
 *
 * Loops over rows run in parallel; every sum over cells runs on one thread, in cell order. Results therefore do not
 * depend on the thread count.
 *
 * Compile without FMA contraction (-ffp-contract=off): every product is rounded before its sum, as in scipy's
 * baseline build.
 *
 * Where today's numbers depend on the CPU, these use a fixed reference instead:
 * - log1p, expm1 and log come from the C library (glibc). numpy's float32 log1p/expm1 and float64 log/log1p run
 *   SIMD code on AVX-512 CPUs that differs from glibc in the last bit.
 * - The shift is a sequential dot product, not OpenBLAS's dgemv. */
#ifndef ECA_DOUBLET_PREP_H
#define ECA_DOUBLET_PREP_H

#include <immintrin.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include <omp.h>

/* One entry of a data array as float32, converted the way numpy's astype(float32) converts it. kind: 0 float32,
 * 1 int32, 2 float64, 3 int64. */
static inline float ep_val(const void *x, int kind, int64_t e) {
    switch (kind) {
    case 0: return ((const float *)x)[e];
    case 1: return (float)((const int32_t *)x)[e];
    case 2: return (float)((const double *)x)[e];
    default: return (float)((const int64_t *)x)[e];
    }
}

/* scanpy's filter_genes(min_cells), then filter_cells(min_genes) on the genes left, of the rows sel[k], k < n_rows
 * (sel NULL: rows 0 .. n_rows - 1). Both count entries that are positive as float32.
 * gid[g]: the gene's index among the kept genes, or -1. npos[g]: its positive entries.
 * len[k]: the number of the k-th row's entries in kept genes if the row is kept, else -1.
 * Returns the number of genes kept; -1 when out of memory; -2 when a row's indices are not strictly increasing (not
 * canonical); -3 when an index is out of range. */
static int64_t ep_filter_count_rows(int64_t n_rows, const int64_t *sel, int32_t n_cols, const int64_t *ip,
                                    const int32_t *ix, const void *x, int kind, int min_cells, int min_genes,
                                    int threads, int32_t *gid, int64_t *len, int64_t *npos) {
    int32_t *cnt = calloc((size_t)threads * (size_t)n_cols + 1, sizeof(int32_t));
    int bad = 0;
    if (!cnt) return -1;
#pragma omp parallel num_threads(threads) reduction(| : bad)
    {
        int32_t *c = cnt + (size_t)omp_get_thread_num() * (size_t)n_cols;
#pragma omp for schedule(static)
        for (int64_t k = 0; k < n_rows; k++) {
            const int64_t r = sel ? sel[k] : k;
            for (int64_t e = ip[r]; e < ip[r + 1]; e++) {
                int32_t g = ix[e];
                if (g < 0 || g >= n_cols) {
                    bad |= 2;
                    continue;
                }
                if (e > ip[r] && g <= ix[e - 1]) bad |= 1;
                if (ep_val(x, kind, e) > 0) c[g]++;
            }
        }
    }
    if (bad) {
        free(cnt);
        return bad & 2 ? -3 : -2;
    }
    int64_t ng = 0;
    for (int32_t g = 0; g < n_cols; g++) {
        int64_t s = 0;
        for (int t = 0; t < threads; t++) s += cnt[(size_t)t * (size_t)n_cols + g];
        npos[g] = s;
        gid[g] = s >= min_cells ? (int32_t)ng++ : -1;
    }
    free(cnt);
#pragma omp parallel for num_threads(threads) schedule(static)
    for (int64_t k = 0; k < n_rows; k++) {
        const int64_t r = sel ? sel[k] : k;
        int64_t n = 0, pos = 0;
        for (int64_t e = ip[r]; e < ip[r + 1]; e++)
            if (gid[ix[e]] >= 0) {
                n++;
                pos += ep_val(x, kind, e) > 0;
            }
        len[k] = pos >= min_genes ? n : -1;
    }
    return ng;
}

/* The same of every row (the Python binding's). */
static inline int64_t ep_filter_count(int64_t n_rows, int32_t n_cols, const int64_t *ip, const int32_t *ix,
                                      const void *x, int kind, int min_cells, int min_genes, int threads,
                                      int32_t *gid, int64_t *len, int64_t *npos) {
    return ep_filter_count_rows(n_rows, NULL, n_cols, ip, ix, x, kind, min_cells, min_genes, threads, gid, len, npos);
}

/* Copies the kept rows (rows[k], k < n_out), restricted to the kept genes and renumbered, into the float32 CSR
 * (op, oi, ox).
 * sums[k]: the row's sum, accumulated in double in stored order and rounded to float (scanpy's normalize_total). */
static void ep_filter_copy(int64_t n_out, const int64_t *rows, const int64_t *ip, const int32_t *ix, const void *x,
                           int kind, const int32_t *gid, const int64_t *op, int32_t *oi, float *ox, float *sums,
                           int threads) {
#pragma omp parallel for num_threads(threads) schedule(dynamic, 64)
    for (int64_t k = 0; k < n_out; k++) {
        int64_t r = rows[k], o = op[k];
        double s = 0;
        for (int64_t e = ip[r]; e < ip[r + 1]; e++) {
            int32_t g = gid[ix[e]];
            if (g < 0) continue;
            float v = ep_val(x, kind, e);
            oi[o] = g;
            ox[o++] = v;
            s += (double)v;
        }
        sums[k] = (float)s;
    }
}

/* Gene ranges for loops partitioned by gene: thread t of nt takes the genes g with cw[g] in [t, t + 1) * cw[n] / nt
 * (cw: cumulative weights, n + 1 entries), so every gene's sum over cells is made by one thread, in cell order. */
static void ep_range(const int64_t *cw, int32_t n, int t, int nt, int32_t *g0, int32_t *g1) {
    int32_t b[2];
    for (int j = 0; j < 2; j++) {
        int64_t want = (int64_t)((double)cw[n] * (t + j) / nt);
        int32_t lo = 0, hi = n;
        while (lo < hi) { /* first g with cw[g] >= want */
            int32_t m = lo + (hi - lo) / 2;
            if (cw[m] < want) lo = m + 1;
            else hi = m;
        }
        b[j] = j && t + 1 == nt ? n : lo;
    }
    *g0 = b[0];
    *g1 = b[1];
}

/* First entry of [b, e) with an index >= g (indices increasing). */
static inline int64_t ep_lower(const int32_t *ix, int64_t b, int64_t e, int32_t g) {
    while (b < e) {
        int64_t m = b + (e - b) / 2;
        if (ix[m] < g) b = m + 1;
        else e = m;
    }
    return b;
}

/* Whole-number values 1 .. EP_SMALL - 1: one log1p/expm1 per row, thread and value. */
#define EP_SMALL 4096
static inline int ep_small(float v) { return v >= 1.0f && v < (float)EP_SMALL && v == (float)(int32_t)v; }

/* The HVG statistics as scanpy's HVG step sums them over the cells in order:
 *   s[g] += f, ss[g] += f * f (squared in float),
 * with f = expm1(log1p(v / scale[r])) in float32 (glibc), the log1p layer and its expm1.
 * Genes are partitioned between threads (cw: cumulative weights).
 * Returns -1 when out of memory. */
static int ep_gene_sums(int64_t n_rows, const int64_t *ip, const int32_t *ix, const float *x, const float *scale,
                        int32_t n_genes, const int64_t *cw, double *s, double *ss, int threads) {
    int fail = 0;
#pragma omp parallel num_threads(threads) reduction(| : fail)
    {
        int32_t g0, g1;
        int64_t *stamp = malloc(EP_SMALL * sizeof(int64_t));
        float *fv = malloc(EP_SMALL * sizeof(float));
        ep_range(cw, n_genes, omp_get_thread_num(), omp_get_num_threads(), &g0, &g1);
        if (!stamp || !fv) fail = 1;
        else if (g0 < g1) {
            for (int i = 0; i < EP_SMALL; i++) stamp[i] = -1;
            for (int64_t r = 0; r < n_rows; r++)
                for (int64_t e = ep_lower(ix, ip[r], ip[r + 1], g0); e < ip[r + 1] && ix[e] < g1; e++) {
                    float v = x[e], f;
                    if (ep_small(v)) {
                        int32_t c = (int32_t)v;
                        if (stamp[c] != r) {
                            stamp[c] = r;
                            fv[c] = expm1f(log1pf(v / scale[r]));
                        }
                        f = fv[c];
                    } else
                        f = expm1f(log1pf(v / scale[r]));
                    float q = f * f;
                    s[ix[e]] += (double)f;
                    ss[ix[e]] += (double)q;
                }
        }
        free(stamp);
        free(fv);
    }
    return fail ? -1 : 0;
}

/* scanpy's seurat dispersions from the HVG sums over n cells, in the order numpy evaluates them:
 *   mean = s / n, var = (ss / n - mean^2) * (n / (n - 1)), mean 0 -> 1e-12, disp = var / mean, disp 0 -> NaN;
 * then lmean = log1p(mean) and ldisp = log(disp) (glibc). */
static void ep_disp(int32_t n_genes, const double *s, const double *ss, int64_t n, double *lmean, double *ldisp) {
    const double nn = (double)n, f = nn / (double)(n - 1);
    for (int32_t g = 0; g < n_genes; g++) {
        double m = s[g] / nn, var = ss[g] / nn - m * m;
        var *= f;
        if (m == 0) m = 1e-12;
        double dp = var / m;
        ldisp[g] = dp == 0 ? NAN : log(dp);
        lmean[g] = log1p(m);
    }
}

/* The number of each row's entries in the HVGs (hid[g] >= 0). */
static void ep_sub_count(int64_t n_rows, const int64_t *ip, const int32_t *ix, const int32_t *hid, int64_t *len,
                         int threads) {
#pragma omp parallel for num_threads(threads) schedule(static)
    for (int64_t r = 0; r < n_rows; r++) {
        int64_t n = 0;
        for (int64_t e = ip[r]; e < ip[r + 1]; e++) n += hid[ix[e]] >= 0;
        len[r] = n;
    }
}

/* Restricts the matrices to the HVGs, into a CSR with indptr hp and indices hi:
 * - hraw: raw[:, hvg] as float32;
 * - obs6: the median-normalised obs[:, hvg] (v / scale[r]), normalised again to a total of 1e6 and converted to
 *   double. */
static void ep_sub_fill(int64_t n_rows, const int64_t *ip, const int32_t *ix, const float *x, const float *scale,
                        const int32_t *hid, const int64_t *hp, int32_t *hi, float *hraw, double *obs6, int threads) {
#pragma omp parallel for num_threads(threads) schedule(dynamic, 64)
    for (int64_t r = 0; r < n_rows; r++) {
        int64_t o = hp[r];
        double s = 0;
        for (int64_t e = ip[r]; e < ip[r + 1]; e++) {
            int32_t g = hid[ix[e]];
            if (g < 0) continue;
            float v = x[e], y = v / scale[r];
            hi[o] = g;
            hraw[o] = v;
            obs6[o++] = y;
            s += (double)y;
        }
        float sc = (float)s / 1e6f;
        if (sc == 0) sc = 1;
        for (int64_t e = hp[r]; e < o; e++) obs6[e] = (double)((float)obs6[e] / sc);
    }
}

/* Scrublet's simulated doublets: raw rows pa[k] + pb[k] as scipy adds two sorted rows (float sums, zeros dropped,
 * indices in order), through a dense row (buf) and a bitmap of its genes, both per thread and left zeroed.
 * Two passes: with sim6 NULL, len[k] gets the number of entries (by popcount when every raw value is positive, so
 * that no sum is zero); otherwise indices go to si and the sums to sim6, from sp[k], normalised to a total of 1e6 and
 * converted to double.
 * Returns -1 when out of memory. */
static int ep_sim(int64_t n_sim, const int64_t *pa, const int64_t *pb, const int64_t *hp, const int32_t *hi,
                  const float *hraw, int positive, int32_t n_hvg, const int64_t *sp, int32_t *si, double *sim6,
                  int64_t *len, int threads) {
    int64_t nw = ((int64_t)n_hvg + 63) / 64;
    float *bufs = calloc((size_t)threads * (size_t)n_hvg + 1, sizeof(float));
    uint64_t *maps = calloc((size_t)threads * (size_t)nw + 1, sizeof(uint64_t));
    if (!bufs || !maps) {
        free(bufs);
        free(maps);
        return -1;
    }
#pragma omp parallel num_threads(threads)
    {
        float *buf = bufs + (size_t)omp_get_thread_num() * (size_t)n_hvg;
        uint64_t *map = maps + (size_t)omp_get_thread_num() * (size_t)nw;
#pragma omp for schedule(dynamic, 64)
        for (int64_t k = 0; k < n_sim; k++) {
            int64_t n = 0, o = sim6 ? sp[k] : 0;
            double s = 0;
            if (!sim6 && positive) { /* no sum can be zero: the entries are the union of the two rows' genes */
                for (int64_t e = hp[pa[k]]; e < hp[pa[k] + 1]; e++) map[hi[e] >> 6] |= 1ull << (hi[e] & 63);
                for (int64_t e = hp[pb[k]]; e < hp[pb[k] + 1]; e++) map[hi[e] >> 6] |= 1ull << (hi[e] & 63);
                for (int64_t w = 0; w < nw; w++) {
                    n += __builtin_popcountll(map[w]);
                    map[w] = 0;
                }
                len[k] = n;
                continue;
            }
            for (int64_t e = hp[pa[k]]; e < hp[pa[k] + 1]; e++) {
                buf[hi[e]] = hraw[e];
                map[hi[e] >> 6] |= 1ull << (hi[e] & 63);
            }
            for (int64_t e = hp[pb[k]]; e < hp[pb[k] + 1]; e++) {
                buf[hi[e]] += hraw[e]; /* 0 + b where the first row has no entry */
                map[hi[e] >> 6] |= 1ull << (hi[e] & 63);
            }
            for (int64_t w = 0; w < nw; w++) {
                uint64_t m = map[w];
                map[w] = 0;
                while (m) {
                    int32_t g = (int32_t)(w * 64 + __builtin_ctzll(m));
                    float v = buf[g];
                    m &= m - 1;
                    buf[g] = 0;
                    if (v == 0) continue;
                    if (sim6) {
                        si[o + n] = g;
                        sim6[o + n] = v;
                        s += (double)v;
                    }
                    n++;
                }
            }
            if (!sim6) {
                len[k] = n;
                continue;
            }
            float sc = (float)s / 1e6f;
            if (sc == 0) sc = 1;
            for (int64_t e = o; e < o + n; e++) sim6[e] = (double)((float)sim6[e] / sc);
        }
    }
    free(bufs);
    free(maps);
    return 0;
}

/* The z-score statistics, as scipy computes obs.mean(axis=0) and obs.multiply(obs).mean(axis=0): sums over the
 * cells in order of v * inv_n and of (v * v) * inv_n. */
static void ep_col_stats(int64_t n_rows, const int64_t *ip, const int32_t *ix, const double *x, double inv_n,
                         double *m, double *m2) {
    for (int64_t r = 0; r < n_rows; r++)
        for (int64_t e = ip[r]; e < ip[r + 1]; e++) {
            double v = x[e], v2 = v * v;
            m[ix[e]] += v * inv_n;
            if (v2 != 0) m2[ix[e]] += v2 * inv_n; /* scipy's elementwise product drops zeros */
        }
}

/* y.T @ pcs, with y = obs @ diag(inv), as scipy computes them: each entry y = v * inv[g] (zeros dropped), accumulated
 * over the cells in order into acc[g * npc + c]. Genes are partitioned between threads (cw: cumulative weights). */
static void ep_axes(int64_t n_rows, const int64_t *ip, const int32_t *ix, const double *x, const double *inv,
                    const double *pcs, int npc, int32_t n_genes, const int64_t *cw, double *acc, int threads) {
#pragma omp parallel num_threads(threads)
    {
        int32_t g0, g1;
        ep_range(cw, n_genes, omp_get_thread_num(), omp_get_num_threads(), &g0, &g1);
        if (g0 < g1)
            for (int64_t r = 0; r < n_rows; r++) {
                const double *p = pcs + r * npc;
                for (int64_t e = ep_lower(ix, ip[r], ip[r + 1], g0); e < ip[r + 1] && ix[e] < g1; e++) {
                    double y = x[e] * inv[ix[e]], *a = acc + (int64_t)ix[e] * npc;
                    if (y == 0) continue;
                    for (int c = 0; c < npc; c++) a[c] += y * p[c];
                }
            }
    }
}

/* shift = w @ axes as a sequential dot product over the genes, products rounded before each sum. */
static void ep_shift(int32_t n_genes, const double *w, const double *axes, int npc, double *shift) {
    for (int c = 0; c < npc; c++) shift[c] = 0;
    for (int32_t g = 0; g < n_genes; g++)
        for (int c = 0; c < npc; c++) shift[c] += w[g] * axes[(int64_t)g * npc + c];
}

/* One row of y @ axes into P doubles of registers (P = 4 * NV <= 32): axes padded to P columns, so that lanes past
 * npc add y * 0 to accumulators that start at +0 and stay unread. Separate multiply and add, as in scipy. */
#define EP_ROW(NV)                                                                                                    \
    do {                                                                                                              \
        __m256d A[NV];                                                                                                \
        for (int v = 0; v < NV; v++) A[v] = _mm256_setzero_pd();                                                     \
        for (int64_t e = ip[r + 1] - 1; e >= ip[r]; e--) {                                                           \
            double y = x[e] * inv[ix[e]];                                                                             \
            if (y == 0) continue;                                                                                     \
            const __m256d Y = _mm256_set1_pd(y);                                                                      \
            const double *ax = pad + (int64_t)ix[e] * 4 * NV;                                                         \
            for (int v = 0; v < NV; v++) A[v] = _mm256_add_pd(A[v], _mm256_mul_pd(Y, _mm256_load_pd(ax + 4 * v)));    \
        }                                                                                                             \
        double a[4 * NV] __attribute__((aligned(32)));                                                                \
        for (int v = 0; v < NV; v++) _mm256_store_pd(a + 4 * v, A[v]);                                               \
        for (int c = 0; c < npc; c++) out[r * npc + c] = (float)(a[c] - shift[c]);                                   \
    } while (0)

/* Each row of y @ axes - shift, rounded to float, into out[r * npc + c]: y = v * inv[g] with zeros dropped, taken in
 * reverse stored order (scipy's product with a diagonal matrix reverses each row). Rows run in parallel; up to 32
 * components the accumulators are AVX2 registers (axes copied with rows padded to 16 or 32), beyond that each
 * thread's accumulators fill whole cache lines.
 * Returns -1 when out of memory. */
static int ep_project(int64_t n_rows, const int64_t *ip, const int32_t *ix, const double *x, const double *inv,
                      const double *axes, const double *shift, int32_t n_genes, int npc, float *out, int threads) {
    const int P = npc <= 16 ? 16 : 32;
    if (npc <= 32) {
        double *pad = aligned_alloc(64, (size_t)n_genes * P * sizeof(double) + 64);
        if (!pad) return -1;
        for (int64_t g = 0; g < n_genes; g++)
            for (int c = 0; c < P; c++) pad[g * P + c] = c < npc ? axes[g * npc + c] : 0;
#pragma omp parallel for num_threads(threads) schedule(dynamic, 64)
        for (int64_t r = 0; r < n_rows; r++) {
            if (P == 16) EP_ROW(4);
            else EP_ROW(8);
        }
        free(pad);
        return 0;
    }
    const size_t stride = ((size_t)npc + 7) / 8 * 8;
    double *buf = aligned_alloc(64, (size_t)threads * stride * sizeof(double) + 64);
    if (!buf) return -1;
#pragma omp parallel num_threads(threads)
    {
        double *a = buf + (size_t)omp_get_thread_num() * stride;
#pragma omp for schedule(dynamic, 64)
        for (int64_t r = 0; r < n_rows; r++) {
            for (int c = 0; c < npc; c++) a[c] = 0;
            for (int64_t e = ip[r + 1] - 1; e >= ip[r]; e--) {
                double y = x[e] * inv[ix[e]];
                const double *ax = axes + (int64_t)ix[e] * npc;
                if (y == 0) continue;
                for (int c = 0; c < npc; c++) a[c] += y * ax[c];
            }
            for (int c = 0; c < npc; c++) out[r * npc + c] = (float)(a[c] - shift[c]);
        }
    }
    free(buf);
    return 0;
}

#endif
