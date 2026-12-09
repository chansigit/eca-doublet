/* eca-doublet's C interface: Scrublet of one library, without Python (libeca_doublet.so, built by
 * tools/build-capi.sh). The steps are the Python package's (eca_doublet.scrublet), in C: the same numbers bit for bit,
 * for any thread count, given the same PCA and neighbour count.
 *
 * The PCA and the neighbour count are the caller's, passed in as functions: eca-pca's and eca-neighbors' engines,
 * already loaded by the caller. The library itself needs only libc, libm and libgomp. */
#ifndef ECA_DOUBLET_H
#define ECA_DOUBLET_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define ED_ABI 1

/* ED_ABI of the library; a caller built against another ABI must not call it. */
int ed_abi(void);
/* The library's version: the package's, e.g. "0.1.1" in the wheel; tools/build-capi.sh adds the commit, "0.1.1+e5a78c5". */
const char *ed_version(void);

/* eca_pca.pcs(X, k, scale=True): the centred PCA of the n x g CSR (indptr int64, indices int32, data double; canonical),
 * each column scaled to unit variance (ddof 1), into out (n x k float32, row-major). Returns 0; 4 when out holds the
 * result with a warning in err; anything else is an error, with its message in err. */
typedef int (*ed_pca_fn)(void *ctx, int64_t n, int64_t g, const int64_t *indptr, const int32_t *indices,
                         const double *data, int k, int threads, float *out, char *err, int errlen);

/* eca_neighbors.knn_counts(X, k, marked): for each row of the n x d float32 X, how many of its k nearest other rows
 * are marked (marked: n bytes, 0 or 1), into counts (n int32); exact, ties to the lower row. Returns 0, or nonzero
 * with a message in err. */
typedef int (*ed_count_fn)(void *ctx, const float *X, int64_t n, int d, int k, const uint8_t *marked, int threads,
                           int32_t *counts, char *err, int errlen);

typedef struct {
    int64_t n_obs;    /* cells kept by scanpy's filters (3 genes in 3 cells) */
    int64_t n_sim;    /* simulated doublets: 2 n_obs */
    int64_t n_hvg;    /* highly variable genes */
    int32_t k;        /* Scrublet's n_neighbors (uns['scrublet']['parameters']['n_neighbors']) */
    int32_t k_adj;    /* the neighbours a score counts over: k_adj - 1 nearest other points */
    int32_t n_pcs;    /* principal components of the manifold */
    double threshold; /* skimage's threshold_minimum of the simulated scores; NaN when none is found */
} ed_info;

/* Return codes. */
enum { ED_OK = 0, ED_RUNTIME = 1, ED_VALUE = 2, ED_NONCANONICAL = 3, ED_WARN = 4 };

/* eca_doublet.scrublet(counts[rows], n_prin_comps, seed, num_threads) of the raw counts in CSR (indptr int64, indices
 * int32, data of `kind`: 0 float32, 1 int32, 2 float64, 3 int64), n_rows x n_cols.
 * rows: n_sel strictly increasing row numbers, or NULL for all n_rows rows (n_sel = n_rows).
 * Outputs, in the order of the selected rows:
 *   score:     n_sel doubles, the doublet score; NaN for a cell scanpy's filter drops;
 *   predicted: n_sel bytes, 1 for a cell scored above the threshold;
 *   score_sim: room for 2 n_sel doubles; the first info->n_sim are the simulated doublets' scores;
 *   info:      the counts above and the threshold.
 * Returns ED_OK; ED_WARN when the results stand with a warning in err (the PCA's); ED_VALUE when the input does not
 * suit Scrublet (too few cells or genes after the filters, an index out of range, ...); ED_NONCANONICAL when some
 * row's indices are not strictly increasing (sort them and sum duplicates first); ED_RUNTIME when out of memory or
 * the PCA or the neighbour count failed. The same results for any `threads`. */
int ed_scrublet(int64_t n_rows, int32_t n_cols, const int64_t *indptr, const int32_t *indices, const void *data,
                int kind, const int64_t *rows, int64_t n_sel, int n_prin_comps, uint32_t seed, int threads,
                ed_pca_fn pca, void *pca_ctx, ed_count_fn count, void *count_ctx, double *score, uint8_t *predicted,
                double *score_sim, ed_info *info, char *err, int errlen);

#ifdef __cplusplus
}
#endif
#endif
