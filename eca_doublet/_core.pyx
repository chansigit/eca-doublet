# distutils: language = c
"""C parts of eca-doublet: the exact neighbour count (knn_count.h) and Scrublet's preprocessing (prep.h). Arguments
are checked by the Python callers in __init__.py. Bounds checks are off, so &a[0] of an empty array is its data
pointer, which the C code does not read."""
import numpy as np

cimport numpy as cnp

cnp.import_array()
from libc.stdint cimport int32_t, int64_t, uint8_t


cdef extern from "knn_count.h" nogil:
    int ed_sim_counts(const float *X, int n, int d, int n_obs, int k, int threads, int cell, int32_t *counts,
                      int32_t *idx, int64_t *stats)


cdef extern from "prep.h" nogil:
    int64_t ep_filter_count(int64_t n_rows, int32_t n_cols, const int64_t *ip, const int32_t *ix, const void *x,
                            int kind, int min_cells, int min_genes, int threads, int32_t *gid, int64_t *len,
                            int64_t *npos)
    void ep_filter_copy(int64_t n_out, const int64_t *rows, const int64_t *ip, const int32_t *ix, const void *x,
                        int kind, const int32_t *gid, const int64_t *op, int32_t *oi, float *ox, float *sums,
                        int threads)
    int ep_gene_sums(int64_t n_rows, const int64_t *ip, const int32_t *ix, const float *x, const float *scale,
                     int32_t n_genes, const int64_t *cw, double *s, double *ss, int threads)
    void ep_disp(int32_t n_genes, const double *s, const double *ss, int64_t n, double *lmean, double *ldisp)
    void ep_sub_count(int64_t n_rows, const int64_t *ip, const int32_t *ix, const int32_t *hid, int64_t *len,
                      int threads)
    void ep_sub_fill(int64_t n_rows, const int64_t *ip, const int32_t *ix, const float *x, const float *scale,
                     const int32_t *hid, const int64_t *hp, int32_t *hi, float *hraw, double *obs6, int threads)
    int ep_sim(int64_t n_sim, const int64_t *pa, const int64_t *pb, const int64_t *hp, const int32_t *hi,
               const float *hraw, int positive, int32_t n_hvg, const int64_t *sp, int32_t *si, double *sim6,
               int64_t *len, int threads)
    void ep_col_stats(int64_t n_rows, const int64_t *ip, const int32_t *ix, const double *x, double inv_n, double *m,
                      double *m2)
    void ep_axes(int64_t n_rows, const int64_t *ip, const int32_t *ix, const double *x, const double *inv,
                 const double *pcs, int npc, int32_t n_genes, const int64_t *cw, double *acc, int threads)
    void ep_shift(int32_t n_genes, const double *w, const double *axes, int npc, double *shift)
    int ep_project(int64_t n_rows, const int64_t *ip, const int32_t *ix, const double *x, const double *inv,
                   const double *axes, const double *shift, int32_t n_genes, int npc, float *out, int threads)


def sim_counts(float[:, ::1] X, int n_obs, int k, int threads, int cell, bint indices):
    """See eca_doublet.sim_neighbor_counts."""
    cdef int n = X.shape[0], d = X.shape[1], ret
    counts = np.zeros(n, dtype=np.int32)
    idx = np.zeros((n if indices else 1, k if indices else 1), dtype=np.int32)
    stats = np.zeros(9, dtype=np.int64)
    cdef int32_t[::1] c = counts
    cdef int32_t[:, ::1] ix = idx
    cdef int64_t[::1] s = stats
    with nogil:
        ret = ed_sim_counts(&X[0, 0], n, d, n_obs, k, threads, cell, &c[0], &ix[0, 0] if indices else NULL, &s[0])
    if ret:
        raise MemoryError("eca_doublet: out of memory in the neighbour search")
    return counts, (idx if indices else None), stats


cdef int64_t[::1] _offsets(int64_t[::1] lens):
    """CSR indptr from row lengths."""
    out = np.zeros(lens.shape[0] + 1, dtype=np.int64)
    np.cumsum(lens, out=out[1:])
    return out


_KINDS = {np.dtype(np.float32): 0, np.dtype(np.int32): 1, np.dtype(np.float64): 2, np.dtype(np.int64): 3}


def filter_raw(const int64_t[::1] ip, const int32_t[::1] ix, cnp.ndarray x, int n_cols, int min_cells,
               int min_genes, int threads):
    """scanpy's filter_genes(min_cells) and filter_cells(min_genes) of the CSR (ip, ix, x); x of a dtype in _KINDS.
    Returns the gene mask, the kept rows, the kept matrix as float32 CSR arrays (indptr, indices, data), its row sums
    (double in stored order, rounded to float32) and each gene's positive entries. Returns None when the CSR is not
    canonical."""
    cdef int64_t n_rows = ip.shape[0] - 1, ng, n_out
    cdef int kind = _KINDS[x.dtype]
    cdef const void *xp = cnp.PyArray_DATA(x)
    gid = np.empty(n_cols, dtype=np.int32)
    lens = np.empty(n_rows, dtype=np.int64)
    npos = np.empty(n_cols, dtype=np.int64)
    cdef int32_t[::1] g = gid
    cdef int64_t[::1] ln = lens, npo = npos
    with nogil:
        ng = ep_filter_count(n_rows, n_cols, &ip[0], &ix[0], xp, kind, min_cells, min_genes, threads, &g[0], &ln[0],
                             &npo[0])
    if ng == -1:
        raise MemoryError("eca_doublet: out of memory in the filters")
    if ng == -3:
        raise ValueError("counts: a column index is out of range")
    if ng == -2:
        return None
    rows = np.flatnonzero(lens >= 0)
    n_out = rows.shape[0]
    cdef int64_t[::1] rw = rows, op = _offsets(lens[rows])
    oi = np.empty(op[n_out], dtype=np.int32)
    ox = np.empty(op[n_out], dtype=np.float32)
    sums = np.empty(n_out, dtype=np.float32)
    cdef int32_t[::1] oi_ = oi
    cdef float[::1] ox_ = ox, sm = sums
    if n_out:
        with nogil:
            ep_filter_copy(n_out, &rw[0], &ip[0], &ix[0], xp, kind, &g[0], &op[0],
                           &oi_[0], &ox_[0], &sm[0], threads)
    return gid >= 0, rows, np.asarray(op), oi, ox, sums, npos


def hvg_sums(const int64_t[::1] ip, const int32_t[::1] ix, const float[::1] x, const float[::1] scale,
             const int64_t[::1] cw, int threads):
    """The sums over cells of f = expm1(log1p(x / scale)) (glibc, float32) and of f * f, as scanpy's HVG statistics
    take them; genes split between threads by the cumulative weights cw."""
    cdef int64_t n_rows = ip.shape[0] - 1
    cdef int32_t n_genes = cw.shape[0] - 1
    cdef int ret
    s = np.zeros(n_genes, dtype=np.float64)
    ss = np.zeros(n_genes, dtype=np.float64)
    cdef double[::1] s_ = s, ss_ = ss
    with nogil:
        ret = ep_gene_sums(n_rows, &ip[0], &ix[0], &x[0], &scale[0], n_genes, &cw[0], &s_[0], &ss_[0], threads)
    if ret:
        raise MemoryError("eca_doublet: out of memory")
    return s, ss


def disp(const double[::1] s, const double[::1] ss, int64_t n):
    """scanpy's log1p(mean) and log(dispersion) per gene from the HVG sums over n cells (glibc's log1p and log)."""
    cdef int32_t n_genes = s.shape[0]
    lmean = np.empty(n_genes, dtype=np.float64)
    ldisp = np.empty(n_genes, dtype=np.float64)
    cdef double[::1] lm = lmean, ld = ldisp
    with nogil:
        ep_disp(n_genes, &s[0], &ss[0], n, &lm[0], &ld[0])
    return lmean, ldisp


def hvg_subset(const int64_t[::1] ip, const int32_t[::1] ix, const float[::1] x, const float[::1] scale,
               const int32_t[::1] hid, int threads):
    """raw[:, hvg] (float32) and the median-normalised matrix restricted to the HVGs, normalised to 1e6 (float64),
    sharing indptr and indices."""
    cdef int64_t n_rows = ip.shape[0] - 1
    lens = np.empty(n_rows, dtype=np.int64)
    cdef int64_t[::1] ln = lens
    with nogil:
        ep_sub_count(n_rows, &ip[0], &ix[0], &hid[0], &ln[0], threads)
    cdef int64_t[::1] hp = _offsets(ln)
    hi = np.empty(hp[n_rows], dtype=np.int32)
    hraw = np.empty(hp[n_rows], dtype=np.float32)
    obs6 = np.empty(hp[n_rows], dtype=np.float64)
    cdef int32_t[::1] hi_ = hi
    cdef float[::1] hr = hraw
    cdef double[::1] o6 = obs6
    if hp[n_rows]:
        with nogil:
            ep_sub_fill(n_rows, &ip[0], &ix[0], &x[0], &scale[0], &hid[0], &hp[0], &hi_[0], &hr[0], &o6[0], threads)
    return np.asarray(hp), hi, hraw, obs6


def simulate(const int64_t[::1] pa, const int64_t[::1] pb, const int64_t[::1] hp, const int32_t[::1] hi,
             const float[::1] hraw, int n_hvg, int threads):
    """Rows pa[k] + pb[k] of the raw HVG matrix, normalised to 1e6 (float64): indptr, indices, data."""
    cdef int64_t n_sim = pa.shape[0]
    cdef int ret, positive = bool((np.asarray(hraw) > 0).all())
    lens = np.empty(n_sim, dtype=np.int64)
    cdef int64_t[::1] ln = lens
    with nogil:
        ret = ep_sim(n_sim, &pa[0], &pb[0], &hp[0], &hi[0], &hraw[0], positive, n_hvg, NULL, NULL, NULL, &ln[0],
                     threads)
    if ret:
        raise MemoryError("eca_doublet: out of memory")
    cdef int64_t[::1] sp = _offsets(ln)
    si = np.empty(sp[n_sim], dtype=np.int32)
    sim6 = np.empty(sp[n_sim], dtype=np.float64)
    cdef int32_t[::1] si_ = si
    cdef double[::1] s6 = sim6
    with nogil:
        ret = ep_sim(n_sim, &pa[0], &pb[0], &hp[0], &hi[0], &hraw[0], positive, n_hvg, &sp[0], &si_[0], &s6[0], NULL,
                     threads)
    if ret:
        raise MemoryError("eca_doublet: out of memory")
    return np.asarray(sp), si, sim6


def col_stats(const int64_t[::1] ip, const int32_t[::1] ix, const double[::1] x, int n_cols):
    """scipy's obs.mean(axis=0) and obs.multiply(obs).mean(axis=0)."""
    cdef int64_t n_rows = ip.shape[0] - 1
    m = np.zeros(n_cols, dtype=np.float64)
    m2 = np.zeros(n_cols, dtype=np.float64)
    cdef double[::1] m_ = m, m2_ = m2
    if x.shape[0]:
        with nogil:
            ep_col_stats(n_rows, &ip[0], &ix[0], &x[0], 1.0 / n_rows, &m_[0], &m2_[0])
    return m, m2


def axes(const int64_t[::1] ip, const int32_t[::1] ix, const double[::1] x, const double[::1] inv,
         const double[:, ::1] pcs, const int64_t[::1] cw, int threads):
    """(obs @ diag(inv)).T @ pcs as scipy computes it; genes split between threads by the cumulative weights cw."""
    cdef int64_t n_rows = ip.shape[0] - 1
    cdef int npc = pcs.shape[1]
    cdef int32_t n_genes = inv.shape[0]
    acc = np.zeros((n_genes, npc), dtype=np.float64)
    cdef double[:, ::1] a = acc
    if x.shape[0] and npc:
        with nogil:
            ep_axes(n_rows, &ip[0], &ix[0], &x[0], &inv[0], &pcs[0, 0], npc, n_genes, &cw[0], &a[0, 0], threads)
    return acc


def shift(const double[::1] w, const double[:, ::1] ax):
    """w @ ax as a sequential dot product over the rows of ax."""
    out = np.zeros(ax.shape[1], dtype=np.float64)
    cdef double[::1] o = out
    if ax.shape[1]:
        with nogil:
            ep_shift(ax.shape[0], &w[0], &ax[0, 0], ax.shape[1], &o[0])
    return out


def project(const int64_t[::1] ip, const int32_t[::1] ix, const double[::1] x, const double[::1] inv,
            const double[:, ::1] ax, const double[::1] shift, float[:, ::1] out, int threads):
    """out = float32(obs @ diag(inv) @ ax - shift) as scipy computes it, row by row."""
    cdef int64_t n_rows = ip.shape[0] - 1
    cdef int ret = 0
    if n_rows and ax.shape[1]:
        with nogil:
            ret = ep_project(n_rows, &ip[0], &ix[0], &x[0],
                             &inv[0], &ax[0, 0], &shift[0], ax.shape[0], ax.shape[1], &out[0, 0],
                             threads)
    if ret:
        raise MemoryError("eca_doublet: out of memory")
