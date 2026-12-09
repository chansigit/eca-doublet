"""eca_doublet.manifold and scrublet against references that do what the docs say: scanpy's steps in scipy's order,
log1p/expm1/log from the C library, and the shift as a sequential dot product. The PCs come from eca_pca, or from a
fixed stand-in when eca_pca is not installed (the PCA is eca-pca's)."""

import ctypes
import ctypes.util
import sys
import types

import numpy as np
import pytest
import scipy.sparse as sp

import eca_doublet as ed

libm = ctypes.CDLL(ctypes.util.find_library("m"))
for _f, _t in (
    ("log1pf", ctypes.c_float),
    ("expm1f", ctypes.c_float),
    ("log", ctypes.c_double),
    ("log1p", ctypes.c_double),
):
    getattr(libm, _f).restype = _t
    getattr(libm, _f).argtypes = [_t]


def _libm(name, x, dtype):
    u, inv = np.unique(x, return_inverse=True)
    return np.array([getattr(libm, name)(float(v)) for v in u], dtype=dtype)[inv]


@pytest.fixture(autouse=True)
def pca(monkeypatch):
    """eca_pca.pcs, or a fixed stand-in: the matrix times a seeded random projection."""
    try:
        import eca_pca  # noqa: F401
    except ImportError:
        stub = types.ModuleType("eca_pca")

        def pcs(X, n, scale=True, num_threads=None):
            R = np.random.default_rng(0).standard_normal((X.shape[1], n))
            return np.asarray(X @ R) / 1e3

        stub.pcs = pcs
        monkeypatch.setitem(sys.modules, "eca_pca", stub)
    import eca_pca

    return eca_pca.pcs


def counts(seed, n_cells=300, n_genes=400, kind="int32"):
    """Negative-binomial-like counts, with empty cells, cells with under 3 genes, genes in under 3 cells and whole
    numbers past the per-row table (4096)."""
    rng = np.random.default_rng(seed)
    rate = rng.gamma(0.3, 2.0, n_genes) * rng.gamma(2.0, 0.5, n_cells)[:, None]
    X = rng.poisson(rate).astype(np.float64)
    X[:4] = 0
    X[4, :2] = 1
    X[:, :3] = 0
    X[:2, 3] = 7
    X[10, 10], X[11, 11], X[12, 400 // 2] = 5000, 70000, 4096
    if kind == "frac":
        X *= 0.37
        kind = "float64"
    if kind == "dense":
        return X.astype(np.float32)
    return sp.csr_matrix(X.astype(kind))


def row_scale(X, target):
    """scanpy's normalize_total: row sums in double in stored order, rounded to float32, over target (the median of
    the positive sums when None)."""
    rows = np.repeat(np.arange(X.shape[0]), np.diff(X.indptr))
    sums = np.bincount(
        rows, weights=X.data.astype(np.float64), minlength=X.shape[0]
    ).astype(np.float32)
    if target is None:
        target = np.median(sums[sums > 0])
    scale = sums / target
    scale += scale == 0
    return sp.csr_matrix(
        (X.data / np.repeat(scale, np.diff(X.indptr)), X.indices, X.indptr),
        shape=X.shape,
    )


def reference(counts, pcs_fn, seed=0, npc=30):
    X = sp.csr_matrix(counts, dtype=np.float32, copy=True)
    X.sum_duplicates()
    pos = X.data > 0
    rows = np.repeat(np.arange(X.shape[0]), np.diff(X.indptr))
    genes = np.bincount(X.indices[pos], minlength=X.shape[1]) >= 3
    kept = np.flatnonzero(
        np.bincount(rows[pos & genes[X.indices]], minlength=X.shape[0]) >= 3
    )
    raw = X[kept][:, genes]
    norm = row_scale(raw, None)
    f = _libm("expm1f", _libm("log1pf", norm.data, np.float32), np.float32)
    n = raw.shape[0]
    s = np.bincount(norm.indices, weights=f.astype(np.float64), minlength=raw.shape[1])
    ss = np.bincount(
        norm.indices, weights=(f * f).astype(np.float64), minlength=raw.shape[1]
    )
    mean = s / n
    var = ss / n - mean**2
    var *= n / (n - 1)
    mean[mean == 0] = 1e-12
    disp = var / mean
    disp[disp == 0] = np.nan
    hvg = ed._hvg_mask(_libm("log1p", mean, np.float64), _libm("log", disp, np.float64))
    obs = row_scale(norm[:, hvg], 1e6).astype(np.float64)
    rawh = raw[:, hvg]
    pa, pb = ed._pairs(n, 2 * n, seed)
    sim = row_scale(sp.csr_matrix(rawh[pa] + rawh[pb]), 1e6).astype(np.float64)
    mean = np.asarray(obs.mean(axis=0)).ravel()
    sd = np.sqrt(
        (np.asarray(obs.multiply(obs).mean(axis=0)).ravel() - mean**2) * n / (n - 1)
    )
    sd[sd == 0] = 1
    y, ys = obs @ sp.diags(1 / sd), sim @ sp.diags(1 / sd)
    pcs = np.asarray(
        pcs_fn(obs, min(npc, n - 1, y.shape[1] - 1), scale=True, num_threads=1),
        dtype=np.float64,
    )
    axes = (y.T @ pcs) / (pcs**2).sum(axis=0)
    w, shift = mean / sd, np.zeros(axes.shape[1])
    for g in range(len(w)):
        shift = shift + w[g] * axes[g]
    m = np.vstack([y @ axes - shift, ys @ axes - shift]).astype(np.float32)
    return {"kept": kept, "hvg": hvg, "obs": obs, "sim": sim, "manifold": m}


def same(a, b):
    a.sort_indices()
    b.sort_indices()
    return (
        a.shape == b.shape
        and np.array_equal(a.indptr, b.indptr)
        and np.array_equal(a.indices, b.indices)
        and np.array_equal(a.data, b.data)
    )


@pytest.mark.parametrize(
    "seed,kind",
    [
        (0, "int32"),
        (1, "float32"),
        (2, "int64"),
        (3, "frac"),
        (4, "dense"),
        (5, "int32"),
    ],
)
def test_manifold(seed, kind, pca):
    X = counts(seed, kind=kind)
    ref = reference(X, pca)
    s = ed.manifold(X, num_threads=3)
    assert np.array_equal(s["kept"], ref["kept"])
    assert np.array_equal(s["hvg"], ref["hvg"])
    assert same(s["obs"], ref["obs"]) and same(s["sim"], ref["sim"])
    assert np.array_equal(s["manifold"], ref["manifold"])
    assert s["n_obs"] == len(ref["kept"]) and s["n_sim"] == 2 * s["n_obs"]


def test_not_canonical(pca):
    X = counts(6).tocoo()
    dup = sp.coo_matrix(
        (
            np.r_[X.data, X.data[:50]],
            (np.r_[X.row, X.row[:50]], np.r_[X.col, X.col[:50]]),
        ),
        shape=X.shape,
    )
    order = np.random.default_rng(0).permutation(dup.nnz)
    r, c, d = dup.row[order], dup.col[order], dup.data[order]
    by_row = np.argsort(r, kind="stable")  # rows in order, each row's entries in the permuted order
    r, c, d = r[by_row], c[by_row], d[by_row]
    indptr = np.r_[0, np.cumsum(np.bincount(r, minlength=X.shape[0]))]
    # the arrays as they are (the (data, (row, col)) constructor would sum the duplicates and sort)
    M = sp.csr_matrix((d, c, indptr), shape=X.shape)
    same_row = np.diff(r) == 0
    assert (same_row & (np.diff(c) < 0)).any(), "no unsorted row"
    assert len(set(zip(r.tolist(), c.tolist()))) < len(r), "no duplicate"
    s, ref = ed.manifold(M), reference(M, pca)
    assert np.array_equal(s["hvg"], ref["hvg"]) and np.array_equal(
        s["manifold"], ref["manifold"]
    )


def test_threads():
    X = counts(7, n_cells=700)
    a, b = ed.scrublet(X, num_threads=1), ed.scrublet(X, num_threads=5)
    assert np.array_equal(a["doublet_score"], b["doublet_score"], equal_nan=True)
    assert np.array_equal(a["predicted_doublet"], b["predicted_doublet"])
    assert a["uns"].get("threshold") == b["uns"].get("threshold")


def test_scrublet_record(pca):
    X = counts(8, n_cells=600)
    r = ed.scrublet(X, num_threads=2)
    s = ed.manifold(X)
    k_adj = s["k_adj"]
    m = s["manifold"].astype(np.float64)
    d = ((m[:, None, :] - m[None, :, :]) ** 2).sum(axis=2)
    np.fill_diagonal(d, np.inf)
    nn = np.argsort(d, axis=1, kind="stable")[:, : k_adj - 1]
    score = ed.scores((nn >= s["n_obs"]).sum(axis=1), s["n_obs"], s["n_sim"], k_adj)
    dropped = np.setdiff1d(np.arange(X.shape[0]), s["kept"])
    assert (
        np.isnan(r["doublet_score"][dropped]).all()
        and not r["predicted_doublet"][dropped].any()
    )
    assert np.array_equal(r["doublet_score"][s["kept"]], score[: s["n_obs"]])
    assert np.array_equal(r["uns"]["doublet_scores_sim"], score[s["n_obs"] :])
    p = r["uns"]["parameters"]
    assert (
        p["expected_doublet_rate"],
        p["sim_doublet_ratio"],
        p["n_neighbors"],
        p["random_state"],
    ) == (0.05, 2.0, s["k"], 0)
    if "threshold" in r["uns"]:
        assert np.array_equal(
            r["predicted_doublet"][s["kept"]],
            score[: s["n_obs"]] > r["uns"]["threshold"],
        )


def test_scanpy():
    """The intermediates scanpy's own steps give, as cellgraph.scrublet runs them (scanpy's HVG uses numpy's log1p:
    on an AVX-512 CPU it can differ from glibc's in the last bit, which would show here only if a gene sat on a
    cutoff)."""
    sc = pytest.importorskip("scanpy")
    an = pytest.importorskip("anndata")
    X = counts(9, n_cells=500)
    a = an.AnnData(sp.csr_matrix(X, dtype=np.float32))
    a.obs_names = np.arange(X.shape[0]).astype(str)
    sc.pp.filter_genes(a, min_cells=3)
    sc.pp.filter_cells(a, min_genes=3)
    kept = a.obs_names.astype(int)
    a.layers["raw"] = a.X.copy()
    sc.pp.normalize_total(a)
    a.layers["log1p"] = a.X.copy()
    sc.pp.log1p(a, layer="log1p")
    sc.pp.highly_variable_genes(a, layer="log1p")
    hvg = a.var["highly_variable"].to_numpy()
    a = a[:, hvg].copy()
    sim = sc.pp.scrublet_simulate_doublets(
        a,
        layer="raw",
        sim_doublet_ratio=2.0,
        synthetic_doublet_umi_subsampling=1.0,
        random_seed=0,
    )
    sc.pp.normalize_total(a, target_sum=1e6)
    sc.pp.normalize_total(sim, target_sum=1e6)
    s = ed.manifold(X)
    assert np.array_equal(s["kept"], kept) and np.array_equal(s["hvg"], hvg)
    assert same(s["obs"], sp.csr_matrix(a.X, dtype=np.float64))
    assert same(s["sim"], sp.csr_matrix(sim.X, dtype=np.float64))


def test_threads_default_under_omp_proc_bind():
    """OMP_PROC_BIND binds the thread that loads OpenMP to one CPU; the mask is put back, so the default num_threads
    stays at the CPUs of the mask (numpy is imported first: one built on an OpenMP BLAS narrows the mask itself)."""
    import os
    import subprocess

    code = (
        "import os, numpy; a = os.sched_getaffinity(0); import eca_doublet as ed; ed._load('._core'); "
        "print(os.sched_getaffinity(0) == a, ed._threads(None) == len(a))"
    )
    env = {**os.environ, "OMP_PROC_BIND": "close"}
    out = subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True, check=True)
    assert out.stdout.split() == ["True", "True"]
