"""libeca_doublet.so (eca_doublet.h) against the Python package: ed_scrublet, given eca_pca.pcs and
eca_neighbors.knn_counts as its PCA and neighbour count, gives eca_doublet.scrublet's results bit for bit, for any thread
count; and its ports of numpy, pandas, scikit-learn and scikit-image give theirs.

Needs the libraries tools/build-capi.sh builds (ED_CAPI_DIR, default build/capi) and eca_pca, eca_neighbors installed.
ED_CAPI_INSTALLED=1: test the libeca_doublet.so installed with the package (the wheel's) instead of ED_CAPI_DIR's.
ED_CAPI_DATA: a dataset directory of eca-olap (csr/indptr.npy, indices.npy, counts.npy) to run on as well.
Runs under pytest, or as a script: python tests/test_capi.py"""

import ctypes as C
import os
import time
import warnings

import numpy as np
import scipy.sparse as sp

import eca_doublet as ed

HERE = os.path.dirname(os.path.abspath(__file__))
LIBDIR = os.environ.get("ED_CAPI_DIR", os.path.join(HERE, "..", "build", "capi"))

P = C.POINTER
PCA_FN = C.CFUNCTYPE(
    C.c_int,
    C.c_void_p,
    C.c_int64,
    C.c_int64,
    P(C.c_int64),
    P(C.c_int32),
    P(C.c_double),
    C.c_int,
    C.c_int,
    P(C.c_float),
    C.c_void_p,
    C.c_int,
)
COUNT_FN = C.CFUNCTYPE(
    C.c_int,
    C.c_void_p,
    P(C.c_float),
    C.c_int64,
    C.c_int,
    C.c_int,
    P(C.c_uint8),
    C.c_int,
    P(C.c_int32),
    C.c_void_p,
    C.c_int,
)


class Info(C.Structure):
    _fields_ = [
        ("n_obs", C.c_int64),
        ("n_sim", C.c_int64),
        ("n_hvg", C.c_int64),
        ("k", C.c_int32),
        ("k_adj", C.c_int32),
        ("n_pcs", C.c_int32),
        ("threshold", C.c_double),
    ]


_libs = {}


def lib(name):
    if name not in _libs:
        path = os.path.join(LIBDIR, name)
        if name == "libeca_doublet.so" and os.environ.get("ED_CAPI_INSTALLED"):
            path = os.path.join(
                os.path.dirname(ed.__file__), name
            )  # the one in the installed wheel
        _libs[name] = C.CDLL(path)
    return _libs[name]


def _say(err, errlen, msg):
    b = msg.encode()[: errlen - 1] + b"\0"
    C.memmove(err, b, len(b))


@PCA_FN
def _pca(ctx, n, g, ip, ix, x, k, threads, out, err, errlen):
    import eca_pca

    try:
        indptr = np.ctypeslib.as_array(ip, (n + 1,))
        nnz = int(indptr[n])
        X = sp.csr_matrix(
            (
                np.ctypeslib.as_array(x, (nnz,)),
                np.ctypeslib.as_array(ix, (nnz,)),
                indptr,
            ),
            shape=(n, g),
        )
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            np.ctypeslib.as_array(out, (n, k))[:] = eca_pca.pcs(
                X, k, scale=True, num_threads=threads
            )
        if caught:
            _say(err, errlen, str(caught[0].message))
            return 4
        return 0
    except Exception as e:  # noqa: BLE001 -- reported through err
        _say(err, errlen, repr(e))
        return 1


_seen = {}  # the manifold ed_scrublet hands to the neighbour count, for check()


@COUNT_FN
def _count(ctx, X, n, d, k, marked, threads, counts, err, errlen):
    import eca_neighbors

    try:
        M = np.ctypeslib.as_array(X, (n, d))
        _seen["manifold"] = M.copy()
        m = np.ctypeslib.as_array(marked, (n,)).astype(bool)
        np.ctypeslib.as_array(counts, (n,))[:] = eca_neighbors.knn_counts(
            M, k, m, num_threads=threads
        )
        return 0
    except Exception as e:  # noqa: BLE001
        _say(err, errlen, repr(e))
        return 1


def scrublet_c(X, rows=None, n_prin_comps=30, seed=0, threads=4):
    """ed_scrublet on the CSR X (its rows `rows`, all when None); returns (rc, score, predicted, sim, info, err)."""
    f = lib("libeca_doublet.so").ed_scrublet
    f.restype = C.c_int
    kinds = {
        np.dtype(np.float32): 0,
        np.dtype(np.int32): 1,
        np.dtype(np.float64): 2,
        np.dtype(np.int64): 3,
    }
    ip = np.ascontiguousarray(X.indptr, dtype=np.int64)
    ix = np.ascontiguousarray(X.indices, dtype=np.int32)
    data = np.ascontiguousarray(X.data)
    n_sel = X.shape[0] if rows is None else len(rows)
    rows = None if rows is None else np.ascontiguousarray(rows, dtype=np.int64)
    score, pred, sim = np.empty(n_sel), np.empty(n_sel, np.uint8), np.empty(2 * n_sel)
    info, err = Info(), C.create_string_buffer(512)
    ptr = lambda a: None if a is None else a.ctypes.data_as(C.c_void_p)  # noqa: E731
    rc = f(
        C.c_int64(X.shape[0]),
        C.c_int32(X.shape[1]),
        ptr(ip),
        ptr(ix),
        ptr(data),
        C.c_int(kinds[data.dtype]),
        ptr(rows),
        C.c_int64(n_sel),
        C.c_int(n_prin_comps),
        C.c_uint32(seed),
        C.c_int(threads),
        _pca,
        None,
        _count,
        None,
        ptr(score),
        ptr(pred),
        ptr(sim),
        C.byref(info),
        err,
        C.c_int(512),
    )
    return rc, score, pred, sim[: info.n_sim], info, err.value.decode()


def check(X, rows=None, threads=(1, 6), n_prin_comps=30, seed=0):
    """ed_scrublet with each thread count gives scrublet(X[rows])'s results bit for bit. Returns the info."""
    sub = X if rows is None else X[rows]
    t0 = time.perf_counter()
    ref = ed.scrublet(
        sub, n_prin_comps=n_prin_comps, seed=seed, num_threads=threads[-1]
    )
    man = ed.manifold(sub, n_prin_comps=n_prin_comps, seed=seed, num_threads=threads[-1])["manifold"]
    t1 = time.perf_counter()
    for t in threads:
        _seen.clear()
        rc, score, pred, sim, info, err = scrublet_c(X, rows, n_prin_comps, seed, t)
        assert rc in (0, 4), (rc, err)
        assert np.array_equal(_seen["manifold"], man), "manifold"  # before the scores: they can hide a last-bit change
        assert np.array_equal(score, ref["doublet_score"], equal_nan=True), (
            "doublet_score"
        )
        assert np.array_equal(pred, ref["predicted_doublet"].astype(np.uint8)), "predicted_doublet"
        assert np.array_equal(sim, ref["uns"]["doublet_scores_sim"]), (
            "doublet_scores_sim"
        )
        thr = ref["uns"].get("threshold")
        assert (np.isnan(info.threshold) and thr is None) or info.threshold == thr, (
            info.threshold,
            thr,
        )
        assert info.k == ref["uns"]["parameters"]["n_neighbors"]
    t2 = time.perf_counter()
    print(
        f"  {sub.shape[0]} cells: n_obs {info.n_obs}, {info.n_hvg} HVGs, {info.n_pcs} PCs, k {info.k}, threshold "
        f"{info.threshold:.6g}; Python {t1 - t0:.2f}s, C x{len(threads)} {t2 - t1:.2f}s"
    )
    return info


def counts(seed, n_cells=300, n_genes=400, kind="int32"):
    """tests/test_prep.py's synthetic counts: empty cells, cells under 3 genes, genes in under 3 cells, large values."""
    rng = np.random.default_rng(seed)
    rate = rng.gamma(0.3, 2.0, n_genes) * rng.gamma(2.0, 0.5, n_cells)[:, None]
    X = rng.poisson(rate).astype(np.float64)
    X[:4] = 0
    X[4, :2] = 1
    X[:, :3] = 0
    X[:2, 3] = 7
    X[10, 10], X[11, 11], X[12, n_genes // 2] = 5000, 70000, 4096
    if kind == "frac":
        X *= 0.37
        kind = "float64"
    return sp.csr_matrix(X.astype(kind))


def test_hvg_mask():
    f = lib("libed_parts.so").edt_hvg_mask
    rng = np.random.default_rng(1)
    for case in range(400):
        ng = int(rng.integers(1, 3000))
        mean = rng.lognormal(-1, 1.5, ng)
        if case % 7 == 0:
            mean[:] = mean[0]  # one value: pandas widens the range
        if case % 5 == 0:
            mean = np.round(mean, 1)  # ties
        disp = rng.normal(0, 1, ng)
        disp[rng.random(ng) < 0.1] = np.nan
        if case % 3 == 0:
            disp[mean > np.quantile(mean, 0.9)] = (
                1.5  # a bin of equal dispersions: std 0
            )
        mean, disp = np.ascontiguousarray(mean), np.ascontiguousarray(disp)
        out = np.empty(ng, np.uint8)
        rc = f(
            C.c_int32(ng),
            mean.ctypes.data_as(C.c_void_p),
            disp.ctypes.data_as(C.c_void_p),
            out.ctypes.data_as(C.c_void_p),
        )
        try:
            want = ed._hvg_mask(mean, disp)
        except ValueError:
            assert rc == -1
            continue
        assert rc == 0 and np.array_equal(out.astype(bool), want), case
    # a gene in no bin: pandas labels it NaN and the package raises; C refuses it too, without touching memory
    for mean in ([1.0, 1 + 4e-14, 1 + 2e-14, 1 + 1e-14], [1.0, np.nan, 2.0, 0.5]):
        mean, disp, out = np.array(mean), np.array([0.1, 0.2, 0.3, 0.4]), np.empty(4, np.uint8)
        try:
            ed._hvg_mask(mean, disp)
            raise AssertionError(f"the package took {mean}")
        except IndexError:
            pass
        rc = f(C.c_int32(4), mean.ctypes.data_as(C.c_void_p), disp.ctypes.data_as(C.c_void_p), out.ctypes.data_as(C.c_void_p))
        assert rc == -3, (mean, rc)


def test_pairs():
    f = lib("libed_parts.so").edt_pairs
    for n_obs in (2, 3, 4, 17, 150, 199, 200, 201, 1000, 65536, 65537, 70000):
        for seed in (0, 1, 2**32 - 1):
            n_sim = 2 * n_obs
            pa, pb = np.empty(n_sim, np.int64), np.empty(n_sim, np.int64)
            assert (
                f(
                    C.c_int64(n_obs),
                    C.c_int64(n_sim),
                    C.c_uint32(seed),
                    pa.ctypes.data_as(C.c_void_p),
                    pb.ctypes.data_as(C.c_void_p),
                )
                == 0
            )
            wa, wb = ed._pairs(n_obs, n_sim, seed)
            assert np.array_equal(pa, wa) and np.array_equal(pb, wb), (n_obs, seed)


def test_threshold():
    from skimage.filters import threshold_minimum

    f = lib("libed_parts.so").edt_threshold
    f.restype = C.c_double
    rng = np.random.default_rng(2)
    found = 0
    for case in range(600):
        n = int(rng.integers(2, 20000))
        a = rng.normal(rng.uniform(0, 0.2), rng.uniform(0.001, 0.1), n)
        b = rng.normal(
            rng.uniform(0.2, 0.9), rng.uniform(0.01, 0.2), n // int(rng.integers(1, 20))
        )
        v = np.abs(np.concatenate([a, b]))
        if case % 11 == 0:
            v = np.round(v, 2)
        if case % 50 == 0:
            v[:] = 0.3
        v = np.ascontiguousarray(v)
        got = f(v.ctypes.data_as(C.c_void_p), C.c_int64(len(v)))
        try:
            want = float(threshold_minimum(v))
        except Exception:  # noqa: BLE001
            want = np.nan
        found += not np.isnan(want)
        assert got == want or (np.isnan(got) and np.isnan(want)), (case, got, want)
    assert found > 100


def test_median():
    f = lib("libed_parts.so").edt_median_pos
    med = C.c_float()
    rng = np.random.default_rng(3)
    for case in range(300):
        v = rng.lognormal(5, 2, int(rng.integers(1, 1000))).astype(np.float32)
        v[rng.random(len(v)) < 0.2] = 0
        if not (v > 0).any():
            continue
        assert f(v.ctypes.data_as(C.c_void_p), C.c_int64(len(v)), C.byref(med)) == 0
        assert np.float32(med.value) == np.median(v[v > 0]), case


def test_synthetic():
    for seed, kind in (
        (0, "int32"),
        (1, "float32"),
        (2, "int64"),
        (3, "frac"),
        (5, "int32"),
    ):
        check(counts(seed, n_cells=700, kind=kind))
    X = counts(7, n_cells=900)
    check(X, rows=np.arange(0, 900, 2))
    check(X, n_prin_comps=5, seed=42)
    check(X, n_prin_comps=1)  # one PC: numpy sums the column pairwise, not row by row


def test_pairwise_sq():
    f = lib("libed_parts.so").edt_pairwise_sq
    f.restype = C.c_double
    rng = np.random.default_rng(4)
    for n in list(range(1, 300)) + [1000, 4097, 8192, 8193, 100000, 316984]:
        p = rng.standard_normal(n).astype(np.float32).astype(np.float64)
        want = (p.reshape(n, 1) ** 2).sum(axis=0)[0]
        assert f(p.ctypes.data_as(C.c_void_p), C.c_int64(n)) == want, n


def test_versions():
    # the two libraries from one build (a stale one in ED_CAPI_DIR would test old code); the wheel's has no commit
    v = []
    for name in ("libeca_doublet.so", "libed_parts.so"):
        f = lib(name).ed_version
        f.restype = C.c_char_p
        v.append(f().decode())
        print(f"  {name}: {v[-1]} ({lib(name)._name})")
    assert v[0].split("+")[0] == v[1].split("+")[0], v
    assert v[0] == v[1] or "+" not in v[0], v


def test_errors():
    rc, *_, err = scrublet_c(counts(8)[:6])  # rows 0-3 empty, 4 under 3 genes
    assert rc == 2 and "too few" in err, err
    X = counts(9)
    rc, *_, err = scrublet_c(X, rows=np.array([5, 3]))
    assert rc == 2 and "increasing" in err, err
    Y = X.copy()
    Y.indices[Y.indptr[20]], Y.indices[Y.indptr[20] + 1] = (
        Y.indices[Y.indptr[20] + 1],
        Y.indices[Y.indptr[20]],
    )
    rc, *_, err = scrublet_c(Y)
    assert rc == 3, err


def test_dataset():
    d = os.environ.get("ED_CAPI_DATA")
    if not d:
        return
    load = lambda f: np.load(os.path.join(d, "csr", f), mmap_mode="r")  # noqa: E731
    ip = load("indptr.npy")
    n = len(ip) - 1
    X = sp.csr_matrix(
        (load("counts.npy"), load("indices.npy"), ip),
        shape=(n, int(load("indices.npy").max()) + 1),
    )
    print(f"dataset {d}: {n} cells")
    if n <= 50000:
        check(X)
        for m in (150, 199, 200, 201, 250):
            check(X, rows=np.arange(m))
    check(
        X, rows=np.arange(0, n, max(1, n // 70000)) if n > 70000 else np.arange(0, n, 3)
    )


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            t0 = time.perf_counter()
            fn()
            print(f"ok  {name} ({time.perf_counter() - t0:.1f}s)", flush=True)
