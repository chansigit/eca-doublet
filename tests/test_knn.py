import numpy as np
import pytest

from eca_doublet import sim_neighbor_counts


def reference(X, n_obs, k):
    """Each row's k nearest other rows by the double distance summed over the dimensions in order, ties by index."""
    X64 = X.astype(np.float64)
    n = X.shape[0]
    idx = np.empty((n, k), dtype=np.int64)
    for i in range(n):
        d = np.zeros(n)
        for t in range(X.shape[1]):
            d = d + (X64[i, t] - X64[:, t]) ** 2
        order = np.lexsort((np.arange(n), d))
        order = order[order != i][:k]
        idx[i] = order
    return idx, (idx >= n_obs).sum(axis=1)


def data(seed, n_obs, n_sim, d, dup=0):
    rng = np.random.default_rng(seed)
    centres = rng.normal(0, 6, (8, d))
    obs = centres[rng.integers(0, 8, n_obs)] + rng.normal(0, 1, (n_obs, d))
    pairs = rng.integers(0, n_obs, (n_sim, 2))
    sim = (obs[pairs[:, 0]] + obs[pairs[:, 1]]) / 2 + rng.normal(0, 0.3, (n_sim, d))
    X = np.vstack([obs, sim]).astype(np.float32)
    if dup:  # exact duplicates and points on a grid: ties at the k-th distance
        X[rng.integers(0, len(X), dup)] = X[rng.integers(0, len(X), dup)]
        X[: dup] = np.round(X[: dup])
    return X


@pytest.mark.parametrize("seed,n_obs,n_sim,d,k,dup", [
    (0, 300, 600, 30, 29, 0), (1, 500, 1000, 30, 50, 40), (2, 200, 400, 7, 199, 30), (3, 1000, 2000, 30, 95, 0),
    (4, 50, 100, 1, 10, 20), (5, 400, 0, 12, 20, 10),
])
def test_exact(seed, n_obs, n_sim, d, k, dup):
    X = data(seed, n_obs, n_sim, d, dup)
    ref_idx, ref_counts = reference(X, n_obs, k)
    for threads, cell in [(1, 256), (4, 64), (3, 16), (2, 100000)]:
        counts, idx = sim_neighbor_counts(X, n_obs, k, num_threads=threads, cell=cell, return_indices=True)
        assert np.array_equal(idx, ref_idx), (threads, cell)
        assert np.array_equal(counts, ref_counts), (threads, cell)
        assert np.array_equal(sim_neighbor_counts(X, n_obs, k, num_threads=threads, cell=cell), ref_counts)


@pytest.mark.parametrize("case", ["dup", "far"])
def test_loose_bounds(case):
    """Candidates the float32 bounds cannot tell apart: half the points identical, or every point far from the origin.
    The candidate buffer overflowed on both before the exact fallback in ed_tighten."""
    rng = np.random.default_rng(0)
    X = (rng.normal(0, 6, (8, 8))[rng.integers(0, 8, 2000)] + rng.normal(0, 1, (2000, 8))).astype(np.float32)
    if case == "dup":
        X[::2] = X[0]
    else:
        X += np.float32(3000)
    ref_idx, ref_counts = reference(X, 1000, 10)
    for threads, cell in [(1, 256), (4, 64)]:
        counts, idx = sim_neighbor_counts(X, 1000, 10, num_threads=threads, cell=cell, return_indices=True)
        assert np.array_equal(idx, ref_idx) and np.array_equal(counts, ref_counts), (threads, cell)


def test_all_others():
    X = data(6, 40, 80, 5)
    counts = sim_neighbor_counts(X, 40, 119)
    assert np.array_equal(counts, np.r_[np.full(40, 80), np.full(80, 79)])


def test_identical_points():
    X = np.zeros((50, 3), dtype=np.float32)
    counts, idx = sim_neighbor_counts(X, 20, 7, return_indices=True)
    assert np.array_equal(idx[0], np.arange(1, 8)) and np.array_equal(idx[30], np.arange(7))
    assert counts.tolist() == [0] * 50


def test_refuses():
    X = np.zeros((10, 3), dtype=np.float32)
    for args in [(X, 11, 3), (X, 5, 0), (X, 5, 10), (np.full((10, 3), np.nan, dtype=np.float32), 5, 3)]:
        with pytest.raises(ValueError):
            sim_neighbor_counts(*args)
