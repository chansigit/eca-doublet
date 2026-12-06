"""Scrublet doublet detection for the ECA project: scanpy's Scrublet as eca-rsi runs it, with an exact neighbour
count of our own."""

import os
import time

import numpy as np
import scipy.sparse as sp

__all__ = ["manifold", "scores", "scrublet", "sim_neighbor_counts"]

EXPECTED_DOUBLET_RATE = 0.05
SIM_DOUBLET_RATIO = 2.0


def _threads(num_threads):
    if num_threads is None or num_threads <= 0:
        return max(1, len(os.sched_getaffinity(0)))
    return int(num_threads)


def sim_neighbor_counts(
    manifold,
    n_obs,
    k,
    num_threads=None,
    cell=256,
    return_indices=False,
    return_stats=False,
):
    """For each row of `manifold` (points x dimensions; rows n_obs and later are simulated doublets), the number of
    simulated doublets among its k nearest other rows. Exact: nearest by the squared Euclidean distance computed in
    double on the float32 values, ties to the lower row; the same for any `num_threads` (default: the CPUs of the
    process's affinity mask) and any `cell` (target rows per k-means cell of the search).

    Returns int32 counts; with `return_indices` also the k nearest other rows of each row (int32, nearest first),
    with `return_stats` a dict of search statistics."""
    from . import _core

    X = np.ascontiguousarray(manifold, dtype=np.float32)
    if X.ndim != 2 or X.shape[0] < 2 or not 1 <= X.shape[1] <= 1024:
        raise ValueError(
            "manifold must be 2-D with at least 2 rows and 1 to 1024 columns"
        )
    n = X.shape[0]
    if not 0 <= n_obs <= n:
        raise ValueError(f"n_obs must be within 0..{n}")
    if not 1 <= k <= n - 1:
        raise ValueError(f"k must be within 1..{n - 1}")
    if n > 2**31 - 1 or n * int(k) > 2**62:
        raise ValueError("too many rows")
    if not np.isfinite(X).all() or np.abs(X).max() > 1e15:
        raise ValueError("manifold values must be finite and below 1e15 in magnitude")
    counts, idx, stats = _core.sim_counts(
        X, int(n_obs), int(k), _threads(num_threads), int(cell), bool(return_indices)
    )
    out = (counts,)
    if return_indices:
        out += (idx,)
    if return_stats:
        names = (
            "pairs",
            "kept",
            "selections",
            "cells",
            "needed",
            "ns_setup",
            "ns_bounds",
            "ns_search",
            "ns_final",
        )
        out += (dict(zip(names, stats.tolist(), strict=True)),)
    return out[0] if len(out) == 1 else out


def _hvg_mask(mean, disp):
    """scanpy's highly_variable_genes (flavor seurat, its default cutoffs) from each gene's log1p(mean) and
    log(dispersion): the dispersions normalised within 20 bins of mean by pandas."""
    import pandas as pd

    bins = pd.cut(pd.Series(mean), bins=20, labels=False).to_numpy()
    stats = pd.Series(disp).groupby(bins).agg(["mean", "std"]).reindex(range(20))
    one = stats["std"].isnull()
    stats.loc[one, "std"] = stats.loc[one, "mean"]
    stats.loc[one, "mean"] = 0
    norm = np.nan_to_num((disp - stats["mean"].to_numpy()[bins]) / stats["std"].to_numpy()[bins])
    return (mean > 0.0125) & (mean < 3) & (norm > 0.5) & (norm < np.inf)


def _cumulative(w):
    """Cumulative weights (n + 1 entries, int64) for splitting genes between threads."""
    cw = np.zeros(len(w) + 1, dtype=np.int64)
    np.cumsum(w, out=cw[1:])
    return cw


def _pairs(n_obs, n_sim, seed):
    """scanpy's sample_comb((n_obs, n_obs), n_sim, random_state=seed): the first and second cells (int64) of the pairs
    sklearn's sample_without_replacement(n_obs**2, n_sim, random_state=seed) draws. Where sklearn takes its tracking
    selection (n_sim / n_obs**2 below 0.01: more than 200 cells), drawing RandomState(seed).randint(n_obs**2) one at
    a time and keeping the first n_sim distinct values, the same draws are made in one call."""
    n_pop = n_obs * n_obs
    if n_sim / n_pop < 0.01:
        rng = np.random.RandomState(seed)
        draws = rng.randint(n_pop, size=n_sim + 16)
        while True:
            _, first = np.unique(draws, return_index=True)
            if len(first) >= n_sim:
                break
            draws = np.concatenate([draws, rng.randint(n_pop, size=n_sim - len(first) + 16)])
        pick = draws[np.sort(first)[:n_sim]]
    else:
        from sklearn.utils.random import sample_without_replacement

        pick = sample_without_replacement(n_pop, n_sim, random_state=np.random.RandomState(seed))
    return np.divmod(np.asarray(pick, dtype=np.int64), n_obs)


class _Clock:
    """Wall and CPU seconds of each step, when asked for."""

    def __init__(self, out):
        self.out, self.t = out, (time.perf_counter(), time.process_time())

    def __call__(self, step):
        if self.out is not None:
            now = (time.perf_counter(), time.process_time())
            self.out.append((step, now[0] - self.t[0], now[1] - self.t[1]))
            self.t = now


def manifold(counts, n_prin_comps=30, seed=0, num_threads=None, times=None):
    """Scrublet's manifold as cellgraph.scrublet builds it with scanpy.

    Every step does scanpy's and scipy's arithmetic, in their order, except two that depend on the CPU today:
    - log1p, expm1 and log come from the C library (numpy's differ in the last bit on AVX-512 CPUs);
    - the shift onto the PCs is a sequential dot product (OpenBLAS's dgemv kernel varies with the CPU).

    Returns the observed cells scanpy's filters keep (`kept`), then the coordinates of those cells and of the
    simulated doublets on the observed cells' PCs (float32, n_obs + n_sim rows).

    counts: cells x genes, CSR (or anything scipy turns into one), any real dtype. A CSR that is not canonical first
    has its duplicates summed and its indices sorted, in float32.

    Returns a dict: kept; hvg (a mask over the genes kept); obs and sim (the normalised float64 CSR matrices);
    manifold; n_obs; n_sim; k and k_adj (Scrublet's neighbour counts).

    `times`: a list that gets (step, wall s, CPU s) per step. Results do not depend on `num_threads` (default: the
    CPUs of the process's affinity mask)."""
    import eca_pca

    from . import _core

    clock = _Clock(times)
    threads = _threads(num_threads)
    X = counts if sp.issparse(counts) and counts.format == "csr" else sp.csr_matrix(counts)
    if X.ndim != 2:
        raise ValueError("counts must be 2-D (cells x genes)")
    for _ in range(2):
        data = X.data if X.data.dtype in _core._KINDS else X.data.astype(np.float32)
        f = _core.filter_raw(np.asarray(X.indptr, dtype=np.int64), np.ascontiguousarray(X.indices, dtype=np.int32),
                             np.ascontiguousarray(data), X.shape[1], 3, 3, threads)
        if f is not None:
            break
        X = sp.csr_matrix(X, dtype=np.float32, copy=True)
        X.sum_duplicates()
    # filter_genes(min_cells=3), then filter_cells(min_genes=3) on the genes left; the row sums of normalize_total
    genes, kept, ip, ix, x, sums, npos = f
    n_obs = len(kept)
    if n_obs < 2 or ip[-1] == 0:
        raise ValueError(f"{n_obs} cells left after scanpy's filters (3 genes in 3 cells): too few for Scrublet")
    clock("filter")
    # normalize_total (to the median), HVGs on log1p of it; the observed cells' HVG counts normalised to 1e6
    scale = sums / np.median(sums[sums > 0])
    scale += scale == 0
    s, ss = _core.hvg_sums(ip, ix, x, scale, _cumulative(npos[genes]), threads)
    hvg = _hvg_mask(*_core.disp(s, ss, n_obs))
    n_hvg = int(hvg.sum())
    if n_hvg < 2:
        raise ValueError(f"{n_hvg} highly variable genes: too few for Scrublet")
    hid = np.where(hvg, np.cumsum(hvg) - 1, -1).astype(np.int32)
    hp, hi, hraw, obs6 = _core.hvg_subset(ip, ix, x, scale, hid, threads)
    del ip, ix, x
    clock("normalise, hvg")
    # doublets from pairs of the observed cells' raw HVG counts (scanpy's sample_comb), normalised to 1e6
    n_sim = int(n_obs * SIM_DOUBLET_RATIO)
    sp_, si, sim6 = _core.simulate(*_pairs(n_obs, n_sim, seed), hp, hi, hraw, n_hvg, threads)
    del hraw
    clock("simulate")
    # z-scores (the observed cells' means and deviations, ddof 1), PCA of the observed cells, all cells projected
    mean, m2 = _core.col_stats(hp, hi, obs6, n_hvg)
    sd = np.sqrt((m2 - mean**2) * n_obs / (n_obs - 1))
    sd[sd == 0] = 1
    inv = 1 / sd
    obs = sp.csr_matrix((obs6, hi, hp), shape=(n_obs, n_hvg))
    clock("z-score")
    pcs = eca_pca.pcs(obs, min(n_prin_comps, n_obs - 1, n_hvg - 1), scale=True, num_threads=threads)
    clock("pca")
    pcs = np.ascontiguousarray(pcs, dtype=np.float64)
    axes = _core.axes(hp, hi, obs6, inv, pcs, _cumulative(npos[genes][hvg]), threads)
    axes /= (pcs**2).sum(axis=0)
    shift = _core.shift(mean / sd, axes)
    m = np.empty((n_obs + n_sim, axes.shape[1]), dtype=np.float32)
    _core.project(hp, hi, obs6, inv, axes, shift, m[:n_obs], threads)
    _core.project(sp_, si, sim6, inv, axes, shift, m[n_obs:], threads)
    clock("project")
    k = round(0.5 * np.sqrt(n_obs))
    k_adj = round(k * (1 + n_sim / float(n_obs)))
    return {"kept": kept, "hvg": hvg, "obs": obs, "sim": sp.csr_matrix((sim6, si, sp_), shape=(n_sim, n_hvg)),
            "manifold": m, "n_obs": n_obs, "n_sim": n_sim, "k": k, "k_adj": k_adj}


def scores(n_sim_neigh, n_obs, n_sim, k_adj):
    """Scrublet's Bayesian score: the doublet likelihood from the share of simulated doublets among a point's
    k_adj - 1 nearest other points, counted over k_adj (scanpy with use_approx_neighbors, as cellgraph.scrublet)."""
    rho, r, nn = EXPECTED_DOUBLET_RATE, n_sim / float(n_obs), float(k_adj)
    q = (n_sim_neigh + 1) / (nn + 2)
    return q * rho / r / (1 - rho - q * (1 - rho - rho / r))


def scrublet(counts, n_prin_comps=30, seed=0, num_threads=None, times=None):
    """Doublet scores of one library: cellgraph.scrublet of eca-rsi (sc.pp.scrublet at the defaults osp ran through
    0.4.22: 2 simulated doublets per cell, expected doublet rate 0.05; the PCA by eca-pca), with the neighbours exact
    and counted by sim_neighbor_counts. Returns doublet_score (NaN for a cell scanpy's filter drops: under 3 genes),
    predicted_doublet (all False when no threshold is found) and the uns['scrublet'] record. The same for any
    `num_threads` (default: the CPUs of the process's affinity mask)."""
    from skimage.filters import threshold_minimum

    s = manifold(counts, n_prin_comps, seed, num_threads, times)
    clock = _Clock(times)
    n_obs, n_sim, k, k_adj = s["n_obs"], s["n_sim"], s["k"], s["k_adj"]
    score = scores(sim_neighbor_counts(s["manifold"], n_obs, k_adj - 1, num_threads=num_threads), n_obs, n_sim, k_adj)
    clock("neighbours")
    score_obs, score_sim = score[:n_obs], score[n_obs:]
    record = {
        "doublet_scores_sim": score_sim,
        "parameters": {"expected_doublet_rate": EXPECTED_DOUBLET_RATE, "sim_doublet_ratio": SIM_DOUBLET_RATIO,
                       "n_neighbors": k, "random_state": seed, "pca": "eca-pca", "neighbours": "eca-doublet"},
    }
    n_cells = counts.shape[0]
    doublet_score = np.full(n_cells, np.nan)
    doublet_score[s["kept"]] = score_obs
    predicted = np.zeros(n_cells, dtype=bool)
    try:
        threshold = float(threshold_minimum(score_sim))
    except Exception:  # noqa: BLE001 -- scanpy's rule: no threshold, nothing called, the scores stay
        threshold = None
    if threshold is not None:
        record["threshold"] = threshold
        predicted[s["kept"]] = score_obs > threshold
    clock("threshold")
    return {"doublet_score": doublet_score, "predicted_doublet": predicted, "uns": record}
