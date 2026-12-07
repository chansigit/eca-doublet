# eca-doublet

Scrublet doublet detection for the ECA project.

It runs the steps of `sc.pp.scrublet` the way eca-rsi's `cellgraph.scrublet` runs them:

- scanpy's gene and cell filters;
- normalisation to the median and a seurat HVG selection;
- two simulated doublets per cell;
- a PCA of the observed cells, by [eca-pca](https://github.com/chansigit/eca-pca), with every cell projected onto it.

The neighbour count is exact, by [eca-neighbors](https://github.com/chansigit/eca-neighbors). Everything else
except the PCA is computed in C.

## What the results are

**Each step.** Every step does scanpy's and scipy's arithmetic in their order: the same sums, accumulated in the same
order and precision. This covers cell filters, row sums, HVG statistics, the doublet pairs and their sums, z-scores
and the projection. On the four test libraries every intermediate up to the manifold is bit for bit
`cellgraph.scrublet`'s, except one or two entries of the manifold in some libraries, which differ in the last bits
because of the shift below (see [docs/experiments.md](docs/experiments.md)).

**Two choices that do not depend on the CPU.** Today's results vary with the CPU type at two points, and eca-doublet
takes a fixed reference there:

- log1p, expm1 and log come from the C library. numpy's own SIMD versions, used on AVX-512 CPUs, differ from it in
  the last bit for about 5% of values.
- The shift onto the PCs is a sequential dot product, not OpenBLAS's CPU-specific dgemv.

**The PCA.** It is eca-pca's (0.1.0 or later): the same PCs for any number of threads on one machine, but not bit for
bit the same on every CPU model, and the manifold and the scores follow the PCs. On the four test libraries an AVX2 and
an AVX-512 CPU gave PCs that differ, but the same thresholds and calls. eca-doublet's own steps give the same result on
both.

**The neighbours are exact.** cellgraph uses brisc's approximate search. eca-doublet counts with eca-neighbors'
`knn_counts`, which finds each point's k nearest other points:

- by the squared Euclidean distance, summed in double over the float32 manifold;
- with ties going to the lower row.

As in scanpy, a cell's score counts the simulated doublets among its `k_adj - 1` nearest other points, over `k_adj`.

**The rest is unchanged.** The score formula, the threshold (skimage's `threshold_minimum`) and the
`uns['scrublet']` record keep their meaning.

**Threads.** Results are identical for any thread count.

## Use

```python
import eca_doublet

res = eca_doublet.scrublet(counts, num_threads=8)  # counts: cells x genes raw counts, CSR
res["doublet_score"]      # float, NaN for cells scanpy's filter drops (under 3 genes)
res["predicted_doublet"]  # bool, all False when no threshold is found
res["uns"]                # doublet_scores_sim, parameters, threshold (when found)
```

The steps are also available on their own:

- `manifold(counts, ...)`: the cells kept, the HVGs, the normalised matrices and the float32 manifold.
- `sim_neighbor_counts(manifold, n_obs, k, ...)`: the exact count of simulated doublets among each point's `k`
  nearest other points, by eca-neighbors.
- `scores(...)`: Scrublet's score from those counts.

`num_threads` defaults to the CPUs of the process's affinity mask.

## Install

The release wheel is for CPython 3.12 on x86-64 Linux:

```
pip install https://github.com/chansigit/eca-doublet/releases/download/v0.1.0/eca_doublet-0.1.0-cp312-cp312-manylinux2014_x86_64.manylinux_2_17_x86_64.manylinux_2_28_x86_64.whl
```

From source (needs a C compiler with OpenMP):

```
pip install git+https://github.com/chansigit/eca-doublet@v0.1.0
```

It needs:

- an x86-64 CPU with AVX2 and FMA (x86-64-v3);
- numpy 2, scipy, pandas, scikit-learn and scikit-image;
- eca-pca 0.1.0 or later and eca-neighbors 0.0.2 or later, installed separately from their GitHub releases. eca-pca
  0.1.1 and 0.1.3 give 0.1.0's results bit for bit; the newest is recommended.

## Tests

```
pytest tests
```

The tests check three things:

- the neighbour count against a brute-force search in double, also with exact ties and with points far from the
  origin;
- the manifold against a reference built from scipy's operations, on synthetic inputs (dtypes, dense input, input
  that is not canonical, counts past 4096, fractional values);
- the intermediates against scanpy's own steps, when scanpy is installed.

## Speed

The experiments, kept and rejected, and the timings are in [docs/experiments.md](docs/experiments.md).
