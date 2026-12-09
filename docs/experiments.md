# Experiments

Every experiment, kept or rejected, with its numbers. The scripts and their outputs are in the project's run
directory, `eca-doublet-20261205/dev/`.

## How things are measured

**Today's path** is `cellgraph.scrublet` (eca-rsi dev). `compare.py` copies its code step by step to keep every
intermediate:

- scanpy's `filter_genes` and `filter_cells`, `normalize_total`, the log1p layer and the seurat HVGs;
- `scrublet_simulate_doublets`, the normalisation to 1e6 and the z-score in scipy;
- `eca_pca.pcs`, the projection, brisc's neighbour search, the score and `threshold_minimum`.

`compare.py` then checks eca-doublet against it:

- the cells, the HVGs, both normalised matrices and the manifold, bit for bit;
- the neighbour counts, the scores, the thresholds and the calls;
- eca-doublet's result at 1 and 2 threads against 4.

**Libraries.** Raw counts. b3k, ln10k and fat14k are the cells a finished run kept (its counts layer); liver20k is a
whole sample as qc.py receives it. The filters keep every cell of all four.

| name     | cells × genes   | non-zeros | technology, tissue  | HVGs  | k_adj |
|----------|-----------------|-----------|---------------------|-------|-------|
| b3k      | 2,777 × 42,128  | 9.6 M     | 10x, blood          | 3,525 | 78    |
| ln10k    | 10,157 × 42,128 | 23.9 M    | 10x, lymph node     | 2,799 | 150   |
| fat14k   | 14,351 × 42,128 | 31.8 M    | 10x, fat            | 3,160 | 180   |
| liver20k | 20,017 × 54,651 | 16.4 M    | sci-RNA-seq3, liver | 2,046 | 213   |

**Machines.**

- A: Intel Xeon Gold 5118 (Skylake-SP, AVX-512), shared with other jobs. Development runs; each output line carries
  the load.
- B: Intel Xeon E5-2640 v4 (Broadwell, AVX2), 4 CPUs of the job's own, load about 8. The final run.
- C: AMD EPYC 8224P (AVX-512), quiet. The neighbour benchmark.

Wall times move with the load. CPU seconds are steadier.

**Software.** The project's image:

- Python 3.12.14, numpy 2.5.5, scipy 1.18.1, pandas 2.3.3;
- scikit-learn 1.9.0, scikit-image 0.26.0, scanpy 1.12.6, anndata 0.13.4, brisc 0.2.7.dev6;
- glibc 2.41.

eca-doublet is built with gcc 14 and `-O3 -fopenmp -ffp-contract=off -fno-math-errno -march=x86-64-v3`.

The final run, the profile and E12 use eca-pca 0.1.0 and eca-neighbors 0.0.2. Every run before them used eca-pca 0.0.2
(brisc's IRLBA), and every run before E11 counted the neighbours with eca-doublet's own kernel, which gives the same
counts as eca-neighbors (E11).

## Results on the four libraries

The final run: machine B, 4 threads, eca-pca 0.1.0 (`final-0.1.0-54893928.out`).

|                                                     | b3k                | ln10k                 | fat14k                | liver20k                       |
|-----------------------------------------------------|--------------------|-----------------------|-----------------------|--------------------------------|
| cells, HVGs, normalised matrices                    | identical          | identical             | identical             | identical                      |
| manifold                                            | identical          | identical             | identical             | 1 entry differs, by 2.2 × 10⁻¹⁶ |
| rows whose neighbour count differs, brisc vs exact  | 49 of 8,331, max 3 | 569 of 30,471, max 40 | 791 of 43,053, max 29 | 21,101 of 60,051, max 15       |
| threshold, today                                    | 0.256538           | 0.373862              | 0.507649              | 0.622807                       |
| threshold, eca-doublet                              | 0.256538           | 0.361093              | 0.504915              | 0.622807                       |
| calls, today                                        | 11                 | 11                    | 2                     | 8                              |
| calls, eca-doublet                                  | 11                 | 11                    | 2                     | 7                              |
| cells called by only one of the two                 | 0                  | 0                     | 0                     | 3                              |
| 0.75-quantile of the simulated scores, today        | 0.506494           | 0.663717              | 0.311594              | 0.375912                       |
| 0.75-quantile of the simulated scores, eca-doublet  | 0.506494           | 0.663717              | 0.311594              | 0.375912                       |
| simulated doublets above the threshold, today       | 52.95%             | 35.93%                | 19.87%                | 3.94%                          |
| simulated doublets above the threshold, eca-doublet | 52.95%             | 35.92%                | 19.86%                | 3.73%                          |
| eca-doublet at 1 and 2 threads                      | identical          | identical             | identical             | identical                      |

The manifold entry comes from the shift (E5): today it is OpenBLAS's dgemv, in eca-doublet a sequential sum. Every
other difference comes from the neighbours: brisc's search is approximate, eca-doublet's exact. liver20k is where brisc
misses most (recall 0.970 there against 0.999 on the other three, measured on eca-pca 0.0.2's manifolds).

On machine A (AVX-512) the thresholds and calls of both paths are machine B's, on all four libraries. Today's manifold
differs from eca-doublet's in one entry of ln10k and two of liver20k, by at most 1.8 × 10⁻¹², again from the shift
(`smoke-0.1.0-A.txt`, `compare-0.1.0-A-ln10k-fat14k.txt`).

## The PCA and the CPU

eca-pca 0.1.0 gives the same PCs for any number of threads on one machine, but does not promise the same bits on every
CPU model. Machine A's and machine B's PCs are not bit for bit the same on any of the four libraries, nor are the
manifolds (`xcpu_ed.py`: `xcpu-ed-0.1.0-A.txt` and the end of `final-0.1.0-54893928.out`). The HVGs, the normalised cells and the simulated
doublets hash the same on both machines. On these libraries the difference does not reach the result: the thresholds
and calls are the same on both machines, in both paths. With eca-pca 0.0.2 they were not (E12).

## Speed

The final run: machine B, eca-pca 0.1.0, the second of two repetitions, wall seconds (CPU seconds in brackets).

4 threads:

| step               | b3k, today  | b3k, eca-doublet | ln10k, today | ln10k, eca-doublet | fat14k, today | fat14k, eca-doublet | liver20k, today | liver20k, eca-doublet |
|--------------------|-------------|------------------|--------------|--------------------|---------------|---------------------|-----------------|-----------------------|
| before the PCA     | 1.96 (2.10) | 0.10 (0.36)      | 5.43 (5.71)  | 0.25 (0.90)        | 7.41 (7.76)   | 0.33 (1.20)         | 4.19 (4.41)     | 0.21 (0.78)           |
| PCA (eca-pca)      | 0.12 (0.36) | 0.11 (0.32)      | 0.29 (1.00)  | 0.25 (0.84)        | 0.27 (0.95)   | 0.21 (0.74)         | 0.28 (0.92)     | 0.25 (0.84)           |
| projection         | 0.17 (0.17) | 0.03 (0.13)      | 0.48 (0.48)  | 0.09 (0.34)        | 0.66 (0.66)   | 0.12 (0.47)         | 0.34 (0.34)     | 0.06 (0.22)           |
| neighbours         | 0.36 (0.72) | 0.06 (0.23)      | 0.88 (2.88)  | 0.40 (1.55)        | 1.35 (4.35)   | 0.49 (1.92)         | 1.97 (7.04)     | 1.77 (6.98)           |
| score, threshold   | 0.04 (0.04) | 0.02 (0.03)      | 0.02 (0.02)  | 0.01 (0.02)        | 0.01 (0.01)   | 0.01 (0.01)         | 0.02 (0.02)     | 0.01 (0.01)           |
| **total**          | 2.65 (3.39) | 0.32 (1.07)      | 7.10 (10.09) | 0.99 (3.65)        | 9.71 (13.73)  | 1.16 (4.34)         | 6.79 (12.73)    | 2.29 (8.84)           |

1 thread:

| step               | b3k, today  | b3k, eca-doublet | ln10k, today | ln10k, eca-doublet | fat14k, today | fat14k, eca-doublet | liver20k, today | liver20k, eca-doublet |
|--------------------|-------------|------------------|--------------|--------------------|---------------|---------------------|-----------------|-----------------------|
| before the PCA     | 1.99        | 0.22             | 5.71         | 0.69               | 7.73          | 0.94                | 4.44            | 0.54                  |
| PCA (eca-pca)      | 0.25        | 0.23             | 0.71         | 0.62               | 0.64          | 0.57                | 0.70            | 0.67                  |
| projection         | 0.17        | 0.11             | 0.48         | 0.32               | 0.66          | 0.46                | 0.36            | 0.25                  |
| neighbours         | 0.52        | 0.17             | 2.32         | 1.38               | 3.47          | 1.68                | 5.94            | 6.50                  |
| score, threshold   | 0.02        | 0.02             | 0.01         | 0.01               | 0.01          | 0.01                | 0.01            | 0.01                  |
| **total**          | 2.95        | 0.75             | 9.23         | 3.02               | 12.51         | 3.66                | 11.45           | 7.97                  |

- In total eca-doublet is faster on all four libraries: 3.0 to 8.4 times at 4 threads, 1.4 to 3.9 times at 1.
- Before the PCA it is 20 to 23 times faster at 4 threads.
- The PCA and the neighbour search are most of eca-doublet's time: 54% to 88% at 4 threads.
- Apart from the PCA, which is the same call in both, liver20k's neighbour search is the one step that is not clearly
  faster: 1.77 against 1.97 s at 4 threads, but 6.50 against 5.94 s at 1 thread. Its manifold has a high intrinsic
  dimension, so the exact search computes 94% of all pairs (E2); brisc's search is approximate there and misses
  neighbours.
- This run's machine was slower than that of the eca-pca 0.0.2 run (`final-54880622.out`): today's steps before the
  PCA, the same code in both runs, took 8% to 18% longer. eca-pca 0.1.0's PCA is faster nonetheless (E12).

Where eca-doublet's time goes, part by part (machine A, `prof_c.py`, third repetition, wall s). The rows are a run with
eca-pca 0.0.2 (`prof-final.txt`), except the PCA with eca-pca 0.1.0 (`prof-0.1.0.txt`, load 24 to 27):

| part                                     | fat14k, 4 threads | fat14k, 1 thread | liver20k, 4 threads | liver20k, 1 thread |
|------------------------------------------|-------------------|------------------|---------------------|--------------------|
| filters, copy, row sums                  | 0.086             | 0.303            | 0.053               | 0.160              |
| median and scale                         | 0.029             | 0.029            | 0.015               | 0.016              |
| HVG statistics                           | 0.062             | 0.185            | 0.035               | 0.096              |
| HVG selection (pandas)                   | 0.006             | 0.007            | 0.006               | 0.007              |
| HVG subset, normalisation to 1e6         | 0.056             | 0.229            | 0.027               | 0.105              |
| pairs                                    | 0.005             | 0.005            | 0.007               | 0.007              |
| simulated doublets                       | 0.120             | 0.356            | 0.076               | 0.206              |
| mean and sd of the genes                 | 0.012             | 0.015            | 0.007               | 0.006              |
| PCA (eca-pca 0.0.2)                      | 0.444             | 1.448            | 0.842               | 2.755              |
| PCA (eca-pca 0.1.0)                      | 0.207             | 0.565            | 0.472               | 0.841              |
| axes                                     | 0.042             | 0.087            | 0.022               | 0.055              |
| projection, cells                        | 0.012             | 0.039            | 0.008               | 0.024              |
| projection, simulated doublets           | 0.038             | 0.132            | 0.024               | 0.075              |

## Experiments

### E1. A numpy replica of scanpy's steps: rejected

The first version did scanpy's steps in numpy and scipy, in scanpy's order, and replaced only the neighbour search. It
was no faster than scanpy before the search (machine A, 4 threads, load 10 to 18, second repetition):

| step, wall s         | ln10k, today | ln10k, replica | fat14k, today | fat14k, replica | liver20k, today | liver20k, replica |
|----------------------|--------------|----------------|---------------|-----------------|-----------------|-------------------|
| filter               | 1.79         | 2.57           | 2.33          | 2.09            | 1.33            | 1.07              |
| normalise, HVG       | 1.78         | 3.12           | 2.14          | 3.24            | 1.16            | 1.67              |
| simulate             | 0.68         | 0.36           | 0.91          | 0.48            | 0.57            | 0.35              |
| 1e6, z-score         | 1.13         | 0.95           | 1.38          | 1.28            | 0.77            | 0.68              |
| total                | 9.11         | 8.42           | 9.60          | 8.72            | 7.85            | 7.07              |

What the totals gained came from the neighbour search alone (ln10k 1.86 s today, 0.48 s exact). Everything before the
PCA moved to C (E3).

### E2. The neighbour count

Scrublet needs, for each point, how many of its k nearest other points are simulated doublets. k is large: k_adj − 1
is 77 to 212 here. Three ways to get it, on the 60,000 × 30 Scrublet manifold of 20,000 PBMC cells (eca-neighbors'
"scrub" input, k = 212; `bench_knn.py`):

| machine C, quiet          | 4 threads, wall s | 4 threads, CPU s | 1 thread, s | rows whose count differs from exact |
|---------------------------|-------------------|------------------|-------------|-------------------------------------|
| brisc (today)             | 1.93              | 6.51             | 6.19        | 16,430 of 60,000, max 20            |
| eca-neighbors, exact      | 2.61              | 9.44             | 9.50        | 0                                   |
| eca-doublet, exact count  | 1.20              | 4.75             | 4.72        | 0                                   |

On machine A, loaded (load 60 to 81; 4 threads and 1), the ranking is the same: brisc 9.1 to 10.8 CPU s,
eca-neighbors 14.5 to 17.0, eca-doublet 6.2 to 7.2.

eca-doublet's kernel (`knn_count.h`):

- a k-means index of cells, rows sorted by cell and by distance to the centroid;
- bounds on the distance from the centroids, to skip whole cells and rows;
- the remaining distances in 6 × 16 AVX2 FMA tiles, in float32 with an error bound per pair, the candidates
  narrowed by selection;
- the final ranking in double over the float32 manifold, ties to the lower row.

Its result does not depend on the number of threads or on the cell size.

On this input (machine C, 4 threads), 2.34 × 10⁹ pairs were computed, 65% of all pairs, 39,000 per row. 1,054 per row
passed the bound. The tiles took 3.94 thread-seconds, 1.69 ns per pair; the setup 0.02, the bounds 0.28, the final
ranking 0.45.

Rows per cell (machine A, 2 threads, CPU s):

| rows per cell | liver20k | fat14k |
|---------------|----------|--------|
| 128           | 9.57     | 2.59   |
| 256           | 8.41     | 2.24   |
| 512           | 8.22     | 2.33   |

256 is the default. On machine A, loaded, 128 cost 7.2 to 8.3 CPU s on the "scrub" input, against 6.2 to 7.2 for 256
and 6.2 to 7.1 for 512.

Not every input prunes well. liver20k's manifold has a high intrinsic dimension: 94% of all pairs are computed, against
25% for fat14k.

Since E11 the count is eca-neighbors' `knn_counts`, ECA-RSI's port of this kernel into eca-neighbors 0.0.2. The
"eca-neighbors, exact" row above is eca-neighbors' search before that port.

### E3. Preprocessing in C: kept

The filters, the normalisation, the HVG statistics, the simulated doublets, the z-score and the projection moved to C
(`prep.h`), each doing scanpy's and scipy's arithmetic in their order. The HVG selection itself stays in pandas, as in
scanpy. The first C version (machine A, 4 threads, load 13 to 14, second repetition, wall s):

| step           | b3k, today | b3k, C | ln10k, today | ln10k, C | fat14k, today | fat14k, C |
|----------------|------------|--------|--------------|----------|---------------|-----------|
| filter         | 0.70       | 0.04   | 1.84         | 0.08     | 2.32          | 0.13      |
| normalise, HVG | 0.69       | 0.09   | 1.68         | 0.21     | 2.29          | 0.29      |
| simulate       | 0.21       | 0.08   | 0.68         | 0.20     | 0.92          | 0.28      |
| z-score        | 0.32       | < 0.01 | 1.14         | 0.01     | 1.39          | 0.01      |
| PCA            | 0.18       | 0.16   | 0.52         | 0.49     | 0.47          | 0.45      |
| project        | 0.16       | 0.17   | 0.39         | 0.47     | 0.53          | 0.62      |
| neighbours     | 0.48       | 0.05   | 1.07         | 0.46     | 1.85          | 0.57      |
| total          | 2.76       | 0.62   | 7.33         | 1.93     | 9.78          | 2.37      |

The intermediates were bit for bit today's on all three. E6, E8 and E9 then took the slow parts of this version.

### E4. log1p, expm1 and log from the C library: kept

On an AVX-512 CPU numpy uses its own SIMD versions of these functions. They differ from glibc's in the last bit
(machine A, `cpu_dep.py`):

| | b3k | liver20k |
|---|---|---|
| float32 log1p of the normalised values | 6,787 of 140,767 distinct values | 3,997 of 71,193 |
| float32 expm1(log1p(·)) | 7,603 | 4,314 |
| float64 log1p of the gene means | 1,203 of 21,520 genes | 732 of 22,941 |
| float64 log of the dispersions | 11 | 5 |

So today's HVG statistics depend on the CPU. eca-doublet takes glibc's on every CPU. No HVG changed on any of the four
libraries, on either machine.

### E5. The shift as a sequential dot product: kept

Today the shift, (mean / sd) · axes, is OpenBLAS's dgemv, whose kernel depends on the CPU. eca-doublet sums it in gene
order. On machine A this changes fat14k's manifold in some entries, by at most 7.45 × 10⁻⁹; its neighbour counts,
threshold and calls stay the same. The other three manifolds do not change. On machine B all four are identical. With
eca-pca 0.1.0's PCs it changes one entry of ln10k and two of liver20k on machine A, and one of liver20k on machine B
(Results); no threshold or call changes.

### E6. Simulated doublets: a merge, then a bitmap (bitmap kept)

A simulated doublet is the sum of two cells' raw counts over the HVGs, as scipy adds two rows. The first version merged
the two sorted rows: fat14k 0.61 s at 1 thread, 0.18 s at 4. The second scatters both rows into a dense buffer and
marks the genes in a bitmap, then reads the genes back in order; when every count is positive, the length of each row
is a popcount. fat14k 0.36 s at 1 thread, 0.12 s at 4.

### E7. Drawing the pairs: kept

scanpy draws the pairs with scikit-learn's `sample_without_replacement`. For Scrublet's sizes that is its tracking
selection, a loop that draws one number at a time. eca-doublet draws the same numbers from the same `RandomState`
stream with numpy's vectorised `randint`, and falls back to scikit-learn when the draw is not that method.
On 277 cases the draws are identical:

- 2 to 70,001 cells;
- 5 seeds;
- ratios 0.5 to 3.

scikit-learn took 7.44 s for all of them, eca-doublet 0.42 s.

### E8. The projection: false sharing, then registers

The projection multiplies every cell's z-scores by the axes. The first parallel version gave each thread rows of one
shared buffer: fat14k's simulated doublets took 0.42 s at 4 threads, against 0.32 s at 1. Threads were writing to the
same cache lines. Padding each thread's buffer brought it to 0.19 s. Keeping the row's sums in AVX2 registers (up to 32
PCs) brought it to 0.04 s. Each sum still adds in scipy's order.

### E9. Sums over cells, split by genes: kept

A sum over cells (the HVG statistics, the axes) split between threads by cells would add in an order that depends on
the number of threads. eca-doublet splits the genes instead, with equal shares of non-zeros, so each gene is summed by
one thread in cell order. fat14k, 4 threads: the HVG sums went from 0.27 s to 0.06 s, the axes from 0.10 s to 0.04 s.

### E10. A partial-distance check in the kernel: rejected

The idea: compute the distance over the first m PCs, and skip the rest when that already exceeds the current k-th
distance. Over 400 queries (`partial.py`), the share of pairs the first m PCs alone would rule out:

| m | liver20k: variance share | liver20k: pairs ruled out | fat14k: variance share | fat14k: pairs ruled out |
|---|---|---|---|---|
| 4 | 0.44 | 0.45 | 0.59 | 0.79 |
| 8 | 0.61 | 0.67 | 0.72 | 0.87 |
| 12 | 0.71 | 0.79 | 0.80 | 0.92 |
| 16 | 0.78 | 0.87 | 0.87 | 0.95 |

In the kernel the tiles compute 16 pairs at a time, and the check has to drop whole tiles. Splitting at PC m
(machine A, 2 threads, ns per computed pair):

| split at | none | 8 | 10 | 12 | 15 | 18 |
|---|---|---|---|---|---|---|
| liver20k | 2.34 | 2.27 | 2.87 | 2.85 | 2.11 | 2.34 |
| fat14k | 3.29 | 3.32 | 3.52 | 3.46 | 3.38 | 3.27 |

At best 10%, within the load's noise, and only on liver20k. The split was removed.

### E11. The neighbour count moved to eca-neighbors: kept

eca-neighbors 0.0.2 carries E2's kernel (`_knn.h`, ECA-RSI's port, with F1's fix) and a counts-only entry point,
`knn_counts(X, k, marked)`: for each row, how many of its k nearest other rows are marked. `sim_neighbor_counts` is now
a thin wrapper over it, with the simulated doublets marked, so that eca-neighbors' later improvements reach
eca-doublet. `knn_count.h` and its Cython part are gone. The wrapper keeps eca-neighbors' default cell size, 512 rows
(eca-doublet's was 256). The counts do not depend on it.

Checks (machine A, eca-pca 0.0.2):

- On the four libraries' manifolds the counts are the old kernel's (c2ecc80), bit for bit, at 4 threads and at 1
  (`ab_neighbors.py`, `ab-neighbors.txt`).
- The whole path gives the same HVGs, cells, simulated doublets, PCs and manifold as before (the hashes of machine A,
  native, in "The PCA depends on the CPU"), and the same thresholds and calls (`xcpu_ed.py`, `xcpu-ed-ecan.txt`).
- The test suite passes under glibc's malloc checking, with `tests/test_knn.py`'s brute-force tests now on the wrapper.

Time (machine A, load 12; the lower of two repetitions):

|                                          | b3k           | ln10k         | fat14k        | liver20k      |
|------------------------------------------|---------------|---------------|---------------|---------------|
| 4 threads, wall s (CPU s), old           | 0.061 (0.244) | 0.473 (1.880) | 0.569 (2.270) | 2.082 (8.270) |
| 4 threads, wall s (CPU s), eca-neighbors | 0.070 (0.278) | 0.451 (1.798) | 0.529 (2.109) | 1.908 (7.609) |
| 1 thread, s, old                         | 0.168         | 1.674         | 2.120         | 8.269         |
| 1 thread, s, eca-neighbors               | 0.199         | 1.604         | 1.963         | 7.372         |

On ln10k, fat14k and liver20k eca-neighbors takes 4% to 11% less time; on b3k 0.01 s more at 4 threads and 0.03 s
more at 1.

### E12. eca-pca 0.1.0: kept

eca-pca 0.1.0 replaces brisc's IRLBA with eca-pca's own block Lanczos engine. eca-doublet calls it as before,
`pcs(X, n_comps, scale=True, num_threads)`. Its PCs differ from 0.0.2's in the last bits.

eca-doublet's thresholds (`xcpu_ed.py`; the calls are 11, 11, 2 and 7 in every case):

| threshold, eca-doublet   | b3k      | ln10k    | fat14k   | liver20k |
|--------------------------|----------|----------|----------|----------|
| eca-pca 0.0.2, machine A | 0.256538 | 0.361093 | 0.504915 | 0.622807 |
| eca-pca 0.0.2, machine B | 0.256538 | 0.363647 | 0.504915 | 0.622854 |
| eca-pca 0.1.0, machine A | 0.256538 | 0.361093 | 0.504915 | 0.622807 |
| eca-pca 0.1.0, machine B | 0.256538 | 0.361093 | 0.504915 | 0.622807 |

Today's path moves with it: on machine B its thresholds are now 0.373862 for ln10k (0.371308 with 0.0.2) and 0.622807
for liver20k (0.620035); b3k's and fat14k's stay.

The PCA step in eca-doublet (machine B, second repetition, wall s; `final-54880622.out` and `final-0.1.0-54893928.out`;
the 0.1.0 run's machine was the slower one, see Speed):

| PCA, wall s      | b3k  | ln10k | fat14k | liver20k |
|------------------|------|-------|--------|----------|
| 0.0.2, 4 threads | 0.14 | 0.46  | 0.45   | 0.60     |
| 0.1.0, 4 threads | 0.11 | 0.25  | 0.21   | 0.25     |
| 0.0.2, 1 thread  | 0.27 | 1.19  | 1.16   | 1.79     |
| 0.1.0, 1 thread  | 0.23 | 0.62  | 0.57   | 0.67     |

The first call in a new process gains most (`cold.py`, machine B, 4 threads, two runs each; eca-doublet's whole call in
wall s, its PCA step in brackets):

|               | b3k, first call       | b3k, second call      | liver20k, first call  | liver20k, second call |
|---------------|-----------------------|-----------------------|-----------------------|-----------------------|
| eca-pca 0.0.2 | 3.86–3.94 (1.85–1.87) | 0.38–0.39 (0.14)      | 6.35–6.37 (2.44–2.50) | 2.80–2.82 (0.67–0.68) |
| eca-pca 0.1.0 | 2.13–2.20 (0.13–0.14) | 0.34–0.37 (0.09–0.11) | 4.17–4.19 (0.30)      | 2.36–2.37 (0.24–0.25) |

The rest of the first call's extra time is outside the PCA, mostly modules imported on first use: pandas alone takes
about 1 s to import.

On a loaded machine 0.0.2's PCA could stall. On machine A at load 36, the cold b3k call's PCA took 12.4 s and the
second call's 5.7 s, against 0.22 and 0.17 s with 0.1.0 (`cold-A-smoke.txt`, one run each). eca-pca's notes for 0.1.0
say it no longer stalls on busy CPUs, since it no longer uses libgomp.

eca-pca 0.1.1 changes nothing here. With eca-doublet's 0.1.0 release wheel on machine A, at 4 threads and at 1, it gave
0.1.0's hashes on all four libraries, from the HVGs through the PCs to the manifold, and 0.1.0's thresholds and calls
(`xcpu-ed-0.1.1-A.txt`). Nor does eca-pca 0.1.3: with eca-doublet 0.1.0's code built from source, the same check gave
the same hashes, thresholds and calls (`xcpu-ed-0.1.3-A.txt`).

**With eca-pca 0.0.2 the PCA depended on the CPU.** The two machines gave different thresholds, in both paths
(`final-54880622.out` on machine B):

| threshold           | ln10k, today | ln10k, eca-doublet | liver20k, today | liver20k, eca-doublet |
|---------------------|--------------|--------------------|-----------------|-----------------------|
| machine A (AVX-512) | 0.368755     | 0.361093           | 0.622807        | 0.622807              |
| machine B (AVX2)    | 0.371308     | 0.363647           | 0.620035        | 0.622854              |

The calls were the same on both (11, 11, 2; 8 today and 7 in eca-doublet). The rest of this entry is where the
difference came from.

eca-pca 0.0.2 ran brisc's IRLBA. brisc ships its compiled code in three builds (x86-64-v2, v3 and v4) and loads the v4
build when numpy reports AVX-512. numpy and OpenBLAS also pick their code by the CPU: numpy its SIMD paths, OpenBLAS
its kernels.

`xcpu_ed.py` hashes eca-doublet's intermediates and prints the threshold. It ran on machine A under three settings, and
natively on machine B. `xcpu_run.py` makes brisc load its v3 build on machine A;
`NPY_DISABLE_CPU_FEATURES="X86_V4 AVX512_ICL AVX512_SPR"` keeps numpy to its AVX2 paths;
`OPENBLAS_CORETYPE=Haswell` picks OpenBLAS's AVX2 kernels.

|                                             | A, native | A, brisc's v3 build | A, all three AVX2 settings | B, native |
|---------------------------------------------|-----------|---------------------|----------------------------|-----------|
| HVGs, normalised cells, simulated doublets  | h₁        | h₁                  | h₁                         | h₁        |
| PCs and manifold                            | h₂        | h₃                  | h₄                         | h₄        |
| threshold, b3k                              | 0.256538  | 0.256538            | 0.256538                   | 0.256538  |
| threshold, ln10k                            | 0.361093  | 0.363647            | 0.363647                   | 0.363647  |
| threshold, fat14k                           | 0.504915  | 0.504915            | 0.504915                   | 0.504915  |
| threshold, liver20k                         | 0.622807  | 0.622902            | 0.622854                   | 0.622854  |

(Equal symbols mean equal hashes, on each library.)

`compare.py` under the three settings on machine A (`xcpu-v3.txt`) printed, line for line, machine B's run with
eca-pca 0.0.2 (`final-54880622.out`):

- the rows whose neighbour count differs from exact;
- both thresholds, the calls and the quantiles;
- a manifold identical to today's on all four libraries.

So eca-doublet's own steps gave the same result on both CPUs. The PCA did not, today or in eca-doublet: brisc's build
alone moved ln10k's threshold, and numpy and OpenBLAS moved liver20k's further.

### E13. A C interface without Python: kept

For eca-olap, which calls engines through C (`extern "C"`, no Python in the process). `libeca_doublet.so`
(`eca_doublet/capi.c`, `eca_doublet.h`; built by `tools/build-capi.sh`) runs `scrublet` in one call, `ed_scrublet`:

- the steps prep.h already did, unchanged;
- in C, what the package did with numpy, pandas, scikit-learn and scikit-image, each with their arithmetic in their
  order: the median of the row sums; the seurat cutoffs (`pd.cut` into 20 bins, groupby mean with pandas' Kahan sum
  and std with its Welford update); the doublet pairs (numpy's legacy MT19937 and masked bounded draws, high word first
  past 32 bits; scikit-learn's three paths of `sample_without_replacement`); `(pcs**2).sum(axis=0)`; the score; and
  `threshold_minimum` (numpy's 256-bin histogram, scipy's `uniform_filter1d`);
- the PCA and the neighbour count are the caller's, passed in as two functions: eca-pca's `pcs(scale=True)` and
  eca-neighbors' `knn_counts`. The library needs libc, libm and libgomp only.
- `rows`: the cells to score, as row numbers of the caller's matrix, which is read in place (no copy of the subset).

One port needed a second try. `uniform_filter1d` keeps a running sum and divides each output by 3; a running mean
(`+= (in - out) / 3`) drifts. On a histogram with a run of zero bins it left -7.8 × 10⁻¹⁶ where scipy has 0, and the
threshold moved by one bin. On 2,000 histograms with values from 10⁻³⁰ to 10²⁵, only the running sum gave scipy's
values every time (adding then subtracting: 99 of 2,000; summing each window afresh: none).

Checks (`tests/test_capi.py`, in the project's image, against the installed 0.1.0 with the same eca-pca 0.1.3 and
eca-neighbors 0.0.2 called back through ctypes):

- scores, calls, simulated scores, threshold and k bit for bit at 1 and 6 threads: synthetic libraries
  (int32, float32, int64, fractional values, a subset by rows, 5 PCs and seed 42); shi-2024-cep, 7,973 cells, whole,
  every third cell, and its first 150, 199, 200, 201 and 250 cells (all three paths of the pairs); every fourth cell
  of wot, 79,246 cells (the pairs' 64-bit draws);
- the ports alone: seurat cutoffs on 400 random cases (ties, one mean, NaN dispersions, zero std), the pairs for 12
  cell counts up to 70,000 and three seeds, the threshold on 600 random cases (both found and not), the median on 300;
- errors: too few cells, rows out of order, a row with unsorted indices.

Time on wot's 79,246 cells, 6 threads (sh03-08n25, AMD EPYC 7543): 5.2 s, the same as the package (5.2 s, of which
3.8 s the neighbour count), whether the subset is copied first or passed as row numbers.

## Fixes

### F1. The candidate buffer could overflow

ECA-RSI found this while porting the search to eca-neighbors.

**Symptom.** Two cases crashed with heap corruption. Both used 2,000 × 8 points, 1,000 of them observed, k = 10:

- half the points identical;
- every point shifted 3,000 away from the origin.

Real data can hit the first case: cells with no counts in the HVGs all project onto one point.

**Cause.** Each point keeps at most B + 32 candidates, where B = 2(k + 1) + 64 rounded up to 16. When more than B are
kept, `ed_tighten` drops those whose lower bound exceeds the (k + 1)-th smallest upper bound. With exact ties, or with
float32 bounds that are wide because the norms are large, it dropped none. The next groups were then written past the
buffer.

**Fix.** When the bounds leave more than B − 32 candidates, `ed_tighten` ranks them by the double distance and keeps
the first k + 1 by (distance, row). Every one it drops has k other points before it. At most B − 32 candidates remain,
so the next group of 16 fits.

**Checks.**

- Both cases, and two mixes of them at k = 10 and 40, are exact against brute force at every thread count and cell
  size. `test_loose_bounds` covers the two cases; the old build aborts on it.
- The test suite passes with glibc's malloc checking (`MALLOC_CHECK_=3`).
- On fat14k's and liver20k's manifolds the counts are the old build's, and so is the time.

eca-neighbors' port carries this fix. `test_loose_bounds` now runs through it (E11).

### F2. The C interface: one PC, genes in no bin, tests that tested less than they said (0.1.2)

A review of 0.1.1 (Claude and Codex gpt-6.2-astra, independently) found these. Python's `scrublet` is unchanged; only
`libeca_doublet.so` and the tests change.

**One PC.** Before the projection, each PC's sum of squares divides its axis. Python takes it with
`(pcs**2).sum(axis=0)`. With two or more columns numpy adds row by row, as C did. With one column (`n_prin_comps=1`, or
two HVGs, or two cells) numpy adds the contiguous column pairwise (0 plus the sum: blocks of 8 below 128 values, halves
above), so the double could differ in its last bit. A replica of numpy's sum matched it at all 307 lengths tried, up
to 316,984. C now does that sum for one column (`ed_pairwise_sq`). The old build's manifold never differed in 15 runs
(12 synthetic libraries, three cep subsets, `n_prin_comps=1`): the last bit of the double did not cross a float32
rounding. `test_pairwise_sq` checks the sum against numpy's; `check()` now also compares the manifold handed to the
neighbour count, bit for bit, before the scores (they could hide a last-bit change).

**A gene in no bin.** pandas' `cut` gives a gene no bin when its mean is NaN, or when the means span so little that
lowering the first edge by 0.1% of the range rounds back to the minimum (all within about 5 × 10⁻¹⁴ of 1). The package's
indexing by the labels then raises an `IndexError`. C read and wrote the bins' arrays at index −1. It now returns
`ED_VALUE`. `test_hvg_mask` covers both inputs. Real data does not come near either; eca-olap's counts are int32.

**Out of memory in the median** now returns `ED_RUNTIME`; it used to continue with a NaN median.

**Tests.**

- `test_not_canonical` (`test_prep.py`) built its matrix with scipy's `(data, (row, col))` constructor, which sums the
  duplicates and sorts the indices: the input was canonical. It now builds the arrays itself and asserts that a row is
  unsorted and that an entry is duplicated. The package passes it.
- `test_capi.py` compares `predicted` as the bytes C writes (0 or 1), not as booleans.
- `test_versions` checks that `libeca_doublet.so` and `libed_parts.so` come from one build: a stale `build/capi` had
  kept 0.1.0's libraries, which the tests loaded by default.
