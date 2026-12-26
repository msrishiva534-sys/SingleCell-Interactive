# How did this cell pass quality control and end up here on the map?

Pick a cell in **Explore my data**. Start with how many counts it had and which quality rules it passed. Then check its closest matches before and after drawing the map. Clicking a dot selects a cell without rerunning the analysis.

## Start with the observations

1. In **Explore → Quality control**, click a point in **Library depth and cell quality**. The horizontal coordinate is the original total count T on a logarithmic axis. Positive-depth candidates appear even if excluded. The ring follows the selected cell. Squares mark overrides, blue circles indicate retention and orange triangles indicate exclusion. Overlapping dots can coincide. Use the barcode selector for an exact ID.
2. If mitochondrial genes were mapped, compare depth with 100 M/T, where M is the mitochondrial count. A measured zero is meaningful. If there is no measurement the plot uses detected genes instead. The depth plot omits zero-depth observations with undefined fractions and reports how many were unscorable. The [OSCA PBMC workflow, figure 3.2](https://bioconductor.org/books/release/OSCA.workflows/unfiltered-human-pbmcs-10x-genomics.html) motivated the axes. SingleCell Interactive uses its own rules below.
3. Switch to detected genes. For each cell, count the rows with a positive measurement. The **top-k share** instead asks how concentrated the counts are, using 100 times the sum of the largest k values divided by T. A few highly expressed genes can drive a large share even at high depth. See the [pancreatic delta example](INDEPENDENT-VALIDATION.md).

[qc_depth_data, qc_depth_plot and qc_depth_note](../R/qc_lesson.R) build a single ordered table for the graph and its legend. [The Shiny click handler](../R/mod_explore.R) uses plot coordinates and an eight-pixel radius to select the nearest point. It never edits retention.

## Reconstruct a decision and its export

[qc_reference and qc_limits](../R/qc.R) include only positive-depth candidates measured for the metric. For values x write m = median(x) and D = median(|x − m|). This is the **unscaled** median absolute deviation. [Genomics Class](https://genomicsclass.github.io/book/pages/robust_summaries.html) shows the common scaled version, 1.4826 D. R's default mad() uses that scaling. SingleCell Interactive requests constant = 1, so copying a multiplier between these conventions changes the width of a limit.

- For ln(1 + T), ln(1 + detected genes) and top-k share, flag values strictly outside m ± cD. The three c settings start at 5 independently. Exact limits pass. When D = 0, inspect departures instead of automatically excluding them by that rule.
- For mitochondrial counts M and remaining counts N, compute ln[(M + 1)/(N + 1)]. Adding one on both sides keeps zero counts finite. The same zero-MAD review rule applies. Otherwise, the default flag requires both an upper departure greater than 3D and a measured share above 8%. The dashed horizontal line represents only the percentage condition.
- [export_run and methods_summary](../R/pipeline.R) report each multiplier and the matching references. Alias the full candidate list first, then use each metric's mask. This preserves the same barcode number even if another cell lacked a measurement. In the 80-cell subset MT has zero reference observations, so the ID field is empty.

Inspect the underlying cell, library and biologically informative genes before changing a cutoff. A quality flag alone cannot distinguish a doublet from a single RNA-rich cell.

## From principal components to a directed edge

In **Neighbors → Across all cells → How much variation enters this graph?**, each bar shows 100 × variance of PC j / total variance of the PCA input. The denominator includes variation beyond the computed PCs. Green marks the PCs in the applied graph. On the small example the first 8 of 30 explain 51.00%. Editing to 14 leaves that display unchanged until rebuilding, when it becomes 61.01%. Lock the graph first to compare neighbors. Variance explained alone cannot settle whether a rare group is resolved.

Select a row and open **Show the math · from scores to a symmetric edge**. [pl_pair](../R/graph_math.R) takes the two vectors of applied PC scores and computes coordinate gaps. Euclidean distance is the square root of the sum of squared gaps. For cosine distance, first give each nonzero vector unit length. Half the sum of squared gaps then equals 1 minus their dot product, a unitless distance. The leading terms and the expandable full sum use the saved fit.

[pl_pair_lesson](../R/pair_lesson.R) aligns scores by barcode, requires map rows in graph order, ranks the partner and compares the arithmetic with the saved directed and symmetric matrices. [The display functions](../R/neighbor_lesson.R) show four distinct operations.

1. Exclude the source itself. Rank by distance, then input order for equal distances. Keep k other IDs. Another cell with identical scores stays eligible.
2. For the fitted offset ρ and scale σ of the source, evaluate exp(−max(0, d − ρ)/σ). With local connectivity 1, the first positive distance normally supplies ρ. The scale search targets log₂(k + 1) here because the supplied list contains a self column. Only listed neighbors receive the weight. A tiny weight can round to zero even when listed.
3. Repeat in reverse with the other cell's list and scale. If the two directed weights are u and v, the union u + v − uv subtracts their overlap once. Compare this with the saved graph entry.
4. Try the [synthetic tie fixture](../tests/teaching.R). A and B coincide. C and D are both five units away. At k = 2, B and C take the slots. The nearest distance is zero, ρ is five and two weights of one already exceed log₂(3) ≈ 1.585. Changing σ cannot reach the target. For D the kernel is one, the applied A → D weight is zero by rank, and D → A contributes about 0.585.

## From the graph to the map

In **UMAP → Show the math · map distance and overlap**, search for a retained partner. **Inspect this pair in Neighbors** carries both IDs back to the PC calculation. [The server](../R/mod_graph.R) waits for the browser to bind its search field. A transient empty value while choices reload cannot trigger a refresh loop. [The plot builder](../R/ui_common.R) keeps a real category called Other separate from grouped traces. With only one PC, it draws a strip with the second axis hidden. Mapping one input axis to two or three output axes may trigger a package warning. Extra display axes do not create new independent observations.

- A fitted graph and a layout have different roles. For layout optimization, positive edge weights below maximum weight / epochs are pruned. The original graph used for clustering stays intact. The displayed initialization is the **requested** start. With [recorded PBMC scores](../tests/acceptance/from-runner/pbmc-scores.csv), 30 PCs, seed 42, 10 epochs and k = 2, the graph had four components. Installed uwot 0.2.4 switched a spectral request to scaled PCA. The connected k = 15 control used spectral initialization. If a spectral start fails, choose Random and fit both maps.
- Map distance d uses all coordinates in that fit. The [UMAP paper](https://arxiv.org/abs/1802.03426) and [algorithm explanation](https://umap-learn.readthedocs.io/en/latest/how_umap_works.html) describe the low-dimensional similarity curve q = 1 / (1 + a d^(2b)). The saved a and b depend on min_dist and spread. As d increases, q decreases. It measures model affinity. It gives no probability of sharing a cell type. The optimizer samples many pair updates. This single calculation cannot reconstruct the whole loss.
- Overlap is the number of identical IDs in the two top-k lists divided by k. The view shows the IDs gained and lost. Rotating the camera preserves distances. Choosing 3D switches to a separately fitted layout.

**Reproduce one counterexample.** Load the small PBMC example and use 30 PCs, Euclidean k = 15, seed 42, random start, 60 epochs, min_dist 0.1 and spread 1. Compare `ATGCCAGAACGACT` with `TCTGATACACGTGT`. In the tested runtime the partner ranks 16th in PC space, outside the list. It ranks 7th on the 2D map (d ≈ 0.759264, q ≈ 0.509379) and 2nd on the 3D map (d ≈ 0.421811, q ≈ 0.748333). The symmetric graph entry remains zero. A visually close pair can have no original edge.

[Browser checks](../tests/e2e/test-pair-lesson.R) independently recompute d and q from exported coordinates, inspect the reverse navigation and compare graph, cluster, PC and map files before and after. [Upload checks](../tests/e2e/test-qc-upload.R) cover a real download, missing measurements and switching capture. No QC defaults or graph-fitting formulas changed.
