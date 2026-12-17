# Implementation notes · tabs after PCA

These historical notes describe the addition of downstream tabs to the Phase 1 app.
See the [current setup guide](../README.md) for installation and launch.

## New tabs inside Explore

| Tab | Question on screen | Code |
|---|---|---|
| Artifacts | Could background RNA or two-cell droplets change my conclusion? | `R/artifact_math.R`, `R/mod_artifacts.R` |
| Counts & models | Why does this gene have so many zeros? Do the same neighbors survive another representation? | `R/norm_math.R`, `R/mod_models.R` |
| Neighbors | Which cells sit closest to this cell in PC space? | `R/graph_math.R`, `R/mod_graph.R` |
| UMAP | Does the map keep each cell's graph neighbors nearby? | same |
| Clusters | Which groups does the graph support, and do they survive a change? | same |
| Cell typing | Which cells could these be, and where do the methods disagree? | `R/annotate_math.R`, `R/annotate_backends.R`, `R/mod_annotate.R`, `tools/celltypist_run.py` |
| Compare & export | (existing tab) now also writes `after_pca/` | `R/export_next.R` |

Shared pieces live in `R/ui_common.R` (clickable numbers, check box, maps, ID tables) and
`R/jobs.R` (background jobs). Browser behaviour lives in `www/explore-next.js` and
`www/explore-next.css`.

## Identity and joins

- Each cell is keyed by capture plus barcode, and each gene by its stable feature ID.
  Symbols are display labels only. For methods that need symbols, `pl_symbol_layer` keeps
  the first stable ID of a duplicated symbol and lists the rest.
- Label joins (`pl_join_labels`) reject duplicate keys. They distinguish *called*,
  *unknown* (the method declined) and *missing* (no row). Disagreement is scored only
  through an explicit, editable coarse mapping. An unmapped label is never counted as an
  error.
- Every click (map dot, table row, cross-tab cell, ID chip) sends a stable ID plus the run
  ID. A late click from an old run is ignored.

## Fits, keys and jobs

- Every fit has a key hashed from input content, settings, IDs, package versions and seed:
  graph, UMAP, partition, annotation run, representation and artifact run.
- The registry (`pl_job_registry`) reuses a result only when the key matches. A late result
  whose key is no longer current is discarded. A new source clears every result after PCA.
- Long work (graph, UMAP, Leiden grid, SingleR, CellTypist, scran, SCTransform, SoupX,
  DecontX, scDblFinder) runs in a separate R process through `callr`. Tests set
  `options(pencil.jobs.inline = TRUE)` to run the same function in a blocking child process.
- Memory guards: Pearson residuals refuse a dense allocation above the per-job limit, and
  scran refuses fewer than 2 × min.size cells. Each failure names its cause. There is no
  fallback to another method.

## Methods and the layers they use

| Method | Input layer | Library call |
|---|---|---|
| kNN | first *n* PCs of the active fit | exact search in R: self excluded by position, ties broken by input order |
| Edge weights | kNN distances | `uwot::similarity_graph`. The app rebuilds every weight from uwot's ρ and σ and stops at a difference above 10⁻⁶ |
| UMAP | the saved graph | `uwot::umap(nn_method = …)`, single-threaded and seeded. `fgraph` is checked against the pruned saved graph |
| Leiden | the saved graph, not map coordinates | `igraph::cluster_leiden(objective_function = "modularity")`, stated explicitly because igraph defaults to CPM |
| Markers | log-normalized active layer | vectorized Wilcoxon rank-sum (matches `wilcox.test` for every gene). Labelled exploratory |
| SingleR | counts → `scuttle::logNormCounts` over all genes | `SingleR::SingleR(fine.tune = TRUE, prune = TRUE)`. Keeps first (pre-fine-tune), final and pruned labels and delta.next |
| CellTypist 1.7.1 | counts → log1p(count / total × 10⁴) over all genes in its own Python | `celltypist.annotate`. Majority voting is a separate run over the carried-forward Leiden partition |
| scran | counts | `quickCluster` + `computeSumFactors`, no fallback |
| Pearson residuals | counts | analytic, θ = 100, clip √n (Lause et al. 2021) |
| SCTransform | counts | `sctransform::vst(vst.flavor = "v2")` |
| HVG | log counts | `scran::modelGeneVar` + `getTopHVGs`, compared with the active binomial-deviance ranking |
| SoupX | cells + matched empty droplets (1–99 UMIs) | `autoEstCont` on the carried-forward clusters, then `adjustCounts(roundToInt = TRUE)` |
| DecontX | cells, optional background | the `decontX` package with the same clusters as `z` |
| scDblFinder | counts by capture | `scDblFinder(samples = capture)` |

Educational approximations are labelled on screen, for example the ambient tester's
marker-based ρ and the two-barcode doublet simulator. Simulated profiles are never added to
the matrix.

## Security and privacy

- Uploads stay local. The installer receives the selected options only. The launcher can fetch missing CRAN packages. Setup and the command-line installer can also contact Bioconductor, Python package servers, R for macOS, celldex data services and the CellTypist model host. Selected public matrices come directly from 10x Genomics and NCBI GEO.
- Models are never deserialized from uploads.
  - CellTypist loads only the two named models, and only after their SHA-256 matches the
    hash pinned in `pl_references()`.
  - A custom SingleR reference must be plain-text TSV: expression plus labels, checksummed
    and displayed.
- Optional dependencies are isolated.
  - New Bioconductor packages go in a private library for this R series and CPU.
  - CellTypist runs in its own venv under the user cache, started with `python -I`.
  - The app never installs anything during navigation.
- The default export aliases every barcode, including graph edge endpoints, and withholds
  review reasons and reviewer names. The private export is an explicit choice.

## Deviations and known limits

- **Seurat label transfer is not implemented.** The two working automated methods are
  SingleR and CellTypist, alongside manual marker review.
- **UMAP coordinates** are reproducible for a given platform, uwot version and seed.
  Tests check finite outputs, IDs and graph identity, not exact coordinates.
- **Zheng evaluation (D05, D07).**
  - The data come from one donor, so whole-donor hold-out is impossible.
  - Labels are confounded with capture.
  - CellTypist's training overlap with these cells is unknown.
  - See `docs/EVALUATION-ZHENG.md`.
- **The scran 1.42 deprecation warnings** (pointing to scrapper) are expected. Results are
  unaffected in this version.
- **CellTypist model terms:** the files are served under Sanger terms, read conservatively
  as CC BY-NC-ND 4.0, so they are not bundled. celldex references are not bundled either.
  [Setup](../README.md#choose-an-installation) or `tools/setup_annotation.R` retrieves the selected assets and reuses verified copies.
