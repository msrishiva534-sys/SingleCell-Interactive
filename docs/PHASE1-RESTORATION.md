# Can I undo a cell exclusion or a background correction?

Local review on 16 December 2026, starting at `421836b`. The [graph and mathematics review](GRAPH-REVIEW.md) compares the Bioconductor and GenomicsClass references with the code and lists additional empirical benchmarks.

## What changed

The original restore control cleared the child label. The exclusion had already changed manual decisions, or the correction had replaced the in-memory source. Clearing the label could reverse neither change. The original public input files remained intact. The first regression test on the old implementation failed 15 checks. The exclusion went from 80 retained cells to 79 and stayed at 79. The corrected GP9 count stayed at 2 instead of returning to 3.

The core change is to choose the analysis layer independently of the imported data. The following lines are from `run()` in [R/mod_explore.R](../R/mod_explore.R).

```r
if (!is.null(returning())) return(returning()$run)
s <- settings()
r <- if (is.null(branch())) qc_base() else branch()$run
```

1. [The artifact preview](../R/mod_artifacts.R) checks the parent, method and relevant inputs again at adoption. The ambient methods also depend on the partition and background. Changing them makes the preview ineligible. A second adoption requires a return to the parent.
2. [`pl_artifact_run`](../R/artifact_math.R) validates the proposed result before any state changes. An exclusion changes the child’s retained IDs and decisions, including an explicitly conflicting keep. A correction changes only the working sparse layer and its totals. A reordered matrix, negative or fractional entries, and zero-depth corrected cells are rejected. A removed cell has no normalized value. A retained cell can have a measured zero.
3. [Explore](../R/mod_explore.R) saves the parent run, selection, focus, [locked reference and controls](../R/phase_controller.R) and [manual reviews](../R/mod_annotate.R). On either transition it cancels jobs, clears derived results and resets export permission. The source identity survives. A different upload forgets the checkpoint. A session restart ends this in-memory history.
4. `ctx$return_parent` keeps the original layer active while the browser restores QC, normalization, PCA, barcode and gene controls. It blocks a new fit and export during that interval. The browser test caught a stale child barcode even after the counts had been restored. The server now waits for both selection inputs as well as the numerical controls. Run PCA and computed predictions again after returning.
5. [Snapshot keys and export metadata](../R/phase_run.R) include layer provenance. A child ZIP has no standalone replay recipe because it cannot reconstruct the omitted artifact result. [The exported label table](../R/export_next.R) must belong to the same capture and ordered cohort.

### Trace one real observation through a simulated change

At `ATCATCTGACACCA` in the 230-gene PBMC example, GP9 was measured 3 times in 168 counts. The simulated correction removes one count. [`pl_measure`](../R/phase_evidence.R) uses the gene count and total **from the same layer**.

| Step | Gene count / total | Scaled to 10,000 | Natural log of 1 + scaled |
|---|---:|---:|---:|
| Original | 3 / 168 | 178.5714 | 5.190573 |
| Simulated correction | 2 / 167 | 119.7605 | 4.793809 |
| Returned parent | 3 / 168 | 178.5714 | 5.190573 |

The fractions illustrate denominator changes. This example supplies no evidence that one GP9 molecule really was ambient RNA. Corrected entries remain estimates even if their value matches an original observation. The model panel also explains that matching expected zeros alone cannot establish their biological cause.

## Why rotation was unreliable

[The browser binding](../www/explore-next.js) repeatedly reported WebGL capability as a fresh event. This invalidated both plots on each render. A separate issue arose when Plotly reported a point click before a drag finished. The binding now reports capability once per input, releases the temporary probe, and waits for release before accepting a click. Movement over four CSS pixels counts as a drag.

[The map controls](../R/mod_graph.R) stay mounted while new results arrive. [The Plotly layout](../R/ui_common.R) keys each view to its coordinate fit and dimension. It keeps the toolbar above the legend and specifies camera position, center and up vector. In testing, tracking position alone missed a tilt reset after changing the neighbor rings. The regression compares all camera fields. A new coordinate fit can reset the view.

## Test evidence

R 4.6.1 on Apple silicon, Shiny 1.14.0, Matrix 1.7.6, Plotly 4.12.1, Seurat 5.5.1, uwot 0.2.4 and igraph 2.3.3. The tests used public examples and synthetic fixtures. No researcher uploads were used.

| Test | Observed result | What the result establishes |
|---|---|---|
| [Server transitions](../tests/parent-restore.R) | 39 checks passed | Exact sparse layers, membership, review history, locked reference, stale jobs, invalid adoption, changed input files, repeated return and delayed inputs. Two worker results were simulated. |
| [Browser restoration](../tests/e2e/test-parent-restore.R) | 28 checks passed | Chrome exercised both adoption controls and both returns using the same test workers. It checked the selected barcode, gene arithmetic, export consent, review undo and refit state. |
| [Camera interaction](../tests/e2e/test-map-interaction.R) | 12 checks on the small PBMC example and 13 on PBMC 1k | With real pointer drags in headless Chrome, both cameras moved independently. The earlier 80-cell probe had 106 WebGL events and 110 renders. The final drag windows had zero of either, no selection changes, and identical coordinates and neighbor overlap. An intentional click selected one cell in PBMC 1k. The test uses software WebGL at 1366 × 820. Safari, touch and physical GPU drivers remain unverified. |
| Original browser suites | 29 and 24 checks passed | The unchanged post-PCA browser suite initially failed at SingleR when the backend was missing. It passed with the full local environment. |
| Existing R checks | 41/41 in `check.R`, original automated test scripts completed successfully including testthat, real artifact packages, comparisons and annotation | The original Learn script skipped 46 output reads with zero candidates and 15 with zero retained. The strengthened regression now checks the exact blocked output IDs and validation messages for all 61. These were not counted as successful renders. No live backend was skipped in the final run. |
| [Seurat comparison](../tests/acceptance/pbmc-seurat.R) | 35,684,432 entries per target, maximum absolute log difference 8.882 × 10⁻¹⁶ for both 10,000 and median 7,069 | The test appended stable IDs to every symbol to preserve 24 repeated symbol entries. All 33,538 genes and 1,222 barcodes entered import. The 1,064 retained cells agreed numerically at matched settings. Agreement does not validate the cutoffs. |
| [Cell typing](../tests/explore-next.R) | SingleR 2.14.2 produced 8 labels and pruned 21 assignments. CellTypist 1.7.1 matched 5,966 of 6,639 model genes and returned 23 labels. Majority voting changed 192 assignments. | Monaco main and Immune_All_Low differ in label granularity. These are observed outputs and sensitivity checks. No independent cell-type truth was supplied. |
| [Pancreas check](../tests/acceptance/baron.R) | Six libraries from [Baron et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5228327/), [GSE84133](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133) | The test adapter preserves feature order and pairs each barcode with its library. QC retained 1,935/1,937 human and 822/822 mouse cells. Bare barcodes repeated 32 and 4 times, respectively. No MT prefix matched, so MT stayed unavailable. Both excluded human cells were labelled acinar and high in total counts. Their doublet status is unknown. Child changes here were simulated. This test bypasses the upload interface. |

### Real artifact workers on the 1,064 post-QC PBMC cells

[The live server regression](../tests/acceptance/live-restore.R) invokes each real worker, adopts its actual result through the Shiny input, compares its returned cells and sparse counts with the working layer and reads `analysis.json` from the download. All three restored the exact parent and removed child provenance from the parent download.

| Method | Cells after adoption | Total UMI change in the working matrix |
|---|---:|---:|
| scDblFinder 1.26.9 | 1,026 | −462,522 over 38 removed cells |
| DecontX 1.10.0 with background | 1,064 | −261,373 |
| SoupX 1.6.2 with background | 1,064 | −86,172 and −86,108 in two runs |

The original `tests/artifacts.R` scores 1,222 called cells before app QC and produced 37 doublet calls. The live restoration test starts with a different cohort. The numbers cannot be compared as accuracy rates. [SoupX integer rounding](https://rdrr.io/cran/SoupX/src/R/adjustCounts.R) adds a Bernoulli draw with probability equal to the fractional remainder. The current wrapper does not fix the rounding seed. Each adoption matches its own preview, and the count fingerprint distinguishes results. Exact repeatability across independent SoupX runs remains open.

The R checks emitted upstream deprecation warnings, including sparse matrix construction and scran and scuttle functions. The small browser run also logged a connection warning at shutdown after its assertions. The NGS Analysis post-count QC preflight found Scanpy 1.10.3. The plugin informed the QC and evidence checks. SingleCell Interactive ran its own analysis code.

## Reproducing the checks

From the application root with the dependencies, references and Chrome available, run each command in a clean R process. The setup check reports missing packages and downloads nothing. Use the original GEO archive for Baron. Its SHA-256 is pinned in the test.

```sh
Rscript --vanilla tools/setup_annotation.R --check
Rscript --vanilla check.R
Rscript --vanilla tests/parent-restore.R
Rscript --vanilla tests/acceptance/live-restore.R
Rscript --vanilla tests/acceptance/pbmc-seurat.R
Rscript --vanilla tests/acceptance/baron.R /path/to/GSE84133_RAW.tar
Rscript --vanilla tests/e2e/test-parent-restore.R
Rscript --vanilla tests/e2e/test-map-interaction.R
Rscript --vanilla tests/e2e/test-map-interaction.R --pbmc1k
```

Other checks run from the root include `tests/acceptance/check-inputs.R`, `tests/testthat.R`, `tests/smoke.R`, `tests/learn-regression.R`, `tests/pca.R`, all seven `tests/phase-*.R` scripts, `tests/graph-math.R`, `tests/annotate.R`, `tests/evaluate.R`, `tests/models.R`, `tests/artifacts.R` and `tests/explore-next.R`. The synthetic validation used `tests/make-validation-fixture.R` followed by `tests/validate-seurat.R` on its TSV. Run the original `tests/e2e/test-app.R`, `tests/e2e/test-next.R` and `tools/package.R` only in a disposable copy because they replace screenshots or an archive.

The roadmap still includes comparison settings and stale previews outside artifact adoption, source-specific scientific benchmarks, richer QC and PCA plots, and the gene-withholding experiment. This phase made no changes to the classroom lesson, QC thresholds, PCA, graph weights, UMAP algorithm or cluster assignments.
