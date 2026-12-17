# Test report

**Run:** 2026-12-16. Windows 11 Enterprise 10.0.26200, R 4.6.2 (2026-10-29 ucrt), headless Microsoft Edge 159.0.4402.55.
All commands run from the project root. **21 suites: 21 passed, 0 failed, 0 skipped.**
Every optional backend was installed for this run. On a machine without them, the
affected checks print `SKIP` with the reason. They never use a substitute method.

## Baseline (Phase 1) regressions: unchanged behaviour

| Command | Result | Time |
|---|---|---:|
| `Rscript check.R` | PASS, 41 checks passed, 0 failed | 5 s |
| `Rscript tests/smoke.R` | PASS (classroom and MTX trace, compressed TSV, ZIP export without barcodes) | 49 s |
| `Rscript tests/learn-regression.R` | PASS, all Learn regressions | 100 s |
| `Rscript tests/pca.R` | PASS | 4 s |
| `Rscript tests/phase-math.R` | PASS | 6 s |
| `Rscript tests/phase-layers.R` | PASS | 13 s |
| `Rscript tests/phase-two.R` | PASS | 6 s |
| `Rscript tests/phase-pca.R` | PASS | 13 s |
| `Rscript tests/phase-biology.R` | PASS (B06 holdout: 49 / 55, 34 persist, 21 replacements) | 12 s |
| `Rscript tests/phase-pbmc.R` | PASS (A01) | 39 s |
| `Rscript tests/phase-session.R` | PASS (A05: cancel, stale jobs, recovery, session isolation) | 126 s |
| `Rscript tests/testthat.R` | PASS, 8 files, 0 failures | 38 s |
| `Rscript tests/e2e/test-app.R` | PASS, 29 / 29 browser checks | 116 s |

## New work

| Command | Acceptance rows | Result | Time |
|---|---|---|---:|
| `Rscript --vanilla tests/acceptance/check-inputs.R` | supplied fixtures | PASS, 5 | 4 s |
| `Rscript --vanilla tests/graph-math.R` | C02–C06 | PASS, 7 | 16 s |
| `Rscript --vanilla tests/annotate.R` | D01–D03, D06, coarse map | PASS, 5 | 4 s |
| `Rscript --vanilla tests/evaluate.R` | D05, D07 arithmetic | PASS, 2 | 5 s |
| `Rscript --vanilla tests/models.R` | B01–B05 + representation runs | PASS, 9 | 122 s |
| `Rscript --vanilla tests/artifacts.R` | E01, E03, E04 + SoupX, DecontX, scDblFinder | PASS, 8 | 93 s |
| `Rscript --vanilla tests/explore-next.R` | server path A → B, D04, D06, E06, C05 fallback | PASS, 9 | 249 s |
| `Rscript tests/e2e/test-next.R` | real browser clicks | PASS, 24 / 24 | 220 s |
| `Rscript --vanilla tools/package.R` | E07 clean extraction | PASS: 191 files, 14.2 MB; extracted copy serves Learn, Explore and PBMC 1k | 30 s |
| `tests/explore-next.R` + `check.R` inside a fresh extraction, proxy set to a dead port | offline | PASS, 9 / 9 and 41 / 41 | 260 s |
| `Rscript tools/evaluate_zheng.R <zheng8.rds>` | D05, D07 on sorted labels | completed, see [EVALUATION-ZHENG.md](EVALUATION-ZHENG.md) | 186 s |

### What the browser test clicks (`tests/e2e/test-next.R`, 1366 × 820)

1. Learn opens first.
2. Load PBMC 1k: 33,538 genes × 1,222 barcodes.
3. Run through PCA.
4. Build graph, maps and clusters (background job).
5. Click a neighbor row: the pair math shows the squared gaps and a + b − ab.
6. UMAP finishes, and the overlap is reported for the selected cell.
7. Focus a derived number and press **Enter**: its math panel opens.
8. No table covers a map.
9. Click a map point: the selected barcode changes everywhere.
10. 3D renders, and plotly exports the drawn WebGL scene (`screens-next/umap-3d-scene.png`).
11. Leiden partition is carried forward, and the resolution grid runs. Markers are marked exploratory.
12. The SingleR reference card shows "Cannot predict" before Run.
13. SingleR runs, then CellTypist runs.
14. The agreement summary appears.
15. Click a cross-tab count: the cell table filters.
16. No table covers a map in Cell typing.
17. No errors in the Shiny logs.

Screenshots are in `tests/e2e/screens-next/`. Headless page screenshots show 3D WebGL panes as
blank, which is a capture limitation. The exported scene image shows the actual drawing.

### Key numbers on PBMC 1k (reproduced by `tests/explore-next.R`)

- QC: 1,064 of 1,222 cells retained. PCA uses 2,000 genes and 30 PCs.
- Graph: 15,960 links (k = 15). UMAP neighbor overlap is 38.1% in 2D and 42.2% in 3D.
  Leiden finds 11 groups.
- SingleR Monaco main: 8 labels, 21 cells pruned to Unknown, 29,054 genes matched.
- CellTypist Immune_All_Low: 23 labels, 5,966 of 6,639 model genes matched. Majority voting
  changes 192 cells.
- Coarse agreement: 1,028 of the 1,043 cells called by both methods.
- Representation comparison, share of baseline links kept:

  | Change | Links kept |
  |---|---:|
  | Median target | 92.4% |
  | scran | 68.4% |
  | Pearson residuals | 46.7% |
  | modelGeneVar HVGs | 41.2% |
  | SCTransform v2 | 34.3% |

- Artifacts:
  - SoupX ρ = 0.0100.
  - DecontX median contamination is 2.0% in the test (k-means groups) and about 2.5% in the
    app (Leiden groups).
  - scDblFinder calls 27 doublets in the test and 25 in the app, out of 1,222. The two runs use
    different seeds and contexts.

## Versions

| Component | Version | Component | Version |
|---|---|---|---|
| shiny | 1.16.0 | SingleR | 2.16.0 |
| Matrix | 1.7.6 | celldex | 1.24.0 (refs 2024-02-26) |
| ggplot2 | 4.0.5 | scuttle | 1.24.0 |
| DT | 0.34.0 | scran | 1.42.0 |
| plotly | 4.12.1 | SingleCellExperiment | 1.36.0 |
| uwot | 0.2.5 | sctransform | 0.4.3 |
| igraph | 2.3.4 | glmGamPoi | 1.26.0 |
| callr | 3.8.0 | SoupX | 1.6.2 |
| irlba | 2.4.1 | decontX | 1.12.1 |
| jsonlite / digest / zip | 2.0.0 / 0.6.39 / 3.0.2 | scDblFinder | 1.28.1 |
| shinytest2 / chromote / testthat | 0.6.0 / 0.6.0 / 3.3.2 | DuoClustering2018 | 1.31.0 |
| Python (CellTypist venv) | 3.14.7 | celltypist / scanpy | 1.7.1 / 1.13.1 |
| numpy / anndata | 2.5.5 / 0.14.0 | CellTypist models | Immune_All_High/Low v2, SHA-256 verified |

## Acceptance checklist coverage

- **A01–A05:** baseline suites above (unchanged code paths still pass).
- **B01–B05:** `tests/models.R`. **B06:** `tests/phase-biology.R`.
- **C01:** `tests/phase-pca.R`, `tests/pca.R`. **C02–C06:** `tests/graph-math.R`, plus the
  browser and server paths.
- **D01–D03, D06:** `tests/annotate.R` and `tests/explore-next.R`.
- **D04:** `tests/explore-next.R`. It runs SingleR and CellTypist through the same functions
  the app uses, and runs majority voting separately.
- **D05, D07:** `tests/evaluate.R` and `tools/evaluate_zheng.R`.
- **E01, E03, E04:** `tests/artifacts.R`. **E02:** artifact package runs plus the refusal of
  cell-only SoupX input.
- **E06:** `tests/explore-next.R` checks the export.
- **E07:** browser checks for laptop viewport, keyboard Enter and no overlap, plus the clean
  extraction start.

## Not verified

- **D04 direct package comparison.** The SingleR and CellTypist outputs were not separately
  diffed against hand-written direct package calls in a test. The app wraps those calls
  (shown on screen) with no post-processing beyond the join.
- **D07 donor hold-out.** It was impossible with the available data (Zheng 8 is one donor).
  Labels are confounded with capture.
- **Seurat label transfer.** Not implemented.
- **Platforms and input.** Touch input, macOS and Linux were not run. A browser with WebGL
  actually turned off was not tried; the server-side 2D fallback is tested.
- **First-time setup.** `tools/setup_annotation.R` was run on this machine incrementally while
  building, not as one clean first-time run on a fresh machine.
- **Large data.** Real uploads larger than PBMC 1k were not tested for the new tabs. Memory
  guards are in place for Pearson residuals and job workspaces.
