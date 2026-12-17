# SingleCell-Interactive

**Pencil Lab** is a local R and Shiny prototype for exploring how single-cell RNA sequencing decisions affect individual observations and downstream results.

Open **Pencil-Lab.Rproj** and run **app.R**. Use **run.R** to install missing core dependencies. Start with the classroom or a bundled PBMC example before loading a count matrix.

## Guided experiments

- [Compare normalization methods](docs/PHASE2C-METHODS.md) and [trace downstream changes](docs/PHASE2D-EVIDENCE.md).
- [Trace QC thresholds, PC variance and a pair of cells through UMAP](docs/QC-GRAPH-REVIEW.md).
- [Withhold one gene](docs/PHASE3A-WITHHOLDING.md), [compare panels](docs/PHASE3B-PANELS.md) or [track a nine-cell group across removal orders](docs/PHASE3C-CURVES.md).
- [Review validation against sorted cells, surface proteins and pancreatic libraries](docs/INDEPENDENT-VALIDATION.md). External downloads and optional models are separate from this repository.

This prototype supports exploratory research and teaching. A stable cluster alone cannot establish cell identity or quality. Review [what was tested locally](docs/LOCAL-RELEASE.md) before interpreting a result.

## Where to start

- **Learn: the pencil classroom.** A 25-gene × 10-bag classroom where every UMI is a
  pencil. Six lessons cover the matrix, quality control, background RNA and doublets,
  review, expression, and compare/export. Every number is calculated live from the
  matrix and the decisions in the sidebar. Change one decision and watch which answers change.
- **Explore my data.** Open a single gene-by-barcode TSV or a 10x Matrix Market folder. Run the same QC and
  normalization, click any histogram bar to list its barcodes, and backtrack a plotted point:
  `ln(1+scaled)` → scaled → `× total / target` → the exact matrix entry it came from.

- **After PCA, inside Explore:** Artifacts (optional, upstream), Counts & models, Neighbors,
  UMAP (2D and 3D), Clusters (Leiden) and **Cell typing**. Cell typing runs SingleR and
  CellTypist on the same frozen cells, next to your own marker review, then lets you keep
  reviewed labels and export them side by side. Start with
  [the walkthroughs](docs/WALKTHROUGHS.md).
- **PCA** at the top of the window is the classroom simulation. The **PCA** tab inside **Explore my data** follows the cells in the currently selected matrix.
- **About** summarizes what the app calculates and what it leaves to other tools.

## Start in RStudio

1. Clone the repository or extract the entire ZIP. Open **Pencil-Lab.Rproj** in the project folder.
2. Open **app.R** and click **Run App**. Keep the R session running while you work.
3. If a package is missing, open **run.R** and click **Source** instead. This launcher installs missing dependencies from CRAN. Internet access is only needed for installation.

From Terminal, run `Rscript run.R` in the project directory. Shiny picks an available local port. Use `Rscript run.R 3838` to specify a port without opening a browser. To stop, press Esc in RStudio or Ctrl+C in Terminal.

The app needs R ≥ 4.3. `run.R` installs any missing core packages from CRAN: `shiny`, `Matrix`,
`ggplot2`, `DT`, `jsonlite`, `digest` and `zip`, plus `callr`, `uwot`, `igraph`, `plotly` and
`irlba` for the graph, maps and clusters.

### Optional backends (one-time, needs internet once)

```
Rscript tools/setup_annotation.R --check   # report what is present; installs nothing
Rscript tools/setup_annotation.R           # install and verify
```

This installs SingleR, celldex, scran, scuttle, sctransform, SoupX, decontX and scDblFinder
into your user library. It caches MonacoImmuneData and HumanPrimaryCellAtlasData under
`tools::R_user_dir("PencilLab", "cache")` (override with `PENCIL_CACHE`). It also creates a
private Python venv for CellTypist 1.7.1 and downloads Immune_All_High/Low v2, which are
loaded only after their SHA-256 matches. To use your own Python, set
`PENCIL_CELLTYPIST_PYTHON`, and set `PENCIL_CELLTYPIST_MODELS` for a model folder. Nothing in
the app downloads during navigation. When a backend is missing, its card says why and names
the command to run. Manual marker review always works offline.

## Try the PBMC example offline

1. Choose **Explore my data → Load PBMC example**. This opens the 80-cell, 230-gene subset from SeuratObject. Keep the defaults to reproduce the [example screen](docs/PBMC-PCA.png). The example resets QC and PCA settings and clears the previous fit and reference. Export any run you want to keep before switching data.
2. Select **Run through PCA**, then **Normalize**. The starting cell `ATGCCAGAACGACT` has 5 IL7R counts among 70 counts in the supplied genes. Scaling gives 5 ÷ 70 × 10,000 ≈ 714.29. The logged value is ln(1 + 5 ÷ 70 × 10,000) ≈ 6.57268.
3. Open **PCA** inside Explore. Keep two PCs. On the right, the dashed line connects this cell's reconstruction to the original point in the standardized gene space. Its length is √(306.13866 − 14.73714) ≈ 17.07. Select **Show the math** for the calculation. Try increasing the number of PCs and watch the distance shrink.
4. Across the 80 cells, the first two PCs keep 60.2809 ÷ 230 × 100 ≈ 26.21% of total variance. The remaining 73.79% is the share left out. The 230 here is the sum of the sample variances of 230 standardized genes, each with variance 1.

The [bundled counts and their source](data/examples/README.md) are separate from the classroom data. No Seurat installation or example download is required. See [Phase 1 evidence](docs/PHASE1-EVIDENCE.md) for limits on biological interpretation.

## Opening your own data

For CancerSCEM, use **Explore my data** and select the single `.tsv` or `.tsv.gz` instead of the 10x files in step 1. The first line lists barcodes, with an optional corner field. Each remaining line starts with a unique gene ID followed by tab-separated counts. Use one capture per analysis. When filtering history is uncertain, choose Unknown. The confirmation asks about count values. Check the source before confirming. See [the validation note](docs/VALIDATION.md) for scope and limitations.

1. Go to **Explore my data**. Choose the three files from Cell Ranger's
   `filtered_feature_bc_matrix/` folder (`matrix.mtx.gz`, `features.tsv.gz`,
   `barcodes.tsv.gz`), or upload the folder as one `.zip`. Older `genes.tsv` folders
   also work.
2. Say whether the matrix is filtered. A raw (unfiltered) matrix also needs the
   called-cell barcodes from upstream.
3. Tick the box confirming the values are raw UMI counts.
4. Check the mitochondrial prefix (`MT-` for human, `mt-` for mouse). If nothing
   matches, MT metrics are shown as *unavailable*, never as 0%.

Files stay on your computer. Uploads are copied to a temporary folder that is
deleted when the session ends, and exports leave barcodes out unless you opt in.
Bad files are rejected with the field and an example of the problem. That covers
corrupt gzip, mismatched dimensions, out-of-range or repeated coordinates, and
negative, fractional or non-finite values. It also covers duplicate barcodes or
feature IDs and missing sidecar files. Antibody and other non-RNA rows are set
aside before totals are computed.

Real data uses handbook defaults: top 20 genes and a target of 10,000. The
**Load classroom MTX** button switches the settings to the
classroom's top 5 and target 60.

## Methods

| Step | What the app computes | Source |
|---|---|---|
| QC | Unscaled MAD (`mad(x, constant = 1)`). A bag is flagged if ln(1+total), ln(1+genes) or the top-k share is more than 5 MADs from the median. The MT rule needs both: ln[(M+1)/(N+1)] above 3 MADs **and** raw MT share above 8%. A value equal to a bound passes. A zero MAD triggers a review, not an exclusion. | sc-best-practices QC chapter |
| Normalization | count / cell total × target, then natural `log1p`. The target is fixed or the median retained total. | Seurat `LogNormalize`; handbook shifted log |
| Background | Soup profile = pooled counts of droplets with total strictly inside (0, 100) ÷ pooled total. Contamination = (observed − owned marker) / marker share / group total. | SoupX `estimateSoup`, `autoEstCont` (simplified) |
| Doublets | Built by hand, by adding two columns. | scDblFinder (explained, not run) |

`docs/LITERATURE.md` has the source-by-source check, including where real tools
differ from the classroom:

- scDblFinder **adds** counts to build a doublet, it doesn't average them.
- scuttle uses log2 with mean-centered size factors.
- SoupX corrects every cell, not just Amy.
- Seurat's "scaling" means `ScaleData` z-scores.

After PCA, the app runs real packages. See [implementation notes](docs/IMPLEMENTATION.md) for
the exact layer and call for each method, and [sources](docs/SOURCES.md) for citations and
versions.

**Not in this release:** integration, trajectories, differential expression and
perturbation modeling. Never feed the displayed log values into a count model.

## Tests

Run from this folder. The smoke and Learn checks use the app dependencies. The Seurat check also requires Seurat, SeuratObject and data.table. The original optional test suites require testthat and shinytest2 with a compatible Chrome browser.

```
Rscript tests/phase-pbmc.R
Rscript tests/smoke.R
Rscript tests/learn-regression.R
Rscript tests/validate-seurat.R /path/to/counts.tsv
```

For the full MCC integration check, pass the uncompressed MCC-001-06-1A TSV to `tests/smoke.R` as its first argument. Other matrices can use the general validation script. The numerical acceptance suite and optional tests follow.

```
Rscript check.R              # page 34 acceptance checks (41) against tests/expected/
Rscript tests/testthat.R     # unit + edge-case tests (8 files)
Rscript tests/e2e/test-app.R # drives the real app in headless Edge/Chrome (29 checks)
```

Tests for the tabs after PCA (results in [docs/TEST-REPORT.md](docs/TEST-REPORT.md)):

```
Rscript --vanilla tests/acceptance/check-inputs.R   # supplied acceptance fixtures
Rscript --vanilla tests/graph-math.R      # C02–C06: kNN, uwot weights, UMAP, Leiden, markers
Rscript --vanilla tests/models.R          # B01–B05: count models, scran, Pearson, SCT, HVG
Rscript --vanilla tests/annotate.R        # D01–D03, D06: joins, compatibility, review/undo
Rscript --vanilla tests/evaluate.R        # D05, D07 arithmetic
Rscript --vanilla tests/artifacts.R       # E01, E03, E04 + SoupX, DecontX, scDblFinder runs
Rscript --vanilla tests/explore-next.R    # server path PBMC 1k → cell typing → export (E06)
Rscript tests/e2e/test-next.R             # real browser clicks through the new tabs (20 checks)
Rscript tools/evaluate_zheng.R zheng8.rds # optional: FACS-sorted labels (data not shipped)
```

Optional backends that are not installed are reported as SKIP with a reason. They are never
silently replaced.

`check.R` and the unit tests compare the R code with `tests/expected/`. Those
values were computed independently in Python (`tools/make_expected.py`). The app
never loads them. `tests/fixtures/` holds one valid MEX folder and 13 others: some
with a single deliberate defect, plus edge cases such as a mixed panel and a zero
column. See `tests/fixtures/README.md`. To regenerate data and fixtures:

```
python -I tools/make_classroom.py && python -I tools/make_fixtures.py && python -I tools/make_expected.py
```

## Layout

```
app.R, run.R            UI wiring and launcher (no math here)
R/import.R              10x MEX / CSV reader and validation
R/qc.R                  metrics, MAD limits, flags
R/review.R              membership decisions and overrides
R/background.R          soup profile and contamination estimate
R/normalize.R           branches, targets, scaling, log1p, gene trace
R/bins.R, R/compare.R   histogram membership; run comparison
R/pipeline.R            one run = one set of decisions; export
R/mod_learn.R           Learn tab
R/mod_explore.R         Explore tab
R/ui_helpers.R          pencils, number cards, backtrace, QC explanation
R/graph_math.R, R/mod_graph.R          neighbors, UMAP, Leiden, markers
R/annotate_*.R, R/mod_annotate.R       cell typing, review, coarse mapping
R/norm_math.R, R/mod_models.R          count models and representation comparison
R/artifact_math.R, R/mod_artifacts.R   ambient RNA and doublets
R/jobs.R, R/ui_common.R, R/export_next.R
tools/setup_annotation.R, tools/celltypist_run.py, tools/make_pbmc1k.R, tools/evaluate_zheng.R
data/classroom/         the classroom (CSV + MEX) and background examples
data/examples/pbmc1k_v3 10x pbmc_1k_v3 called cells + its empty droplets (CC BY 4.0)
docs/API.md             function contract; docs/LITERATURE.md source check
```
