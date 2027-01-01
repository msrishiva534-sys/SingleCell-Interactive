# How we checked SingleCell Interactive

If a method changes the cells in a group, how would we know whether the difference was real or a mistake in the code? Start with a case where the answer should stay the same. Then change just one decision.

## Recheck the v0.5.0 Normalization Advisor

The [Advisor walkthrough](NORMALIZATION-ADVISOR.md) separates the live workflow from the saved benchmark. The browser test checks the raw profile, linked stencils, visibility of advanced controls, explicit preview and rollback, gene inclusion, and score reveal. The surface and sensitivity tests opt in to the advanced tools. The upload math test writes three new synthetic count files, checks unequal block sizes and compares every displayed block with direct calculations. The teaching navigation test visits all 16 Explore steps, the separate scTerrain explanation, six classroom steps and both PCA lessons.

The preview-stencil test opens a temporary app with the bundled blood dataset. It manually chooses scran, SCTransform v2 and fixed Freeman–Tukey, inspects the unadopted values and compares all raw and transformed blocks with the subsequent named fit. It checks stale drafts, the research archive, the existing method selector, actual units and a feature-only comparison. The R checks also reconstruct individual saved entries on a smaller display sample, including full-library Pearson denominators, and guard a running map against repeat clicks.

Run these checks from the project root with the pinned setup and test libraries available. The browser test requires local Chrome. The drawing test uses Node.js with its standard library.

```sh
Rscript --vanilla tests/normalization-advisor.R
Rscript --vanilla tests/normalization-advisor-session.R
Rscript --vanilla tests/e2e/test-normalization-advisor.R
Rscript --vanilla tests/e2e/test-normalization-upload-math.R
Rscript --vanilla tests/e2e/test-normalization-preview-stencils.R
Rscript --vanilla tests/e2e/test-step-motivation.R
Rscript --vanilla tests/normalization-guide.R
Rscript --vanilla tests/normalization-evidence.R
Rscript --vanilla tests/normalization-freeman-tukey.R
Rscript --vanilla tests/normalization-large-mex.R
Rscript --vanilla tests/normalization-landscape.R
Rscript --vanilla tests/normalization-landscape-fit.R
Rscript --vanilla tests/scterrain.R
Rscript --vanilla tests/normalization-landscape-session.R
node tests/normalization-landscape-renderer.js
Rscript --vanilla tests/e2e/test-landscape.R
Rscript --vanilla tests/e2e/test-normalization-guide.R
```

[The comparison guide](SCTERRAIN-GUIDE.md) has numerical and browser checks. The first verifies the association against direct linear fits and tests excluded genes, invalid tables and choice rules. The browser follows a suggestion to the gold block, downloads the template, uploads shuffled artificial measurements, runs a real SCTransform v2 fit, then checks that changing inputs clears the result. The artificial column only tests the controls.

[Read one real example](NORMALIZATION-LANDSCAPE.md). The checks compare fixed formulas, finite sampling, active fitted layers, held-cell predictions, conservation, movement at individual positions, allocation to observed zeros and all four display orders. They exercise cancellation, invalid inputs, layer toggles, the relation between a contour and its 3D surface, and whether the same selection survives a view change. The renderer checks the same shape at four widths and seven separation settings. The browser changes the spacing control by sending a range input event. It verifies that the plot changes height while the count difference and selected position stay fixed. Correct calculations alone cannot establish biological accuracy.

### What does a large import preserve?

The reader expects Matrix Market coordinate files marked `integer general` or `real general` with whole counts. The [Matrix Market specification](https://math.nist.gov/MatrixMarket/formats.html) permits symmetric files to store a single triangle. Reading one as general can change a column total from seven to four. The test checks rejection of these unsupported headers.

A compressed test file has 1,000,000 entries, one antibody row and three empty barcode columns. The test checks every position, including stored zeros, before selecting the 999 RNA rows. It verifies that splitting a column across batches or changing the input order gives identical counts. It also checks rejected duplicate coordinates, truncated files, invalid dimensions, negative values and fractional counts.

For a MEX file with at least one million entries, the reader checks 250,000 entries at a time. When the file lists each barcode in turn with increasing feature rows, it can store one offset per barcode. Otherwise it reads the file again with the general reader, which can require more memory. QC counts the entries in a column as detected genes only when all stored counts are strictly positive. Explicit zeros trigger the direct positive-count check.

The upload request limit is 2 GiB. A compressed file can occupy much more memory after loading. An unfiltered barcode file includes empty droplets. Supply the matching called barcodes before interpreting the retained cells. The preview reports how many of those cells it uses. A successful import does not establish that the sampled view represents every population.

## What kind of evidence do I need?

| Question | What we checked | What that can tell you |
|---|---|---|
| Did we calculate the value correctly? | Rebuilt the class exercise independently and compared raw rows, totals and calculated values. Tested zeros, ties, missing labels and very large counts. | Arithmetic and how the app handles edge cases. |
| Did the app do what I selected? | Opened the example and an uploaded 10x ZIP, changed methods, restored the first run and checked cell IDs, neighbors and exports. | Whether the controls and the saved results agree. |
| Would the same result hold under different assumptions? | Repeated a blood cell analysis, changed the normalization and compared each cell’s neighbors. | Which cells depend on this choice. |
| Does another measurement support the grouping? | Compared RNA patterns with [sorting labels and antibody measurements](INDEPENDENT-VALIDATION.md) withheld from the fit. | Agreement in those samples. A new sample needs its own checks. |
| Did the analysis handle independent donors correctly? | Checked artificial paired data and [real pancreatic cells with simulated conditions](RESEARCH-DE.md#evidence-and-limits). | Whether sample counts and model inputs were correct. The simulated comparison cannot establish a treatment effect. |

## Real-data checks you can repeat

We use a few specific observations to challenge the implementation. The numbers below come from our runs. The studies provide the biological context. None establishes a universal cutoff.

### Would a 5% cutoff change which heart cells we see?

[Goodyer and colleagues](https://pubmed.ncbi.nlm.nih.gov/31284824/) measured cells in the region of the mouse heart that starts each heartbeat. [Galow and colleagues](https://pubmed.ncbi.nlm.nih.gov/34427691/) found that a common quality filter could remove many cells of interest. We asked a narrower question in the [original 6,342-cell sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3885058). Which cells would disappear if we used that filter alone?

We counted a gene as detected when its original count was at least one. For each cell, we added the counts for the 13 mitochondrial genes in this matrix and divided by all counts in that cell. We compared the actual cell IDs with those selected by the app. Cells exactly at the limit stayed in.

| Genes detected | Starting cells | Lost above 5% | Lost above 10% |
|---|---:|---:|---:|
| Both Tnnt2 and Hcn4 | 149 | 128 (86%) | 86 (58%) |
| Tnnt2 only | 4,949 | 3,215 (65%) | 1,772 (36%) |
| Hcn4 only | 10 | 2 (20%) | 0 |
| Neither | 1,234 | 183 (15%) | 34 (3%) |

Changing the limit changes which cells remain available to study. Two RNA markers can’t establish that a particular cell is a healthy pacemaker cell. We used these groups to see how much a filter could change the sample. Neither percentage is a recommended cutoff.

### Can we recognize cells copying DNA from their RNA?

In [Buettner et al.](https://pubmed.ncbi.nlm.nih.gov/25599176/), researchers sorted mouse stem cells by the amount of DNA in each cell before measuring RNA. Those measurements gave us a separate way to check the app. We kept the labels hidden until we had calculated each RNA percentage.

The [deposited files](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-2805) contain 96 wells per group. We used all 288, including low-count wells. A well is one measurement site. We did not assume every well contained a single healthy cell. The study reports read counts. We summed reads assigned to mouse genes, leaving out added RNA standards and summary rows. The app correctly refused to treat the reads as individually counted molecules.

| What share of reads went to these genes? | Before copying (G1) | Copying DNA (S) | Preparing to divide or dividing (G2/M) |
|---|---:|---:|---:|
| Eight genes involved in copying DNA | 0.330% | 0.316% | 0.312% |
| Eight genes associated with division | 0.254% | 0.317% | 0.648% |

Each number is the middle percentage across wells in that group. **Our first prediction failed.** The DNA-copying genes took up a slightly smaller share during copying than before it. In fact, 57 of 96 earlier wells were above the middle value for the copying group. The division genes showed a clearer pattern. Only 2 of 96 earlier wells exceeded the middle value for the division group. We kept both findings and both gene lists.

The sorting groups were processed separately. Differences in which cells were captured or how the samples were handled could affect the results. A correct sum can still be a poor way to tell which stage one cell has reached. Use **Highlight matches** to investigate before excluding a group.

### Other questions we tested

- **Gene detection.** In the [PBMC example](RESEARCH-DE.md#when-i-detect-one-gene-which-others-tend-to-appear), we compare CD3D with CD3E because both encode parts of the same protein complex. A separate check uses the less uniform detection of NKG7 and GNLY to test cells that fall between zero and a stricter cutoff. We count the original entries to check membership and denominators. It cannot establish true cell identity.
- **Tissue processing.** [Adam and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC5665481/) compared kidney dissociation conditions. In two [GSE94333 matrices](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94333), we detected Fos in 0.38% of 9,856 cold-preparation columns and 75.35% of 11,913 warm 30-minute columns. A 1% stress-panel rule flagged zero and 1,354 respectively. That cutoff is a test input. The comparison checks the gene set, count sums and sensitivity to processing. It does not identify dead cells.
- **Batch adjustment.** We took the first 40 alpha and 40 beta cells in each of four [Baron pancreatic donor files](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133). With 30 PCs, 15 neighbors and seed 42, links across donors increased from 12.3% to 58.8% after Harmony. Links within the same published type changed from 98.3% to 99.1%. This is a check against two broad RNA labels. It cannot show whether subtler differences between donors survived. A separate simulation imposes a known batch shift. We compare every neighbor with a direct Harmony calculation and recompute the distances.
- **Treatment response.** In [Kang et al.](https://doi.org/10.1038/nbt.4042), donors contributed both stimulated and control cells. We checked the sums for all 5,697 selected CD14 monocytes against the original matrix. ISG15, IFIT1 and MX1 increased in all eight donors. Both methods recovered that direction. As a separate artificial test we swapped the treatment labels for four donors. None of the three met the 5% adjusted threshold with edgeR after the swap. Those genes are positive controls, so this exercise cannot estimate a discovery rate for an unfamiliar dataset.

### Files for repeating these checks

Use the original compressed files where provided. Each script checks that it received the same files we used. These data are optional. You can run the app without downloading them.

- [Mouse heart](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3885nnn/GSM3885058/suppl/) · the three GSM3885058 files together.
- [Mouse stem cells](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-2805) · G1, S and G2M single-cell count tables and the sample sheet `E-MTAB-2805.sdrf.txt`. The sample sheet lists each well twice because sequencing read each fragment from both ends. We match each well once.
- [Mouse kidney](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94333) · the original GSM2473317 and GSM2473319 DGE text archives.
- [Treatment response](https://zenodo.org/records/10069528) · the file named `kang_counts_25k.RDS`.
- [Pancreas](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133) · use the GSE84133 archive from Setup if you already have it.

```sh
Rscript --vanilla tests/public-heart.R /path/to/heart-directory
Rscript --vanilla tests/public-cycle.R /path/to/stem-cell-directory
Rscript --vanilla tests/public-kidney.R /path/to/kidney-directory
Rscript --vanilla tests/public-kang.R /path/to/kang_counts_25k.RDS
Rscript --vanilla tests/public-harmony.R /path/to/GSE84133_RAW.tar
```

## What did the package versions change?

We used R 4.6.1 with two lists of exact package versions, one for the Mac app and one from the earlier R project. For each list we ran **85 regression cases**, **22 research scripts** with 227 checks and **two more browser walkthroughs** with 26 checks. The software checks cover calculations, saved results and controls. The biological predictions above are separate. A browser check can confirm that an explanation appeared. It cannot tell us whether a reader understood it.

In the 1,222-cell blood capture before filtering, scDblFinder flagged 33 possible doublets with the Mac packages and 37 with the older set. Only 24 barcodes appeared in both lists. **22 cells changed status** even though the totals differed by just four. Both runs used seed 42. Other packages changed too, and the sample has no independent doublet labels. We can’t say which particular code change caused the difference or which list is more accurate.

| Method | Mac packages | Earlier source packages |
|---|---:|---:|
| scDblFinder | 1.28.1 | 1.26.9 |
| edgeR | 5.0.0 | 4.10.7 |
| DESeq2 | 1.54.2 | 1.52.0 |
| Harmony | 2.0.5 | 2.0.5 |
| MAST | 1.40.0 | 1.38.0 |

In the pancreatic example, comparing each method **with itself** across versions gave the same tested gene IDs and the same decisions at a 5% adjusted threshold. The largest absolute difference in estimated log₂ fold change was below 0.00000008 for edgeR and below 0.00000000000001 for DESeq2. The two methods themselves tested different sets of genes.

When you repeat your own analysis, keep the original counts, settings and version information. Check the barcodes in `doublet_calls.csv` before deciding whether to exclude cells. A stable group name can hide a change in membership.

## Which calculations belong to the classroom?

In **Learn**, bags stand for cells and pencils stand for counts. The small example lets you inspect every step. Each real analysis in **Explore my data** starts from your chosen matrix.

- **Quality control.** A median is the middle value. The median absolute deviation (MAD) measures the typical distance from that middle value. The classroom uses unscaled MAD. A value right on the limit passes. If the MAD is zero, the app asks for review. [Inspect the exact limits](QC-GRAPH-REVIEW.md).
- **Normalization.** The app divides by the cell total, multiplies by a common target and takes the natural log of one plus that result. You can also choose [Freeman–Tukey](PHASE2C-METHODS.md#try-the-freeman-tukey-square-root) on the same scaled counts.
- **Background RNA.** In the classroom we estimate the RNA mixture from droplets with 1 to 99 counts. Compare the marker counts you can’t explain with how often the marker occurs in that mixture. The [source comparison](LITERATURE.md) explains why this exercise is simpler than fitting SoupX.
- **Doublets.** The exercise adds two columns to show what two cells in one droplet could look like. In Explore the optional scDblFinder model predicts possible doublets. The counts alone cannot confirm them.

[Methods and references](SOURCES.md) · [Earlier acceptance results](TEST-REPORT.md) · [Local release procedure](LOCAL-RELEASE.md)

## How to repeat the checks

Run these commands from the project root using the package set you’re checking. Install the optional methods required by the tests. A skipped check is still untested. For the last two setup commands, select and verify the three public archives first. If you use a custom download location, point the test to a runtime with those files under `data/`.

```sh
# Use the project's installed packages, including private libraries in paths containing spaces.
export R_LIBS="$(Rscript --vanilla -e 'source("R/setup_plan.R"); pl_setup_environment(); cat(paste(.libPaths(), collapse=.Platform$path.sep))')"
runtime="$(Rscript --vanilla -e 'source("R/setup_plan.R"); cat(pl_setup_root())')"
Rscript --vanilla tests/setup-versions.R
Rscript --vanilla tests/setup-macos.R
Rscript --vanilla tests/setup-reuse.R
# On an Apple silicon development Mac with R 4.6 and Full installed
Rscript --vanilla tests/setup-lock.R
for case_file in tests/setup-storage*.R; do Rscript --vanilla "$case_file" || break; done
bash packaging/macos/test-uninstall.sh
Rscript --vanilla tests/setup-archives.R
Rscript --vanilla tests/setup-python-archive.R
Rscript --vanilla tests/setup-python.R
Rscript --vanilla tests/setup-brand.R
Rscript --vanilla tests/setup-plan.R
Rscript --vanilla tests/setup-backends.R
Rscript --vanilla tests/e2e/test-setup.R
Rscript --vanilla tests/setup-demos.R "$runtime"
Rscript --vanilla tests/setup-pdc.R "$runtime"
```

The smoke and Learn checks use bundled examples and the app’s dependencies. Run these commands from the project folder.

```sh
Rscript tests/phase-pbmc.R
Rscript tests/smoke.R
Rscript tests/learn-regression.R
```

To compare calculations with Seurat on your own data, supply an uncompressed, filtered gene-by-barcode count matrix in TSV format. This optional check requires Seurat, SeuratObject and data.table.

```sh
Rscript tests/validate-seurat.R "/path/to/counts.tsv"
```

For the unit tests, install testthat. The browser tests require shinytest2, chromote and a compatible Chrome browser. These development packages are separate from the app’s installation plans.

```sh
Rscript check.R              # page 34 acceptance checks (41) against tests/expected/
Rscript tests/testthat.R     # unit + edge-case tests (8 files)
Rscript tests/e2e/test-app.R # drives the real app in headless Edge/Chrome (29 checks)
```

The following checks cover the analysis pages. Some require the optional tools listed in [Setup](SETUP.md).

```
Rscript --vanilla tests/acceptance/check-inputs.R   # supplied acceptance fixtures
Rscript --vanilla tests/graph-math.R      # C02–C06: kNN, uwot weights, UMAP, Leiden, markers
Rscript --vanilla tests/normalization-freeman-tukey.R  # transform, preset and replay
Rscript --vanilla tests/feature-inclusion.R             # GP9, ties, missing genes and replay
# Separate arithmetic, application behavior, live comparisons and browser controls.
for study in bio4 guide workflows session sensitivity de de-session mast; do
  Rscript --vanilla "tests/research-$study.R" || break
done
for case_file in populations population-session cell-screen harmony; do
  Rscript --vanilla "tests/$case_file.R" || break
done
Rscript --vanilla tests/research-deseq2.R "$runtime/data/GSE84133_RAW.tar"  # verify both sample tests
Rscript --vanilla tests/acceptance/research-pbmc.R  # actual blood cells and all methods
Rscript --vanilla tests/e2e/test-research.R         # needs the Monaco SingleR reference
Rscript --vanilla tests/e2e/test-research-upload.R  # local public subset, no download
Rscript --vanilla tests/models.R          # B01–B05: count models, scran, Pearson, SCT, HVG
Rscript --vanilla tests/count-graphs.R    # zero, rare and constant genes, empty selections and marker ranks
Rscript --vanilla tests/annotate.R        # D01–D03, D06: joins, compatibility, review/undo
Rscript --vanilla tests/evaluate.R        # D05, D07 arithmetic
Rscript --vanilla tests/artifacts.R       # E01, E03, E04 + SoupX, DecontX, scDblFinder runs
Rscript --vanilla tests/explore-next.R    # server path PBMC 1k → cell typing → export (E06)
Rscript tests/e2e/test-next.R             # browser checks with both annotation backends (24 when installed)
Rscript tools/evaluate_zheng.R zheng8.rds # optional: FACS-sorted labels (data not shipped)
```

Optional backends that are not installed are reported as SKIP with a reason. Install the missing tool before counting that check as passed.

`check.R` and the unit tests compare the R code with `tests/expected/`. Those
values were computed independently in Python (`tools/make_expected.py`). The app
never loads them. `tests/fixtures/` holds one valid MEX folder and 13 others: some
with a single deliberate defect, plus edge cases such as a mixed panel and a zero
column. See `tests/fixtures/README.md`. Only run the following in a disposable development directory if you intend to regenerate the fixtures.

```
python -I tools/make_classroom.py && python -I tools/make_fixtures.py && python -I tools/make_expected.py
```

## Layout

```
app.R, run.R            UI wiring and launcher
R/setup_*.R             setup choices, verified downloads and functional checks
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
R/norm_math.R, R/mod_models.R          count models and normalization comparisons
R/normalization_*.R                    two cells, calculations and method switching
R/research_*.R                         guided experiments, comparisons and differential expression
R/artifact_math.R, R/mod_artifacts.R   ambient RNA and doublets
R/jobs.R, R/ui_common.R, R/export_next.R
tools/setup_annotation.R, tools/celltypist_run.py, tools/make_pbmc1k.R, tools/evaluate_zheng.R
data/classroom/         the classroom (CSV + MEX) and background examples
data/examples/pbmc1k_v3 10x pbmc_1k_v3 called cells + its empty droplets (CC BY 4.0)
docs/API.md             function contract; docs/LITERATURE.md source check
```
