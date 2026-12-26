# Can the app read my count table correctly?

SingleCell Interactive supports inspection of count matrices, QC sensitivity checks and tracing a gene from its count to its log-normalized value. Use one capture at a time. Keep the original matrix with the exported parameters, decisions and QC metrics.

These are the original import checks. For the later browser and numerical checks, see [Testing](TESTING.md).

## What was checked

The RStudio Run App button opened the classroom on an Apple silicon Mac using R 4.6.1 and Shiny 1.14.0. The project passed the 41 numerical acceptance checks. The Shiny server tests covered the classroom, MTX and compressed TSV input, the full MCC import, an HBB trace and ZIP export. The optional shinytest2 browser and testthat suites were not run.

For CancerSCEM MCC-001-06-1A the TSV reader and an independent import agreed on all 17,541 genes, 3,876 barcodes and 9,608,283 UMIs. In Seurat 5.5.1, total counts and detected features matched exactly. Mitochondrial percentages differed by at most 1.8 × 10⁻¹⁵ percentage points. With the default Explore settings, 346 barcodes were flagged and 3,530 were retained. At fixed target 10,000 and median target 2,185, maximum absolute difference from Seurat LogNormalize was below 9 × 10⁻¹⁶ over 61,919,730 entries per target. See validation-results.txt and tests/validate-seurat.R. Those are arithmetic checks on a single sample.

## Method boundaries

- **Cell selection.** A call set defines which columns enter QC. This TSV starts at 501 UMIs. It contains no columns in the default SoupX background range of 1–99 UMIs. Prior correction remains unknown. [SoupX source](https://github.com/constantAmateur/SoupX/blob/master/R/estimateSoup.R) and [CancerSCEM 2.0](https://pmc.ncbi.nlm.nih.gov/articles/PMC11701606/).
- **QC.** The app uses unscaled median absolute deviations for log totals, log detected genes, top-gene concentration and mitochondrial log odds. The thresholds are exploratory. Review the distributions and flagged populations per capture before adopting them. Change one decision at a time using the locked reference. Cells with no usable counts are unscorable. [Single-cell best practices](https://www.sc-best-practices.org/preprocessing-visualization/quality-control/).
- **Interpretation.** In this sample 8,061 of 331,408 HBB counts remained under the default filter. QC excludes whole columns. This loss does not measure ambient contamination. Inspect potential erythroid populations and mixed barcodes before interpreting this result.
- **Normalization.** Each retained count is divided by its column total, multiplied by the target and transformed by natural log1p. Compare runs at a fixed target to isolate the effect of selection. [Seurat NormalizeData](https://satijalab.org/seurat/reference/normalizedata).
- **Scope.** Background correction and synthetic doublets are teaching demonstrations only. Research use may require separate cell calling, decontamination, doublet detection and donor-level analysis. See [EmptyDrops](https://pubmed.ncbi.nlm.nih.gov/30902100/), [SoupX](https://pubmed.ncbi.nlm.nih.gov/33367645/) and [scDblFinder](https://bioconductor.org/packages/release/bioc/vignettes/scDblFinder/inst/doc/scDblFinder.html). Preserve original counts for downstream count models.
