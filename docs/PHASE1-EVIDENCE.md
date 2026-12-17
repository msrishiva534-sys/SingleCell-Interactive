# Can the same score hide different cells?

**Yes.** In a local public-data check both normalization targets put 49 of 55 links inside the same marker group. Only 34 of those 55 starting links survived the change. Every one of the 11 cells gained or lost a neighbor. Inspect individual barcodes before trusting an aggregate.

## Reproduce the checks

From the extracted project root run `Rscript --vanilla tests/phase-biology.R`. This offline script uses the app’s readers, review, expression, ranking and PCA functions. Its small distance calculation runs only in the test. It adds no graph or clustering step to Explore.

The run used R and stats 4.6.1, Matrix 1.7.6, SeuratObject 5.4.0 and Seurat 5.5.1. Synthetic checks run without either Seurat package. The public rerun needs a local SeuratObject 5 or later. The separate normalization comparison needs Seurat. Missing optional checks print SKIP. There is no download or user-data input.

## Public rerun with a restricted PBMC panel

[SeuratObject’s pbmc_small](https://satijalab.github.io/seurat-object/reference/pbmc_small.html) is a subset of the 10x PBMC 3k example. The script reads the RNA counts layer and round-trips it through a temporary TSV. All 230 gene IDs, 80 barcodes and 19,633 counts matched. Panel totals describe the supplied genes only. This is a numerical check with no independent donor validation or cell-type truth.

| Question | Local result |
|---|---|
| Does the untouched input survive Explore QC? | With the top 20 genes for concentration and no mitochondrial mapping, 80/80 remained. Mitochondrial share was unavailable. |
| Can I trace one value? | IL7R in ATGCCAGAACGACT had 5 of 70 counts. At 10,000 the natural log of 1 + 5 × 10,000 / 70 was 6.572682 rounded. |
| Do all normalized values agree with Seurat? | Over 18,400 entries, maximum absolute differences were 8.89 × 10⁻¹⁶ or less at 10,000 and 4.45 × 10⁻¹⁶ or less at the median of 180. |
| How much variance do 30 PCs retain? | At 10,000, requesting 2,000 features used 230 varying genes. With unit scaling, 30 PCs retained 79.0940% of the total variance in that space. The script compares each variance and the full denominator with R’s prcomp. |

### One withheld gene, as in the plan on pages 137 and 141

Fix all 80 barcodes. Remove MS4A1 **before** computing the 229-gene totals. Find the five closest other cells by Euclidean distance across all 229 logged features without scaling or PCA. Break equal distances by barcode. Restore the withheld detection indicator only for scoring. Each cell supplies five directed links.

| Starting cells | Same detection status at 10,000 | Same detection status at median 180 |
|---|---:|---:|
| 12 with MS4A1 counts | 51/60 | 49/60 |
| 68 with zero MS4A1 counts | 324/340 | 327/340 |

For CTAAACCTGTGCAT, positive neighbors fell from 5/5 to 2/5. Both lists matched the plan barcode by barcode. Only TACGCCACTCCGAA and AGAGATGATCTCGC remained in both lists. A shared zero does not establish a shared identity. Links reuse cells and cannot be treated as independent replicates.

### Three withheld genes, an additional sensitivity check

[Liu et al., iScience, 2022](https://doi.org/10.1016/j.isci.2022.105509) described a PBMC B-cell cluster expressing MS4A1, CD79A and CD79B in a study of Sjögren’s syndrome and controls. That observation motivated the panel. The rule **at least two genes detected** is our diagnostic choice. It has no validated sensitivity or specificity here.

Hold all three genes out of totals, deviance ranking and PCA. Use the same 80 barcodes, 50 top genes, unit scaling, five PCs and five neighbors per cell for both targets. The remaining 227 genes give a median total of **176.5**. For the 11 cells meeting the rule, both targets gave 49/55 within-group links. For the other 69, both gave 340/345. Of the 55 links from the first group, 21 were replaced. This comparison uses a different representation from the single-gene example. Compare targets **within** each test.

The script checks exact IDs, logged values to absolute tolerance 10⁻¹¹, and deviance, PC variance, score distances and the selected cell’s squared-distance identity to 10⁻⁸. An independent binomial log-likelihood calculation checks all 227 deviances. Dense prcomp verifies score distances without imposing axis signs.

**Next biological check.** Pick a marker panel and independent samples before comparing targets. Within each donor, check whether support survives matching on depth. Inspect one-count detections, background and mixed-cell evidence. Keep a rare group provisional when the evidence comes from one sample or one marker.

**Candidate for a future donor check, metadata only.** The [OneK1K paper’s PubMed abstract](https://pubmed.ncbi.nlm.nih.gov/35389779/) reports 1,267,758 PBMCs. The [CELLxGENE collection](https://cellxgene.cziscience.com/collections/dde06e0f-ab3b-46be-96a2-a8082383c4a1) description says 1,267,768, while its structured dataset record lists 1,248,980 cells for version `1e44db10-b572-46cc-adae-dcc7acd44ca6`. The reason for the differences is unresolved. Verify actual count layers, donor IDs and inclusion masks before setting denominators. No OneK1K matrix was downloaded or analyzed.

## Synthetic stress tests

| Controlled change | What the test requires |
|---|---|
| One gene has 0, 1 and 3 counts in three cells of depth 1,000. Four other totals are 80, 120, 160 and 180. | On this gene alone, one count lies closer to zero at target 180 and closer to three at 10,000. Detection is unchanged. |
| Remove the cell of depth 80. | The median rises from 180 to 590. Under fixed 10,000 the entire retained log matrix is identical. A refitted PCA can still move because its means and directions depend on membership. |
| Double both RNA counts, then contrast a cell where only the other gene rises. | 5/100 and 10/200 give the same value. With 5/200 the relative value falls even though the marker count stays at five. Absolute RNA output needs independent calibration. |
| Mix two RNA features and an antibody with the same display name. | The two RNA IDs remain distinct. Even 75,000 antibody counts contribute zero to the RNA denominator. Missing mitochondrial annotation stays unknown. |

## Published methods and implementation boundaries

**Input and QC.** [10x MEX documentation](https://www.10xgenomics.com/support/software/cell-ranger/9.0/analysis/cr-outputs-mex-matrices) defines feature types. The RNA denominator assumes that the rows designated as gene expression are correct. A plain TSV has no such type column. Nonnegative integers alone cannot establish UMI provenance, prior correction or cell calling. The [single-cell QC handbook](https://www.sc-best-practices.org/preprocessing-visualization/quality-control/) demonstrates unscaled median absolute deviations, five for logged depth, logged detected genes and top-20 share. Its mitochondrial rule requires both a high smoothed log odds above three deviations and a raw fraction above 8%. Explore uses this starting example. The classroom uses five top genes. A zero deviation prompts review and a missing mapping prevents that mitochondrial test. Tissue and assay differences limit transfer of these cutoffs.

**Normalization.** For a positive cell total N across all eligible RNA genes, use ln(1 + T × count / N). [Seurat LogNormalize](https://satijalab.org/seurat/reference/normalizedata) defaults to 10,000 in the tested version. The [handbook example](https://www.sc-best-practices.org/preprocessing-visualization/normalization/) uses the median. This same transformation equals ln(T) + ln(count / N + 1 / T). Thus a larger target reduces the effective offset in share units, giving a zero-to-positive gap more weight relative to a positive-to-positive gap. [Ahlmann-Eltze and Huber, Nature Methods, 2023](https://doi.org/10.1038/s41592-023-01814-1) compared transformations for recovering structure. Their results cannot identify the best target for a new sample.

**Feature selection.** [Townes et al., Genome Biology, 2019](https://doi.org/10.1186/s13059-019-1861-6) motivate a common gene share under a multinomial UMI model. Each cell contributes twice the binomial log-likelihood difference between its own share and the pooled share, including contributions from cells with zero observed counts. Rankings are independent of the log target for fixed counts. SingleCell Interactive uses its own implementation with the standalone runner’s positive-score threshold of 10⁻⁹ and cutoff tolerance of 10⁻¹⁰. [Bioconductor scry](https://www.bioconductor.org/packages/release/bioc/manuals/scry/man/scry.pdf) documents binomial counts and optional batch adjustment. No scry installation, batch adjustment, GLM-PCA or residual PCA was used here. [Zhao et al., Genome Biology, 2025](https://doi.org/10.1186/s13059-025-03887-x) observed different gene sets across selection methods. Treat rank as a measure of departure from constant share, with technical and biological explanations both possible.

**PCA.** [Pearson’s closest-fit formulation](https://doi.org/10.1080/14786440109462720) underlies the projection. The two-gene refit learns its own directions. Full PCA uses centered logged cells by genes, optionally divided by sample SD. [R prcomp](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/prcomp.html) defaults to centering alone. The scaled comparisons explicitly set `scale. = TRUE`. Divide each score sum of squares by cells minus one, then divide that variance by the sum of all input gene variances in the fitted space. Tied axes can rotate. Check the entire tied subspace. [Germain et al., Genome Biology, 2020](https://doi.org/10.1186/s13059-020-02136-7) examined scaling, depth associations and interactions among pipeline steps. Check depth within comparable groups before interpreting a PC.

These small fits use base SVD. Larger eligible problems use [irlba](https://cran.r-project.org/web/packages/irlba/irlba.pdf), an iterative approximation based on [Baglama and Reichel, 2005](https://doi.org/10.1137/04060593X). The local package was 2.3.7. The app sets tolerance 10⁻⁸ instead of the package default 10⁻⁵, uses seed 42 and requests one extra direction to check boundary ties. A truncated fit cannot reveal the entire numerical rank. See `R/phase_math.R` for the solver and memory checks.
