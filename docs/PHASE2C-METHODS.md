# Which number should represent a gene in a cell?

The count tells you how many molecules you detected. Its share tells you how much of the cell’s recorded RNA came from that gene. A residual tells you how far the count fell from a particular prediction. The examples below let you check the difference for one cell. [Start with the biological question](RESEARCH-GUIDE.md) or follow the calculation here.

In Explore, load the PBMC example, keep the fixed target of 10,000 and run through PCA. On **Normalize**, select gene `IL7R`, barcode `ATGCCAGAACGACT` and **Analytic Pearson residuals**. Click a number or focus it and press Enter. Expand the barcode and gene tables to inspect the sums. Repeat with `CD79A`. The same chooser is available in **Counts & models**.

For scran and SCTransform, load PBMC 1k, fit 100 genes and 10 PCs with scaling and seed 42, build a graph using five PCs, five neighbors and cosine distance in **Neighbors**, select a method and press **Preview**. These calculations require real fitted parameters. The app can illustrate the log, Freeman–Tukey and analytic Pearson formulas from counts alone. An illustrative value may be outside the PCA feature set. An entry described as verified was compared with a saved matrix element.

**Preview** and reading the lesson leave the current fit intact. **Use for analysis** adopts the named trial. **Return to previous run** restores the previous fit and its completed results. See the [Phase 2B guide](PHASE2B-NORMALIZATION.md) for saved history and the difference between a session return and recipe verification.

## Choose a question before a method

| Question | Useful starting point | What would challenge it? |
|---|---|---|
| How much of the measured RNA belongs to this gene? | Log normalization for an interpretable relative scale. Fix the target to compare QC runs, or choose median depth to represent the current cohort. | A treatment may change total cellular RNA. Equalizing totals can conceal that change. Check external calibration where available. |
| Would a different curve change which cells look similar? | Compare log and Freeman–Tukey at the same target depth. | Check whether the cells that change neighbors differ in RNA depth or show consistent patterns across several markers. |
| Could abundant genes distort the total? | scran when enough comparable cells support pooled estimation. | Compare matched size factors by population. Investigate small, mixed or systematically shifted groups. A disagreement warrants investigation. |
| How surprising is this UMI count given the depth? | Analytic Pearson residuals to explore deviations from one explicit common-share model. | Inspect rare deviations before clipping and question the chosen dispersion. Residuals can reflect composition or technical artifacts. |
| How much variation remains under a gene-dependent error model? | SCTransform v2 when fitted dispersions and depth modeling are appropriate for the UMI assay. | Check convergence, detection filters, variance floors and changed feature lists. Compare to a simpler representation. |

These choices affect representation for exploration. A ranking by visual separation cannot establish biological accuracy. Inspect known markers, independent labels or replicate behavior where possible. Use the same assay, count source and cohort when interpreting paired differences.

## 1 · Library-depth log normalization

Write **y** for the selected count, **n** for the total over all measured RNA genes in its cell and **T** for the target. A share of y/n becomes y × T/n in a cell scaled to T counts. Adding one preserves zero before taking the natural log.

**L = ln(1 + y × T/n)**

On the public 230-gene example, the selected cell contains 70 panel counts. The middle two of the 80 retained depths are 173 and 187. Their average is 180. With five IL7R counts the fixed calculation gives ln(1 + 5 × 10,000/70) = **6.572682**, and the median calculation gives ln(1 + 5 × 180/70) = **2.628801**. CD79A has zero counts in that cell, giving zero under both targets. Changing T changes the units of positive values and cannot change the observation.

Suppose u and v are two cell vectors of gene shares in the same unscaled space. Before logging, ‖Tu − Tv‖ = T‖u − v‖ for T > 0. Every Euclidean distance has the same multiplier, so ranks and ties survive. After logging, the derivative with respect to a share x is T/(1 + Tx). Small and large shares respond differently. Re-estimation of PCA can change distances further. Removing other cells can change the median even when this cell is untouched. At fixed T its individual log values remain unchanged if its counts and denominator stay fixed.

[Seurat documents this log transform](https://satijalab.org/seurat/reference/normalizedata). [Ahlmann-Eltze and Huber](https://pmc.ncbi.nlm.nih.gov/articles/PMC10172138/) found shifted-log methods competitive for several representation tasks. Their benchmark does not identify an optimal target for this capture.

### Try the Freeman-Tukey square root

**Cell 25 has twice as many LYZ counts as cell 24. Does LYZ make up twice as much of its measured RNA?** Load the 80-cell PBMC example and run through PCA with the defaults. Under **Normalize**, select `LYZ` and **Freeman–Tukey square root**. Choose each barcode below. Open **Show the calculation, source rows and code** to see where each number comes from.

| Cell | Barcode | LYZ / total across the 230 genes | Scaled to 10,000 | Log | Freeman–Tukey |
|---|---|---:|---:|---:|---:|
| 24 | `ACTCGCACGAAAGT` | 49 / 231 | 2,121.21 | 7.660 | 91.124 |
| 25 | `ATTACCTGCCTTAT` | 98 / 463 | 2,116.63 | 7.658 | 91.025 |
| 67 | `ATTGTAGATTCCCG` | 87 / 745 | 1,167.79 | 7.064 | 67.360 |

Cells 24 and 25 both devote about 21% of their measured counts to LYZ. In cell 67 the share is about 12%. Read **down** either of the last two columns. Both put cells 24 and 25 close together for this gene. Comparing 91.124 directly with 7.660 would mix two different scales.

Both calculations start with **x = count ÷ cell total × target**. Log uses **ln(1 + x)**. Freeman–Tukey uses **√x + √(x + 1) − 1**. The square root compresses high values less strongly. The final subtraction shifts every value equally so an observed zero stays zero. [Tjärnberg et al., §4.4](https://doi.org/10.1371/journal.pcbi.1008569) used that shift with a median target. Here you keep your current target so you can change one thing at a time. The [original variance calculation](https://doi.org/10.1214/aoms/1177729756) assumes Poisson counts. Scaling and biological differences mean that equal variance across genes is not guaranteed.

**Now check all the genes together.** Keep all 230 genes and 30 fitted PCs. In **Neighbors** build a graph with 10 PCs, 5 neighbors and cosine distance. In **Normalize** preview the square root from the default log run. In our example, 334 of the 400 directed links remained. Cell 24 kept all five neighbors in a different order. The amount of overlap tells you how sensitive this comparison was to the transform. It cannot tell you which grouping is biologically correct.

Name the preview and choose **Use for analysis** to follow it into full PCA, neighbors, UMAP and clusters. The two-gene lesson and marker summaries keep their log reference. **Return to previous run** restores your earlier fit. If you later withhold a gene and recalculate totals, the median target follows the remaining counts and a fixed target stays fixed.

## 2 · scran pooled size factors

**L = ln(1 + y/s)**, where s is a positive estimated cell-size factor scaled to arithmetic mean one. A larger factor divides a positive count more strongly. When comparing to simple depth normalization, use **d = n / mean(n)** and ln(1 + y/d). Both divisors now average one. A fixed target of 10,000 would also change the scale at which the added one matters.

In [Lun and colleagues’ approach](https://doi.org/10.1186/s13059-016-0947-7), pooling gives more information about genes with many zeros. SingleCell Interactive calls `scran::quickCluster` to find roughly comparable cells, then `scran::computeSumFactors` with requested sizes 21, 26, …, 101 and `positive = FALSE`. It rejects invalid factors. The requirement for 200 cells with minimum precluster size 100 is a SingleCell Interactive safeguard. It is not a universal biological cutoff. Pooling alone cannot remove a batch effect.

**Read the plot.** Horizontal position is d and vertical position is s, both on log axes. A point on the diagonal has identical factors. Below the line, the smaller pooled divisor yields a larger normalized value for a positive count. Select a point or a keyboard-accessible table row. The fitted model stays fixed.

**Read two overlapping equations.** The reconstruction supports scuttle 1.22.0 and 1.24.0. Both versions divide each column by its depth. Each gene’s reference is its mean share times the precluster’s mean depth. The implementation retains genes at or above a mean-count threshold, arranges cells by depth around a circle and forms overlapping windows. For each window it sums the prescaled shares per gene, divides by the corresponding reference and takes a median over eligible genes. The [scuttle source](https://github.com/bioc/scuttle/blob/RELEASE_3_24/src/pool_size_factors.cpp#L145-L172) defines the equation construction.

For two adjacent windows A and B, the unknown contributions of the cells in A must sum approximately to the median ratio for A. The same holds for B. Shared cells contribute the same unknown to both equations. The solver combines many such equations and weak individual constraints by least squares, corrects for prescaling and rescales between groups. Adding raw UMIs alone cannot recover s.

A public PBMC 1k example illustrates the distinction. For PPBP (`ENSG00000163736`) in `CCTTCAGAGGAACGTC-1`, y = 300 and n = 3,622. Among 1,064 retained cells, mean depth is 8,607,417/1,064. With seed 42 the two 21-cell windows shared 20 cells. Their reconstructed right-hand sides were 0.00136591 and 0.00136291. The final factor was **0.278472** versus d = **0.447731**. The corresponding logs were **6.983148** and **6.508836**. This barcode was chosen for a large factor difference. Treat this as an extreme example.

The package saves factors but does not return those intermediate windows. The app labels them as reconstructions. It uses the version recorded when the model was fitted and withholds the equations if that version is missing, ambiguous or unverified. It also withholds them for a precluster above 3,000 cells, insufficient usable windows or a memory constraint. The fitted factors and both log values remain available.

## 3 · Analytic Pearson residuals

For a UMI matrix let **p** equal the selected gene’s total across retained cells divided by the sum of every retained RNA count. If its share were constant across cells, the expected count in this cell would be **μ = np**. At that expectation, a negative-binomial model allows the count variance to exceed the mean.

**V = μ + μ²/θ**, **r = (y − μ)/√V**, **output = min(b, max(−b, r))**

Here θ is a positive size parameter. Smaller θ permits more variance and moves a given residual toward zero. Infinite θ gives the Poisson variance μ. The matrix defaults are θ = 100 and b = √(number of cells). Changing a one-gene diagnostic slider leaves the matrix unchanged. The [analytic method of Lause et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8419999/) provides a simple baseline for detecting departures from a common proportion.

| Gene in ATGCCAGAACGACT | Model calculation from 19,633 panel counts | What this means |
|---|---|---|
| IL7R, 5 counts | μ = 70 × 58/19,633 = 0.206795. V ≈ 0.207222. r ≈ 10.529500. | The value entering a selected row is capped at √80 ≈ **8.944272**. This limits leverage and hides the size of the excess above the bound. |
| CD79A, 0 counts | μ = 70 × 56/19,633 ≈ 0.199664. r ≈ **−0.446392**. | The observation is zero molecules in this panel. The negative number measures a shortfall relative to the model. |

If the whole gene row is zero, μ and V are both zero. The residual is undefined and the gene is excluded from PCA. An assay zero alone cannot distinguish sampling loss from absent expression. Similarly, observing variance above the mean does not establish multiple modes. Inspect the counts and the populations before interpreting outliers.

## 4 · SCTransform v2

SingleCell Interactive uses [sctransform::vst](https://rdrr.io/cran/sctransform/man/vst.html) directly with v2 settings. [Seurat’s wrapper](https://satijalab.org/seurat/reference/sctransform) has its own defaults and extra steps. Use the actual fitted bounds and solver when reproducing these values. In the [v2 model described by Choudhary and Satija](https://pmc.ncbi.nlm.nih.gov/articles/PMC8764781/), the depth slope is constrained and information is shared across genes to stabilize the noise estimates.

**μ = exp(β₀ + β₁ log₁₀(n))**, **V = max(μ + μ²/θ, floor)**

The log link uses base e. The stored coefficient β₁ = ln(10) converts the base-10 depth term to ln(n). Compute the residual with the same subtraction and division as in section 3, then limit it to the lower and upper bounds returned by the fit. A variance floor prevents a tiny denominator from exaggerating a deviation. Clipping limits the final score. These operations act at different stages.

For PBMC 1k, choose S100A9 (`ENSG00000163220`) and `AAACCCAAGGAGAGTA-1`. In the 100-feature run with seed 42, y = 214 and n = 8,288. The fitted β₀ ≈ −7.234866, β₁ ≈ 2.302585 and θ ≈ 3.183714 gave μ ≈ 5.975681 and V ≈ 17.191754, above the 0.04 floor. The residual was **50.171145**. The saved matrix value was **32.619013** after clipping to √1,064. Reproduction uses full precision. The figures above are rounded for reading.

Check the method’s warning log and detection threshold. A row can be absent because it was detected in fewer than five cells or because the fit retained other features. The lesson distinguishes these cases. When the comparison changes both the transformation and feature set, attribute downstream changes to the **combined recipe**. Only a matched analysis can isolate the method effect.

## From the button to the number

The new code reads the fit. It never calls a normalization solver from a lesson. Inline comments explain the arithmetic and the purpose of each loop. Follow these lines in execution order.

| Lines | Purpose |
|---|---|
| [mod_models.R 44](../R/mod_models.R#L44) and [193](../R/mod_models.R#L193) | Insert the lesson beside Preview. Pass it the existing preview and the check for whether that preview still applies. |
| [normalization_lesson.R 114–118](../R/normalization_lesson.R#L114) and [271–289](../R/normalization_lesson.R#L271) | Create one output and the optional pool plot. Read the shared method, barcode and gene. Use a completed preview only if both method and reference agree. Otherwise use a matching active fit or a labeled example. |
| [normalization_trace.R 3–19](../R/normalization_trace.R#L3) | Prepare an unavailable result. Require valid IDs in both matrices before indexing. Read the adopted fit only when a preview did not supply parameters or values. |
| [21–35](../R/normalization_trace.R#L21) | Keep the imported observation and its original depth beside the input actually analyzed. Read one row for the gene total. Check positive depth, retained ID order and whether a transformed row exists. |
| [37–53](../R/normalization_trace.R#L37) | Trace the cell total and target, rescale the count and calculate the log and optional [square root](../R/phase_math.R#L35) from that same value. |
| [54–63](../R/normalization_trace.R#L54) | Require aligned, positive factors with mean one. Calculate both logs from the same count. |
| [65–78](../R/normalization_trace.R#L65) | Use recorded analytic settings for a fitted matrix. Calculate the common share and expected count. Stop before dividing by zero. |
| [79–103](../R/normalization_trace.R#L79) | Check SCT eligibility, solver, settings and coefficients. Reconstruct the mean at the measured depth and read the floor and bounds. |
| [105–124](../R/normalization_trace.R#L105) | Compute variance, signed deviation and clipped value. Reject nonfinite entries and discrepancies larger than 10⁻⁸. Display the stored value after the check. |
| [normalization_lesson.R 2–111](../R/normalization_lesson.R#L2) | Give the biological question, assumptions and a way to challenge each method. Substitute the selected values into the equations. Round at display time. |
| [121–184](../R/normalization_lesson.R#L121) | Show versions and calls. Resolve the paired IL7R/CD79A example only when both symbols uniquely identify rows. Recalculate from this sample. |
| [189–268](../R/normalization_lesson.R#L189) | Render the active example and its numerical tiles. Keep observed counts distinct from corrected estimates. List each warning and explain any missing result. |
| [291–323](../R/normalization_lesson.R#L291) | Accumulate the nonzero counts down the chosen column. Keep measured zeros across the chosen row. Check the run and selection before accepting a table click. |
| [normalization_pools.R 2–20](../R/normalization_pools.R#L2) | Align the precluster and both divisors by barcode before plotting. |
| [25–54](../R/normalization_pools.R#L25) | Guard version, subgroup size and memory before copying the selected subgroup. Keep valid final factors visible when reconstruction is unavailable. |
| [55–89](../R/normalization_pools.R#L55) | Divide by depth, construct the reference and form a ring of ranked cells. The loop steps through two adjacent starts, wraps the indices, and calculates each median and its member IDs. |
| [92–162](../R/normalization_pools.R#L92) and [165–237](../R/normalization_pools.R#L165) | Display the reconstructed equations, draw the log axes and equality line, and link point or row selection to the shared barcode. Lines 192–205 stamp the fit on the image and reject clicks or hovers carrying another fit’s identifier. |
| [phase-layers.css 22](../www/phase-layers.css#L22) | Let the numerical hint inherit the light text color on the dark result tile. |
| [mod_explore.R 439–454](../R/mod_explore.R#L439) | Resolve the staged source and read the matrix before subscribing to its error message. This prevents invalid uploads from triggering another update in the middle of the same status render. |

## What the checks establish

**Failure history.** The baseline lacked the trace, guide, pool comparison and disclosure. The first eight arithmetic and guide checks failed. Chrome stopped at the missing lesson. Later checks exposed malformed model settings, a hard-to-read hint and an import status update that logged a Shiny error on duplicate barcodes. The first combined runner also stopped with a shell error. A fresh 52-case pass preceded one more regression. Delivering an old scran plot click after a new preview changed the displayed barcode. The new check reproduces that ordering and verifies that old clicks and hovers are ignored while new ones work.

**Public data and package comparisons**

- On the small PBMC panel, the [lesson tests](../tests/normalization-lesson.R) recompute the two examples with absolute tolerance 10⁻¹². The supplemental [Scanpy calculation](https://scanpy.readthedocs.io/en/stable/generated/scanpy.experimental.pp.normalize_pearson_residuals.html) used version 1.10.3, θ = 100 and clip √80. Across 18,400 ID-aligned entries the maximum absolute difference was 7.11 × 10⁻¹⁵, below 10⁻¹¹.
- On PBMC 1k, 1,064 barcodes remained after QC. The matched [Seurat comparison](../tests/acceptance/pbmc-seurat.R) gave maximum absolute log errors of 8.882 × 10⁻¹⁶ at both 10,000 and the retained median of 7,069, below the error tolerance of 10⁻¹⁰. Each comparison covered 35,684,432 entries.
- The [direct scran check](../tests/normalization-controls.R) reproduced the factors and group median ratios with maximum error zero. The [pool reconstruction check](../tests/normalization-pools.R) compared 24 windows across all six PBMC preclusters in each of two environments, scran 1.40.0 with scuttle 1.22.0 and scran 1.42.0 with scuttle 1.24.0. The memberships and right-hand sides matched each installed package’s sparse equations exactly. This checks the explanation for this capture. It does not establish that pooling removes bias in other samples.
- The [model lesson test](../tests/normalization-lesson-models.R) rebuilt 106,400 values from the fitted coefficients of sctransform 0.4.3 with `glmGamPoi_offset`. The maximum absolute difference from saved output was zero, below 10⁻⁹. The floor affected 3,717 variances and 904 residuals were clipped. The [multi-method switch](../tests/normalization-chain.R) used a separate calculation and found a maximum difference of 3.2 × 10⁻¹⁴ for SCT, below 10⁻⁸. Both checks reuse fitted estimates. Neither independently validates the estimates.
- A fresh R process hiding glmGamPoi exercised the native `nb_offset` fallback on the 80-cell panel. All 4,000 saved values matched their reconstruction. **The solver reported iteration and convergence warnings.** Treat this as a test of reporting and arithmetic. The quality of that fitted model remains uncertain.
- The independent [Baron pancreas data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133) supplied three libraries each from human1 and mouse1. Per library we traced 100 selected genes at both depth extremes after adopting median normalization. All 1,200 entries matched direct rescaling exactly at tolerance 10⁻¹². Ordered neighbor identities matched the separate PCA and cosine calculation. This check covers the median path on those six libraries. It does not rank methods or validate cell-type calls.

**Synthetic stress tests.** Seed 421, 18 genes and 36 cells. Multiplying whole cell columns by 2, 5 or 9 preserves shares. Maximum fixed-target log discrepancy was 8.89 × 10⁻¹⁶ or less and all 108 directed links survived. In a separate copy we added 10,000 counts to gene 18 in 12 cells. All 144 values for genes 1–12 in those cells decreased despite identical raw counts for those genes. The other 24 cells were unchanged. This demonstrates a denominator effect and why withholding a gene only from PCA still allows its counts to influence the result.

**Browser and state.** The [Chrome lesson test](../tests/e2e/test-normalization-lesson.R) covers the small panel, focus, Enter, pointer selection, table contents, layout and pre-fit guidance. The final hint contrast measured 6.53 to 1. A supplemental Chrome run on PBMC 1k selected the PPBP example on the actual plot by hover and click and opened the equations without changing PCA. Delayed-event order was tested separately in Shiny’s server harness. The [switch and return test](../tests/e2e/test-normalization-switch.R) exercises the downstream workflow. These checks cover Chrome on this machine. Other browsers and physical touchscreens remain unverified.

### Repeat the new checks

From the project root with the SingleCell Interactive environment activated, use these commands. The package tests require the named backends. The browser test needs local Chrome.

```sh
Rscript --vanilla tests/normalization-freeman-tukey.R
Rscript --vanilla tests/normalization-lesson.R
Rscript --vanilla tests/normalization-lesson-models.R
Rscript --vanilla tests/normalization-pools.R
Rscript --vanilla tests/e2e/test-normalization-lesson.R
```

The full test runner, package logs, native fallback check and supplemental scripts are stored with the local runtime records, outside the distributable source. Preserve the original observations when comparing analyses. A computational match by itself leaves the biological decision open.
