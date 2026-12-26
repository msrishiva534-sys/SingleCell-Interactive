# Would a group still form without its marker?

A marker can help form a cluster and then appear to confirm its identity. To check how much the group depends on that marker, leave it out, repeat the analysis and look for the same cells.

In the small blood panel, all nine platelet-like cells have counts for GP9. They stay together after we withhold GP9, even with PPBP and PF4 already removed. Five neighbor choices change across the 80 cells. The group stayed intact even though some cells changed neighbors.

## Try it in SingleCell Interactive

1. Open **Explore my data → Load PBMC example**. Use the small 80-cell, 230-gene panel. Leave the original default settings and run through PCA.
2. Under **Neighbors** build the graph with 30 PCs, 15 neighbors and Euclidean distance. Under **Clusters**, run Leiden at resolution 1 and seed 42. The example does not require a UMAP.
3. Below the markers, select **Try the nine-cell example**. This sets the shared barcode to `ATCATCTGACACCA` and the gene to `GP9`. The lesson builds a 228-gene reference after removing PPBP and PF4. It then hides GP9 too. The active 230-gene fit remains available above the card.
4. Compare the best match with another refitted group. Open **Every retained cell and its counts**. Click a barcode or press Enter on its row. Try `GAGTTGTGGTAGCT` to see one neighbor lost and another gained.
5. Use **Withhold selected gene from active fit** for a fresh one-gene comparison on your own data. Choose the original group in the group size table, and select an exact feature ID in the marker table or gene selector. Duplicate symbols do not identify a unique row. GP9 alone on the original example starts from all 230 genes.

The existing classroom and PCA lessons are unchanged. The marker table above the exercise describes the active fit. Check the heading of the last completed study before interpreting it. A draft selection never reruns the study.

## Start with one actual observation

Each column is a barcode and each row is an assayed gene. A depth is the sum of one column across the rows still available in that fit. Here the units are UMI counts in a **restricted gene panel**. The totals cannot recover the original whole-transcriptome library sizes.

| Rows entering the calculation | Selected barcode | Same nine barcodes | All 80 barcodes |
| --- | ---: | ---: | ---: |
| Original 230 | 168 | 2,026 | 19,633 |
| 228 after PPBP and PF4 | 118 | 1,438 | 19,035 |
| 227 after GP9 as well | 115 | 1,401 | 18,998 |
| Separate 229 after GP9 alone | 165 | 1,989 | 19,596 |

For the selected barcode, **168 − 36 PPBP − 14 PF4 = 118**. GP9 accounts for another three, giving **118 − 3 = 115**. For the group, **2,026 − 417 − 171 = 1,438**, then **1,438 − 37 = 1,401**. The group denominator always refers to the original nine IDs, even when looking at a different candidate match.

### Why can another gene change when its count stays fixed?

GNG11 stays at nine counts. Fixed-target log normalization divides by the total still available in that column, multiplies by 10,000 and takes a natural logarithm after adding one.

- Before hiding GP9, `ln(1 + 9 × 10000 / 118) = 6.63819058`.
- After hiding GP9, `ln(1 + 9 × 10000 / 115) = 6.66390978`.

The fraction increased because the denominator shrank. Nothing was newly measured. Reusing 118 in the second calculation would let hidden GP9 counts affect every remaining positive value. The strict rerun rebuilds the matrix before any totals are computed.

### Three questions that can have different answers

**1. Is GP9 unusually variable across cells?** In the 228-gene reference, the constant-share model assigns GP9 a pooled fraction `p = 37 / 19035`. For the selected cell it expects `μ = 118 × p = 0.229366956`. Compare the observed count to this expectation, also accounting for all the other counts in the same cell.

```text
Dᵢ = 2 × [y ln(y/μ) + (n − y) ln((n − y)/(n − μ))]
   = 2 × [3 ln(3/μ) + 115 ln(115/(118 − μ))]
   ≈ 9.95069867
```

A term with zero observed numerator contributes zero by continuity. A cell with zero GP9 can still contribute through the other term. Summing across 80 cells gives **199.62646236**, rank 72 by binomial deviance. The 2,000-gene budget admits all 228 varying genes here. This calculation follows [Townes et al.](https://pubmed.ncbi.nlm.nih.gov/31870412/) and the app's [per-cell implementation](../R/phase_math.R#L124). The constant-share model is a reference assumption. It cannot identify the source of the excess variation.

**2. Does GP9 distinguish this group after clustering?** Observed detection is 9/9 inside and 0/71 outside. On the reference log scale, each inside value beats each outside value. There are 9 × 71 = 639 pairs, so AUC = (639 wins + 0.5 × 0 ties) / 639 = **1**. This is descriptive. An outside group of size zero makes AUC undefined. The marker score uses the log layer even if signed residuals went into PCA. [Zhang et al.](https://pubmed.ncbi.nlm.nih.gov/31521605/) explain why selecting groups and testing them on the same observations complicates inference.

**3. Does the group survive a refit without GP9?** The app recalculates the chosen normalization and feature scores. For this example it centers and standardizes each retained varying gene, then finds 30 orthogonal PCA directions. The Euclidean distance between two cells is the square root of the sum of their squared score differences across those 30 PCs. Each cell chooses its 15 nearest other cells. The app turns distances into local membership weights and combines the two directions into the same weighted graph used by [Leiden](https://r.igraph.org/reference/cluster_leiden.html). Leiden optimizes modularity here with resolution 1, seed 42, two iterations and beta 0.01. UMAP is optional for display.

For every trial group B, compare its members with the frozen group A using their capture and barcode. Count the shared members once in the union.

```text
Jaccard(A, B) = shared / (size A + size B − shared)
best match    = 9 / (9 + 9 − 9) = 1
disjoint      = 0 / (9 + 20 − 0) = 0
```

A renamed group can score 1. Equal best scores remain tied. Splits and mergers are recorded for all competitors. The separate [Ward.D2 check](https://search.r-project.org/R/refmans/stats/html/hclust.html) uses five groups cut from a hierarchy built on the PCA distances. Both procedures recover the same nine here even though they can differ elsewhere.

- All 80 cells make 80 × 15 = 1,200 directed choices. Exactly 1,195 persist in the 228 → 227 comparison. Each of the five changed choices loses one destination and gains one.
- The nine make 9 × 15 = 135 choices, with 133 kept. Their 9 × 8 = 72 possible internal directed links remain present. The selected barcode keeps 15/15.
- For `GAGTTGTGGTAGCT`, the destination `GCGTAAACACGGTT` leaves and `GCGCATCTTGCTCC` enters. Neighbor order and changes in edge weights are outside this unweighted retention count.
- In the separate 230 → 229 single-gene run, 1,199/1,200 choices persist. Different starting panels answer different questions.

## How the code implements the comparison

Previously Clusters compared saved partitions and displayed markers. It had no way to remove a measured row upstream of normalization. This is the central operation in [pl_withhold_refit](../R/withhold_refit.R#L31).

```r
keep <- !rownames(x) %in% omit      # Match exact IDs, regardless of the displayed symbols.
counts <- x[keep, , drop = FALSE]  # Preserve the cell axis and matrix dimensions.
totals <- Matrix::colSums(counts)  # Include every remaining measured gene in each depth.
```

| Code to inspect | What to verify |
| --- | --- |
| [Refit 3–30](../R/withhold_refit.R#L3) | Confirm the active fit, barcodes, backend, feature rule and memory estimate before allocating the reduced count matrix. |
| [Refit 31–46](../R/withhold_refit.R#L31) | Remove rows before depths. Stop on empty cells or too few genes. Keep the applied feature budget, seed and Pearson assumptions. |
| [Refit 47–68](../R/withhold_refit.R#L47) | Call the [normalization code](../R/norm_math.R#L157) with the reduced matrix. Rerank using count deviance or refitted SCT residual variance. Preserve diagnostics and check the actual solver. |
| [Refit 69–94](../R/withhold_refit.R#L69) | Refit PCA with the same scaling and effective rank. Rebuild [neighbors](../R/graph_math.R#L82) and [Leiden](../R/graph_math.R#L256) using the recorded settings. |
| [Study 2–35](../R/withhold_study.R#L2) | Keep disjoint groups, splits, mergers and tied maxima. Join imported counts and fitted observations by barcode. Preserve estimates separately from observations. |
| [Study 37–85](../R/withhold_study.R#L37) | Give the worker the relevant measurements and applied fit. For the bundled example alone, construct the 228-gene baseline and freeze the members around the anchor barcode before testing GP9. |
| [Study 86–113](../R/withhold_study.R#L86) | Compare exact memberships and [directed destinations](../R/normalization_overlap.R#L3). Validate every denominator by subtraction, score the reference marker by ranks, then repeat each fixed graph with the next Leiden seed. |
| [Study 114 onward](../R/withhold_study.R#L114) | Name package versions, preserve both feature lists and record the graph recipe. Pass only reference display coordinates to the viewer. |
| [Server 9–34](../R/withhold_server.R#L9) | Link a study to its applied fit, graph, partition and analysis generation. Ignore unrelated job updates. Clear retired studies even if the old controls return. |
| [Server 35–77](../R/withhold_server.R#L35) | Give every launch a distinct key. Separate the pending attempt from the visible result. Cancel only the pending job. Swap on successful completion. |
| [Server 78 onward](../R/withhold_server.R#L78) | Check the saved run and study keys on keyboard or mouse selection. Recolor by original and refitted membership without moving points. |
| [Viewer](../R/withhold_ui.R#L38) | Read the saved result for the summary, [barcode arithmetic](../R/withhold_ui.R#L75), [score](../R/withhold_ui.R#L86) and [plots](../R/withhold_ui.R#L123). Deterministic horizontal offsets make tied observations visible without sampling. |
| [Export](../R/export_next.R#L90) | Check study ownership and reapply the same barcode aliases to cells and both endpoints of every edge. Exclude free-text warnings and run titles. Aliasing does not guarantee anonymity. |

### Applied rules and limits

- Fixed log keeps the target. Median log recomputes the median across the frozen cells after removing the row. Analytic Pearson recomputes the gene shares while preserving dispersion and clipping. scran re-estimates the pools and factors. SCTransform v2 refits the model and ranks residual variance. If another method inherited that ranking, the ranking step is repeated first.
- Keep QC fixed. A cell excluded earlier remains outside both fits. A measured zero stays available in the original table. A hidden gene contributes no row. An unavailable measurement cannot be silently filled with zero. An accepted correction remains an estimate, and its earlier fit may already have used the hidden feature.
- The study stops if the new matrix would leave an empty cell or fail to support the fitted PC count. Review the listed IDs or choose a compatible model on both sides. No automatic deletion or sampling is used.
- The ordinary comparison follows one measured ID in the active group. The guided lesson alone starts with the PPBP/PF4 removal. Changing the inspected trial group changes the coloring and the lost/gained rows. The parent, its normalized history and maps are unchanged. Refitting or replacing the applied analysis can retire a study. Save the download before changing analyses.

In **Compare & export**, look in `after_pca/`. The four files are `withhold_cells.csv` for the observations, original and trial clusters and reference display scores, `withhold_clusters.csv` for all competitors, `withhold_links.csv` for directed destinations by status, and `withhold.json` for the recipe and summaries. Only one completed study is carried at a time. Keep the source data and matching library versions to rerun it.

## What the checks establish

**Public observations.** An independent dense log calculation and `prcomp` on the small panel reproduced the PCA pairwise distances to within 5 × 10⁻¹⁴ for the four masks above. The worksheet's nine IDs and the 80 individual GP9 deviance terms matched. With seeds 42 through 51, Leiden recovered the nine at all four settings. The interactive seed check uses a single repeat on each graph. Its adjusted Rand index compares the entire partition. A degenerate comparison may be undefined.

**Larger public integration check.** In the bundled PBMC1k capture, 1,064 retained cells have 63 counts of GP9 (`ENSG00000169704`). It lies outside the selected 100 PCA genes. Withholding it still removes counts from the normalization input. The live test checks fixed and median log, Pearson, scran and SCT, then removes the leading SCT gene after switching to Pearson to exercise reranking. These checks test numerical agreement with separately constructed transformations and PCA on the resulting genes. They provide no independent cell-type labels.

**Synthetic regressions.** Deliberately tied, disjoint, merged, split, renamed and singleton groups test exact set arithmetic. Fabricated empty columns, missing observations, duplicate symbols, low rank and a restricted memory budget test error handling. A delayed job tests stale events and cancellation. These are software checks.

**Biological interpretation.** [Lee et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10099319/) report PPBP, GP9 and PF4 among platelet markers in a different cohort. This motivates the description *platelet-like*. The nine were selected on a limited panel, and other features may encode similar information. A result here cannot prove a cell identity, a mechanism, a perturbation effect or a condition difference. Validate in independently labeled samples with replicated donors before making biological claims.

**Separate exploratory check.** In an offline sweep after PPBP/PF4 removal, all 228 individual omissions kept the nine intact under both Ward and Leiden. A post hoc panel of 42 genes chosen for reducing separation left 237 counts in the nine. The matching Ward group gained eight outsiders and Leiden gained ten. Selection on those same data and the large loss of counts confound that comparison. Matched controls for abundance, detection, removed counts and population are still needed. This panel is outside the single-gene interface.

## Reproduce the focused checks

From the application root with the persistent local runtime, run the following commands. Chrome and installed optional methods are required for the last two.

```sh
# Use the project's installed packages, including private libraries in paths containing spaces.
export R_LIBS="$(Rscript --vanilla -e 'source("R/setup_plan.R"); pl_setup_environment(); cat(paste(.libPaths(), collapse=.Platform$path.sep))')"
Rscript --vanilla tests/withhold-refit.R
Rscript --vanilla tests/withhold-study.R
Rscript --vanilla tests/withhold-session.R
Rscript --vanilla tests/withhold-refit.R --cross-method
CHROMOTE_CHROME="/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" Rscript --vanilla tests/e2e/test-withhold.R
```

The original application lacked the refit function, controls and session result. The baseline browser check confirmed the nine barcodes before failing on the missing actions. The [refit tests](../tests/withhold-refit.R), [study tests](../tests/withhold-study.R), [session tests](../tests/withhold-session.R) and [Chrome journey](../tests/e2e/test-withhold.R) distinguish a computation, a session transition and a visible interaction.
