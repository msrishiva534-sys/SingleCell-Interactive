# Phase 3B · How much does the group depend on a panel of genes?

**The nine cells stayed together, but other cells joined them.** In the small PBMC example, removing 42 ranked genes after PPBP and PF4 left 237 of 1,438 counts across the nine cells. At the same settings, the best Leiden group gained ten outsiders and Ward gained eight. These are local calculations on the bundled observations. The underlying panel, group and ranked genes were all selected on the same data.

## Try both experiments

1. In **Explore my data**, load the small **PBMC example** and **Run through PCA**. Keep all 80 cells, a fixed target of 10,000, the default feature budget and 30 standardized PCs. In **Neighbors**, build the graph on 30 PCs with 15 Euclidean neighbors. In **Clusters**, run Leiden at resolution 1 and seed 42.
2. Find **Withhold several genes together**. Click **Run ranked panel**. This uses the first 42 entries from a fixed ranking of the 228 genes left after PPBP and PF4. Repeat with 16, 17 and 41. The starting cohort and group are the same each time.
3. To start afresh from the active fit, select a group and choose two or more exact feature IDs under **Custom panel from the active fit**. Choose **Run custom panel**. Try PPBP and PF4 together. This one starts with the full 230 measured genes, leaving 1,438 of the original 2,026 counts in the nine. You can also use your own count matrix and selected Leiden group.
4. Inspect the frozen scores, original observations, group overlaps and candidate control sets. Select a barcode from **Every retained cell and its counts**. Open **Genes and their contributions** to see the panel rows for that cell. Keyboard users can press Enter on a cell row. Switching the inspected refitted group only changes the comparison view.
5. The default uses five proposals of each kind. Set **Draws per strategy** to 100, **Control seed** to 42 and **Tolerance** to 10% to repeat the full historical comparison and the new matching attempts. Draws take time, especially with package-based normalization. **Cancel comparison** stops that worker and preserves the last successful study.

The [single-gene comparison](PHASE3A-WITHHOLDING.md) still starts from its own reference. A new successful study replaces the previous result. Download a result before changing the applied analysis or replacing the study.

## Follow the counts

For barcode `ATCATCTGACACCA`, the initial pair removes 36 PPBP and 14 PF4 counts. This gives **168 − 36 − 14 = 118**. Of the 42 further genes, 26 are detected here. They contribute 108 counts together, leaving **118 − 108 = 10**. That cell is still retained. A cell left with no counts would stop the target refit. A failed control remains listed without a score.

| Reference cells | Available counts | Removed | Left | Positive gene–cell pairs |
| --- | ---: | ---: | ---: | ---: |
| Frozen nine | 1,438 | 1,201 | 237 | 213 / 378 |
| Other 71 | 17,597 | 4,444 | 13,153 | 826 / 2,982 |
| All 80 | 19,035 | 5,645 | 13,390 | 1,039 / 3,360 |

The panel removes **83.52%** of the counts in the nine and **25.25%** outside. One detection is one positive gene in one cell, so the nine have 42 × 9 = 378 opportunities. A gene with 30 counts in one cell contributes one detection. In a corrected analysis the matching statistics use the accepted estimates. Imported observations remain in separate columns.

For cell i, let nᵢ be the sum across reference rows and yᵢ the sum across the panel. The new depth is nᵢ − yᵢ. The strict rerun first removes all selected rows together, then recomputes normalization, ranking, PCA, graph and Leiden on the unchanged cohort. Repeated single-gene results cannot be added to predict the new partition.

The pooled share is p = 5,645 / 19,035. The selected cell's expected count is μ = 118p ≈ 34.9939585 under a constant-share model. Its descriptive deviance is

```text
2 × [108 ln(108 / μ) + 10 ln(10 / (118 − μ))] ≈ 201.095886
```

The pooled marker value uses ln(1 + 10,000 × 108 / 118) ≈ 9.12189623. The AUC compares this pooled log scale across all nine-by-71 pairs, giving ties half credit. It is 639 / 639 = 1 here. PCA still ranks individual genes using the applied rule. An excellent score on the selected cells does not identify a causal gene.

## Why compare different panel sizes?

The teaching list comes from the original nine-cell worksheet. Start from the 228-gene fit. Freeze the nine barcodes in the Ward group containing the anchor and verify that the reference Leiden group has the same IDs. Leave out one gene at a time and fit a fresh, centered and standardized 30-PC analysis. For each such fit, average the score vectors within the nine and within the other 71. Rank the omitted genes by the Euclidean distance **left** between the two centroids, smallest first. Original feature order resolves ranking ties. The resulting ordered list is fixed for the lesson. The [replay](../tests/panel-replay.R#L6) regenerates the order from the original matrix so an interactive click does not need to perform 228 fits.

Each row below removes the indicated number of genes together from the 228-gene reference. A Jaccard overlap is the number of shared barcodes divided by the number of distinct barcodes in either group.

| First genes withheld | Counts left in nine | Best Leiden overlap | Best Ward overlap |
| ---: | ---: | ---: | ---: |
| 1 (GP9) | 1,401 | 9/9 | 9/9 |
| 16 | 736 | 9/9 | 9/9 |
| 17 | 714 | 9/19 | 9/9 |
| 41 | 238 | 9/19 | 9/9 |
| 42 | 237 | 9/19 | 9/17 |

The first nonexact membership occurs at different positions under these two algorithms. The change from 41 to 42 removes only one additional count **inside the nine**. Removing the row can alter many other cells, their normalization, the PCA basis and graph edges. The transition gives no biological threshold and does not establish that the last gene drives the group.

At 42, Leiden retains 9 of 9 and adds 10, giving 9 / (9 + 19 − 9) = **0.4737**. Ward retains 9 and adds 8, giving **0.5294**. Leiden uses the graph. Ward uses five groups cut from the hierarchical tree. Neither uses the UMAP display. The frozen plot lets you locate the gained cells on the same reference axes. Across the cohort, 862 of 1,200 directed neighbor choices survive. From the nine, 125 of 135 survive, including all 72 directed links between members.

## What counts as a fair comparison?

**Equal size.** Uniform sets draw the same number of distinct measured rows without replacement within a draw. They can overlap the target. The 100 seeded historical sets shared 3 to 16 genes with the 42, median 8. All recovered the original group in both methods. They left **827–1,386 counts, median 1,172**, versus 237 after the targeted removal. This baseline answers what happened for those same-size sets. It does not isolate which specific genes matter at equal signal loss.

**Disjoint matching.** A candidate control cannot contain a target gene or repeat a gene within the set. The matching code compares total counts and positive gene–cell detections overall, inside and outside. If you supply group labels, it also checks each observed label within each side. The number of opportunities is fixed by the same panel size and cells in each scope. Matching count sums at equal size therefore compares total signal as well as average abundance in that scope. This does not ensure a match for each gene's full expression distribution or each cell's exact lost depth.

1. For each gene, form a vector of counts and detections over those scopes. Transform each entry with ln(1 + value).
2. Visit target genes in seeded random order. Pair each with an unused disjoint candidate minimizing the sum of squared differences across vector entries. Sample uniformly among equally close unused genes, including ties crossing the cached cutoff.
3. Sum the original counts and detections per proposed set. For each metric require `abs(actual − target) ≤ tolerance × target`. A target of zero requires exactly zero. The displayed error there is the absolute excess. The overall match requires every test to pass.
4. Refit every uniform draw and every passing proposal with the same biological cohort and applied algorithms. Mark proposals that miss a constraint **unmatched** and failed refits **failed**. Both lack an outcome score. Flag repeated sets. Medians include completed repeats, which do not constitute independent biological replicates.

For the historical target, 10% tolerance requires at least **ceiling(0.90 × 1,201) = 1,081** counts inside the nine. Every one of the remaining 186 genes together contains only **237**. This bound alone proves the requested disjoint match is impossible. A greedy search missing a match in other cases is much weaker evidence. It may simply have missed a feasible set.

A deliberately selected positive software test uses AIF1 and IFITM2 in the active 230-gene reference. With the nine selected, CTSS and FCER1G formed a disjoint comparison with 3 versus 3 counts inside, 543 versus 564 outside and 93 versus 102 total detections. It met all six default checks. This verifies the scored-control path. It does not independently validate a cell type.

**Research context.** [scDRS](https://pmc.ncbi.nlm.nih.gov/articles/PMC9891382/) uses control sets matched for size, expression mean and variance. [Adjusted Neighborhood Scoring](https://pmc.ncbi.nlm.nih.gov/articles/PMC12951948/) compares expression-matched control genes and evaluates the effect of dataset composition. Both are gene scoring methods. SingleCell Interactive's combination of count loss, detection, membership strata, a greedy search and an adjustable 10% default is an exploratory design choice. It has no calibrated significance level. The selected group and ranking reuse the same observations, a concern related to [post-clustering inference](https://pubmed.ncbi.nlm.nih.gov/31521605/). [Platelet marker work in another cohort](https://pmc.ncbi.nlm.nih.gov/articles/PMC10099319/) supports the platelet-like interpretation. Independent labels, replicated donors and a held-out dataset would make the biological check stronger.

## Label files, saved results and privacy

**Match within supplied cell types** accepts tab-separated `capture`, `barcode` and `group` columns. Use the displayed capture ID. Provide one unambiguous label for every retained barcode. The app aligns by barcode and rejects wrong captures, duplicated IDs and missing retained labels. A supplied group might itself have been inferred from these genes. Only the researcher can establish its independence. With no supplied labels the app compares frozen group membership, with no claim of matching true cell types.

Use **Compare & export** before replacing the study. In `after_pca/`, the existing cell and edge files still describe the trial against its frozen reference. For panels the per-cell input column is the **sum** of the withheld rows. New files include the following.

| File | Contents |
| --- | --- |
| `withhold_panel.csv` | Ordered target IDs, imported and accepted counts and detections on both sides |
| `withhold_controls.csv` | One row per attempt with balance status, overlap with target genes, refit status and calculated outcomes |
| `withhold_balance.csv` | Numerators, cell counts, errors and pass flags by attempt, scope and metric |
| `withhold_control_genes.csv` | Attempt ID and the actual rows proposed, including unsuccessful candidates where available |
| `withhold_ward.csv` | All Ward overlaps for the guided example only |
| `withhold.json` | Applied models, feature IDs, matching rule, chosen tolerance, control seed and draws |

The cell file uses numeric label codes for the matching strata. Keep the group dictionary separately if you need to interpret them later. The local details panel shows the key. Free-text errors and label names stay out of these files. Default barcode aliases apply to both endpoints of directed links. Aliasing is not a guarantee of anonymity.

## Implementation walkthrough

The earlier action accepted one ID, so it could only estimate the effect of one omission at a time. The panel action passes the full ID vector to the same strict refit. In the lesson, the initial two IDs are added back to the removal list on every trial. Nothing mutates the active counts.

```r
trial <- pl_withhold_refit(a, graph, partition, c(initial, gene))  # Omit all selected rows together.
new <- trial$partition$membership                                 # Read the new Leiden groups by cell.
matches <- pl_withhold_matches(old, new, group)                    # Compare complete memberships by ID.
```

| Source | What the lines do |
| --- | --- |
| [panel_study.R 3–36](../R/panel_study.R#L3) | Define the historical order. Check exact IDs, draw bounds, memory and label coverage before passing the inputs to the worker. |
| [panel_study.R 39–61](../R/panel_study.R#L39) | Sum panel rows per cell and counts per gene. Keep imported observations distinct from any accepted correction. |
| [panel_controls.R 3–51](../R/panel_controls.R#L3) | Build sparse summaries across the measured gene universe and frozen subsets. Budget allocation before constructing the matching tables. |
| [panel_controls.R 52–112](../R/panel_controls.R#L52) | Bound possible signal removal. Compute nearest unused candidates, include all cutoff ties and preserve the caller's random-number generator. |
| [panel_controls.R 113 onward](../R/panel_controls.R#L113) | Audit every proposal, including repeated sets, exact-zero targets and insufficient pools. |
| [panel_study.R 63 onward](../R/panel_study.R#L63) | Evaluate eligible controls one at a time and retain summary statistics. Keep failure messages in local memory. |
| [withhold_study.R 56 onward](../R/withhold_study.R#L56) | Fix the reference, refit, compare membership and check all depths. Use the saved log target for pooled marker scoring even when PCA used residuals or scran. |
| [withhold_server.R 35 onward](../R/withhold_server.R#L35) | Validate uploads and separate a panel draft, a cancellable worker and the last complete result. Discard stale work on applied-analysis or label changes. |
| [panel_ui.R 53 onward](../R/panel_ui.R#L53) | Display observed counts, Jaccard numerators and denominators, scoreable controls, unmatched attempts, the label key and selected-cell rows. |
| [export_next.R 110 onward](../R/export_next.R#L110) | Recheck current ownership and produce the joined cell, edge, recipe and panel tables with the same identity policy. |

## Focused verification

From the application root in the persistent Mac runtime, run the checks below. The replay performs 228 independent single omissions and 100 equal-size control refits. The Shiny and Chrome tests include cancellation and changes in the active study.

```sh
# Use the project's installed packages, including private libraries in paths containing spaces.
export R_LIBS="$(Rscript --vanilla -e 'source("R/setup_plan.R"); pl_setup_environment(); cat(paste(.libPaths(), collapse=.Platform$path.sep))')"
Rscript --vanilla tests/panel-controls.R
Rscript --vanilla tests/panel-study.R
Rscript --vanilla tests/panel-replay.R
Rscript --vanilla tests/panel-session.R
CHROMOTE_CHROME="/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" Rscript --vanilla tests/e2e/test-panel.R
```

The initial regressions failed on missing panel and control helpers and missing browser actions. Later checks identified premature selection among tied candidates, restoration of nondefault RNG settings, and a missing marker-scale target after a switch to Pearson. The regression comparing every inside/outside pair checks the correction directly.

**Evidence limits.** The small PBMC results and the larger PBMC1k checks use real expression observations. The supplemental PBMC1k label assignments, artificial low-depth cell, tied-gene matrices and randomized partition checks test software behavior. They provide no independent biological truth. The six larger method paths include Pearson after SCT feature ranking. All start from accepted count layers. Re-estimating upstream ambient corrections is a separate experiment.
