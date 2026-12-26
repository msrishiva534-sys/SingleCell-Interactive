# Can a stable score hide a change in group membership?

**Try steps 34, 35 and 36.** All three keep the same nine platelet-like cells in a group of 19 at Leiden seed 42. At step 35 all ten accompanying cells change. At step 36 the first ten return. Looking only at the fraction 9/19 misses both exchanges.

## Try the experiment

1. In **Explore my data**, load the small PBMC example, keep all 80 cells and run through PCA. Use the default 10,000 target, all 230 measured genes and 30 scaled PCs. In **Neighbors**, build the graph on 30 PCs with 15 Euclidean neighbors. Run Leiden in **Clusters** at resolution 1 and seed 42.
2. Under **Withhold several genes together**, enable **Trace every removal step in two orders**. Leave the comparison on **Reverse order** and run the ranked 42-gene panel. The earlier [GP9 experiment](PHASE3A-WITHHOLDING.md) and [joint panel comparison](PHASE3B-PANELS.md) remain available.
3. Click the plot or move the slider with the arrow keys. The vertical line selects a step. A diamond flags a change in the best group's members compared with the preceding step, even on a flat line. Inspect **Which cells changed**. Search for `ATGCCAGAACGACT` and `AGAGATGATCTCGC` at steps 34–36. The first leaves and the second joins at 35.
4. Change **Measure** to **Original members recovered**. Follow the flat lines back to **Jaccard overlap**. Switch order and try step 37. These controls read saved results. The original PCA, graph, clustering and the full panel comparison stay fixed.
5. For a custom study, choose a group and select 2–42 exact feature IDs in order. Start **Run custom panel**. This comparison starts at the active analysis, including any accepted correction. It follows two Leiden seeds. Ward is reserved for the small guided lesson to avoid quadratic distance matrices on uploads. A seeded shuffle can reproduce the original order by chance. The app reports this case.

## What each point means

Freeze the cell IDs, the applied settings and a reference group A. In the lesson, first withhold PPBP and PF4. Check that the five-group Ward cut and the Leiden group containing `ATCATCTGACACCA` identify the same nine IDs among the 80 cells. That leaves 228 measured genes and 1,438 counts across the nine at step zero.

Each step removes a longer prefix of the **same ordered list** from the accepted matrix before recomputing totals, normalization, feature selection, PCA, the neighbor graph and Leiden. Only the prefix changes. Every fit retains all cells. The alternative order may remove very different amounts of signal by the same step. The endpoints use identical gene sets and share the same fits. The shuffle and reverse paths are order checks. Random and disjoint controls from Phase 3B still apply only at the full endpoint.

For every new group B count the shared cells s. The reference size is a and the new size is b. Choose every group that maximizes Jaccard, then ask all three questions of that **same** match.

| Question | Calculation | Leiden at 42 | Ward at 42 with five groups |
| --- | --- | --- | --- |
| How many original members stayed together? | s / a | 9 / 9 = 100% | 9 / 9 = 100% |
| How much of the new group comes from the original? | s / b | 9 / 19 = 47.37% | 9 / 17 = 52.94% |
| How similar are the sets? | s / (a + b − s) | 9 / (9 + 19 − 9) | 9 / (9 + 17 − 9) |

The second measure is called `purity` in the CSV. Here it only describes original membership. An independent cell-type measurement would answer a different question. At step 35 the adjacent groups themselves share 9 / (19 + 19 − 9) = **9/29**. The plot uses the fixed reference, so the plotted value at this step remains **9/19**.

Ties can hide different recoveries. In a synthetic example, the reference contains A, B and C. One new group contains A alone, another contains B, C, D, E and F. Both have Jaccard 1/3 since 2/6 = 1/3. They recover 1/3 and 2/3 respectively. The plot shows all tied points and breaks the connecting line. An ambiguous match at either end of a transition leaves entry and exit counts undefined.

## What happened on these cells?

| Setting | First change in ranked order | First change in reverse | Final match |
| --- | --- | --- | --- |
| Leiden seed 42 | Step 17, MYL9 | Step 37, SPARC | 9/19 |
| Leiden seed 43 | Step 17, MYL9 | Step 37, SPARC | 9/19 |
| Ward, five groups | Step 42, HLA-DPB1 | Step 42, GP9 | 9/17 |
| Ward, six groups | Exact throughout | Exact throughout | 9/9 |

At the first ranked Leiden change, 1,438 − 724 = **714** counts remain in the nine and 1,021 of 1,200 directed links remain across all cells. The first reversed change leaves **573** counts and 979 links. The final step leaves **237** counts and 862 links. At seed 43, ranked overlap rises from 9/20 to 9/19 between steps 41 and 42. More removal can increase agreement.

[R's Ward.D2](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/hclust.html) starts with Euclidean distances in PC space. We cut its tree at five groups for the historical comparison and separately at six, the initial Leiden group count. Each cut stays fixed. [Leiden](https://r.igraph.org/reference/cluster_leiden.html) optimizes modularity on the weighted graph here. At seed 42, the number of groups shifts from six to five. Equal numbers of groups do not guarantee equivalent resolutions. Neither method uses the UMAP view.

**Interpretation.** The five-group Ward solution resisted entry of outsiders longer under these specific settings. All settings kept the nine together. A stable method can overlook genuine differences. [Hennig's cluster stability study](https://www.sciencedirect.com/science/article/pii/S0167947306004622) discusses this problem for resampling and Jaccard matching. The ordered gene-removal experiment here is a separate exploratory design. The group, ranking and restricted gene panel reuse the same observations. No particular gene, threshold, mechanism or cell type is established by a transition.

## Follow the implementation

Previously a study recorded the full joint omission only. The optional curve now retains the intervening assignments and compares them by barcode. The accepted expression matrix remains unchanged. A failed required step stops the scan and leaves the preceding successful experiment available.

```r
m <- pl_withhold_matches(reference, trial, group)  # Count shared IDs for every candidate group.
m$recovery <- m$shared / m$n_before                # How many of the frozen members stayed?
m$purity <- m$shared / m$n_after                   # How much of the match came from that group?
```

| Code | What to follow |
| --- | --- |
| [curve_study.R 2–22](../R/curve_study.R#L2) | Validate the request, budget both paths and choose one permutation with the recorded seed. Restore the caller's RNG state. |
| [curve_study.R 25–31](../R/curve_study.R#L25) | Keep all Jaccard candidates and add the two fractions above. |
| [curve_study.R 33–62](../R/curve_study.R#L33) | Freeze the cohort and Ward cuts. Walk through the two orders, recompute each interior point from the parent and reuse that graph for the next seed. |
| [curve_study.R 63 onward](../R/curve_study.R#L63) | Store memberships by barcode, then count adjacent changes by set difference. Keep scalar fit summaries instead of saving 86 graphs. |
| [withhold_study.R 147 onward](../R/withhold_study.R#L147) | Attach the complete scan and its reproduction settings to the endpoint. Record step-zero warnings on a custom path. |
| [withhold_server.R 87 onward](../R/withhold_server.R#L87) | Pass only applied controls into the cancellable worker. Replace the selected step only on a successful result. |
| [curve_ui.R](../R/curve_ui.R) | Build the controls, display per-method traces, calculate each cell's remaining accepted depth in the selected order and expose competing groups. |
| [export_next.R](../R/export_next.R#L110) | Check the cell and fit order. Use the existing alias policy for the new tables. |

In **Compare & export**, join the `key` in `withhold_curve.csv` to the corresponding column of `withhold_curve_cells.csv`. Join rows to `withhold_cells.csv` by barcode. `entered` and `exited` apply to unique successive best matches only. The curve's split and merger flags use the fixed starting Leiden partition for every series. The earlier `withhold_ward.csv` uses the starting Ward partition. The nine target IDs agree. The other groups need not agree. `withhold.json` records both orders, seeds and cuts. Local warning text stays outside the export.

## Verification

```sh
# Use the project's installed packages, including private libraries in paths containing spaces.
export R_LIBS="$(Rscript --vanilla -e 'source("R/setup_plan.R"); pl_setup_environment(); cat(paste(.libPaths(), collapse=.Platform$path.sep))')"
Rscript --vanilla tests/curve-study.R
Rscript --vanilla tests/curve-session.R
CHROMOTE_CHROME="/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" Rscript --vanilla tests/e2e/test-curve.R
```

Initial regressions found no scan argument, session result or opt-in control. A later synthetic warning exposed a lost step-zero diagnostic. Independent local calculations using R 4.6.1, uwot 0.2.4 and igraph 2.3.3 checked 344 partitions, 27,520 assignments, 1,922 candidate rows and 336 transitions. The wider sensitivity audit used ten Leiden seeds and three Ward settings, including a diagnostic cut changing with the group count. Only the two fixed cuts appear in the lesson.

Additional probes checked the 1,064-cell PBMC capture with six normalization and feature-selection combinations. Synthetic corrections, manufactured ties, a singleton, a one-group result and an identical permutation test software safeguards. They supply no cell-type truth. The private audit files stay outside the repository.
