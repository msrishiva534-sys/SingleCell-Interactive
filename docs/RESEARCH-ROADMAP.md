# Would the same cells group together if I changed the analysis?

Suppose a small group of cells expresses a marker you care about. You want to know whether those cells also look alike across the rest of their genes. Start by saving the group you found. You can then change one decision and ask **which of those same cells still belong together**.

## How do I make a fair comparison?

1. In **Explore my data**, open your matrix, review quality control and select **Run through PCA**. In **Neighbors**, click **Build graph, maps and clusters**. Each cell picks other cells with similar gene expression patterns. We call those cells its *neighbors*.
2. In **Compare & export**, choose **Freeze baseline**. This saves your starting counts, cells, selected genes, neighbors and groups for comparison.
3. Select **Normalization alone**. Start with **Repeat baseline fit**. Identical inputs and settings should recover every neighbor under the same deterministic calculation. If they don’t, check the versions, seeds and settings before interpreting any further changes.
4. Try **Median log**. Inspect **Links kept**. If cell A picks B and B also picks A, that’s two choices. With 80 cells and five choices per cell, there are 400 to check.
5. Open a completed attempt. Choose a barcode and inspect who stayed, who appeared and who left. Open **Do the methods agree?**. A large population can drive the overall score while a small group disappears.
6. A comparison does not replace your active analysis. To switch, go back to **Normalize**, preview your choice, give it a name and choose **Use for analysis**. **Return to previous run** restores the earlier fit and its saved graph. Save the preview history before changing datasets.

## How much difference can normalization make?

Here’s what we saw in the bundled **PBMC 1k** blood dataset. After quality control, each of the 1,064 cells chose 15 neighbors. We compared all 15,960 choices with the original log calculation at 10,000. For this comparison we kept the same 2,000 genes, 30 principal components, straight-line distance (Euclidean) and seed (42).

| Trial | Neighbor choices that stayed the same |
|---|---:|
| Repeat the original run | 15,960 of 15,960 |
| Log with the median total | 14,752 of 15,960 |
| Freeman–Tukey square root | 13,536 of 15,960 |
| scran | 10,913 of 15,960 |
| SCTransform v2 | 8,548 of 15,960 |
| Analytic Pearson residuals | 7,450 of 15,960 |

A higher number means a closer match to the starting analysis. Matching it perfectly would also preserve any bias it had. Try to find a group that changes and ask whether a separate measurement, such as a surface protein, supports one interpretation. The [independent checks](INDEPENDENT-VALIDATION.md) use a different dataset for that question.

## Keep a marker in PCA

A gene can miss the cutoff for PCA and still be relevant to your hypothesis. Choosing it in **Gene** lets you see the counts. Choosing **Always include** asks the app to give it a role in deciding which cells are similar.

On the 80-cell panel, open **Feature and PCA settings**, set the top count to 5 and the PC count to 3 and click **Run through PCA**. In **Select features**, choose GP9. It ranks 83rd by count deviance, a score for how poorly one common gene share explains the counts across cells. The ordinary cutoff leaves it out. Its measurements are still available to inspect.

1. Build the graph and clusters and freeze this run under **Compare & export**.
2. Choose **Always include GP9 in PCA** in **Select features**, or search the sidebar for several markers. Check the ID when two rows share a name. Add LYZ as well. Run through PCA again and rebuild the graph and clusters.
3. The five original genes remain. LYZ already ranked second. GP9 adds one row, so six distinct genes enter PCA. The counts, totals and deviance ranks stay fixed. Check the same barcodes against the saved baseline. Use **Let rank decide** or remove names in the sidebar to reverse the choice, then rerun.
4. A changed group suggests dependence on the marker. A marker used to construct the group cannot independently confirm its identity. Compare an independent label or measurement when available.

You can repeat this on an upload. Ties at the cutoff remain included. A constant gene cannot separate cells, and a zero-total gene has no defined Pearson residual. SCTransform requires a fitted residual for every requested marker and explains a missing fit. Return to the original run to edit the list after adopting another normalization. Explicitly withholding a marker overrides inclusion for that experiment. Removing it from PCA only keeps its counts in totals. Removing it from counts also rebuilds the totals.

## Which decision did I change?

| Question | What changes | What stays fixed |
|---|---|---|
| Could the transformation alone matter? | Recalculate expression values and fit PCA again. | Original input for this run, cells, gene IDs, scaling, number of axes, distance, neighbor count and clustering settings. The trial stops if it can’t keep the requested genes or axes. |
| Would a different workflow give a different answer? | The transformation, choice of genes and their weights may change together. | Input counts and included cells. |
| Could a different step matter? | Choose a feature, gene removal, graph, clustering or annotation comparison under **Another step**. | Same capture. To compare different cell lists or corrected counts, compare two saved runs from it. |

The optional **Freeman–Tukey** transform changes how much large and small differences affect the result. To compare it with the log, use the same target and genes. To compare the **Wagner-inspired** workflow as a whole, allow it to change those choices too.

<details>
<summary>Which genes, calculations and settings does each workflow use?</summary>

The original log calculation remains the default. The **Freeman–Tukey** option in Normalize first multiplies the raw gene count by the current target divided by the cell total. For that scaled count x, it computes √x + √(x + 1) − 1. For cell 24 in the small blood panel, LYZ accounts for 49 of 231 counts. At target 180, x = 49 × 180 ÷ 231 ≈ 38.1818. This gives an unshifted value of 12.43868 and a shifted value of 11.43868. Subtracting one preserves sparse zeros. Centering each gene removes that constant.

The **Wagner-inspired** option changes several decisions. It uses the median total, all varying genes, centering without division by each gene’s standard deviation and Euclidean distance in PC space. Check the included and excluded gene IDs before adoption. A memory limit stops the operation without switching to a smaller list. The [published implementation](https://github.com/yanailab/knn-smoothing/blob/master/knn_smooth.py) provides the preprocessing reference. The app does not run that algorithm’s iterative smoothing or reproduce [Galapagos](https://doi.org/10.1101/770388), t-SNE or DBSCAN.

The other complete workflows use [count deviance](https://doi.org/10.1186/s13059-019-1861-6) for log and ordinary Freeman–Tukey, a modeled variance trend for scran and residual variance for Pearson and SCTransform v2. A change in grouping in this mode cannot be assigned to the transformation alone. [Ahlmann-Eltze and Huber](https://pubmed.ncbi.nlm.nih.gov/37037999/) compared transformations across specific datasets and tasks. The app makes no universal ranking from that work.

</details>

## Are differences in RNA totals driving the groups?

Inspect the depth plot. Each dot is a cell. Moving right means more captured RNA counts. Moving up means a larger value for the selected gene or principal component. A clear slope is a clue that the analysis still tracks total counts.

Check whether the slope remains **within** a cell type, batch or donor. Activated cells may genuinely contain more RNA. A batch where capture worked better could look similar on this graph. If every treated sample came from a different batch than every control, these data alone can’t separate treatment from batch.

In the group comparison, follow a row of the original group into the new groups. Entries spread across columns indicate a split. Several rows feeding one column indicate a merger. Check who left the analysis as well. A rare group might have disappeared during filtering.

<details>
<summary>How does the app calculate agreement?</summary>

- **Depth.** Move right for cells with more measured RNA. Each dot is one cell. Height is a PC score or the selected gene’s value. Spearman correlation compares ranks. For the combined graph space, fit a straight line against log total for each coordinate, sum the squared fitted departures from each coordinate’s mean and divide by their total squared spread. Cosine graphs use unit-length score vectors. A small association can hide opposing patterns in different populations. A large one can reflect activation or cell size.
- **Donors and batches.** Use a [sample sheet](RESEARCH-DE.md) before freezing. Inspect the pattern within each group, then ask whether the group averages differ. The between-group share divides the sum of group size times squared distance of the group mean from the overall mean by total squared distance from that mean. Missing labels stay outside both sums. Biology and batch can be inseparable in a particular study.
- **Membership.** The adjusted Rand index compares which cell pairs share a cluster, allowing for chance. A split sends members of one original group to multiple new ones. A merger brings cells from several original groups together. Inspect the counts, especially for small groups. Use the shared cells for pair comparisons. Check losses and gains separately so removing a difficult group cannot look like better agreement.
- **Different methods.** Each successful attempt is compared with the first successful attempt on that baseline in the same mode. A cell counts once if any neighbor set or set of group mates differs. Reordering neighbors or renaming clusters cannot produce a difference. The gene table ranks changes in the sum of squared PCA loadings over the graph dimensions. A gene left out of a fit has zero weight there. Weights flag candidates for follow-up. They do not identify a causal gene.

</details>

## What if the difference came from an earlier decision?

For quality control, ambient RNA or doublets, save the baseline first. Change a single review decision or apply a correction or exclusion. Rebuild the analysis, choose **Another step** and compare the current run with the frozen one. Inspect both settings if more than one choice changed. The same barcode in two different captures cannot serve as a match.

For feature selection, change the gene budget. For withholding, choose between excluding a gene from PCA while retaining it in cell totals and removing it before recalculating totals, rankings and normalization. For graph experiments, change the number of fitted PCs used, distance rule or number of neighbors. Changing only Leiden resolution should keep the graph links. For annotation, compare two saved label sources for the same set of cells. A missing or undecided label is never counted as an agreement.

For **Compare cell type labels**, the main table gives the number of changed calls among cells with a definite label from both sources. A label missing from either side counts as unpaired. The graph stays fixed by design, so a perfect link score would tell you nothing about agreement between labels. Inspect the individual calls before interpreting a change.

## Keep a record

The trial table includes canceled and unsuccessful runs. A failed row has no score. Read the reason under the table. If a method needs more cells than the current example provides, you can select a larger matrix or a method appropriate to the current one.

Download the comparison before changing datasets. The default download leaves out identifiers, detailed rows and free text. **Include real barcodes** adds the settings, individual cells, gene weights, neighbor IDs, group changes and failed attempts. Keep these files private and save the original matrix for a repeat analysis.

Continue with the [four normalization experiments](RESEARCH-GUIDE.md), [reduced capture and independent evidence](RESEARCH-SENSITIVITY.md), [sample-level differential expression](RESEARCH-DE.md) and [independent data checks](INDEPENDENT-VALIDATION.md).
