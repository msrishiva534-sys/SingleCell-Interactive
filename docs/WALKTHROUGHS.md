# Follow a cell from its original counts to a cell type

You might see more counts for a marker in one cell than another. Before giving those cells different labels, check how much RNA you measured in each, whether the difference repeats in other cells and which genes placed them together.

Start with [your own data](#opening-your-own-data) or [a built-in example](#how-much-of-one-cell-does-the-plot-show). For a paper-and-pencil introduction, choose **Learn** in the top menu. Each bag represents one cell. Each pencil represents one recorded count. Change a quality rule and see which bags remain. The **PCA** tab in the top menu uses classroom data. Use **PCA inside Explore my data** for real cells.

To inspect the same counts across normalization methods, [compare the stencils with raw counts](NORMALIZATION-ADVISOR.md). For the separate experimental fit, enable **Advanced research tools** and [follow the surface walkthrough](NORMALIZATION-LANDSCAPE.md).

## Opening your own data

1. In **Explore my data**, open one capture. Use the three files in the 10x `filtered_feature_bc_matrix/` folder together (`matrix.mtx.gz`, `features.tsv.gz`, `barcodes.tsv.gz`) or upload one ZIP containing them. Older `genes.tsv` files also work.
2. For a count table, choose a single `.tsv` or `.tsv.gz`. The first line lists cell barcodes with an optional corner field. Each remaining row starts with a unique gene ID followed by tab-separated counts. [Check the table format](VALIDATION.md).
3. Check whether someone already identified the droplets containing cells. For an unfiltered matrix, supply those cell barcodes as well. If you don’t know the history, choose **Unknown**. Check the source records before confirming that these are original UMI counts. A UMI is a tag used to count captured molecules.
4. In **Import report**, compare the numbers of genes and cells with your records. The app sets aside antibody and other non-RNA rows before adding up RNA counts. In **Quality control**, check the mitochondrial gene prefix (`MT-` in humans, `mt-` in mice). If it matches no genes, that measurement is unavailable. A blank result doesn’t mean zero mitochondrial RNA.
5. Click a bar in a quality plot. The horizontal axis groups cells by the measurement shown below it. The bar height is the number of cells in that range. Read the listed barcodes and the reasons for any exclusions. A cell with many detected genes may be a large cell or two cells captured together. Check other evidence before excluding it.

Files stay on your computer when running the app locally. Shiny keeps uploads in temporary storage during the session. If import stops, use the field name and example in the message to check file dimensions, duplicate IDs, repeated coordinates or invalid counts. You need the original counts for a count model. A table of logged values cannot supply them.

## Does the higher count belong to a larger share of the RNA?

Choose **Run through PCA**. Pick your gene and a retained barcode at the top. In **Normalize**, pick a different barcode under **Cell B**. Each horizontal bar represents one cell. Its length initially shows the number of counts for your gene. Switch to **Share of total (%)**. The bars still represent the same two cells. Now they show how many of every 100 recorded counts came from the gene.

We uploaded the first 96 columns of the public 10x PBMC 1k matrix with all 33,538 genes. Of those 96 cells, 86 passed review. We deliberately picked a pair where the answer changed. Column numbers refer to this upload. Use barcodes to find the same cells in the full 10x PBMC 1k matrix.

| Cell | CD14 counts | All RNA counts | Share from CD14 |
|---|---:|---:|---:|
| A · column 47 · `AAGCATCCAGTCTTCC-1` | 4 | 15,971 | 0.0250% |
| B · column 22 · `AACAACCAGTAGTCCT-1` | 3 | 2,770 | 0.1083% |

A has one more CD14 count. Yet CD14 accounts for a larger share in B. In **How did we get these shares?**, follow the gene ID `ENSG00000170458` back to the row. Divide 4 by 15,971 for A and 3 by 2,770 for B. Multiply each by 100. With just three or four detections, one extra count can shift a percentage considerably.

Now open **Counts & models**. Across the 86 retained cells in this upload, 188 of 701,798 counts came from CD14. If every cell had this share, A would average 15,971 × 188 ÷ 701,798 ≈ 4.28 counts. Its four counts put the orange dot just below the horizontal zero line. We compared A with B first, then A with a reference made from all 86 cells. Your pooled reference will change if you open the full dataset.

**Try this with your own gene.** Pick two cells with different totals. Check whether the ordering changes. Then look across the other cells in **Trace a gene**. A single pair can show why the denominator matters. To argue that a whole cell type expresses more of this gene, look for the pattern in other cells and independent samples.

## How much of one cell does the plot show?

1. Choose **Explore my data → Load PBMC example**. This opens the 80-cell, 230-gene subset from SeuratObject. Keep the defaults to reproduce the [example screen](PBMC-PCA.png). The example resets QC and PCA settings and clears the previous fit and reference. Export any run you want to keep before switching data.
2. Select **Run through PCA**, then **Normalize**. The starting cell `ATGCCAGAACGACT` has 5 IL7R counts among 70 counts in the supplied genes. Scaling gives 5 ÷ 70 × 10,000 ≈ 714.29. The logged value is ln(1 + 5 ÷ 70 × 10,000) ≈ 6.57268.
3. Open **PCA** inside Explore. Keep two PCs. On the right, the dashed line connects this cell's reconstruction to the original point in the standardized gene space. Its length is √(306.13866 − 14.73714) ≈ 17.07. Select **Show the math** for the calculation. Try increasing the number of PCs and watch the distance shrink.
4. Across the 80 cells, the first two PCs keep 60.2809 ÷ 230 × 100 ≈ 26.21% of total variance. The remaining 73.79% is the share left out. The 230 here is the sum of the sample variances of 230 standardized genes, each with variance 1.

**Try the optional square root.** In **Normalize**, choose **Freeman–Tukey square root**. The app shows both transforms for the same count and target. To compare neighbors, build a graph in **Neighbors**, return to **Normalize** and click **Preview**. The log analysis stays active until you name the preview and choose **Use for analysis**. **Return to previous run** restores it. [Try the comparison with LYZ in cell 24](PHASE2C-METHODS.md#try-the-freeman-tukey-square-root).

The [bundled counts and their source](../data/examples/README.md) are separate from the classroom data. No Seurat installation or external example download is required. See [Phase 1 evidence](PHASE1-EVIDENCE.md) for limits on biological interpretation.

The left triangle measures distances on the two visible axes. The right triangle uses **all the components selected by the slider**. When you show PC1 and PC2 and keep exactly those two components, the diagonal on the left and the blue side on the right measure the same distance. Moving the slider changes the reconstruction. It doesn’t add axes to the plot.

For the cell above, those two components keep 14.73714 ÷ 306.13866 ≈ **4.81%** of its squared distance from the average cell. The **26.21%** shown for all cells comes from adding the squared distances across the whole panel before dividing. A picture that summarizes the main differences among many cells can miss much of what makes this particular cell unusual.

## Which cells still look alike on the map?

Choose **Load PBMC 1k (all genes)**. Export your previous results first. This 10x blood dataset includes 1,222 cells. The default quality checks kept 1,064 in our run.

1. Click **Run through PCA**. With the defaults the app selects 2,000 genes and calculates 30 patterns of expression. A cell gets a score for each pattern. Two cells can be close on the first two axes and differ on the other 28.
2. In **Neighbors**, choose **Build graph, maps and clusters**. Each cell picks its 15 closest matches using all 30 scores. Click a row to follow how the app squares each score difference, adds the 30 squares and takes a square root to get a distance.
3. Open **UMAP**. Each dot is a cell. These axes locate dots on a map. They don’t measure expression of particular genes. Select a dot and compare its nearest dots with the 15 cells it originally picked. Try **Fit again with the next seed**. This changes how the app draws the graph. The original neighbor choices stay fixed.
4. In **Clusters**, use **Run 0.25, 0.5 and 1.0** to change how finely the graph is divided. Read across one row of the comparison table. A row spread across several columns tells you that cells formerly grouped together have split. Click a count to check the actual barcodes.

The [calculation for a pair of cells](QC-GRAPH-REVIEW.md) explains why a close dot on a UMAP can be a poor match in the original graph. [Compare normalization methods](RESEARCH-ROADMAP.md) if you want to change how the original neighbors were chosen.

## Could a marker come from outside this cell?

Under **Artifacts → Ambient RNA**, choose the matched background droplets when available. RNA released by other cells can end up in a droplet alongside a cell. Choose a group you have reason to think should lack a marker. Check that assumption in your tissue.

- Each row in the preview is a gene. The horizontal scale counts molecules across the selected cells. Compare the original bar with the bar that would remain at the contamination fraction you selected. Moving the slider changes a hypothetical correction. It cannot tell you which individual molecules came from outside the cell.
- Choose **All retained cells** for the group. Change **Background profile** to **Called cells only (proxy)**. Now the same cells supply both the observation and your estimate of the background. If the group has 17 marker counts and you multiply its own marker share by its total, you predict exactly 17. Dividing 17 by 17 gives 1. That is a result of comparing the group with itself. It provides no independent estimate of contamination.
- If you run **SoupX** or **DecontX**, check both where the marker fell and whether it stayed detectable where you expected genuine expression. In **Doublets**, a high score suggests two cells might have been captured together. Compare their other markers and total RNA before deciding whether to exclude them.

Review the proposal before adopting it. Adoption starts a new analysis from the changed counts or retained cells. You can return to the earlier run. [How restoration works](PHASE1-RESTORATION.md).

## Can we trust the proposed cell type?

In **Cell typing**, check whether the tissue and genes in the reference fit your experiment. With the optional tools installed, try **SingleR → MonacoImmuneData · main labels**, then **CellTypist → Immune_All_Low v2** on the same cells.

1. Use **Compare runs**. Click a disagreement in the table to find the cells behind it. A missing label tells you one method left the cell undecided. Keep that separate from two conflicting labels.
2. In **Marker review**, inspect a gene for each proposed group. Hover over a dot to see how many cells had a count and the average log expression across the whole group, including zeros. Check genes you expect and genes that would make you reconsider the label.
3. Use **Review & history** to preview a proposed edit. Apply it, then choose **Undo the last edit** to check the earlier calls. Your reviewed labels stay separate from model predictions.
4. In **Compare & export**, save the selected results. By default, aliases replace barcodes and private review reasons stay out. Treat the exported data as potentially identifiable.

Two methods can agree and both be wrong. This blood dataset has no independent cell labels. [See a separate check using sorted cells](EVALUATION-ZHENG.md).

<details>
<summary>What did an earlier run show?</summary>

In the [original Windows test](TEST-REPORT.md), 1,043 cells received a comparable broad label from both methods. They agreed on 1,028 and disagreed on 15. SingleR left 21 undecided. The same analysis found 11 groups at Leiden resolution 1. The 2D map kept 38.1% of the original neighbor links nearby. The 3D map kept 42.2%. These are observations from one run. Check the settings, versions and barcodes before comparing them with your results.

</details>
