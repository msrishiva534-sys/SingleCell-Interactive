# Choosing a starting normalization

In v0.5.0, try the first example with **Basic** setup and the bundled blood cells. Open **Explore my data → Load PBMC 1k (all genes) → Normalize**. Expand **Normalization Advisor** if it is closed. The first three answers describe the goal, sample and comparison. **Not sure** is a valid answer. Changing an answer never fits or adopts a model. The Advisor suggests comparisons to try. The questionnaire has not been prospectively validated.

[See the illustrated release](releases/v0.5.0.md) · [Suggested methods to compare](#suggested-methods-to-compare) · [Compare maps](#reading-the-stencils) · [Check the arithmetic](#from-one-entry-to-one-block) · [Preview your own choice](#trying-your-own-method) · [Reveal an archived result](#when-a-different-gene-ranking-scored-higher)

## A live comparison

**First, check which cells you kept.** Open **Quality control** before interpreting the suggestions. The blood example starts with 1,222 called cells. The default checks retain 1,064. The Advisor reads the original counts for those cells. Opening the tab is optional because the checks run when you load the example.

Quality control flags unusual RNA totals, numbers of detected genes, shares of RNA concentrated in the most abundant genes and mitochondrial RNA shares. Flagged cells start excluded. A genuine population can naturally have little RNA. Select a dot and read **Every check for the selected barcode** to see what triggered a flag. Under **Review this barcode manually**, record a reason and choose **Keep**, **Exclude** or **Use QC decision**. A cell with zero total counts cannot be kept. If you change the retained cells, review the updated sample summary before comparing methods.

### Suggested methods to compare

When the Advisor can suggest a comparison, it gives you one starting setting and up to two alternatives. In this blood sample, choosing **The main cell populations** gives you three options under **Choose a setting to explore**.

- **Log 10,000** is the starting point.
- **Log 1,000** gives a smaller gap between the log values for zero and one count at the same cell total. The original counts stay the same.
- **Pearson θ = 100** lets you compare each count with the number expected for that gene at the cell’s RNA total.

You decide which settings to preview. Use **Try another method** to explore other options, such as scran or SCTransform v2. [See where their results appear](#trying-your-own-method).

Return to **Normalize → Normalization Advisor → My sample**. Leave the original QC decisions in place to reproduce the numbers below.

1. Choose **The main cell populations**, **Mixed cell types** and **Cells within this sample**. Check the retained count summary. The example has 1,064 cells and 33,538 genes after the default quality checks. The median UMI total is 7,069.
2. Choose **Log 1,000** and click **See how this changes the data**. Under **Compare stencils with raw counts**, drag any surface or use **Rotate together** to turn all of them. Click a point or use the arrow keys to follow the same gold point across every panel. Use **Top down** to choose a block hidden behind a peak. The strip below shows how often the raw count is zero or one.
3. Click **Run through PCA** above the tabs. When it is ready, open **Neighbors → Build neighbor graph**. Return to **Normalize**, select one option and click **Preview comparison**. The active analysis stays fixed. On the example, the starting fit already uses fixed log 10,000. Try Pearson θ = 100 and then Log 1,000. For a small population the second alternative is ordinary Freeman–Tukey at 10,000 instead.
4. Under **Live previews · neighbors kept**, each bar shows the percentage of directed neighbor links retained for a suggested setting you previewed against the same analysis. Run **Preview comparison** once per setting. If you only see Pearson, select **Log 1,000** and click **Preview comparison** again to add the second bar. Even if most links survive overall, a small population could lose every one of its links. Inspect the cells you care about. Link retention alone cannot establish biological accuracy. Only the most recent successful full preview is retained. Re-preview an earlier setting to use it.
5. Follow **Review … and name this preview** to inspect the normal preview controls. Only a completed, matching normalization preview and a nonempty **Analysis name** can be used with **Use for analysis**. **Return to previous run** restores the parent fit and graph. **Keep current analysis** closes the preview without altering the fit.

<details>
<summary>See two previews against the same Log 10,000 analysis</summary>

![On the same Log 10,000 baseline, Pearson retains 46.7 percent of directed neighbor links and Log 1,000 retains 67.1 percent.](releases/v0.5.0/preview.png)

Imagine asking each cell for its list of nearest neighbors. Count a link from cell A to cell B if B appears on A’s list. Check how many of those same links remain after the preview, then divide by the original number of links. In this run, 46.7% remain with Pearson θ = 100 and 67.1% with Log 1,000. Log 1,000 kept more of the original links. This measures how closely each preview resembles the original graph. It cannot tell us which grouping better represents the biology.

</details>

For uploaded data, confirm the units, calling status and correction history in the sidebar. Raw droplets require a matching upstream called list. Whole numbers alone cannot establish UMI chemistry. Unknown correction history allows count inspection on a declared UMI input but blocks normalization advice.

## What would make a method useful here?

Read **When it can help**, **When it can mislead** and **What to check** for the method you are considering. Changing the choice updates these examples before any fit. They illustrate assumptions and never use the uploaded values to infer a cell identity or an experimental outcome.

For example, imagine two plasma cells. A few antibody genes take up much more of one cell’s counts, while most other genes stay steady. Scaling by the full total can make those other genes look less abundant. scran can use the many steady genes to estimate a divisor. Check **Do a few genes dominate some cells?** and the fitted factor plot. The [plasma-cell study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9523353/) motivates the example. The two cells are hypothetical.

Now suppose activated T cells genuinely contain more RNA per cell. If both the count and the divisor double, the normalized value stays constant. A change from 10 to 20 counts would disappear in that comparison. An [activation study in mouse T cells](https://pmc.ncbi.nlm.nih.gov/articles/PMC23052/) illustrates why a global change is plausible. A real rise in RNA need not double the recorded counts. To measure total RNA per cell, seek an independent measurement. The [Bioconductor normalization chapter](https://bioconductor.org/books/3.19/OSCA.basic/normalization.html) explains the underlying ambiguity.

The CD79A and GP9 examples ask what else could explain a signal. A marker can distinguish lineages without indicating activation. A smaller positive log value is still a detection. See the [Seurat PBMC example](https://satijalab.org/seurat/articles/pbmc3k_tutorial) and the [GP9 cell-type profile](https://v24.proteinatlas.org/ENSG00000169704-GP9/single%2Bcell).

## Trying your own method

For scran or SCTransform v2, install **Setup → Custom → Analysis methods** and restart the app if needed. In the Advisor, click **Try another method** under the suggested options. This opens **Trying out · method or comparison**, the same selector used by **Counts & models**. Choose **scran pooled size factors**, **SCTransform v2 and residual variance genes** or **Freeman–Tukey 10,000 · fixed**. The suggested starting point stays visible in the Advisor. The two “How does …” explanations for scran and SCTransform use small, explicitly illustrative numbers and are available before running a preview.

1. With a neighbor graph ready, click **Preview**. Look for **Neighbor links kept** in the panel titled **Which cells stay together when normalization changes?** The Advisor only shows bars for its current suggestions. Open **Which previews did I try on this dataset?** in the full panel to see other attempts, including scran and SCTransform. Click **Inspect preview stencil** for a completed normalization preview. This reads the saved values and opens scTerrain without refitting or changing your active analysis.
2. The banner names the pending method. **Compare with** changes only the plotted formula. Select the entry beginning with **Preview ·** to see your fitted values again. **How the matrix is split** and **Show the math** follow the selected block.
3. **Back to preview controls** returns to the same preview. You can stop there. To switch the analysis explicitly, enter an **Analysis name** and click **Use for analysis**. **Inspect fitted stencil** reads the active run. **Return to previous run** restores the earlier fit and graph.

Each view compares a method with the raw counts for the same displayed cells and genes. One fitted layer may include many more genes than another. The SCTransform recipe also chooses genes by residual variance. A change in neighbors can come from both the transformation and gene selection. A feature-only comparison reuses the expression values, so it has no new normalization stencil or adoption button.

The [scran pooling explanation](https://doi.org/10.1186/s13059-016-0947-7) follows a shared cell through overlapping pools. Its fitted example uses the real divisor and the natural log of one plus the divided count. For [SCTransform v2](https://doi.org/10.1186/s13059-021-02584-9), the explanation holds the observed and expected counts fixed while varying θ. The fitted example uses the saved gene parameters, variance floor and clipping bounds. Genes detected in fewer than five cells are excluded before fitting. Either method needs the corresponding optional packages. The app requires 200 retained cells for scran.

## Follow one entry back to the matrix

Open **Show the math → Trace this entry to the count matrix**. The highlighted block determines the example. The app uses the lowest-total cell in the block and the first gene with one count in that cell, falling back to the first largest count. Changing the block, ordering or formula closes the old trace. The selected gene and barcode elsewhere in the app stay unchanged.

The source shows the gene ID, available symbol, barcode, imported RNA row and imported column. The matrix contains genes in rows and cells in columns. The map draws cells down and genes across. The source file can also contain other feature types, a header or extra metadata. For example, the original 10x feature row can differ from the row among RNA features. A trace starts at the supplied matrix. It cannot recover values before an upstream correction.

Expand the tables to sum the selected block by gene or by cell and audit the total over all measured genes in the selected cell. A map can use a sample of cells and fewer genes than the fit. The package estimates belong to the retained fit. The imported identifiers stay out of the background map calculation and its summary. The trace requests the selected rows locally.

### Where do scran’s overlapping pools come from?

Before a fit, choose **scran pooled size factors → How does scran estimate one size factor per cell?** Cell B is highlighted in two pools. Open **Where does B’s factor of 1.5 come from?** for the arithmetic and **How are pools built from my count matrix?** for the actual rules. A second synthetic example is in **How do the normalization methods work? → Try four small experiments before deciding → C · Why pool cells?**

![In this illustration, cell B appears in two pools. Each pool combines the individual cells’ shares for gene M.](releases/v0.5.0/scran-pools.png)

1. Start with the retained input matrix. The app uses seeded `quickCluster` to group cells with similar expression. These are preliminary groups. The displayed graph, stencil blocks and user-selected markers do not decide pool membership.
2. Within a group, rank cells by the sum across measured genes, keeping column order for ties. Follow odd ranks up and even ranks down around a circle. The window starts at every position for each requested size from 21 to 101 in steps of five that fits the group. Sliding a 21-cell window forward by one leaves 20 shared cells.
3. For each gene, divide each input count by its own cell total. Sum these shares across the cells in a pool. The reference for that gene is its average share across the entire preliminary group times the group’s average cell total. The reference cutoff is 0.1 count when the median total of the full input is below 100,000 and 1 count otherwise. Divide each eligible sum by its gene’s reference and take the median across genes, including zero ratios.
4. The [scuttle pooling implementation](https://bioc.r-universe.dev/scuttle/doc/manual.html#pooledSizeFactors) fits all pool equations jointly with a weak constraint per cell. It restores cell totals, aligns groups and centers the factors. The app rejects invalid results, gives the final factors mean one and applies the natural log of one plus the input count divided by that cell’s factor.

After previewing, open **Inspect preview stencil**, keep **Preview · scran** selected and trace a block. Alternatively, select a barcode in the factor plot or table and open **Trace this cell through two overlapping pools**. The first route follows the block example. The second follows the globally selected gene and cell. Inspect which cell enters and leaves, the full reference group, the two medians and the exact saved factor. All tables follow the current data. The counts and shares used by an accepted correction are labeled separately in the method lesson. The raw stencil is unavailable for corrected inputs.

The preliminary group IDs and final factors come from the fit. Pool membership and ratios are reconstructed for scuttle 1.22.0 and 1.24.0 only. The trace explains when a reconstruction is unavailable, including internally split groups over 3,000 cells and memory limits. Neither the temporary clustering graph nor the intermediate solver coefficients are stored. Two pools cannot determine an individual cell factor. The fit settings and code remain available, and opening a trace never launches another fit.

## Reading the stencils

Start with **Why this step?** at the top of Normalize. **Assumptions & checks** gives an example of a difference that normalization can hide. At scTerrain the same tabs explain how grouping can reveal broad patterns and how sorting can create a peak. Both tabs are read-only.

- **X** is the gene group. **Y** is the cell group. Both follow increasing raw totals by default. In **Top down**, genes run across and cells run down the map. Rotating the camera and switching methods keep the same block selected. Reordering changes who belongs to each block.
- **Actual average** shows the selected block’s average per gene per cell, including zeros. Raw counts and log values have different units. Read the Z-axis on each plot separately.
- **Relative height** compares the block average with the average of all displayed entries on the same map. Each entry has equal weight, including in unequal blocks. The units cancel. A height of 2× means twice that map’s average. Doubling every value of a completed map leaves its relative heights unchanged.
- **Pearson** uses signed residuals in both views. Purple is below expectation and orange is above. Opposite differences can cancel. Dividing by a mean near zero could exaggerate differences or reverse the sign.
- A smooth surface alone cannot show that biology was preserved. **Advanced research tools** starts off. Enabling the switch reveals the separate research check and experimental fit. It runs nothing. Turning it off cancels an unfinished research map and clears the research view.

### From one entry to one block

![The 8 by 8 display of summed counts. Cell group 1 and gene group 8 intersect at the highlighted total of 402,103.](releases/v0.5.0/matrix-blocks.png)

1. Open **How the matrix is split**. For PBMC 1k, the gene-by-cell count file is displayed with cells down the rows and genes across the columns. Cells are sorted by counts across all measured genes. Genes are sorted by counts across the displayed cells. Equal totals keep their file order. Each axis is divided into nearly equal groups by position. Click a raw total to select those cells and genes across the plots.
2. In the default top-right block, cell positions 1–133 intersect gene positions 12,132–13,863. That makes 133 × 1,732 = 230,356 entries. In the displayed matrix, $x_{ij}$ is the count for cell $i$ and gene $j$. The example uses $i=1$ and $j=12{,}150$. Inside this block, the entry is in row 1 and column 12,150 − 12,132 + 1 = 19. The indices are positions in this order. They can change when you reorder the matrix.
3. Open **Show the math**. Of those entries, 139,097 zeros contribute 0 counts, 49,123 ones contribute 49,123 counts and the remaining 42,136 entries contribute 352,980 counts. Add them to get **402,103 raw counts**. For **counts per cell in this block**, divide by 133 to get 3,023.33. For **counts per gene per cell**, divide again by 1,732 to get 1.74557.
4. Select **Log 1,000**. Transform every entry separately. The example’s raw count is 1. Its cell total is 1,588 across all 33,538 measured genes. The scaled value is 1,000 × 1 ÷ 1,588 ≈ 0.629723. Taking ln(1 + 0.629723) gives 0.48841. The illustration uses a cell with the smallest total in its group and prefers an entry with count 1. Each other entry uses its own cell’s total.
5. The block’s log values sum to 0 + 11,788.85 + 36,633.77 ≈ 48,422.62. Divide by 133 cells to get 364.08, then by 1,732 genes to get 0.210208 per gene per cell. The raw relative height is 1.74557 ÷ 0.582952 ≈ 2.994×. The log relative height is 0.210208 ÷ 0.0401632 ≈ 5.234×. The same region stands out more compared with the rest of the log map. Displayed numbers are rounded.
6. Open **Compare Log 1,000 and Log 10,000 · more digits**. The same count of 1 at a target of 10,000 becomes ln(1 + 10,000 ÷ 1,588) ≈ 1.987494717. The block sum is 171,625.1692 and its mean is 0.7450431906. The full displayed map has 1,064 × 13,863 = 14,750,232 entries. The mean is 2,713,473.416 ÷ 14,750,232 ≈ 0.1839614059. The relative height is about 4.05×. Changing the target tenfold multiplies the scaled count by ten before applying the log.

   ![Two log targets applied to the same count. The table follows every zero, one and larger entry into the block average and relative height.](releases/v0.5.0/log-targets.png)

7. Click **Pearson θ = 100**. This gene has 562 counts. Its expected count in the illustrated cell is 1,588 × 562 ÷ 8,607,417 ≈ 0.1036845316. Divide the observed minus expected count by the modeled spread of 0.3221677148 to get a residual of 2.782139325. Repeat across the block with each entry’s own cell and gene totals. Clipping at ±√1,064 limits 32 entries. The 73,060 positive residuals sum to about 109,091.5078 and the 157,296 negative residuals sum to about −114,280.6733. Using unrounded values gives −5,189.165464 ÷ 230,356 ≈ **−0.02252672**. The totals grouped by raw zeros, ones and larger counts are another way of adding the same entries. Never add both breakdowns together.

### What changes with an upload?

The live map recalculates from your retained matrix. Reopen it after changing files or QC. The displayed grid uses at most eight groups along each axis, fewer for small inputs. The map uses up to 1,536 eligible cells, subject to the memory limit. It requires at least four cells with two or more counts and two displayed genes. It normally shows genes detected in at least five of those cells. The app reports any smaller cutoff. On PBMC 1k it shows 13,863 genes, with 8,598,676 raw counts. All 33,538 measured genes still contribute to cell totals, with 8,607,417 counts overall. A sampled surface can differ from the full preview. The research example uses separate, precomputed files.

## A marker below the cutoff

Choose **Load PBMC example** for the 80-cell teaching panel. Under **Feature and PCA settings** set the top positive scores to 5 and maximum components to 3. Click **Run through PCA**. In **Neighbors**, choose 3 PCs, 5 neighbors and **Build graph, maps and clusters**.

In **Normalize**, choose **Cells expressing a gene or pathway**, search for **GP9** and choose **Show raw counts**. The panel contains GP9 RNA in 9 of 80 cells, even though it ranks below the cutoff. Return and choose **Test whether it changes grouping → Preview grouping with vs without this gene**. This freezes a diagnostic comparison in **Compare & export** without replacing a manually frozen baseline. Adding GP9 gives six distinct genes. If a gene already participates, the diagnostic withholds only that gene from PCA. RNA totals, normalization, PC count and graph settings stay fixed.

**Add to Always include** edits the existing sidebar draft. Click **Run through PCA** and rebuild neighbors to fit the change. Remove the gene under **Feature and PCA settings** to return to ranking alone. A marker you force into grouping cannot independently confirm the result. The small panel has unknown upstream correction history, so use the 1k example for normalization advice.

## When a different gene ranking scored higher

In **Normalize**, choose **Try the research example**. Select **Main cell populations → MS_3 → Opposite health status**. Read the profile and suggested settings, then click **Reveal benchmark results**. Under simulated half depth, the starting log 10,000 scored 0.5218 macro-F1. Pearson θ = 100 scored 0.5608, while changing its gene ranking as well reached 0.5773. Both Pearson rows use the same θ. Changing the gene ranking accounts for the 0.0165 gap, which exceeds the historical 0.01 tolerance. The table follows the corrected v0.3.0 eligibility list. Pearson θ = 10 was a teaching control, so it is excluded. The row labeled **Pearson θ = 100 + new gene ranking** changes the features as well as the transformation relative to the log baseline. Changing examples hides the outcomes again.

Choose **A small population → Zhengmix4uneq → Simulated rarity**. With half the molecules removed, Freeman–Tukey recovered 86.5% of target cells and had an adjusted Rand index of 0.722. Pearson recovered 54.8% and had higher overall cluster agreement of 0.927. Recall alone cannot quantify false positives.

The six files under `data/advisor` contain aggregate benchmark results and count summaries. They include coded public donor and health-group labels. The blood benchmark (GSE345981) used protein-gated labels offline and eight donors across repeated reference and loss conditions. The sorted mixtures reuse a single donor. The CD19 table is a separate descriptive example (GSE166489). These saved results do not measure performance on the open capture. The suggested methods were revised after the results were known. No prospective validation of this questionnaire has been established.

## Reproducibility and scope

- The profile reads the retained columns of the original sparse RNA layer, keyed by source identity and ordered feature and cell IDs. Changing a goal or target reuses the profile. Selecting another source clears the sample answers, marker selection and live comparison history.
- The Advisor’s suggested log previews use fixed targets of 1,000 or 10,000. Its Freeman–Tukey preview uses 10,000 regardless of the active target. Custom previews can use the sidebar target or the median cell total. A switch updates the teaching log target only at named adoption. The Pearson preview uses θ = 100 and clips at ±√(retained cell count). The one-gene θ control is independent.
- The Advisor’s suggested comparisons preserve the original fitted gene IDs and order, scaling, fitted and graph PC counts, graph search settings and seed. Custom choices can change several decisions. SCTransform v2 reselects genes, and the Wagner-inspired preset uses unscaled PCA and Euclidean distance.
- The default requests 2,000 positive deviance scores plus ties and up to 30 scaled PCs. The older reference benchmark used 1,000 training genes and centered PCA. Its six represented settings exclude θ = 10 and include one workflow changing gene rank. The strongest score among suggestions is retrospective coverage, never the score of an automatically selected winner.
- If the fitted graph has fewer than three PCs and lacks existing map settings, named adoption uses the app’s seeded Random UMAP start. An existing map configuration is preserved. A 3D layout from fewer than three graph PCs needs particular caution.
- Under **Which previews did I try on this dataset?**, download the history CSV and JSON settings manifest. The default omits names, raw IDs and error messages. To include ordered gene IDs and failure details, use the existing private export opt-in under **Compare & export**. Keep private exports local.
- For condition changes, use raw donor counts and independent biological replicates in **Differential expression**. The Advisor cannot measure absolute RNA per cell, perform reference transfer or determine whether an apparent group is real. It uses no uploaded labels, model training, downloads or GPU.

## Local checks

Run the following checks from the app root with its R libraries available. The browser checks use Chrome and isolated local workers. The [testing guide](TESTING.md) lists additional checks.

```sh
Rscript --vanilla tests/normalization-advisor.R
Rscript --vanilla tests/normalization-advisor-session.R
Rscript --vanilla tests/normalization-pools.R
Rscript --vanilla tests/normalization-landscape.R
Rscript --vanilla tests/normalization-lesson.R
Rscript --vanilla tests/e2e/test-normalization-advisor.R
Rscript --vanilla tests/e2e/test-normalization-preview-stencils.R
Rscript --vanilla tests/e2e/test-normalization-upload-math.R
```
