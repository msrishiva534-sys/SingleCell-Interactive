# Did we measure more of this gene or more RNA overall?

A cell can give you more counts for two quite different reasons. It may contain more RNA, or your experiment may recover a larger fraction of what was there. Only some of the molecules inside a cell end up in the count matrix. **Normalization** gives us a way to compare cells after accounting for a difference in what we measured.

## What changes when we compare shares instead of counts?

In **Explore my data**, select a gene and a cell you’re interested in. In **Normalize**, choose a second cell with a different total. Switch **Gene counts** to **Share of total (%)**. The bars still represent the same two cells. Does the longer bar stay longer?

You can see both outcomes in **Load PBMC example**. These are real blood cells. The file contains just 230 genes, so every total below counts only those genes.

| Cell | Counts for one gene (LYZ) | All recorded counts | Share |
|---|---:|---:|---:|
| 24 | 49 | 231 | 21.21% |
| 25 | 98 | 463 | 21.17% |
| 67 | 87 | 745 | 11.68% |

Try both shortcuts. Cell 25 has twice as many counts for LYZ as cell 24 and almost the same share. Cell 67 also has more counts than cell 24, yet the gene takes up a **smaller** fraction of its total.

To get cell 24’s share, divide its 49 LYZ counts by the 231 counts across all its genes. Multiplying by 100 puts the result in percent. Multiplying by 10,000 instead expresses the same fraction per 10,000 counts. The default method then adds one and takes the natural logarithm. This keeps zero at zero and compresses large gaps. Changing the target alone can change how much the log compresses low counts.

## Can two similar cells both stand out from the sample?

Select cell 24 again. Click **Run through PCA** and open **Counts & models**. We now compare one cell with a simple assumption about the whole sample. Imagine LYZ made up the same fraction of captured RNA in every cell.

Across the 80 cells, the matrix contains **1,181 LYZ counts among 19,633 counts**. Apply that share to cell 24’s 231 counts. You get 231 × 1,181 ÷ 19,633 ≈ **13.90**. That’s an average you’d expect over repeated measurements under the assumption. We actually observed **49**.

- **Left plot.** The horizontal axis counts molecules for this gene. The height of a bar counts cells. The curves show how many cells two models predict in each bar, accounting for each cell’s total. The Poisson model describes random counting at a given expected count. The negative binomial allows more spread. Extra spread can come from cell type, cell state or technical differences.
- **Right plot.** Each dot is one cell. Move right for a larger total across genes. The height shows how far the observed gene count is above or below the expected count, measured in units of the model’s typical spread. This is a *Pearson residual*. Zero means observed equals expected. The orange dot is your cell.
- **Why the curved bands?** Cells with the same whole count sit along a curve. As you move right, you’d expect more counts for this gene. Seeing five in a cell with little captured RNA can stand out. Seeing five in a cell with much more captured RNA can be ordinary.

A high point tells you where to look next. Check whether other cells with similar totals show the same excess and share additional markers. A residual alone has no universal cutoff for calling a cell type. When a gene has zero counts everywhere, the model has zero spread and there’s no residual to plot.

## Is one abundant gene changing how the others look?

Under **Normalize → Which normalization method makes sense for my data?**, inspect the totals, then open **Do a few genes dominate some cells?**

- The horizontal axis groups cells by the fraction of counts in their most abundant genes. The bar height counts cells. The orange line locates your cell. In cell 24, the five most abundant genes account for 102 of 231 counts. If one gene rises sharply, the others can take up a smaller share even when their counts stay the same.
- Switch to **Average gene count and variation**. One dot is now a gene. The horizontal axis shows the average count across cells. The vertical axis shows variance, a measure of how far counts spread around that average. Both axes use the log of one plus the value so you can see genes with small counts too. Compare dots with similar averages. Highly counted genes can show larger absolute differences from random counting alone.
- **Split the summary by** uses labels from your [sample sheet](RESEARCH-DE.md#use-your-own-experiment). The first plot stays pooled. Open **See the distribution within a group** to compare donors or batches on the same scale. A taller bar may simply mean one group has more cells.

<details>
<summary>How the app gets the numbers in these plots</summary>

The app follows the counts you are using, including any accepted background correction. Only the retained cells contribute. The middle total in the small panel is 180. The 10th and 90th percentiles are 71.8 and 466.9, about 6.5-fold apart. The app estimates those boundaries between neighboring values, which is why they can include decimals.

Cell totals include every RNA row in the matrix. A detected gene has a positive count. The fraction of zero entries divides the number of zeros by cells times genes. An absent measurement does not prove that the gene was silent. Per-gene variance uses all retained cells, including zeros, and divides the sum of squared differences from the mean by one less than the number of cells. One cell cannot give an estimate of this spread.

Top shares use the largest 1, 5, 10 or 20 counts per cell divided by that cell’s total. Ties follow input row order. Cell and gene tables show fractions from zero to one. Group summaries show top shares as percentages. The **cells** column counts the group, and **used** counts the cells entering the calculation. A zero total gives no share. The ratio above uses only positive totals and R’s type-7 calculation. Other summaries include all retained totals.

**What does this comparison suggest about my data?** follows your chosen view. It compares a cell with the other cells or explains the selected gene’s average and variance. Open **How do we calculate these numbers?** to check the selected gene, its detection rate, spread, the cell’s largest counts, and the arithmetic behind the depth percentiles.

</details>

## Four experiments you can try without changing your analysis

These controls use **simulated counts**. You can change them without changing any measurements, neighbors or clusters in your sample.

### A. How much could counting alone change what I see?

Keep the expected share at 2% and the observed share at twice that. Increase the cell total from 100 to 2,000. At 100 counts you’re comparing 4 with an expectation of 2. At 2,000 you’re comparing 80 with 40. The difference in shares stays at two percentage points. It becomes harder to explain by random counting alone under these models.

The first plot shows possible shares along the bottom and how likely they are on the vertical axis. The second shows the gap in units of typical spread. Keep the same scale as you change the total. The green line is your chosen share. The triangle is the nearest possible whole count.

<details>
<summary>What do the blue and orange models assume?</summary>

Blue shows binomial probabilities, which assume a fixed total and the same chance of observing the gene on every draw. Orange uses a negative binomial model with the same expected count and more variation. The setting θ controls how much extra variation the model allows. A smaller θ allows more. Its variance is the mean plus its square divided by θ. The negative binomial can assign some probability above the cell total. The display omits that part of the share axis and truncates negligible upper tails for drawing. The right plot uses the orange model’s standard deviation for both distributions.

</details>

### B. Can a gene’s share fall even when its count stays fixed?

Raise C. Leave A at 10 and B at 20. Both shares fall because the denominator grew. Their ratio stays the same. Switch to **Per100** and **Log**. Both calculations carry the change forward.

### C. Can combining cells help when many genes are zero?

Change C in cell III. The diagram adds pairs of cells so each total contains more information. Different pairs share some of the same cells. The app uses those overlaps to work backwards to a number for each cell that tells us how much to scale it. Follow the three equations. Real scran needs many more cells.

<details>
<summary>How the three-cell calculation differs from scran</summary>

Fractions are divided by the average fraction for each gene, then the median of the resulting ratios estimates each pool. The in-app example solves the three equations with QR decomposition, reverses the initial scaling, then centers the factors to mean one. Real scran uses many pools, weak-gene filtering, within-group estimation and rescaling across preliminary clusters. The miniature demonstrates the arithmetic only.

</details>

### D. Could different biological changes give the same answer?

Move from 1 to 2. One scenario halves C. The other doubles A and B. Gene A ends up with either 10 of 60 or 20 of 120 counts. Both give one sixth. Taking the log after scaling gives the same value in both cases. To distinguish those possibilities you would need other evidence, such as an independent measurement of total RNA.

## Which method should I try?

Open **What does each method assume about my cells?** Choosing a card changes the menu. Your current analysis stays in place. Build a graph in **Neighbors**, then **Preview** a method. To isolate the effect of the transformation, keep the genes, cells and graph settings fixed in [Compare & export](RESEARCH-ROADMAP.md).

| If you want to check… | Try | Main limit |
|---|---|---|
| How much of each cell’s captured RNA belongs to this gene? | [Log normalization](https://satijalab.org/seurat/reference/normalizedata) at a fixed target, or the median for a typical cell in this run. | The median can change with QC. A share cannot reveal absolute RNA output. |
| Could strongly expressed genes look too similar after logging? | [Freeman–Tukey](https://doi.org/10.1371/journal.pcbi.1008569) at the same target and with the same genes. | It gives a different weight to large differences but still divides by the same total. |
| Could a few abundant genes distort the other shares? | [scran](https://doi.org/10.1186/s13059-016-0947-7) to estimate scaling factors from many overlapping groups of comparable cells. | Broad shifts across genes can bias the pooled estimates. |
| How unusual is the count given this cell's total? | [Analytic Pearson](https://doi.org/10.1186/s13059-021-02451-7) on original UMI counts. | One shared noise setting can fit some genes poorly. |
| Does spread differ by gene at similar depths? | [SCTransform v2](https://doi.org/10.1186/s13059-021-02584-9) when genes have enough detections. | This preset also reselects genes. Check the controlled comparison to separate those effects. |
| Could our short gene list be hiding a group? | The [Wagner-inspired preset](https://github.com/yanailab/knn-smoothing/blob/master/knn_smooth.py) with all varying RNA genes. | Several settings change at once. This app omits smoothing. |

**Why did scran stop?** The app requires 200 retained cells for this configuration. The 80-cell lesson falls below that limit. Use **Load PBMC 1k (all genes)** to try it. In the factor plot, compare each fitted divisor with the cell total divided by the mean cell total. Both sets of factors have a mean of one. A large gap is a reason to inspect which genes dominate that cell.

[Ahlmann-Eltze and Huber](https://pubmed.ncbi.nlm.nih.gov/37037999/) benchmarked transformations across datasets and tasks. Start with a biological question of your own, then check whether the same cells support it after a change.

## Evidence and verification

- [Single-cell Best Practices on normalization](https://www.sc-best-practices.org/preprocessing-visualization/normalization/) and [OSCA on normalization and composition](https://bioconductor.org/books/3.23/OSCA.basic/normalization.html).
- [Lun and colleagues on pooling](https://doi.org/10.1186/s13059-016-0947-7) and the [scuttle normalization vignette](https://bioconductor.posit.co/packages/3.22/bioc/vignettes/scuttle/inst/doc/norm.html).
- [Lause and colleagues on analytic Pearson residuals](https://doi.org/10.1186/s13059-021-02451-7), [Choudhary and Satija on SCTransform v2](https://doi.org/10.1186/s13059-021-02584-9) and the [v2 implementation](https://github.com/satijalab/sctransform/blob/master/R/vst.R).

<details>
<summary>Package settings and reproducible checks</summary>

Source checks used scran 1.40.0, scuttle 1.22.0 and sctransform 0.4.3 in the development environment. The app uses quickCluster and computeSumFactors with a minimum group size parameter of 100 and sizes 21 through 101 in steps of five. The v2 vst call uses min_cells of five, a fixed depth slope and a lower bound on variance. It ranks the modeled genes by residual variance. Check the recorded solver and versions for the run you interpret.

To rerun the focused checks from the project root, use the pinned library.

```r
source("R/setup_plan.R")
pl_setup_environment()
source("tests/research-guide.R")
```

The script compares sparse summaries with independent dense arithmetic on the small panel, tests sparse edge cases and the experiments, then exercises the Shiny outputs. This does not establish biological accuracy or prescribe a preferred method.

</details>
