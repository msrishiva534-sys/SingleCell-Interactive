# See what a fitted stencil does to the counts

For a starting method and linked views of the raw and transformed values, [open the Normalization Advisor](NORMALIZATION-ADVISOR.md). This walkthrough covers the separate experimental fit under **Advanced research tools**.

**Does the fit keep a difference that matters to your experiment?** A picture can show where the calculation changes the counts. To decide whether a change preserves biology, compare it with something measured independently, such as the recipe of an RNA mixture.

In v0.5.0, turn on **Advanced research tools** in Normalize to see the earlier research experiment. **scTerrain 0.2 is an experimental preview.** It estimates relative RNA composition. Opening it leaves the counts, quality filters, active normalization, selected features, neighbors and downstream analyses unchanged. It does not choose a method for you.

## Which cells are used?

Quality control comes first. The app keeps the unnormalized counts for the cells you retained, including manual keeps. The fit uses that pool for both reference and prediction, subject to the sampling limits below. A change to the retained pool can change the reference and the fitted surface.

**Gene-only** estimates each gene’s usual share in other cells. It gives a cell’s measured share more weight when differences across cells exceed the variation expected from counting a finite number of molecules. **scTerrain** also asks whether a weight change helps repeatedly in adjoining parts of the map. Both redistribute the estimated shares so they sum to one in each cell. The preview converts shares back to count equivalents by multiplying by the original cell total.

## Start on the surface

1. In **Explore my data**, load **PBMC 1k (all genes)**. Complete the usual quality checks. Go to **Normalize → How much does normalization change the counts?**
2. Choose **Inspect raw counts**. Imagine one stack for every gene in every cell. Genes run along X and cells along Y. A block contains a group of cells crossed with a group of genes. **Actual average** shows the block’s average per gene per cell, including zeros. **Relative height** compares this with the average of all entries on that map. Open **How the matrix is split** to see the raw totals, then **Show the math** to follow the [worked example](NORMALIZATION-ADVISOR.md#from-one-entry-to-one-block).
3. In **Order**, try **File order**, **Gene total only**, **Cell depth only**, then **Gene total and cell depth**. Depth is the total UMI count across all measured genes in one cell. Sorting places large totals together, so a peak in the far corner is expected even without an underlying biological group. The numbers on the floor are group numbers. They do not identify cell types.
4. Turn on **Advanced research tools** and choose **Fit scTerrain · experimental**. The upper teal sheet shows fitted counts. The lower orange sheet shows recorded counts. The two use the same count scale, camera angle and group boundaries. Drag the slider from **Stacked** toward **Overlay** to bring the two zero levels together. The spacing between the sheets is a display choice. Switch **Raw scaffold** and **Normalized stencil** on and off independently. Switch on **Linear height** under **Angle and height scale** to remove the visual compression of large heights.
5. Set **Cell group** to **4** and **Gene group** to **8** with both axes sorted. Find the two gold dots. Each marks the same intersection. In **Change along gene group 8**, the horizontal axis follows the highlighted line through all eight cell groups. The vertical axis is the fitted mean minus the recorded mean, in counts per stack. Above zero means the fit raised that mean. Group 4 falls by about 0.02213 counts. This difference uses the original numbers even when tall peaks are compressed. Open **Follow gene group 8 across cell groups**. The horizontal axis of that cut follows the highlighted trace on the 3D surface. The vertical axis gives the block heights. Turn to **Contour map** to see the same positions from above.
6. In **Plot**, switch to **Movement from raw**, then **Movement from gene-only**. The first includes every fitting step. The second isolates the extra change from the map. **Where did the map matter most?** takes you to the largest average absolute difference from the gene-only fit. **Back to both surfaces** returns to the two surfaces at your chosen spacing.

**Inspect preview stencil** appears beside a completed normalization preview when the raw-count surface is available. Use [Try another method](NORMALIZATION-ADVISOR.md#trying-your-own-method) to preview a setting beyond the Advisor suggestions. **Inspect fitted stencil** reads the active run. Both display saved values. Neither refits or adopts a method. A different preview, sample, graph or incompatible draft clears the previous preview view. The research example stays separate.

A fitted surface compares its available genes with raw counts for those exact genes. The full fit determines each saved value, even when only some cells are on screen. The math panel uses one matched entry, then totals the actual saved values in the selected block. For analytic Pearson it uses the gene share and clipping threshold of the original fit. For SCTransform v2 it uses the fitted gene-specific parameters. The fixed-formula illustrations beside those layers use the displayed sample. The loss bars describe these fixed formulas only.

## When two surfaces nearly overlap

With the original 1,064 retained blood cells, group 4 has 133 cells and gene group 8 has 1,732 genes. Their intersection contains 133 × 1,732 = **230,356** individual stacks. All heights below are means over the same positions.

| Height in this block | Mean count equivalents |
|---|---:|
| Observed | 3.170098 |
| Gene-only estimate | 3.148421 |
| scTerrain estimate | 3.147969 |

**Why can the surfaces overlap?** separates increases and decreases. In this block increases added 0.335553 per position and decreases removed 0.357681. Their difference is −0.022128. Their sum is 0.693234. Individual movements were much larger than the change in mean height. Comparing scTerrain with gene-only, the average movement was 0.009817. Most of the visible change from the raw counts happened before the map was used.

**How much fitted RNA went to zeros?** follows the 111,720 positions where the raw count was zero in this block. For each fit, add its estimated amounts in those positions. Divide by its total estimated amount across all 230,356 positions. The gene-only bar reaches about **7.896%** and scTerrain reaches **7.976%**. That is a fraction of estimated RNA. It is different from the fraction of empty positions. When the denominator is zero the app reports that no fitted counts are available. A fitted value above zero does not verify that a molecule was present.

If you change filtering, the sample or the ordering, the example numbers can change. Changing the order changes which entries belong to the highlighted block. It never recalculates the fit.

## What the rulers mean

| Display | Which quantity determines height? |
|---|---|
| Observed and either fitted-count stencil | Mean molecules or count equivalents, with the same ruler for both. A fitted share is multiplied by the cell’s original total. Fractional heights are estimates. |
| Movement from raw or gene-only | Average of the absolute per-position differences in count equivalents. Moving down by one and up by one count equally. |
| Raw, share, log and square-root maps | Transform each entry first. In the raw viewer, **Actual average** uses a separate ruler for each map’s values. **Relative height** divides by the average over all displayed gene–cell pairs on the same map. A height of 2× means twice that average. |
| Pearson or saved SCTransform | Signed residuals use their own ruler. Zero represents the fitted expectation. Raw counts and residuals use different units. Choose **Stacked** or **Overlay**. Intermediate spacing is disabled for signed scores. |
| Variation vs shuffle | A ratio to the expected variance after randomizing the allocation of molecules while holding both sets of totals fixed. A value above one can reflect biology, cell mixture, processing or background. |

A **contour** traces one height. Move **Tallest** to follow regions as they join or separate. Blocks at the cutoff enter together. Touching along an edge joins blocks into an island. A shared corner does not. The count of islands uses the measured block values. A curved line can appear to connect regions that are separate by that rule. Movement below or equal to 10⁻¹² count equivalents is treated as numerical zero for this display.

**Slope arrows** point toward increasing displayed height. One horizontal step is a change of one rank group, which can span very different count ranges. These arrows describe the surface. They give no direction of biological time. Adjacent groups do not require a nearest-neighbor graph, a PCA or a UMAP.

The surface passes through the measured dot heights using shape-preserving piecewise cubic interpolation. The app interpolates along genes and then cells, repeats in the reverse order, and averages the two heights. The slice reports the cubic for the highlighted interval. The value at the midpoint is drawn between measured locations. No interpolated values enter the fit or the biological tests.

## How scTerrain learns the stencil

Take the number of molecules for one gene and divide by everything measured in its cell. Call that share $y$ and the cell total $d$. The calculation has three steps.

### 1. How much should the estimate follow this observation?

For each gene use other cells to estimate the mean share $m$ and the sample variance of those shares. If molecules are sampled independently at fixed depth, the share of a gene with underlying probability $p$ has variance $p(1-p)/d$. A quantity calculated from the observed counts whose expectation equals this variance is $t=y(1-y)/(d-1)$. Subtract the average of $t$ from the sample variance and bound the result $v$ between 0 and $m(1-m)$.

For the **gene-only** estimate, the direct weight on the individual observation is

$$w=\frac{dv}{dv+m(1-m)-v}.$$

This comes from minimizing the mean squared error of a straight-line estimate between $m$ and $y$ when the underlying shares have mean $m$ and variance $v$ at that depth. A higher depth or greater excess variance increases the direct weight. A gene missing from the reference keeps its observed share. The same fallback applies at $m=1$. The estimate need not have the same variance as the underlying population.

### 2. Is the weight change supported in neighboring parts of the matrix?

Group cells by depth and genes by their total in the reference cells. For each of 8 × 8 regions, let $a=(y-m)^2$. The proposed weight change before clipping is

$$\Delta=\frac{\sum[(1-w)a-t]}{\sum a}.$$

This is the stationary point of the estimated squared error for adding one common weight change in that region, before the constraints below. An empty denominator gives zero. Bound the proposed change to [−1, 1]. Use two separate groups of cells. Keep the smaller magnitude where both groups agree on the sign. Otherwise set it to zero.

A change also needs support from a region that shares an edge and agrees on direction. For each such edge keep the smaller of the two magnitudes. Use the largest of these supported magnitudes for that block with the agreed sign. Add the result to the direct weight and bound it to [0, 1]. This edge rule is the experimental use of connected regions. The visible curvature of the surface plays no part in the rule.

### 3. Return the full amount and choose the size of the step

For one cell, keep $w_g y_g$ for each gene $g$. The unused share is $B=\sum_g(1-w_g)y_g$. Distribute it in proportion to $(1-w_g)m_g$. With $D=\sum_g(1-w_g)m_g$, the complete estimate is

$$q_g=w_g y_g+B\frac{(1-w_g)m_g}{D}.$$

If $D=0$, keep the measured shares. Each complete estimate is nonnegative and sums to one. A gene can move when another gene’s weight changes, because the genes share this remaining amount.

Compute two complete estimates, one with the original weights and one with the full supported adjustment. A separate set of cells estimates a blend between them. At 0% the result is the gene-only estimate. At 100% it is the full adjustment. Intermediate values mix the **complete estimates**. The weights reported for a selected block are average direct weights before redistribution.

For a fixed depth and previously estimated parameters, the complete estimate has the form $q=Ay$. For example, with $u_g=(1-w_g)m_g/D$, the operator is $A=\operatorname{diag}(w)+u(1-w)^\top$. Under multinomial sampling an unbiased estimate of the conditional error of a fixed operator is

$$\|q-y\|^2 + \frac{2[\sum_g A_{gg}y_g-y^\top q]-(1-\|y\|^2)}{d-1}.$$

The blend minimizes the sum of these quadratic estimates over the calibration cells. A flat objective uses 0%. Selecting a blend on those cells can make the minimum optimistic. The displayed predictions come from another set of cells.

Each of six depth-balanced groups takes a turn receiving predictions. Two other groups estimate the reference, two estimate the proposed map separately, and one chooses the blend. Depth is known for the cell being estimated. Its measured allocation across genes is used to predict its own shares but does not train its reference, map or blend. The plot orders the entire displayed sample by totals. A displayed block can summarize estimates from all six training maps.

## Test sensitivity to losing molecules

The six bars compare three log targets, shifted Freeman–Tukey at 10,000, and two analytic Pearson residual settings. For a share $y$, log normalization gives $\log(1+Ty)$ with natural log and target $T$. For $z=10{,}000y$, the shifted square-root formula is $\sqrt{z}+\sqrt{z+1}-1$. Analytic Pearson uses $r=(x-\mu)/\sqrt{\mu+\mu^2/\theta}$, with $\mu$ equal to depth times pooled gene share, clipped to plus or minus the square root of the number of sampled cells. Lowering $\theta$ increases the predicted spread most for abundant genes. A saved SCTransform fit can have different expectations, dispersions and safeguards.

Imagine assigning each cell with equal probability to keep all its molecules or to retain exactly half, rounded down. Sampling is without replacement. The app averages over the possible surviving counts using the hypergeometric distribution, omitting only negligible tails in long sums. It recomputes the depth for those counts and holds the analytic Pearson proportions fixed.

For each gene, let $b$ be the difference between the two mean heights and $V_0,V_1$ the population variances under the two assignments. The fraction of variation associated with random assignment is $b^2/[2(V_0+V_1)+b^2]$. This is the variance between the two equally likely assignments divided by total variance. A negligible denominator contributes zero. The bars average over displayed genes with equal weight. Selecting a bar highlights the region with the largest signed contribution in magnitude. Opposing contributions can cancel.

The separate variance display asks what happens if **every** cell loses half its molecules. It adds the sample variance of the expected new heights to the mean of the extra sampling variances. Neither term isolates all biological variation. The six bars do not evaluate an active fit or scTerrain. Those methods would need their own refitting experiment.

## Limits and checks

* Use uncorrected whole UMI counts from called cells. The drawing samples up to 1,536 eligible barcodes with at least two counts using seed 20261226. A memory guard may reduce this cap. File position breaks display rank ties. A small sample can omit a rare population.
* The fitted preview requires at least 48 eligible cells, eight measured genes and eight genes observed in each reference pair. The fit and cell totals include all measured genes. The usual surface includes only genes seen in five or more cells. Small classroom displays can use a lower cutoff and do not enable fitting.
* Relative composition cannot identify a change in total RNA per cell. A batch can repeat as consistently as a biological effect. The multinomial model can fail when background, capture efficiency or composition varies. A block of equally high estimates cannot distinguish these causes.
* In a development check on the [Tian et al. RNA mixtures](https://www.nature.com/articles/s41592-019-0425-8), the connected map slightly reduced error on unused molecules versus gene-only fitting while preserving less of the known recipe contrast. The preview therefore makes no biological recommendation. The [analytic residual model](https://pmc.ncbi.nlm.nih.gov/articles/PMC8419999/) and [regularized negative-binomial model](https://doi.org/10.1186/s13059-019-1874-1) are separate established approaches. The region rule and blend described here are experimental.
* The local calculation sends block summaries to this plot. The raw viewer also receives an example count and its displayed positions for each block. There are no cell barcodes, gene identifiers or per-cell fitted matrix in the plot data. Switching views or hiding a layer does not repeat estimation.

For implementation details see [the fit](../R/scterrain.R), [block summaries and loss calculations](../R/normalization_landscape.R), [app controls](../R/normalization_landscape_ui.R), [drawing code](../www/normalization-landscape.js) and [testing instructions](TESTING.md).
