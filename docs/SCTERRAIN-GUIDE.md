# How sensitive are these settings to molecule loss?

For everyday guidance [start with the Advisor](NORMALIZATION-ADVISOR.md). For the separate research check, choose **Explore my data → Load PBMC 1k (all genes) → Normalize → Advanced research tools → Run research check**. Pearson θ = 10 appears only as a research illustration. For your own counts, review which barcodes survived quality control first. The guide reads observed UMI counts from called cells before normalization and ambient correction. Your active analysis stays unchanged.

## Start with the question

* **Sensitivity to missing molecules.** We impose an imaginary loss on otherwise unchanged cells. Which setting would make it hardest to detect which cells lost molecules? This checks one technical effect. It cannot identify the most biologically faithful method.
* **A separate measurement in these cells.** Download the barcode template. Keep the capture and barcode fields intact. Add 1 to 12 named numerical measurements per retained cell, such as protein abundances, and save as tab-separated text. Use the scale appropriate to the assay. The app centers and rescales columns for the linear fit. It does not normalize the external assay. Do not supply cluster numbers, RNA-derived scores or cell ranks. The association is only as informative as the measurement.
* **Differences in total RNA per cell.** The guide abstains. Capturing 10% of 100 molecules or 5% of 200 gives the same expected count. A calibrated external reference is needed to distinguish those explanations.

## Locate the decision on the map

Select a setting in the table. The **lower surface** is the observed count scaffold. The **upper surface** uses that setting. Read the two rulers separately. A log value and a count cannot be subtracted directly. Select **Return to the comparison** to restore the suggested setting.

By default both axes run low to high. Genes use their summed counts in the sampled cells. Cells use their totals over all measured genes. Ties follow file order. The other views keep one or both axes in file order. Each dot averages one cell group crossed with one gene group, zeros included. Adjacent groups need not be related biologically.

For a setting with a loss estimate, the gold point locates the largest absolute block contribution to the loss difference from log at 10,000. The label gives its direction. Blocks may offset each other. The app sums their signed contributions. The last two table columns always separate the most abundant group from the other genes using the sorted gene totals, even if the plot order changes. The table score uses the individual cells and genes before display grouping.

## What the suggestion means

A reproducible sample uses at most 1,536 retained cells with two or more molecules, subject to the memory limit. Seed 20261226 fixes the sample and sampled cells keep file order. Score genes detected in at least five sampled cells. Optional RNA exclusions use exact row IDs. Excluded genes still contribute to cell totals and the optional SCTransform fit. Every scored gene has equal weight. Rare populations may be missed.

1. Start with log at 10,000 as the reference. Compare log at 1,000, 10,000, 100,000 and the sample median total, shifted Freeman–Tukey at 10,000 and analytic Pearson residuals with θ of 10 or 100.
2. For each cell consider retaining its original counts or sampling half its molecules, rounded down, without replacement. Weight the two scenarios equally. Keep the median target and pooled gene shares fixed. For each gene divide the variance between scenario means by total variance, including sampling noise. Average across genes and express as a percentage. Smaller values mean less sensitivity to the imposed loss. A low value can also arise from high unrelated variation.
3. With a separate measurement, fit each normalized gene across the same cells using a constant, optionally adding log cell total. Then add the measurement columns. Report the average percentage reduction in residual mean square, correcting for fitted terms. Constant residual profiles count as zero. A negative score means error increased after this correction. Shared handling can inflate association and adjusting for depth may remove biology. This is an association in the sampled cells, with no test of prediction in new cells.
4. Retain settings meeting or exceeding the reference association when supplied. Choose the smallest estimated loss effect among those with both scores. Without measurements use loss alone. Ties within one billionth of a percentage point favor the reference if present, then table order. Small differences can be noise. The strongest measured association is shown separately. No significance test or confidence probability is implied.

**SCTransform v2** can be fit to the same sample with seed 42. It has a surface and can receive a measurement score. Its parameters would need refitting after loss, so it has no loss rank. **Fit scTerrain · experimental** is a separate research preview described in the [surface walkthrough](NORMALIZATION-LANDSCAPE.md). Neither is automatically applied.

## Evidence and limits

Earlier tests of six settings excluded median log and SCTransform. Across 57 captures from nine studies, a rule based on squared slopes and connected contours suggested two settings to compare for each capture. In 17 captures, one of those settings had the highest RNA–protein association score. Always comparing log at 10,000 with log at 100,000 included the highest-scoring setting in 41 captures. A model trained with shape features and tested on one held-out study at a time did so in 37. These retrospective counts motivate using the map to explain a difference. They do not validate the present seven-setting rule.

In a test on a subset of the six-setting measurement rule, four of ten captures switched from the reference. Those four improved on both measures over 12 imposed loss trials. Repeated trials reuse the same cells. The new median setting needs independent replication. The guide cannot test every batch effect, contamination, cell type, or downstream task. Check the candidate against the reference in an independent sample before adopting it.

[Verification commands and test scope](TESTING.md) · [Transformation benchmark](https://pmc.ncbi.nlm.nih.gov/articles/PMC10172138/) · [Analytic Pearson residuals](https://pmc.ncbi.nlm.nih.gov/articles/PMC8419999/)
