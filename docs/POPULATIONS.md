# How do I follow a group of cells through the analysis?

Suppose a small group on your map has unusually high RNA counts. Did you capture more RNA from those cells? Are they a different cell type? A different colour can help you see where to look. To check your idea, keep track of the actual cells and compare their genes.

## Start on the map

1. In **Explore my data**, open a matrix. Choose **Run through PCA**, then **Neighbors → Build graph, maps and clusters**.
2. In **UMAP**, choose **Colour by → Total counts**. Each dot is one cell. Darker blue means more RNA counts across the genes in the active matrix. If you accepted a background correction, these totals reflect that correction. The graph, positions and cluster assignments stay fixed. Orange marks the selected cell.
3. Look for a whole region of darker dots. Switch to a marker or a sample label. A matching pattern is a reason to inspect those cells. It could reflect the tissue, how well the RNA was captured, or both.
4. On the **2D** plot choose **Box Select** or **Lasso Select** and draw around the cells. To include a whole cluster, choose it from the group list. This includes cells hidden beneath other dots. Rotating the 3D map changes the camera only.
5. Read the highlighted count above the tabs. **Save as A** keeps those cell IDs in this session. Highlight another group and **Save as B**. Choose disjoint groups. **Add highlight to A** combines two selections and counts each barcode once. **Compare with rest** uses all other retained cells.

**Try the other plots.** Drag across a range on a count histogram or a rectangle on the RNA depth, residual or PCA plot. In **PCA**, open **Which cells are poorly represented by these PCs?** and choose **Measure all cells**. Drag across the low end. Those cells differ from the average in ways your chosen PCs missed. Check whether the same cells have very little RNA or share markers. This observation alone cannot diagnose a failed capture.

## Analyze only those cells

**Analyze highlighted cells** opens a smaller analysis with the same genes. It keeps the original quality decisions. Run PCA and rebuild the graph for that group. A new PCA asks which genes vary *among the selected cells*. It can expose distinctions hidden when many cell types were pooled. A different cluster number by itself tells you little. Check which cell IDs and marker patterns travel together.

**Return to previous analysis** brings back the earlier fit. Save files before changing datasets or exiting. For another subset, return to the parent first.

## Which cells would a quality rule remove?

Open **Select features → Choose cells to keep or leave out**. Pick all retained cells, a recorded cell type, a cell-typing result or a cluster. To use a label alone, choose **Cell type only**. To inspect one RNA pattern within a type, choose a pattern and enter a percentage.

The app adds the original counts for matching genes in each cell, divides by that cell’s original RNA total and multiplies by 100. Open **Which measurements went into this percentage?** to see the actual matched genes. A missing symbol set gives no measurement. A cell with a zero total has no meaningful share.

| If you notice… | What else could explain it? |
|---|---|
| High mitochondrial share | Some damaged cells have lost cytoplasmic RNA. Healthy cells with high energy needs can also exceed an automatic cutoff. [Cardiac example](https://pubmed.ncbi.nlm.nih.gov/34427691/) |
| High ribosomal protein share | Translation or a small amount of other RNA can raise this share. Look at the cell type and total together. |
| Hemoglobin RNA | Red cell precursors make it. RNA released into the liquid can also appear in unrelated cells. [SoupX](https://doi.org/10.1093/gigascience/giaa151) |
| Unusual MALAT1 and NEAT1 share | Compare like preparations. These two RNAs alone cannot tell you if a droplet contained an intact nucleus. [DropletQC](https://doi.org/10.1186/s13059-021-02547-0) uses a different measurement. |
| High stress response | Processing tissue can induce a response. A biological stimulus can do that too. [Mouse kidney study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5665481/) |
| DNA copying or division genes | Check how many of the eight names the app found. Some of this RNA can appear before DNA copying starts. [See what happened when we knew the stage independently](TESTING.md#can-we-recognize-cells-copying-dna-from-their-rna). |

Start with **Highlight matches**. Check the donor and cell-type table before choosing **Keep only matches** or **Exclude matches**. Neither action drops genes. A rule that removes every example from one donor can also change the question you can test.

## Would I get the same neighbors after adjusting for batch?

A batch is a group of measurements made under similar technical conditions. Two donors measured on separate days can differ because of the people, the days or both. When every control was measured on one day and every treated sample on another, the experiment cannot tell you which caused the difference.

1. Start with one combined matrix, unique cell IDs across samples and the original graph, maps and clusters. In **Integrate batches**, click **Open sample sheet**. Use the [same sheet as differential expression](RESEARCH-DE.md#use-your-own-experiment). Keep each sample's identifier unique and record the technical batch. Add condition and independent cell labels if known.
2. Start with **Technical batch**. Choose **Compare with Harmony**. Harmony adjusts a copy of the cell coordinates along the PCs used for neighbors. The app rebuilds the graph, UMAP and clusters with the same settings. It preserves the original PCA and counts.
3. Colour both maps by batch, then by recorded cell type and a marker. Each map has its own horizontal and vertical coordinates. A cell can move across the page when the layout rotates. The **neighbor list** tells you which relationships changed.
4. Click a cell from a rare population. Check which neighbors it gained and lost. Are its new neighbors from more batches? Do they still have the markers you expect? More mixing is a warning sign if it also mixes unrelated cell types.
5. Highlight groups after Harmony to follow those barcodes into the other tools. A C number belongs to the original clusters and an H number to the comparison. Use the overlap counts to see how they correspond. **Discard comparison** removes the trial. A saved group remains a list of the original cell IDs.
6. Enable **Include real barcodes** in **Compare & export** to save the private comparison. The ZIP contains the input PC scores, chosen labels, settings, adjusted coordinates, memberships and instructions to replay the calculation. Keep the source matrix to recreate the earlier steps.

Increasing the mixing penalty encourages groups containing more batches. Turning the penalty to zero still allows an adjustment. To see the unadjusted result use the original graph. A donor or sample label can carry real biology, so use it only to test a specific concern. We require 30 retained cells, at least five per batch and two PCs for this implementation. These are software limits. They cannot determine whether your study supports integration.

Read the [Harmony paper](https://doi.org/10.1038/s41592-019-0619-0), [integration benchmark](https://doi.org/10.1038/s41592-021-01336-8) and [Single-cell Best Practices](https://www.sc-best-practices.org/cellular-structure/integration/). Use [original counts from independent samples](RESEARCH-DE.md) for condition tests.

## Keep a picture or the underlying cell labels

Use **Save PNG** below a plot. Choose the view, marker, zoom and labels first. The image uses the current display. Review visible sample, donor and cell-type labels before sharing. For the actual assignments, use **Compare & export** and look for `cell_types_side_by_side.csv` after cell typing. Save the analysis settings too. A picture alone cannot reproduce the calculation.
