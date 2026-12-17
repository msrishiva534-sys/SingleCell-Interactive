# Two short walkthroughs

Both use the bundled **PBMC 1k** example (10x Genomics pbmc_1k_v3, Cell Ranger 3.0.0,
CC BY 4.0). It works offline. Numbers below were produced on Windows 11 with R 4.6.2 and the
versions in [TEST-REPORT.md](TEST-REPORT.md). Coordinates can differ slightly on another
platform. IDs, counts and links should match.

## 1. PBMC 1k: from one cell to a reviewed label

1. **Explore my data → Load PBMC 1k (all genes).** The import report shows 33,538 genes ×
   1,222 called barcodes. The Gene picker starts on CD3E. QC keeps 1,064 cells. No ambient
   correction has been applied upstream, and the example's own empty droplets (233,233
   droplets with 1–99 counts) are bundled for SoupX.
2. **Run through PCA.** This uses 2,000 deviance genes, standardized, with 30 PCs and seed 42.
3. **Neighbors → Build graph, maps and clusters.** This builds an exact Euclidean 15-NN graph on 30
   PCs (15,960 directed links), fits 2D and 3D UMAP from that graph, and runs Leiden at
   resolution 1 (11 groups). Click any row of the neighbor table to see the pair math: 30
   squared gaps, the distance, rank, both directed weights and the symmetric edge a + b − ab.
4. **UMAP.** Click a dot. The selected cell is highlighted in both maps, with its graph
   neighbors ringed. The overlap line shows how many of its 15 graph neighbors are among its 15
   nearest map points. Across all cells, 2D keeps 38.1% of links nearby and 3D keeps 42.2%.
   **Fit again with the next seed** to see how much of the layout is one draw.
5. **Clusters → Run 0.25, 0.5 and 1.0.** Compare two partitions in the cross-tab. Splits,
   merges and exact common members are listed. Marker rankings are labelled exploratory.
6. **Cell typing.**
   - Pick **SingleR → MonacoImmuneData · main labels**. Read the card (coverage, what it
     cannot predict, matched genes), then **Run on the frozen cells**.
   - Then pick **CellTypist → Immune_All_Low v2** and run it. Both runs use the same 1,064
     cells, each with its own input layer.
   - **Compare runs** shows maps A and B side by side. Through the coarse mapping, 1,043
     cells are called by both: 1,028 agree and 15 disagree. Monaco prunes 21 cells to Unknown.
   - Click a count in the cross-tab to list those cells.
7. **Marker review.**
   - The dot plot shows, for each group, the exact detection fraction and the mean
     log-expression over all cells including zeros. Hover for the counts. Click a dot for the
     cells.
   - Edit the positive and exclusion panel to test your own hypothesis.
8. **Review & history.**
   - Choose a cluster, set *Accepted · T cell*, add one exception and **Preview**. The
     preview shows the exact number of cells that would change.
   - **Apply previewed edit**, then **Undo the last edit** to check that it restores
     exactly.
   - Reviewed labels are kept separately from model outputs. A new model run flags
     conflicts and never overwrites them.
9. **Compare & export.**
   - The ZIP holds raw model outputs, coarse mappings, the side-by-side table, graph edges,
     UMAP coordinates and clusters.
   - By default, every barcode, including edge endpoints, is replaced by the same candidate-order
     alias, and review reasons are withheld. Aliasing is not anonymization.

**What this cannot tell you:** PBMC 1k has no independent labels, so agreement is the only
evidence here. For a check against antibody-sorted labels on a different sample, see
[EVALUATION-ZHENG.md](EVALUATION-ZHENG.md).

## 2. Model comparison: does the same neighborhood survive?

Open **Counts & models** after step 2 above.

1. **One gene.** With CD3E selected, the first panel compares each cell's observed count with
   what one common share would predict at its own depth.
   - Poisson and negative binomial predictions are overlaid, with θ your choice or fitted.
   - Zeros at low depth are expected, not evidence of absence.
   - Extra spread is not proof of two populations: an NB with one mean can be wide.
   - Change θ and the clip to see a Pearson residual move. That residual is signed and per
     gene. It is not the PCA reconstruction distance.
2. **One setting at a time.** In *Change one setting*, run each option. Every run keeps the same
   1,064 cells, 30 PCs and k = 15, and reports the share of the baseline graph's 15,960
   links that survive:

   | Change | Genes shared with deviance | Links kept |
   |---|---:|---:|
   | Median target (same log method) | 2,000 / 2,000 | 92.4% |
   | scran pooled size factors | 2,000 / 2,000 | 68.4% |
   | Analytic Pearson residuals (θ = 100) | 2,000 / 2,000 | 46.7% |
   | HVGs by scran::modelGeneVar | 1,015 / 2,000 | 41.2% |
   | SCTransform v2 (sctransform 0.4.3) | own 2,000 genes | 34.3% |

   A lower percentage means the neighbors changed. It does not tell you which representation
   is right. Open each run to see which cells lost the most neighbors, which genes entered or
   left, and where rare markers went.
3. **Back to the biological question.** In Cell typing, each method still uses its own documented
   input layer. Changing the Explore representation never silently changes annotation.
4. **Artifacts (optional, before final normalization).**
   - The ambient tester estimates contamination from markers a group should not express,
     using the matched empty droplets.
   - **Run SoupX** (ρ ≈ 0.01 on this sample) or **Run DecontX** (median about 2–2.5% with
     background, depending on the clusters supplied), then compare off-target drop with on-target retention.
   - **Run scDblFinder** flags about 25–27 of 1,222 cells (25 in the app, 27 in tests/artifacts.R). The expected v3 rate at 1,222 cells is
     about 0.98% (10x CG000183).
   - Nothing changes until **Adopt as a child run**. Adoption recomputes everything
     downstream, and the parent stays available.
