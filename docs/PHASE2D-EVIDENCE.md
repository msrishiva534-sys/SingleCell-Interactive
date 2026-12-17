# Phase 2D · Did this normalization work for my analysis?

**Start with a cell you can follow.** Until now, the preview reported a number of retained links and Compare & export used a locked QC reference. That reference could predate several method changes. The new panel compares the active named fit to the exact checkpoint immediately before adoption, even when the QC IDs are identical. The locked reference remains available for a separate question about filtering.

## Try it with the small PBMC panel

1. In **Explore**, load the PBMC example. Keep fixed-target log expression at 10,000, 2,000 requested genes, 30 PCs and scaling. Run through PCA. This example supplies only 230 genes across 80 cells.
2. In **Neighbors**, use 10 PCs, cosine distance and five neighbors. Build the graph. In **Clusters**, run Leiden at resolution 1, seed 42. Select barcode `ATGCCAGAACGACT` and gene `IL7R`.
3. In **Normalize**, choose analytic Pearson residuals, preview, name the run and press **Use for analysis**. In **Compare & export**, inspect the previous and current values. Previewing alone leaves the comparison between already adopted runs unchanged.
4. Open **Inspect this cell’s links and PC calculation**. Select a row with Enter or a click. The shared barcode changes. Return to the original cell and inspect its group, the competing overlaps and **Compare with a second Leiden seed**.
5. Keep the named trial, defer the decision or return. Keeping or deferring records your intent on that fit. Returning restores the parent and its earlier decision. The phase 2B session history remains local to that session.

### Worked observation

The imported cell has five IL7R counts among 70 panel counts. The [normalization guide](PHASE2C-METHODS.md) explains the two transformations. With the tested versions, the calculations give the following results.

| Quantity | Fixed log | Pearson |
|---|---:|---:|
| Input for IL7R | 6.572682 | 8.944272 after clipping |
| IL7R contribution to PC1 | −0.087579 | −0.189050 |
| Full PC1 score | −3.118949 | −2.151828 |
| Full PC2 score | −2.238146 | −3.844744 |
| Members shared between this cell’s two clusters | 10 of 10 | 10 of 10 |
| Links to cells of the same original group | 50/50 | 50/50 |
| IL7R-positive to IL7R-positive links in that group | 29/40 | 34/40 |
| Within-group PC variation explained by log depth | 23.19% | 37.81% |

For gene j the first component receives **(inputⱼ − centerⱼ) / divisorⱼ × loadingⱼ₁**. Add those terms over the fitted genes. The two fits have their own means, divisors and axes. PC signs can flip and tied directions can rotate. A coordinate difference alone cannot quantify displacement in a single common space.

The selected cell retained four neighbors. It lost `GATATAACACGCAT` and gained `TGACTGGATTCTCA`. Across all 80 cells, **295/400 = 73.75%** of directed links remained. Exactly 68 cells lost at least one neighbor. Yet all ten members of the selected group stayed together. For this group, marker-positive links rose alongside a higher association with depth. Both findings warrant inspection. The panel offers no independent evidence that one result is biologically better.

## How to read the evidence

**Directed links.** For each common source cell, intersect its two sets of destination barcodes. Divide the sum of those intersection sizes by the sum of eligible outgoing links from the previous graph. A → B and B → A count separately. A different rank alone keeps a link. The general helper reports unmatched cells separately and excludes their incident links. This panel requires exactly the same retained cohort and input matrix, so changing QC cannot masquerade as changing normalization.

**Membership.** Jaccard similarity equals shared members divided by the union. If 8 of 10 previous cells overlap a trial group of 12, the result is 8/(10 + 12 − 8) = 8/14. Every nonempty pair is shown, including all equally good matches. A split or merger can involve a single cell. Group numbers can be assigned afresh after every fit.

**Adjusted Rand index.** Count cell pairs assigned together in each partition (A and B) and together in both (S). If M is the number of cell pairs, expected agreement at fixed group sizes is E = AB/M. Compute **(S − E) / ((A + B)/2 − E)**. Zero denominators remain undefined. See [Hubert and Arabie](https://doi.org/10.1007/BF01908075) and [igraph’s partition comparison](https://r.igraph.org/reference/compare.html). In the worked panel the cross-method index is 0.8201. Repeating [Leiden](https://r.igraph.org/reference/cluster_leiden.html) with seed 43 gives 1.0 within each graph. One repeat only checks that particular seed. Graph construction and PCA stay fixed during this check. If there was no saved parent partition, the button fits a temporary one at the trial settings. It never attaches that partition to the saved parent.

**Depth.** Freeze a group and sample. Take the actual graph PCs, normalizing each score vector to unit length first for cosine distance. Center each PC column and the natural log of all input counts per cell within the stratum. Call these X and d. For each PC the least-squares slope is its dot product with d divided by dᵀd. Add the fitted sums of squares across PCs, then divide by total variation. The resulting fraction is **‖Xᵀd‖² / (‖d‖² × sum(X²))**. This is unchanged by signs or rotation within the retained space. A constant depth, constant coordinates or fewer than three cells gives an undefined estimate. Very small groups can still appear highly predictable. A real difference in RNA content may matter biologically.

**Observed detection.** A positive imported count defines detection even on a corrected branch. For each group and sample, divide positive-to-positive links by the outgoing links from positive cells. For group agreement divide same-label links by outgoing links to known labels. All graph destinations are eligible, including other samples. A common marker can give high agreement by chance. The marker may have influenced the denominator, the fitted model, feature selection, PCA and the decision to inspect that group. **This is descriptive evidence. No marker is held out.** The later gene-withholding experiment will remove selected rows before normalization and refit on a frozen cohort.

## Optional sample labels and export

Open **Add sample or group labels**. For an upload, declare cells or nuclei if known. Use a tab-delimited file containing the displayed capture ID, original barcode and group, sample or both. Here is an example of the format with **invented labels**, covering only two rows of the bundled panel.

```text
capture	barcode	group	sample
Capture-445e876e	ATGCCAGAACGACT	Example A	Sample 1
Capture-445e876e	GCAGCTCTGTTTCT	Example A	Sample 2
```

Leave unknown values blank. The literal text `NA` is a label. Each barcode must occur at most once in the table and belong to this import. Changing a file can change its capture ID. An uploaded group overrides grouping by the previous partition. Without group labels or a previous partition, results pool all cell types within each available sample. Missing sample or group values exclude a source from those summaries. A target with an unknown group is omitted from the same-group denominator. A sample with no observed members contributes no estimate.

The download places five possible artifacts under `after_pca`. Their common prefix is `normalization_evidence`.

| Suffix | Contents |
|---|---|
| `.json` | Both fit IDs, selected observation, settings, denominators, group source, partition parameters and any repeat results. |
| `.csv` | One row per directed pair in the union, classified as retained, gained or lost. |
| `_cells.csv` | Per-cell changes, the two cluster labels, supplied group and sample assignments and observed detection. |
| `_groups.csv` | Every nonempty intersection when both partitions are available. |
| `_populations.csv` | Counts, paired fractions of variance explained and raw link numerators and denominators. No estimates are available if no retained cell has complete metadata. |

Default exports use the same barcode aliases on both sides. Supplied group and sample names are replaced consistently across files. Private export can include real barcodes, names and notes. **Aliases do not guarantee anonymity.** Keep the original metadata table and counts locally. An evidence summary cannot recreate those inputs.

## What the public reruns showed

### PBMC 1k · graph and seed sensitivity

This is an empirical comparison of one capture. We used 1,064 retained barcodes, 33,538 measured genes, 2,000 PCA features, scaling, 30 PCs, Euclidean distance and 15 neighbors. Each trial used the same fixed-10,000 parent. Leiden resolution was 1 with seed 42. The final column compares that trial to itself at seed 43.

| Trial | Links kept of 15,960 | Shared genes of 2,000 | Groups | Adjusted Rand vs parent | Adjusted Rand on repeat |
|---|---:|---:|---:|---:|---:|
| Fixed log control | 15,960 | 2,000 | 11 | 1.000 | 0.819 |
| Median log, target 7,069 | 14,752 | 2,000 | 11 | 0.935 | 0.869 |
| scran | 10,913 | 2,000 | 12 | 0.889 | 0.992 |
| Analytic Pearson | 7,450 | 2,000 | 12 | 0.774 | 0.982 |
| SCTransform v2 recipe | 5,482 | 760 | 13 | 0.770 | 0.780 |

Even the unchanged graph yielded a different partition at another seed. A large graph overlap measures preservation of the starting geometry. It cannot tell us whether the starting geometry was biologically useful. For scran, the separate mean-one library control gave 10,923 retained links. Its scale differs from the fixed-target control.

**Why the original counts changed.** Replaying the previous dense trial PCA on the same values reproduced 14,749 links for median log and 7,451 for Pearson. [The current PCA](../R/phase_math.R#L257) requests an extra component to diagnose the cutoff, uses tolerance 10⁻⁸ and retains 30 components. That change affected 59 median and four Pearson directed pairs between trial graphs despite net retention changes of just +3 and −1. The old native SCT fallback yielded 5,607 links on the historical PCA and 5,608 on the current PCA. Changing to the installed `glmGamPoi_offset` solver gave 5,482 with current PCA. Native `nb_offset` emitted convergence and iteration warnings. The comparison isolates computational sensitivity and cannot validate the native fit biologically.

Tested versions included R 4.6.1, Matrix 1.7.6, irlba 2.3.7, uwot 0.2.4, igraph 2.3.3, scran 1.40.0, scuttle 1.22.0, sctransform 0.4.3 and glmGamPoi 1.24.0.

### Pancreas · group and marker sensitivity

The [Baron et al. study](https://pubmed.ncbi.nlm.nih.gov/27667365/) supplies human and mouse pancreas counts and author annotations via [GSE84133](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133). Our own check used three libraries each from human1 and mouse1. We held 100 genes and 10 fitted PCs fixed, built cosine graphs with five PCs and five neighbors and compared fixed log with median log within each library. Library counts alone cannot establish the number of independent donors.

- Across 2,757 retained cells, 19 of 76 group-by-library rows had fewer than three cells. All directed counts matched independent loops. For estimable groups the maximum absolute discrepancy from separate linear regressions was 3.25 × 10⁻¹⁵.
- In human1_lib1 the 60 alpha cells had depth association 2.94% → 2.17%. Same-label links fell from 288 to 286 of 300, while GCG-positive links fell from 295 to 294 of 300.
- In mouse1_lib1 the three alpha cells all expressed Gcg. All 15 outgoing links reached Gcg-positive cells and zero reached another alpha-labeled cell under both targets. With only two other alpha cells available per source, at most six links could match the label. Marker presence alone cannot establish population retention.

These are local sensitivity results. The published [transformation comparison by Ahlmann-Eltze and Huber](https://www.nature.com/articles/s41592-023-01814-1) included downsampling tasks with a separate reference. Our comparison of two fits on identical counts has no equivalent independent reference. The original labels may themselves depend on expression. The app's depth and marker diagnostics are descriptive measures chosen for this project.

### Synthetic checks

Two hundred randomized graph and partition comparisons matched dense set and contingency-table calculations. Across 168 defined adjusted Rand scores the largest difference from igraph was 7.08 × 10⁻¹⁶. A further 120 randomized metadata exercises included shuffled IDs, groups with punctuation and missing labels. The largest discrepancy across 674 estimable group regressions was 8.05 × 10⁻¹⁵. These tests check the arithmetic under known conditions, separate from empirical examples.

## Follow the implementation

The original graph and normalization engines are unchanged. The new code reads their completed objects. The only extra fit is an explicit Leiden diagnostic.

| File and lines | Operation and purpose |
|---|---|
| [mod_explore.R 113](../R/mod_explore.R#L113) and [839–843](../R/mod_explore.R#L839) | Insert the comparison before the existing QC report and give it the shared decision, restore handler and registry-backed graph. |
| [normalization_run.R 163–171](../R/normalization_run.R#L163) | Read only the top history entry when its source token and parent key agree and restoration is finished. |
| [normalization_evidence.R 2–26](../R/normalization_evidence.R#L2) | Parse the optional TSV as text, reject duplicate or wrong-capture keys, and match partial labels to imported barcodes. |
| [28–52](../R/normalization_evidence.R#L28) | Verify capture, retained cells, QC, input counts and both applied graph settings. Recover the actual saved partition. Hash the graphs and partitions so subsequent edits invalidate repeats. |
| [54–64](../R/normalization_evidence.R#L54) | Use the recorded parent where possible. Otherwise produce a clearly labeled temporary partition from the saved graph. |
| [66–119](../R/normalization_evidence.R#L66) | Clear old metadata before parsing a replacement, including when an edit hides the fit. React to explicit keep, return, defer and repeat actions. |
| [121–176](../R/normalization_evidence.R#L121) | Reuse link and cluster results as gene and barcode selections move. Group by supplied labels or the original partition and provide a single report to display and export. |
| [normalization_overlap.R 3–50](../R/normalization_overlap.R#L3) | Check indices before mapping to IDs. The loop compares separate sets for each source and preserves retained, lost and gained destinations. |
| [53–109](../R/normalization_overlap.R#L53) | Sort observed intersections to avoid a dense cluster grid. Compute unions, ties, splits, mergers and adjusted Rand from membership counts. |
| [112–131](../R/normalization_overlap.R#L112) | Preserve resolution, backend, iterations and weights. Vary only the seed for a diagnostic repeat. |
| [normalization_populations.R 3–32](../R/normalization_populations.R#L3) | Normalize cosine vectors, center depth and scores within strata, and aggregate the squared regression terms without a dense gene matrix. |
| [35–117](../R/normalization_populations.R#L35) | Align metadata by ID. Read one raw gene row. Compute positive and same-label link counts separately for each graph using identical source strata. |
| [normalization_story.R 2–89](../R/normalization_story.R#L2) | Keep controls stable, trace both numerical inputs and use the means, divisors and loadings from each fit. |
| [90–213](../R/normalization_story.R#L90) | Show the selected cell, group membership, seed context and denominators. Display unavailable measurements separately from zero. |
| [214–280](../R/normalization_story.R#L214) | Bind cell, gene and neighbor rows to the current comparison. Ignore stale selections. Search and sort operate on display rows only. |
| [normalization_evidence_export.R 2–64](../R/normalization_evidence_export.R#L2) and [export_next.R 81–89](../R/export_next.R#L81) | Write one status at a time. Apply consistent aliases and record effective settings only for the exported fit. |
| [mod_models.R 222–227](../R/mod_models.R#L222) and [phase_controller.R 315–321](../R/phase_controller.R#L315) | Reuse preview cancellation on return. Record a deferred decision against the specific fit even when the QC hash is shared. |

### Regression history and reproduction

The baseline lacked the graph and population functions and both comparison states in Chrome. Once the panel existed, new tests exposed unwired actions, stale labels after a rejected replacement, missing group-to-cell aliases and an incorrect available flag for disjoint metadata. An early test fixture also lacked the source checksum and was corrected to mirror the actual importer. The final browser check compares complete directed pair sets against two separate graph downloads and checks both return paths.

From the app root, activate the SingleCell Interactive runtime and run the new regression files individually.

```sh
# Use the project's installed packages, including private libraries in paths containing spaces.
export R_LIBS="$(Rscript --vanilla -e 'source("R/setup_plan.R"); pl_setup_environment(); cat(paste(.libPaths(), collapse=.Platform$path.sep))')"
Rscript --vanilla tests/normalization-overlap.R
Rscript --vanilla tests/normalization-populations.R
Rscript --vanilla tests/normalization-evidence.R
Rscript --vanilla tests/e2e/test-normalization-evidence.R
```

The full runner and supplemental scripts live in the permanent local runtime records. Chrome was exercised on this Mac. Physical touchscreens, other browsers and biological accuracy on new uploads remain unverified. The next experiment will test whether grouping persists when genes are withheld before normalization.
