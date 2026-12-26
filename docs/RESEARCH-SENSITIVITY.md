# Could a population disappear just because we captured less RNA?

The experiment picked up two molecules of a marker in a cell. If you had recovered fewer molecules, would you have missed both? Would the cell still look like its neighbors?

In this experiment you keep the original counts safe and randomly keep or discard each recorded molecule in a separate copy. At 50% each molecule gets an equal chance of staying. For a marker with two counts, the chance of losing both is one half times one half, or **one in four**. This can happen without any change inside the cell.

## What to try on your own cells

1. Use an original UMI count matrix. Choose a gene that matters to your question, click **Run through PCA**, then choose **Neighbors → Build graph, maps and clusters**. If you want to practice first, open **Load PBMC example** and choose LYZ.
2. Open **Compare & export**. Under **Would these cells still group together if we had captured less RNA?** select **Keep the original cells**, **50%**, first seed **17**, two draws and **Current workflow**. A seed lets you repeat the same random choices. Click **Test lower capture**.
3. Start with 100%. This repeats your analysis with no molecules removed. Check that the same cells pick the same neighbors and stay in the same groups. If the repeat differs, investigate that first. Each additional method uses its own 100% run as the starting point.
4. Compare both 50% rows. Under **Follow individual cells**, choose a barcode. Did it lose the marker, its neighbors or both? Find another cell that kept its marker. Check whether that was enough to keep its neighbors.
5. Repeat with **Repeat quality control**. Leave the seeds and percentages alone. The app now also checks which cells would pass the new quality limits. Compare the cells lost and gained before interpreting any improvement in the remaining cells.

## What pattern should I look for?

In one run on the 80 blood cells, 51 had at least one count for the chosen gene. At 50% capture, **41 of those 51 cells** still had a count in the first draw and **45 of 51** in the second. The same original cells gave different results because we sampled different molecules.

If a group loses a marker but its cells still group together, other genes may carry the same information. If it breaks up, ask whether you lost the cells during filtering or just changed their neighbors. Neither result establishes that the population is real or that it’s an artifact.

| Read this result | What it measures |
|---|---|
| Empty, lost and added | Which barcodes had no counts left and which cells left or entered the analysis after quality control. |
| Neighbors | How many original choices survived among pairs where we can still see both cells. A high score can hide a group lost entirely during filtering. |
| ARI | The adjusted Rand index asks whether pairs of cells still belong together. Identical groupings score one regardless of group names. Near zero means agreement close to chance for groups of those sizes. |
| Marker | Of all cells that originally had the gene, how many are still present and have a count? |
| Marker lists | How many genes from each group’s original top ten are still on its list? A gene that makes several lists contributes to each. |
| Votes | What label would a cell get from the most common label among its neighbors? Ties and missing evidence stay undecided. |

## Does another measurement support the group?

For a check that goes beyond repeating the same RNA analysis, use a measurement that played no role in defining the group. Open **Check independent evidence after fitting**.

In a [blood sample with RNA and protein measurements](INDEPENDENT-VALIDATION.md), quality control kept 565 of 713 cells. An exploratory rule based on two surface proteins gave 382 of those 565 cells a CD3 or CD19 label. Only 4,811 of 8,475 neighbor choices connected two cells we could label. Of those 4,811 choices, 4,755 linked matching labels.

That tells us something about the labeled subset. It gives no answer for the unclassified cells. Also check whether one label dominates. A graph where almost everybody has the same label can score well even with unhelpful neighbors.

For a separate file, use a tab-separated table with one unique `barcode` per `capture` and the exact capture ID shown. Put the label or measured protein level in `group`. Missing rows are allowed. For sample, donor, batch or cell type choose the corresponding sample-sheet field. These measurements are never passed to the fitting worker.

Use **Download checks for this trial** before switching trials. Export the history before switching datasets. The public version contains summaries. Choose private identifiers only if you need to match the same cells again.

<details>
<summary>What stays fixed, and which steps are repeated?</summary>

A count of four means four chances to retain a molecule. At 50% the expected count is two. Possible observations run from zero to four. An original zero stays zero. For each stored count `y` the app draws `rbinom(1, size = y, prob = p)`. This is independent binomial thinning. See the [R distribution documentation](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/Binomial.html). The app draws all candidate cells in stable feature and barcode order before selecting the cohort. A fixed seed reproduces the draw given the same input, storage order and R random-number settings. Seed 0 marks the unchanged control.

**Fixed cohort** keeps every retained barcode. A zero-total retained cell fails that trial because its share would have a zero denominator. **Repeat quality control** starts with the same upstream candidate calls and reruns the app's QC metrics, reference cutoffs and review overrides. It allows cells to leave or join the cohort. It does not repeat cell calling, ambient correction or doublet classification. The app blocks known corrected counts, child runs and non-UMI inputs. Unknown prior correction leaves a provisional result. For example, the small blood panel has unknown upstream history. A corrected estimate might no longer correspond to a measured molecule.

Every chosen method sees the exact same draw. Compare the matrix fingerprints in the private history. Matching the seed, input order and percentage across fixed and repeated QC holds the draw constant. Different percentages reuse seeds. They are related trials and do not represent new biological samples. A 25% sample need not be a strict subset of the 50% sample. In each trial the app re-estimates gene selection and normalization, then refits principal components, nearest neighbors and Leiden. The active workflow keeps its gene rule, including all varying genes for the Wagner-inspired preset. Alternatives use deviance selection except SCTransform v2, which selects by residual variance. A duplicate of the ordinary active method is suppressed. Median targets follow the changed totals. Fixed targets stay fixed. The PCA weighting, dimension count, distance rule, neighbor count and clustering settings come from the active analysis. The sampling seed varies while PCA and Leiden seeds stay fixed. A rank or memory limit produces a recorded failure. UMAP coordinates do not enter the comparison.

- **ARI** is the adjusted Rand index on shared cells. It compares which pairs were grouped together, so renaming clusters cannot change it. One means identical pair assignments. A value near zero resembles chance agreement at fixed group sizes. A degenerate denominator yields no score. See [Hubert and Arabie](https://doi.org/10.1007/BF01908075).

</details>

<details>
<summary>How does the app compare marker lists, labels and independent measurements?</summary>

- **Marker lists** answer a different question. Which genes account for a larger share of the RNA in one group than elsewhere? For each workflow, keep its original group assignments. For a gene, pool its counts across cells in that group and divide by all counts in that group. Subtract the corresponding share outside it. Rank the positive differences and keep the first ten, breaking ties by gene ID. Repeat on sampled counts for the original cells still present. Count how many original markers remain on that group's list regardless of their new position. New cells lack an original group and stay out. A group with no surviving cells, no remaining comparison population or no positive baseline markers has undefined recovery. The history sums recovered and original list sizes across comparable groups. A gene appearing in two lists contributes twice. Check `groups_unassessed` alongside these totals. Cells with more counts carry more weight and repeated QC can change group composition. These descriptive markers reuse the grouping data. They cannot validate that grouping independently.
- **Votes** use the first available in-app annotation set when viewing the selected trial. Each cell receives its neighbors' most frequent available label. A tie or no usable label leaves it unassigned. Missing, unknown, unresolved, rejected and unreviewed calls do not vote. Votes compare two graphs using the same existing labels. This check does not repeat SingleR or CellTypist classification. New annotations can change the displayed votes without changing a fitted graph.
- **Compare SingleR calls** is an optional second check under **Follow individual cells**. Choose a local reference suitable for human tissue. Confirm the tissue and species, then run the comparison. The app regenerates the selected draw from the saved seed, verifies its matrix fingerprint and uses only barcodes found on both sides. Each side uses the same reference, gene symbol mapping and SingleR procedure on its own count matrix. Repeated symbols use the first ID. At 100% the same result supplies both sides. The table counts changed labels only when both calls survive [SingleR pruning](https://bioconductor.org/books/3.22/SingleRBook/annotation-diagnostics.html). Missing assignments remain separate. The selected normalization affects the grouping comparison. SingleR has its own normalization. A repeatable label can still be wrong if the reference omits a cell type.
- The history records attempts within the current capture, including rejected requests, cancellations and failed fits. Export it before loading another input. The public file contains aggregate measurements and method names. The private option includes identifiers, settings, matrix fingerprints, package versions and diagnostic text. Keep it local. Only the latest completed result has interactive barcode-level detail. The private history retains earlier trial membership and evidence summaries for the current capture.

For categorical evidence the score is the proportion of directed links with matching labels among links with both endpoints measured. For a protein it is the mean absolute difference in the supplied assay units. Check how many endpoints were observed. A dominant population can make agreement high even without meaningful clustering. Donor and batch agreement can indicate confounding. The two PDC101 partitions share a donor. Surface proteins in the 565-cell example offer an imperfect cross-check. Evidence used to train, choose or tune a method is no longer an independent test of that choice.

**Download checks for this trial** records the current attempt and trial numbers, method, seed, level, vote changes and comparable cell counts, plus the selected evidence scores and measured link counts. Compare the trial numbers with the history. An incomplete or failed evidence check is recorded separately from a successful RNA fit. Private mode adds the capture, tracked gene, vote source, marker rankings and any paired SingleR calls. The counts of comparable calls and uncertain calls are available without private IDs. Neither file exports the uploaded evidence values. Download this trial before switching away to keep the individual classifier rows and ranked marker lists. The private attempt history preserves the smaller check summaries automatically.

</details>

<details>
<summary>How to inspect an earlier attempt in R</summary>

Enable **Include real barcodes** under **Compare & export**, then **Download attempt history**. Keep that file local. These additional columns are JSON text inside CSV cells. Use R for large studies because a spreadsheet can truncate long fields. To prevent names from running as formulas, standalone text beginning with a spreadsheet operator after whitespace receives a leading apostrophe. Negative numeric results keep their signs.

- **settings** records the source fingerprint, called-cell file fingerprint when supplied, active normalization, PC count and weighting, graph and clustering settings, QC, overrides and random number generator. **trial_parameters** records the applied recipe and a fingerprint of the ordered fitted genes. The file contains no extra count matrices.
- **candidate_ids** appears once in the first row of each sampling attempt. Its order defines the positions in **baseline_groups** and **trial_groups**. Read the baseline from the 100% row for that method, then compare it with the trial of interest. A null position identifies a barcode outside that fit. A blank trial field means the run did not produce a fit. Compare cells grouped together because numbers can change between runs.
- **reviewed_checks** keeps a summary for each distinct evidence and label check evaluated for the trial. It includes availability, measured link counts, the observed scores, the source of the votes and fingerprints of the aligned inputs when available. Incomplete and failed checks stay separate from the RNA fit. No evidence values or uploaded paths are needed in these records.

To recover a table of shared and missing members for one completed draw, run the following in R after setting the working directory to the download folder.

```r
h <- read.csv("sampling-attempts.csv", stringsAsFactors = FALSE)
# Pick the first successful reduced trial and its own unthinned control.
trial <- subset(h, status == "ok" & retention < 1 & !is.na(trial_groups))[1, ]
attempt <- h[h$attempt == trial$attempt, ]
control <- attempt[which(attempt$method == trial$method & attempt$retention == 1)[1], ]
# Positions in all three arrays refer to the same original barcode.
members <- data.frame(barcode = jsonlite::fromJSON(attempt$candidate_ids[1]),
                      before = jsonlite::fromJSON(control$baseline_groups),
                      after = jsonlite::fromJSON(trial$trial_groups))
table(members$before, members$after, useNA = "ifany")
```

</details>

<details>
<summary>Exact settings, published benchmark and local checks</summary>

Run `Rscript --vanilla tests/research-sensitivity.R` from the project root with the pinned R library on the search path. The test compares the sparse draw against direct binomial draws, checks RNG restoration, verifies paired input fingerprints and repeats QC independently. Synthetic checks cover zero-total failures, sparse evidence coverage, protein differences, and preservation of the selected result when another worker finishes.

On the bundled 80-cell blood matrix, an additional local check used 100 requested features, 10 fitted components, five graph components, five cosine neighbors, scaling enabled, PCA seed 42, default Leiden settings and repeated QC. At 50% retention, seeds 17 and 18 preserved 237 and 201 of the 400 original directed links with fixed log normalization. Freeman–Tukey retained 267 and 252 against its own baseline. LYZ detection remained in 41 and 45 of the original 51 positive cells under either method. The eight original groups provided 80 marker slots per workflow. Fixed log recovered 71 of its 80 and Freeman–Tukey recovered 75 of its 80 on each draw. The groups can differ between methods. The log run's C3 retained nine of its ten marker genes at seed 17. The isolated local worker used R 4.6.1, Matrix 1.7.6, igraph 2.3.3 and callr 3.8.0. These are illustrative runs on real counts. They do not establish a more accurate method, and other settings can change the result.

[Ahlmann-Eltze and Huber](https://www.nature.com/articles/s41592-023-01814-1) studied transformations across multiple datasets and tasks. The local experiment answers a narrower question about reduced observations in this capture. It cannot recreate damaged cells, new background RNA, enrichment, sequencing chemistry or the variation among independent donors.

The numerical entry points are `pl_thin_counts`, `pl_thin_spec`, `pl_thin_study` and `pl_thin_refit` in [research_sensitivity.R](../R/research_sensitivity.R). The shared refit is in [withhold_refit.R](../R/withhold_refit.R). The controls and post-fit comparisons are in [research_sensitivity_ui.R](../R/research_sensitivity_ui.R).

</details>
