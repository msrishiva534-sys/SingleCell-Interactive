# Which genes differ, and does the difference repeat across samples?

You find a cluster with high counts for an immune marker. That raises two different questions.

| Question | What counts as one observation? | What the result can tell you |
|---|---|---|
| Which genes distinguish these groups of cells? | Each cell in the selected groups | Which genes help describe those groups in this dataset |
| Within one cell type, which genes differ between conditions? | Each independent biological sample, with paired measurements linked to the same donor | How large a difference we estimate between conditions and how consistently we see it across donors |

Ten thousand cells from one donor tell us a lot about that person’s cells. They still give us only one person. Treating each cell as an independent donor can make chance differences between people look like convincing treatment effects. [Squair and colleagues investigated this problem](https://doi.org/10.1038/s41467-021-25960-2).

Open **Explore my data → Differential expression** with a matrix loaded. Neither comparison replaces the active analysis.

## Which genes distinguish these groups of cells?

1. Choose **Run through PCA → Neighbors → Build graph, maps and clusters**. In **Clusters**, choose the grouping you want to explore.
2. In **Differential expression**, choose a group for A and one other cluster or all remaining cells for B. Choose a gene. Each dot is a cell. Its position along the group axis identifies A or B and its height gives the log expression after scaling. Look for a shift across many cells or a few high points. Click a point to trace the observation.
3. Choose **Run this comparison**. Select a row. Read the fraction of cells where the gene was detected alongside the average expression. Two groups can have the same mean even when one has a few high cells and the other has many low ones.
4. A gene that helped define the groups has a head start when you ask which genes distinguish them. [Withhold the gene](PHASE3A-WITHHOLDING.md), regroup the cells and check whether the same cells still stay together. [OSCA describes this selection problem](https://bioconductor.org/books/3.12/OSCA/marker-detection.html).

<details>
<summary>How do I read the marker scores?</summary>

The app subtracts the mean log expression in B from the mean in A. The cell plot, means and Wilcoxon ranking use the active log values, including any accepted correction. AUC answers a second question. If we picked one cell from each group, how often would A be higher? The app counts every A–B pair and awards half credit for a tie. An AUC of 0.5 can arise if all pairs tie. A gene with no positive expression in either group on this scale gets no rank.

Detection uses the **original** counts. Divide the number of cells with a positive observation by every cell in the group, including the zeros. If you have sample IDs, check the fraction within each sample as well.

</details>

## When I detect one gene, which others tend to appear?

In **Differential expression → Group cells by detection of a gene**, search for any measured RNA gene, including one left out of PCA. A UMI is a tag used to count captured RNA molecules. With a minimum of one, group A has at least one original UMI for that gene. Group B has zero. A zero means the experiment didn’t detect that RNA in that cell. The cell could still have made it.

**Try this on the bundled PBMC 1k matrix.** CD3D and CD3E encode [two parts of the T-cell receptor complex](https://pubmed.ncbi.nlm.nih.gov/31461748/). If we miss one RNA, do we still see the other? Use the supplied cells, original UMI counts, the MT- prefix and default quality filters. Our run kept 1,064 cells. Choose CD3D for the groups and CD3E in the **Gene** box above the tabs. The first fixes the comparison. The second changes the plotted measurement.

| Original CD3D counts | Cells | Cells with CD3E detected |
|---|---:|---:|
| At least one | 463 | 449 (97.0%) |
| Zero | 601 | 52 (8.7%) |

Look at the **52 cells** in the second row. A rule that requires one CD3D count would miss them despite seeing CD3E. That observation gives you a reason to look at additional T-cell markers. It cannot tell you whether each of those 52 cells is a T cell.

Raise the minimum to two. A shrinks to 416, B stays at 601, and the 47 cells with one CD3D count sit out the comparison. We still see CD3E in 409 of 416 cells in A. In this example the association persists when we set aside single counts. To investigate whether RNA recovery contributes, switch **UMAP → Colour by → Total counts** and use the [linked cell selections](POPULATIONS.md). Compare cells with similar totals and check the pattern in each donor.

The app leaves a gene used directly to define the two groups out of the test table. It remains available for inspection. Other genes that contributed to an exploratory choice can still look unusually strong. A second dataset or a label from another measurement gives a more independent check.

### Which cell-level comparison fits the question?

- **Wilcoxon ranks** are useful for a first look, especially with many zeros. The app reports the chance that an A cell ranks higher than a B cell, counting ties as half. This is a description of these cells. It does not give a treatment p-value.
- **MAST** helps when a gene might appear in more cells yet have a smaller amount in the cells where it appears. It models detection and positive log expression separately, then asks whether group membership improves their combined fit. Read the two effects alongside the plot. The detection effect uses log odds. The amount effect uses log base 2. A positive effect points toward A. The original-count detection percentages can differ from MAST detections if the active layer was corrected. [Finak et al.](https://doi.org/10.1186/s13059-015-0844-5)

MAST is optional in **Setup → Analysis methods**. The app requires eight cells per group and four eligible genes, each with at least five detections and two zeros per group. It flags failed fits. A gene expressed in just one group can fail these checks, so keep the descriptive plot. Adjusting for how many genes each cell detects can reduce capture differences or remove a genuine difference in RNA content. Try both settings and inspect what changes. Neither test turns cells from one donor into independent donors. [Why replication matters](https://doi.org/10.1038/s41467-021-25960-2)

### Can I compare two highlighted populations across donors?

[Save two groups](POPULATIONS.md) as A and B. In the **Sample sheet**, record sample and donor for each original candidate barcode. Choose **Compare A and B within donors** if both groups come from the same sample in each person. The app adds the original counts separately for A and B in each donor. It tests A relative to B with edgeR or DESeq2, accounting for the paired measurements. Check coverage in both groups. This comparison requires complete donor pairs and one selected sample per donor. Two donors is a minimum software check. With very few donors, one person can drive the result.

If your question is about treatment, highlight the cells of interest and choose **Compare conditions here**. Include the original condition labels in the sheet. Compare the same cell type across conditions where possible. If you deliberately combine cell types, a shift in their proportions can account for a change in the total counts for a gene. Use the donor plot and cell totals to inspect that possibility.

## Within one cell type, which genes differ between conditions?

Imagine measuring monocytes before and after treatment. You’ll want to know whether several people show the same change or just one person with many cells does. The app adds up the original counts from the selected cells in each sample. This is called *pseudobulk*. Each donor can then contribute a measurement under each condition.

**Try the controls first.** Turn on **Try a synthetic paired study**. Leave T, control, treated and paired selected. This creates six simulated donors, each measured twice. The example uses seed 42 and runs separately from your matrix.

Choose **Gene1**. The horizontal axis shows conditions. Each point shows one sample’s gene counts per million total counts for the chosen cell type. A line joins the two observations from one donor. Look for several lines moving in the same direction. Click a point to see which cells contributed. These are measured shares before the model makes any adjustments. Ask how the picture would change if you removed the donor with the steepest line.

### Which test should I choose?

Install **Setup → Analysis methods** and restart if a method is missing. Both tests use the same sample counts and study design. Both borrow information across genes to estimate how much measurements vary between donors.

- **edgeR**, the default, is a practical first choice when many genes have very few counts. Its filter uses your study design to set aside genes with too little information. Its robust fit helps limit the influence of genes with unusual variability. [edgeR method paper](https://doi.org/10.1093/nar/gkaf018).
- **DESeq2** gives an estimated change and a standard error, which tells you how precisely that change was estimated. Check that enough genes have counts in every sample. This app uses those genes to put the samples on a comparable scale. [DESeq2 method paper](https://doi.org/10.1186/s13059-014-0550-8) and [official workflow](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html).

Choose your main test before looking at the results. Run **edgeR**, inspect one gene, switch to **DESeq2** and click **Run this comparison** again. The donor dots stay fixed. Scaling and the set of genes tested may change. Check whether the direction and size of the effect hold up. Taking whichever p-value is smaller would exaggerate the evidence.

### Use your own experiment

Use a single original count matrix with a shared set of gene IDs and unique barcodes. If several libraries were combined upstream, retain library prefixes on barcodes and check that rows are aligned. Review cell calling and QC by capture before combining libraries. This screen does not align different gene sets or perform per-capture QC for a merged study. Confirm **UMI counts** and **No** prior ambient RNA correction only if the acquisition record supports those choices.

Under **Compare & export**, check **Include real barcodes** to authorize the private template. Return to **Differential expression → Sample sheet**, download the template and retain the header row. Edit as tab-separated text. Preserve leading zeros and barcode suffixes. Avoid names or direct personal identifiers. Load the sheet using **Load a tab-separated sample sheet**.

| Column | Meaning |
|---|---|
| capture, barcode | Use the exact capture ID and cell IDs from the template. One row per candidate barcode, including QC exclusions. |
| sample | ID for a particular library. Each sample must map to one donor, condition, batch and covariate. |
| donor | Independent biological replicate. Use the same ID for repeated measurements of one individual. |
| condition | Experimental condition such as untreated or treated. The selected comparison minus reference determines the direction. |
| cell_type | Population to compare within. Record whether you measured it independently or inferred it from RNA. |
| batch | Optional categorical laboratory batch. Include for all samples or leave blank throughout. |
| covariate | Optional single numeric sample attribute such as age. Leave completely blank if unused. |

In the six study columns from `sample` through `covariate`, a blank or the exact text `NA` means missing. R often writes missing values this way. Use another unique code consistently if a real donor or group is named `NA`. Keep `capture` and `barcode` exactly as supplied. A partly filled study column blocks the import.

The importer skips extra columns and reports how many were ignored. Leave clinical notes, names and unrelated metadata out of the file. Template fields and identifiers appear in private exports. For descriptive metadata elsewhere, a column can be wholly blank. Testing needs sample, donor, condition and cell type. The app checks whether the IDs match. It cannot validate the biology or resolve incorrect annotations. For example, the two PDC101 batches came from one donor.

### Who actually contributes to the comparison?

Look at **before_QC**, **cells** and **status**. The default minimum of one cell makes every observed sample visible. Consider whether each sample includes enough cells to represent the population.

- **No monocytes in a sample** means we have no measurement for monocytes there. Entering zeros for every gene would falsely suggest that monocytes were measured.
- **Monocytes are present but a gene has no counts** gives a real observed zero. That sample can contribute to this gene’s comparison.
- **Two libraries from the same donor and condition** can be merged only if they are technical repeats with matching sample information. Until resolved, they appear separately and still count as just one donor.
- **Paired** means each contributing donor has both conditions. **Unpaired** requires separate donors in each condition. The app requires at least two contributing donors per condition. That minimum makes the calculation possible. It offers no guarantee of precision.

If all controls came from one batch and all treated samples from another, the model cannot tell batch from treatment. The app stops the test when those effects cannot be separated or the design leaves no information for estimating variation. Use a different design for repeated time courses or more complex experiments.

### What does the result support?

A **log₂ fold change** of +1 means the estimated relative expression is twice as high in the comparison condition as in the reference. A value of −1 means half as high. Check the donor dots before interpreting the group average. The test concerns expression within the chosen population. It does not test whether that population became more common.

A **p-value** tells you how unusual a result at least this extreme would be under the fitted model if there were no condition effect. Testing thousands of genes gives many chances to see a small value. Read the **adjusted p-value** alongside the estimated change and the individual donors. The adjustment covers genes with a reported p-value for this cell type, comparison and method. It doesn’t cover every other question you tried. A blank value means no usable test result.

<details>
<summary>Which counts, assumptions and statistical tests are used?</summary>

For each included donor and condition, the app sums all **original** gene counts in retained cells of the chosen type. The sparse count matrix is multiplied by a sparse cell-to-sample membership matrix. A total of two cells with counts 3 and 0 is 3. An absent sample creates no column. The sample test ignores log values, corrected estimates, residuals and the gene list used for PCA. A transformation change alone leaves this fixed-label analysis unchanged. Excluding cells changes it.

A paired design includes each donor’s baseline so the comparison uses changes within each person.

**edgeR** requires edgeR, limma and statmod. The edgeR 4/5 pipeline runs `filterByExpr` against the stated design, recalculates library totals, obtains TMM normalization factors, runs `glmQLFit(robust = TRUE)` and tests the last coefficient with `glmQLFTest`. Effective library size is filtered total multiplied by the TMM factor. The robust fit moderates gene-wise variability estimates. TMM assumes enough comparable genes remain to estimate relative scales. These measurements alone cannot identify a global change in absolute RNA output.

**DESeq2** removes genes with no counts anywhere. For each gene measured in every sample, it divides each sample’s count by the gene’s geometric mean across samples. The median of those ratios is the sample size factor. If no gene has a positive count in every sample, this calculation stops. Very few shared genes can make the factors unreliable. Both approaches depend on finding enough genes that are comparable between samples.

DESeq2 reports the average count after division by the sample size factors (`baseMean`), an unshrunk log2 fold change (`logFC`) and its standard error (`lfcSE`). The two-sided Wald test uses their ratio, `logFC / lfcSE`. The app requests a parametric trend for variation and reports the trend actually fitted. It disables adaptive independent filtering and count replacement. The default Cook’s check can withhold a p-value for an influential observation when the design permits. A blank p-value leaves the adjusted value blank too. Always inspect individual donors, especially with few replicates. The [fitting code](https://github.com/thelovelab/DESeq2/blob/devel/R/core.R) and [results code](https://github.com/thelovelab/DESeq2/blob/devel/R/results.R) document those options.

For paired samples, the app checks how often each donor’s raw counts per million changed in the fitted direction. For unpaired samples, it compares each donor in one group with every donor in the other. The pairs reuse donors, so they contribute no extra independent observations. A tie agrees only with an exactly zero effect. The reported statistics are the edgeR F statistic with denominator degrees of freedom or the DESeq2 Wald statistic. The app uses Benjamini–Hochberg adjustment and reports no fold-change confidence intervals. Constant covariates and variables fully accounted for by the paired donor terms are disclosed and omitted.

</details>

### What happens when I change the analysis?

After changing quality filters or rebuilding the clusters, check the comparison shown above **Run this comparison**. The app keeps valid selections. A cluster number can survive a refit even when its member cells change. Run the same question again, then open **Which cells changed groups or sample assignments since the last comparison?** under the plot. This compares consecutive runs of the same kind on the same capture. The marker view tracks membership in A and B. The condition view tracks included cells by sample, donor, condition and cell type. A different question or a revised sample sheet can also change those assignments.

Use **Download results** after a successful fit. Imported exports require the real-ID setting. Keep them private. The condition ZIP includes attempt settings, cell coverage, exclusions, design, full tested table, library factors and sample sums. Extract it locally, set R’s working directory to that folder and run `source("replay.R")` with the same engine and package version recorded in `method.txt`. The replay checks that version before fitting. Verify by gene ID. The script starts from sample sums. Reconstructing those sums requires your original matrix and the inclusion ledger. The history records Run requests for this capture, not every exploratory menu movement. A marker ZIP reports exploratory results and cell memberships. A MAST ZIP also includes the eligible expression values, model details and a script to repeat that fit. Keep it local.

### Evidence and limits

- [Single-cell Best Practices](https://www.sc-best-practices.org/conditions/differential-gene-expression/) and [OSCA](https://bioconductor.org/books/3.23/OSCA.multisample/multi-sample-comparisons.html) describe replicated analyses of cell populations. [Squair et al.](https://www.nature.com/articles/s41467-021-25960-2) evaluated false discoveries when biological replication is ignored. [edgeR documentation](https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf) describes the model. This app implements a restricted design for one contrast at a time.

For one real-data check we took 25 pancreatic beta cells from each of four people and assigned **artificial conditions**. In these same 100 cells, edgeR tested 3,437 genes and DESeq2 tested 12,475. The difference reflects which genes the two procedures admitted to the test. Those numbers do **not** count genes that responded to treatment. The comparison used invented groups, so it provides no evidence of a treatment effect.

<details>
<summary>Reproduce the sample checks</summary>

- From the project root in the pinned environment, run `Rscript --vanilla tests/research-de.R` and `Rscript --vanilla tests/research-de-session.R` for synthetic arithmetic, missingness, confounding, pairing, reversal, replay and privacy checks.
- Run `Rscript --vanilla tests/research-deseq2.R` to check against a separate donor formula, including an extreme-sample case with a withheld p-value. Append the path to a verified local `GSE84133_RAW.tar` to reuse the Baron check below and compare DESeq2 against a separate formula. With the same 100 cells, edgeR 5.0.0 tested 3,437 genes. DESeq2 1.54.2 tested 12,475 genes after excluding 7,650 all-zero rows. It used 7,860 genes for median ratios. These totals describe how many genes entered each test. They say nothing about how many changed.
- For a separate input check run `Rscript --vanilla tests/research-de-baron.R /path/to/GSE84133_RAW.tar`. It uses the existing [Baron et al. archive](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133) with its verified checksum. The first 25 author-labelled beta cells in each of four human files share 20,125 genes. The test compares donors 1 and 2 against 3 and 4 using **artificial condition labels**. An independent aggregation and edgeR call matched the sample counts, gene IDs and all 3,437 fitted rows within 10⁻⁶ under edgeR 4.10.7. This validates arithmetic against the same engine. It cannot validate a treatment effect.

</details>
