# Would this cell keep the same neighbors after normalization?

A preview compares the neighbors you already found with those from a second calculation. It leaves the current analysis intact. This guide covers the original preview. You can now also [apply a preview and return to the earlier result](PHASE2B-NORMALIZATION.md).

## Try the 80-cell example

1. In Explore, choose **Load PBMC example**, keep the fixed target at 10,000 and run through PCA. There are 230 measured genes and 30 fitted principal components (PCs).
2. In **Neighbors**, use 10 PCs, five neighbors and Euclidean distance. Build the neighbor graph.
3. In **Counts & models**, run **Repeat active log target (control)**. All 400 directed links should survive on this panel.
4. Select **Median target** and run the comparison. The median total is 180. At barcode `ATGCCAGAACGACT`, the IL7R calculation changes from ln(1 + 5 × 10,000 / 70) = 6.572682 to ln(1 + 5 × 180 / 70) = 2.628801. This is a 230-gene panel total. The observed count stays five.
5. Find that barcode's lost and gained links. Click any listed neighbor to visit its own comparison. Changing the selected cell does not refit either graph.
6. Change the graph metric to cosine. Until you build the graph, the Euclidean comparison remains in force. Build the cosine graph, return to **Counts & models** and repeat the median trial.

| Applied distance | Links retained across all cells | Retained for ATGCCAGAACGACT | Lost for this cell | Gained for this cell |
|---|---:|---:|---|---|
| Euclidean | 312 / 400 (78.00%) | 3 / 5 | GATATAACACGCAT, TCTGATACACGTGT | TGACTGGATTCTCA, GAACCTGATGAACC |
| Cosine | 327 / 400 (81.75%) | 4 / 5 | TCTGATACACGTGT | TGACTGGATTCTCA |

The denominator is 80 cells × 5 nearest other cells. For each cell, count the IDs present in both lists, then sum those counts. A→B and B→A are distinct observations. Ranks may change even when membership stays fixed. The no-change tests additionally check exact rank order, distances and weights. With k equal to the number of other cells, retention is necessarily 100%. A tie at position k makes the answer sensitive to the order of cells in the matrix.

The old comparison reported 937 / 1,200 (78.08%) in **both** rows. Its Euclidean percentage looked plausible even though it used a different graph. An agreement percentage alone would have missed that error.

## Reading the code in execution order

The line numbers refer to the Phase 2A implementation. Comments beside the calculations explain individual operations. Each row below follows one statement or a group of lines forming a single operation.

### 1. Freeze the reference and submit the trial

| File and lines | What to look for |
|---|---|
| [mod_explore.R 703–705](../R/mod_explore.R#L703) | Pass the upload and analysis generation to the models module before constructing it. A corrected layer can have exactly the parent's barcodes. |
| [mod_models.R 8–34](../R/mod_models.R#L8) | Separate the one-gene diagnostic controls from the full-matrix menu. Group the menu by the quantity being changed. |
| [130–135](../R/mod_models.R#L130) | Read the active fit and applied graph. Reject a missing or unrelated graph. Hash the analysis generation, fit identity, fitted gene order, graph key, ordered indices and search rule. The existing [snapshot](../R/phase_run.R#L19) incorporates the count layer, ordered cells, QC, target and PCA choices. |
| [137–139](../R/mod_models.R#L137) | `pending` holds the current request, `shown` the last successful trial. A session-local sequence number distinguishes repeated requests with identical settings. |
| [142–151](../R/mod_models.R#L142) | On reference change, the loop examines both slots, clears incompatible ones and removes their jobs. It runs before ordinary result observers. |
| [153–160](../R/mod_models.R#L153) | A button click reads the selected comparison. The repeat control uses the actual target. The feature-count trial requests half the fitted genes plus cutoff ties. The 15-PC trial changes only the columns used for search. |
| [161–164](../R/mod_models.R#L161) | Remove ambiguous matches from the illustrative human PBMC marker count. The 12 symbols are context for interpretation and never select features for PCA. |
| [166–169](../R/mod_models.R#L166) | Send full retained counts, baseline scores, ordered fitted genes, graph, target, scaling choice and seed together. Changing the PCA gene list cannot alter library totals. |
| [170–176](../R/mod_models.R#L170) | Retire a pending attempt, increment the counter, assign a fresh key and dispatch. Large trials and optional packages run in a separate R process. |
| [jobs.R 44–47](../R/jobs.R#L44) | Convert a background process startup error into a failed job. |
| [112–125](../R/jobs.R#L112) | `discard` cancels one job, stops polling its handle and removes that attempt's result and error. The current reference graph and unrelated jobs survive. |

### 2. Decide which numerical values enter PCA

All line references in this section are to [norm_math.R](../R/norm_math.R). Rows of the input matrix are genes, columns are retained cells.

| Lines | Operation and reason |
|---|---|
| [228–240](../R/norm_math.R#L228) | Check unique cell and feature IDs, identical score order, whole nonnegative counts and positive depth. Sum counts over every gene before choosing features. |
| [241–248](../R/norm_math.R#L241) | Older scores-only scripts can reconstruct a detached graph. The application requires an actual graph. |
| [249–255](../R/norm_math.R#L249) | Require the fitted genes and ordered graph cells to exist. Check the actual shape of the neighbor index matrix and the cap k ≤ cells − 1. |
| [256–259](../R/norm_math.R#L256) | Assign the intervention type. Keep the number of fitted PCs distinct from the subset used in the graph. Change scaling only when requested. |
| [156–166](../R/norm_math.R#L156) | Start with the original gene order. Choose either the median retained total or a specified target. |
| [133–144](../R/norm_math.R#L133) | Check package availability and the app's cohort safeguard. Seed preclustering, estimate pooled factors and refuse nonpositive or undefined values. |
| [145–151](../R/norm_math.R#L145) | Divide each factor by their arithmetic mean. For each cell divide its mean-one library factor by its pooled factor, then take the median within each precluster. A ratio of two group medians can give a different result. |
| [167–174](../R/norm_math.R#L167) | In a sparse column, adjacent offsets in `@p` give its number of stored counts. Repeat that cell's factor that many times. Apply ln(1 + count / factor) only to stored entries, since a zero stays zero. |
| [175–179](../R/norm_math.R#L175) | Analytic Pearson normalization uses signed deviations directly. Store the trial's dispersion and clipping limit. |
| [57–74](../R/norm_math.R#L57) | Estimate memory before dense work and reject invalid scalar parameters. Positive infinity permits Poisson variance or an unclipped residual. |
| [104–120](../R/norm_math.R#L104) | Estimate gene share p from the full total. The outer product gives each expected count μ = p × cell total. Divide observed minus expected by √(μ + μ²/θ), then clip. A gene with zero expected count has undefined residuals. |
| [77–102 and 180–186](../R/norm_math.R#L77) | For feature selection, process blocks of genes and rank by sample variance of clipped residuals. Absent genes receive a zero ranking score and cannot be selected. PCA still uses log values in this mode. |
| [187–203](../R/norm_math.R#L187) | Check memory before `sctransform::vst` v2. Rank genes by fitted residual variance. Match both axes by ID, preserve the actual solver and its settings and describe the combined recipe explicitly. |
| [204–217](../R/norm_math.R#L204) | Choose features from a fitted variance trend or from count deviance. Keep the same log target for PCA. |
| [218–223](../R/norm_math.R#L218) | Reject unknown trials. When a numerical layer has yet to be constructed, use the same sparse log calculation as the active fit. This prevents logging residuals a second time. |

### 3. Refit and compare

| File and lines | What the code does |
|---|---|
| [norm_math.R 261–266](../R/norm_math.R#L261) | The local `graph_for` function takes the first requested PCs and reapplies the committed k and metric. It rejects a different search rule or effective k. |
| [268–275](../R/norm_math.R#L268) | The local `refit` function invokes the production PCA implementation. In a controlled trial, a new constant feature or a loss of fitted rank would introduce another change. Stop and explain why. |
| [277–282](../R/norm_math.R#L277) | A PC-count-only trial uses an existing score matrix. The reference can have any valid dimension, including fewer than 15 PCs. A requested trial dimension must already exist. |
| [284–293](../R/norm_math.R#L284) | Keep distinct package warnings, refit the chosen numerical values, rebuild the trial graph and retain the effective features, solver, fitted dimensions and seed. |
| [phase_math.R 140–160](../R/phase_math.R#L140) | Walk across gene columns of the transposed matrix. Read one sparse column's stored values or one dense column. Check finiteness. Divide their sum by **all** cells, including implicit zeros. |
| [161–178](../R/phase_math.R#L161) | Include zero at the appropriate end of the signed range. Ignore roundoff around constants. Add one squared mean for each omitted zero and divide the centered sum of squares by n − 1. The sample SD of [−2, −1, 0] is 1. |
| [187–220](../R/phase_math.R#L187) | The existing log wrapper and the new numerical-layer entry point share a solver and memory plan. Exact SVD and iterative PCA have different workspace requirements. |
| [238–268](../R/phase_math.R#L238) | The old entry point supplies the log matrix. The common function consumes either that layer or a signed layer, validates IDs, centers, optionally divides by sample SD and accounts for constants. |
| [269–306](../R/phase_math.R#L269) | The existing solver projects each cell onto fitted directions. A projection matrix or distances allow independent checks even when the signs of the axes differ. |
| [graph_math.R 85–96](../R/graph_math.R#L85) | Estimate memory for scores, ordered neighbors and graph weights before allocating them. Blocking distances alone cannot eliminate the n × k output. This estimate covers a single job. Multiple workers and package overhead can increase total memory. |
| [norm_math.R 294–301](../R/norm_math.R#L294) | For scran, also refit a log control with target equal to mean depth. Its factors nᵢ / mean(n) have mean one, matching the pooled factors. This helps separate the log scale from the factor choice. The original graph remains the main reference. |
| [303–315](../R/norm_math.R#L303) | Count intersections with the saved ordered graph. Return IDs, per-cell counts, feature changes, directed indices, the weighted trial graph, versions and effective settings. The dense residual matrix stays out of the results cache. |

### 4. Display only results that still belong to this run

| File and lines | What the code does |
|---|---|
| [mod_models.R 180–188](../R/mod_models.R#L180) | Check the latest pending request, its reference and a completed result before publishing. Release the previous successful trial only after the replacement exists. |
| [190–199](../R/mod_models.R#L190) | Explain an absent graph, a pending fit or a failure. A failed trial can leave a previous result visible only for the same reference. |
| [200–209](../R/mod_models.R#L200) | Recheck the reference at render time. Find the selected cell by ID. Subtract the trial list from the reference for lost neighbors and reverse that subtraction for gains. |
| [210–233](../R/mod_models.R#L210) | Label the completed intervention, PCs, effective k and distance. Warn about saturated graphs and ties. The expandable record reports solver, seed, package versions and warnings. |
| [234–247](../R/mod_models.R#L234) | Show the numerator and denominator, selected markers, gene differences and the selected cell's changes. Attach the trial key and origin barcode to its buttons. |
| [248–264](../R/mod_models.R#L248) | Show the matched scran comparison and the median of paired ratios. Explain why average stability can conceal changes within rare populations. |
| [explore-next.js 36–46](../www/explore-next.js#L36) | The existing click handler attaches the trial and origin when present. The nonce lets a second click on the same cell reach the server. |
| [mod_models.R 267–278](../R/mod_models.R#L267) | Check the reference, attempt, origin and actual changed-neighbor set before following a link. A delayed browser event cannot select a cell from an earlier comparison. |

## Test evidence

The initial Shiny test on the unchanged Phase 1 application reported 15 failures and 10 passes. The initial numerical test reported three behavioral failures and five missing-interface failures. The initial Chrome run reported six failures out of seven. Additional checks cover failed previews and delayed clicks.

Run each script below from the application root with `Rscript --vanilla` and the project libraries active.

| Script | What it checks |
|---|---|
| [normalization-session.R](../tests/normalization-session.R) | 26 checks including draft versus applied graph settings, invalidation, a held result released after target A → B → A, a forced memory failure, a synthetic corrected layer and source replacement. |
| [normalization-math.R](../tests/normalization-math.R) | Eight cases including the independent base-R `prcomp` and `dist` comparison, two distance metrics, identical weighted graphs and a deliberately reordered gene subset. |
| [normalization-signed.R](../tests/normalization-signed.R) | Dense and sparse inputs on both exact and iterative solvers. Largest absolute differences from independently checked projections, variances and scores were 5.13 × 10⁻¹⁶, 1.28 × 10⁻¹³ and 4.97 × 10⁻¹⁴. Tolerances were 10⁻⁶, 10⁻⁷ and 10⁻⁸, respectively. |
| [normalization-edges.R](../tests/normalization-edges.R) | Synthetic duplicates, k capped at n − 1, one PC, tied ranks, missing and constant features, low memory, dispersion, clipping and rank loss. |
| [normalization-controls.R](../tests/normalization-controls.R) | Public PBMC 1k, 1,064 retained cells, 100 genes, 10 fitted PCs, five used for a cosine graph and k = 5. Direct scran 1.40.0 calls matched all factors and all six group summaries with zero maximum absolute error (tolerance 10⁻¹⁰). The pooled trial retained 2,444 / 5,320 links versus target 10,000 and 2,436 / 5,320 versus mean depth 8,089.6776. Direct sctransform 0.4.3 v2 used `glmGamPoi_offset`. The app matched all 100 selected IDs and all 5,320 ordered trial links. |
| [test-normalization.R](../tests/e2e/test-normalization.R) | Nine browser checks including the worked example, no-change control, a valid click, stale clicks and invalidation. |

### Additional local checks

- For the 80-cell example, compare `pl_pearson_residuals(counts, rownames(counts), 100, sqrt(80))` with `scanpy.experimental.pp.normalize_pearson_residuals(adata, theta=100, clip=np.sqrt(80), inplace=False)["X"]`. Use float64 counts and transpose into cells × genes for Scanpy. Align both axes. Across 18,400 entries, the largest absolute difference from Scanpy 1.10.3 was 7.11 × 10⁻¹⁵, below 10⁻¹¹. For the example barcode, the IL7R residual reached the upper clip of 8.944272. The observed CD79A zero corresponded to −0.446392.
- In a separate R worker using 2,000 genes on PBMC 1k, repeating the original target with 10 of 30 PCs, cosine distance and k = 5 reproduced 5,320 directed neighbors, distances and weights exactly.
- When only the system R library was visible, `glmGamPoi` was unavailable. The direct v2 call on the small panel reported `nb_offset`. It produced convergence, iteration-limit and NaN warnings. The check verifies solver reporting only. Do not draw biological conclusions from this fallback run.
- The historical scores-only diagnostic with 2,000 genes, 30 PCs and 15 Euclidean neighbors on PBMC 1k now retains 14,752 / 15,960 links for the median and 7,450 / 15,960 for Pearson. Earlier figures were 14,749 and 7,451. The old trial used a separate PCA implementation. The current trial uses the production solver and tolerance. These runs do not isolate the cause of each changed link.

### External and synthetic checks

In addition to the standard restoration test, a separate local check used the public [Baron pancreas archive GSE84133](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133) and the reader and per-library QC settings in [baron.R](../tests/acceptance/baron.R). For each of six libraries from human sample 1 and mouse sample 1, select the top 100 count-deviance genes, fit 10 standardized PCs at 10,000 and use the first five to find five cosine neighbors. Change to the median target, refit and compare the ordered neighbors against independently scaled `prcomp` scores and unit-vector distances as in [normalization-controls.R](../tests/normalization-controls.R). All 13,785 ordered trial links agreed for the 2,757 retained cells. Across the six separate graphs, 11,082 reference links remained after the change. No author-assigned cell type was used as a correctness label.

Two synthetic stress checks used 18 genes and 36 cells drawn uniformly from integer counts 1 through 50 with R seed 421. Use genes 1–12 for PCA, fit 10 PCs, build a five-PC Euclidean graph with k = 3 and retain all 18 genes in each cell total.

- Multiply whole columns by repeating factors 2, 5 and 9. At target 10,000 the largest absolute difference across the 12 logged features was 8.89 × 10⁻¹⁶. All 108 ordered links were identical.
- Starting from the original matrix, add 10,000 counts only to gene 18 in cells 1–12. The raw values of all PCA genes were identical, yet all 144 logged values in those cells fell because their denominator increased. All other cells' logged values stayed fixed. This is deliberate dilution by a simulated abundant gene.

### Interpretation

For a small sample, a changed neighborhood can be caused by sampling variability, depth, a different gene weighting or the way ties are resolved. Use the changed IDs to investigate. This phase does not rank methods by accuracy, infer cell types from a plot or apply trial results to the active UMAP or clusters. The Baron comparison checks the calculation across libraries. It does not establish biological validity.

The [pooling paper](https://doi.org/10.1186/s13059-016-0947-7), [analytic residual paper](https://doi.org/10.1186/s13059-021-02451-7) and [regularized model paper](https://doi.org/10.1186/s13059-021-02584-9) describe the methods. The matched control, stale-result handling and acceptance criteria are SingleCell Interactive design choices. The numerical results above are local observations.
