# How can I try a different normalization and return to my earlier analysis?

To find out whether normalization changed your cell’s neighbors, keep the same cells, input counts, genes, gene scaling and neighbor settings. A preset that also chooses new genes, such as the combined SCTransform v2 option, answers a broader question. For a comparison that fixes the genes, use [Normalization alone](RESEARCH-ROADMAP.md). The [preview guide](PHASE2A-COMPARISONS.md) explains the original calculations.

## Try it on the bundled PBMC panel

1. Under **Explore**, load the 80-cell PBMC example. Keep the fixed target of 10,000, run through PCA, then build a **Neighbors** graph with 10 PCs, 5 neighbors and cosine distance.
2. In **Normalize**, select **Analytic Pearson residuals (θ = 100)** and click **Preview**. On this example 295 of 400 directed links survive. Open **Counts & models** to see the same preview. The one-gene diagnostic controls do not set the parameters of a whole-matrix fit.
3. Enter `Pearson A` as the analysis name. Press **Use for analysis**. The saved preview supplies the matrix, PCA and graph. The new 2D and 3D maps are fit separately. Leiden uses the graph. If a map is still running, wait for the status on **UMAP**.
4. Choose gene `CD79A` and barcode `ATGCCAGAACGACT`. In **PCA**, open **Show the math · from count to score**. Reconstruct the value below. The separate two-gene lesson still uses the library-depth log scale.
5. Return to **Normalize** and preview **Median target**. Name it `Median B` and adopt it. The panel's median is 180. **Return to previous run** once restores `Pearson A`, including its completed graphs, maps and groups. Press it again to restore the fixed log analysis. If that run had no maps, the restored map tab asks you to fit them.
6. To keep the baseline, leave a preview unadopted or return to the original run. To defer, use the decision control in **Compare & export**. A named normalization and its history live in the current session. Export evidence before closing.

### Trace one zero all the way into a PC

| Quantity | Calculation in this example |
|---|---|
| Count and depth | 0 observed CD79A molecules among 70 panel counts. Across the 80 cells, 56 of 19,633 counts are CD79A. |
| Log reference | ln(1 + 0 × 10,000 / 70) = 0. |
| Common-share expectation | μ = 70 × 56 / 19,633 = 0.1996638313. This assumes a constant underlying gene proportion. |
| Variance | With θ fixed at 100, V = μ + μ² / 100 = 0.2000624878. |
| Pearson input | (0 − μ) / √V = −0.4463921698. Clipping at ±√80 leaves it unchanged. A negative residual means fewer counts than expected. |
| PCA coordinate for this gene | (−0.4463921698 − 0.1488581479) / 2.5855991537 = −0.2302175559. The subtracted mean and sample SD belong to this fit. |
| Component score | Multiply each adjusted gene value by its matching loading and add over all fitted genes. A PC and its loadings can flip signs together without changing distances. |
| Projection check | With orthonormal loadings, total squared length from the center equals the sum of the first k squared scores plus the squared leftover length. The leftover length measures a cell across genes. The Pearson residual above measures one gene in one cell. |

Depth here means the sum over the **230 measured panel genes**. Changing the PCA gene list does not change that denominator. With corrected inputs the corresponding counts are estimates. The imported observations remain available to inspect.

## Read the changes in execution order

The links use the local Phase 2B source line numbers. Each row explains one statement or the lines of one operation. The inline comments mark where data are read, validated, retained or released.

### One chooser, one preview

| Lines | What the code does and why |
|---|---|
| [mod_explore.R 48–65](../R/mod_explore.R#L48) and [mod_models.R 1–9](../R/mod_models.R#L1) | Build one tab set. Place a single conditional panel before the contents so switching tabs keeps the same inputs. |
| [mod_models.R 11–44](../R/mod_models.R#L11) | Group methods separately from feature, scale and PC diagnostics. Expose preview, cancel, name, use and return according to server state. |
| [155–175](../R/mod_models.R#L155) | Hash the active analysis, gene order, applied graph, neighbor rows and search rule. Keep pending and displayed requests separate. The loop visits both slots, revokes any stale entry, then discards its worker or result. |
| [176–190](../R/mod_models.R#L176) | Require the current reference, selected method and a saved fit. A failed retry can leave a matching earlier success usable. The output loop keeps the three visibility flags live even when the controls are hidden. |
| [191–224](../R/mod_models.R#L191) | Display the committed name, units and warnings. Cancel before a return. A method edit retires a pending request. The use handler checks eligibility again and passes the actual displayed object. |
| [225–253](../R/mod_models.R#L225) | Read only committed graph settings and the current count layer. Exclude ambiguous marker symbols. Give every retry a fresh key. Send large fits and optional packages to another process. |
| [255–281](../R/mod_models.R#L255) | Publish only a finished, current result. Release the superseded result. Report a failure separately from the last successful preview. |
| [282–321](../R/mod_models.R#L282) | Count retained, lost and gained links by cell ID. Label the reference and trial, distance, rank, ties, package messages and conditions that force perfect overlap. |

### Which numbers enter PCA?

| Lines | What the code does and why |
|---|---|
| [phase_math.R 60–88](../R/phase_math.R#L60) | Transform only stored sparse entries. Keep the starting method and share the log matrix until switching. `pl_input_values` returns fitted values and refuses a missing signed layer. `pl_input_label` supplies the units. |
| [norm_math.R 139–153](../R/norm_math.R#L139) | Precluster the retained cells, request pool sizes 21, 26, …, 101, and inspect raw scran factors. Reject a zero, negative or nonfinite factor. Divide by the factor mean, then pair each factor with its cell and precluster. |
| [158–186](../R/norm_math.R#L158) | Compute fixed or retained-median log values, pooled ln(1 + count / factor), or clipped analytic residuals. For the sparse pooled matrix repeat each divisor only for stored observations in its column. Save actual parameter values. |
| [187–215](../R/norm_math.R#L187) | Distinguish choosing genes by analytic residual variance from using residuals for PCA. For SCT save the actual `sctransform::vst` v2 solver, eligible genes, ranking, coefficients, variance floor and clipping limits. |
| [216–241](../R/norm_math.R#L216) | Check package dependencies in a loop before trend fitting. Record diagnostic feature rules separately. A log trial uses the production log transform with its effective target. |
| [248–290](../R/norm_math.R#L248) | Freeze the current reference. Estimate dense copies, graph rows, loadings and scores before retaining a preview. Stop above the configured budget. This estimate cannot guarantee the operating system's peak memory use. |
| [291–324](../R/norm_math.R#L291) | Reuse the reference PC count and distance. Reject rank loss or changed genes in a controlled comparison. Capture package warnings and messages, fit the selected layer and recompute neighbors from its scores. |
| [325–353](../R/norm_math.R#L325) | Record fitted rank and dropped genes. Compare scran against a second log reference with a matched mean factor. Save the ordered links and weights. Include the actual fit and inputs only for adoptable methods. |
| [phase_math.R 211–214, 262–265, 334–343](../R/phase_math.R#L211) | Budget, fit and project from the same matrix. Read one cell in fitted gene order. Center, then divide by the saved divisors. With scaling off each divisor is one. |
| [phase_pca.R 10–106](../R/phase_pca.R#L10) | Name the run and layer and show the requested rank, scaling and seed in the reproduction instructions. |
| [133–153](../R/phase_pca.R#L133) | Match immutable IDs. Read the count, full depth and saved input independently. Flag corrected estimates. Substitute the actual target for log methods. |
| [154–169](../R/phase_pca.R#L154) | Look up the scran factor by barcode, or calculate the analytic mean, variance and clipping bounds from the full cohort. |
| [170–184](../R/phase_pca.R#L170) | For SCT use the fitted intercept and slope with log10 depth, then apply its variance floor. For both residual methods show the unbounded calculation and the saved clipped result. |
| [300–316, 379–393, 419–420, 484–520](../R/phase_pca.R#L300) | Color by the fitted layer. When a row was not retained, explicitly label the depth fallback. Record units in the view export and use fitted inputs for gene contributions and adjusted coordinates. |
| [phase_layers.R 149–151, 207–298, 338–458](../R/phase_layers.R#L149) and [phase_two.R 170–172](../R/phase_two.R#L170) | Preserve the deviance ranking as a diagnostic even for an inherited SCT feature mask. Explain which features entered PCA. Keep the two-gene demonstration and library-depth calculation explicitly on the log scale. |

### From a successful preview to a named run

[`pl_adopt_preview` in normalization_run.R](../R/normalization_run.R#L5) is deliberately free of Shiny input reads and model fitting. An error here leaves the session unchanged.

| Lines | Statement and purpose |
|---|---|
| 3, 7–10 | Allow fixed or median log, Freeman–Tukey, Pearson, scran and SCT. Trim and validate one nonempty name. Reject diagnostic-only trials. |
| 11–15 | Read the parent's ordered cell IDs, fitted PCA and trial graph. Require saved numerical values and an attached reference. |
| 17 | Match the active fit key and exact ordered reference neighbors. |
| 18 | Match applied settings, graph cell order and ordered preview neighbors. |
| 19–21 | Match cell rows in scores and cell columns in the matrix. Require every fitted gene by ID and order in the fit. |
| 23–25 | Start from the saved run and expression objects. Test whether this switch changes the log reference itself. |
| 26–32 | For log choices set the rule, assign the actual retained-cell target, update the run ID and replace the log reference. Other methods retain the previous log reference. |
| 33–34 | Assign the method and exact trial values to the PCA input. Preserve the independent counts and depth vector. |
| 35–38 | Read the parent lineage and worker metadata. When genes were held fixed, inherit the prior selection rule, even after SCT. |
| 39–40 | Store one step containing the method, name, applicable target and graph settings. |
| 42–46 | Preserve the original baseline settings, add this step in order and keep the explicit holdout list empty. A dropped or unselected gene is not a deliberate holdout. |
| 48–50 | Rebuild the ordinary control fingerprint. This lets a later change to the capture, QC, target or model hide an outdated analysis. |
| 51–52 | Fingerprint the actual transformed values and feature list separately. Both include the ordered cohort. |
| 54–55 | Create a fit key that also includes the parent, adopted step and scores. Derive a short display ID. |
| 56–58 | Attach the recorded choices, expression layers and exact preview PCA. No solver is called here. |
| 59–62 | Keep the count-deviance mask beside the actual fitted mask. Refresh log variance flags when the log target changes. |
| 63 | Return the complete new object to the session controller. |

### Restoring an analysis without refitting

[`pl_normalization_session`](../R/normalization_run.R#L69) owns a history for one capture and one artifact branch. It holds references in memory. A recipe is a separate record for reopening a dataset.

| Lines | Statement and purpose |
|---|---|
| 70–72 | Bind the graph controller. Create a most-recent-first list and a temporary slot for a restore waiting for the browser. |
| 74–78 | Clear both on source replacement. The observer runs before ordinary view updates. |
| 79–83 | Require an active fit. Ask annotation review for saved decisions and candidate predictions. |
| 84–86 | Read each prediction by key. Retain only completed results. Worker handles never enter the checkpoint. |
| 87–90 | Save the fit, controls, decisions, graph, review, completed predictions, selected gene and cell, focus and source identity. |
| 92–95 | Restore review state. On a switch discard majority-voted predictions because they depend on the old partition. |
| 96–98 | The loop puts each valid prediction back by key before the review UI can refer to it. |
| 100–103 | Wait for the matching active fit. Consume the pending checkpoint once, after any browser control updates. |
| 104–108 | Restore that graph, its related results, reviewed predictions, focus, gene and barcode. |
| 110–114 | Send the saved target rule and matching control state. Queue the rest of the restore until the fit is current. |
| 115–120 | Read the newest parent. Stop at an empty list or mismatched source or called-cell set. |
| 121–124 | Revoke real-barcode export consent. Resume the saved run, then remove that one history entry. |
| 125–129 | Block an overlapping restore or PCA job. Capture the parent, then validate the trial using the function above. |
| 130–136 | Estimate retained inputs, fits, features, graphs, predictions and review state for each checkpoint plus the preview. Reject an excessive history before publication. |
| 137–141 | Synchronize the target, publish the fit, install the graph and carry forward eligible predictions. |
| 142–145 | An immediate job or validation error here restores the checkpoint and explains why adoption stopped. |
| 146–149 | Push the parent only after successful dispatch. Clear obsolete cluster focus and require fresh export consent. |
| 151–156 | Before adopting corrected counts or exclusions, save the current named analysis and its whole normalization history on the artifact parent. |
| 157–163 | On artifact return, reinstate the parent list and current fit. Expose separate use, return, suspend, reinstate and clear functions. |

### How the surrounding controllers cooperate

| Lines | What the code does and why |
|---|---|
| [mod_explore.R 384–404](../R/mod_explore.R#L384) | Temporarily supply the selected log rule while the radio button catches up. Clear it on browser acknowledgement or a new source. |
| [714–725, 750, 793–795, 828–830](../R/mod_explore.R#L714) | Connect the normalization controller, reset private export, suspend the parent before creating an artifact child, then choose the appropriate return path. A plain Phase 1 parent still follows its original restore workflow. |
| [phase_controller.R 93–94, 150–156](../R/phase_controller.R#L93) | Gate the active fit by its controls. Refuse a baseline PCA click that would silently replace a named method. Return before changing baseline settings. |
| [258–266, 302–304](../R/phase_controller.R#L258) | While a named analysis is committed, direct both ordinary locked-reference restoration and recipe replay to the explicit return control first. |
| [343–357, 369–372](../R/phase_controller.R#L343) | Validate the new control key. Publish current and recoverable fits together. Restore decisions and pins with the previous fit. Export the active key. |
| [mod_graph.R 62–82, 107, 312, 587](../R/mod_graph.R#L62) | Label results by their actual run. Track graph, map and partition keys separately from unrelated jobs, including new graph builds and alternate seeds. |
| [353–358, 613–620, 674–680](../R/mod_graph.R#L353) | Display incomplete or failed maps and partitions. Require both independent layouts for readiness. Compare only partitions of the active graph. |
| [726–768](../R/mod_graph.R#L726) | Rank markers on explicitly labeled library-depth log expression. Compute the fraction with counts above zero in each group from imported observations. Add separate estimated fractions for corrected inputs. Marker ranks are exploratory because these cells also defined the groups. |
| [809–825](../R/mod_graph.R#L809) | Capture the applied graph, selected edge, partition and baseline. Loop over every saved seed, collecting keys for both map dimensions. Keep completed objects for restoration across artifact changes. |
| [828–844](../R/mod_graph.R#L828) | Put the applied graph, UMAP and partition settings back in the controls without initiating a new analysis. |
| [847–869](../R/mod_graph.R#L847) | Verify ownership, reinsert saved objects, then discard only keys created by the trial. This cancels late map workers and frees their results. Restore the former edge, seed list, selection and partition. |
| [872–885](../R/mod_graph.R#L872) | Check cell order and available PC count. Associate the exact preview graph with the new fit key. Clear prior partition choices. |
| [886–894](../R/mod_graph.R#L886) | Inherit applied settings. If absent, use seed 42, minimum distance 0.1, spread 1, 500 epochs, spectral initialization and Leiden resolution 1. Request two independent UMAP fits and run Leiden on the graph. |
| [895–899](../R/mod_graph.R#L895) | Inspect all three job keys for immediate errors, including failures recorded without an R exception. Raise one error so the controller can roll back. A later background map error is visible on UMAP, where the researcher can retry or return. |
| [mod_artifacts.R 290–305, 331–349](../R/mod_artifacts.R#L290) | Choose two distinct cell columns, add their counts, and calculate detected genes. Project a simulated cell only for fixed and median library-depth log fits. The other methods need their own valid out-of-sample rule. |
| [phase_evidence.R 94–110, 165–169, 195–199](../R/phase_evidence.R#L94) | Report actual names and units in comparisons, distinguish teaching arithmetic from fitted values, and separate the requested control fingerprint from the active result and worker versions. |

### Export and replay

| Lines | What the code does and why |
|---|---|
| [phase_run.R 38–54](../R/phase_run.R#L38) | Reuse a previous log calculation only when its layer and feature rule are compatible. A residual fit cannot become a baseline cache hit. |
| [120–127](../R/phase_run.R#L120) | Hash the source, ordered counts, method, values, genes, model settings, adoption graph settings and relevant solver choices. Exclude run names and PCA signs. |
| [129–146](../R/phase_run.R#L129) | Align counts, PCA rows and cell columns before export. Include the selected fitted input, center and divisor alongside the log trace. Exclude unfitted genes and cells from the fitted trace. |
| [147–166](../R/phase_run.R#L147) | Record lineage, layer, versions, parameters and feature policy. The path loop removes user labels from shared archives. Save only warning and message counts when hiding identifiers. |
| [167–183](../R/phase_run.R#L167) | Save the applicable target or Pearson parameters. Check scran factors and their preclusters before writing `normalization_factors.csv` with the chosen ID policy. |
| [184–206](../R/phase_run.R#L184) | Restrict SCT arguments. Write eligible feature ranks to `normalization_ranking.csv` and fitted gene coefficients to `normalization_model.csv`. |
| [210–270](../R/phase_run.R#L210) | Export dropped genes, loadings and scores beside `analysis.json`. Label the teaching calculation separately. Only consenting, non-artifact runs can include a standalone recipe. |
| [export_next.R 11–28, 47–49](../R/export_next.R#L11) | Bind downstream files to the fit. Check graph ownership and barcode order. Fingerprint neighbors, distances and directed and combined weights. Record the actual Leiden settings. |
| [phase_replay.R 3–35](../R/phase_replay.R#L3) | Preserve schema 1 for original log runs. For named runs, recover the original log settings and save each adoption as an ordered step in schema 2. |
| [40–42, 70–101](../R/phase_replay.R#L70) | Check schema, source and verification record. Validate each method, name, applicable target, metric and integer graph setting. Compare known package versions only. |
| [phase_controller.R 280–299](../R/phase_controller.R#L280) | Restore original settings and list the steps to repeat. Report a match only when the final inputs and settings reproduce the fingerprint. |

**Within a session**, Return restores the actual saved objects. **Across sessions**, reopen the same source and load the private `recipe.json`. Run the baseline PCA, rebuild the specified graph and repeat the named choices in order. No recipe executes uploaded commands or recreates an ambient correction, exclusion, stochastic layout or investigator decision. A matching input hash does not establish identical clusters or biological correctness.

**Privacy.** Shared exports use aliases and run IDs. Private exports include true barcodes and user-entered labels. Aliasing is not anonymization. Treat both archives as research data.

## What the checks establish

Before the application changed, the new session test reported ten failures. The numerical test reported eight, including a projection from the wrong input. Export checks reported five failures and a passing privacy check. Chrome could not find the controls on Normalize and stopped before adoption. Later checks reproduced a growing graph cache, a stranded successful preview after a failed retry and six failures involving simulated dispatch errors or competing restore controls.

| Regression | What it tests |
|---|---|
| [Switching](../tests/normalization-switch.R) | Refuse empty names, late cancelled results, edited methods and stale graphs. Restore exact objects on two returns. Release trial-only entries. Recover the previous success after a failed retry. |
| [Rollback](../tests/normalization-rollback.R) | Preserve fit, maps, partition and history after a simulated Leiden failure. Refuse legacy restore and replay during a named analysis. |
| [Nested history](../tests/normalization-history.R) | Simulate one-count corrections and single-cell exclusions on real counts. Verify parent annotation undo, pins, graph, decisions and invalidation on new upload. |
| [Layers](../tests/normalization-layers.R) | Check signed inputs, sparse columns, missing layers, low memory, clipping, SCT coefficients and scran factors. |
| [Switch chain](../tests/normalization-chain.R) | Verify each coordinate, projection triangle, views, inherited features and original snapshot across five switches on the post-QC PBMC 1k example. |
| [Export](../tests/normalization-export.R) | Check backend metadata, ordered replay, aliasing, a mismatched graph and a corrected branch without a standalone recipe. |
| [Chrome](../tests/e2e/test-normalization-switch.R) | Adopt Pearson and inspect PCA, neighbors, both maps, clusters, marker units and doublet gating. Rebuild cosine neighbors from the downloaded scores. Return to a parent with no maps. |

### Numerical evidence and its limits

These local regressions test the implementation on empirical counts. They provide no independent truth labels for selecting a method.

| Data and check | Result |
|---|---|
| Bundled 80-cell panel against Seurat 5.5.1 | Largest absolute log differences were at most 8.89 × 10⁻¹⁶ at 10,000 and 4.45 × 10⁻¹⁶ at 180. |
| Same panel against Scanpy 1.10.3 | Independent residual calculation at θ = 100 and clip √80, aligned by both axes. Maximum absolute difference 7.11 × 10⁻¹⁵ across 18,400 values, required below 10⁻¹¹. |
| PBMC 1k after QC, 1,064 cells, 100 fitted genes | scran → SCT → median log → Pearson → scran. Across 532,000 values the maximum difference from formulas using fitted parameters was 3.2 × 10⁻¹⁴ for SCT and zero elsewhere, required below 10⁻⁸. Each triangle discrepancy had to be below 10⁻⁸. |
| Direct package checks on the same cohort | scran 1.40.0 reproduced the factors and precluster median ratios exactly (tolerance 10⁻¹⁰). Direct sctransform 0.4.3 v2 used `glmGamPoi_offset`. The selected 100 IDs and all 5,320 ordered links matched. A separate isolated fallback check used `nb_offset` without glmGamPoi and emitted package warnings. No equivalence between solvers is assumed. |
| Sparse and dense signed PCA | On 230 × 80 and 512 × 1,222 matrices, maximum errors were 5.13 × 10⁻¹⁶ for projections, 1.28 × 10⁻¹³ for variance and 4.97 × 10⁻¹⁴ for scores. |
| Public pancreas counts, GSE84133 | Three human and three mouse libraries processed separately. For 2,757 retained cells the median-log values matched exactly on 100 features per library. Independent base R `prcomp` and cosine ordering agreed on 13,785 of 13,785 neighbor IDs, using five PCs and five neighbors. These are matches to the recalculation, distinct from overlap with the original fixed target. |
| Chrome and Shiny | All 400 ordered directed edges matched the independent calculation from downloaded scores. In a second two-switch round trip the returned Pearson scores, loadings, edge table, Leiden assignments and both coordinate files were byte-identical. Enter and click both opened the numerical trace. The four controls fit without overlap at 1366 × 920. |

**Synthetic stress tests.** On a constructed 18-gene, 36-cell matrix, multiply whole columns by factors of 2, 5 or 9. The fixed-target ratios should cancel depth. The largest log error was below 8.89 × 10⁻¹⁶ and all 108 tested links were unchanged. Next add 10,000 counts to a single gene outside PCA in 12 cells. All 144 tested log values in those cells fell even though their 12 fitted genes had unchanged counts. Every other tested value stayed fixed. This isolates a composition effect caused by the denominator.

**What to trust.** Exact returns and independent recalculations check implementation consistency. A change in neighbors can arise from depth, composition, feature selection, rare populations, ambient RNA or doublets. Validate the scientific interpretation with independent samples and suitable biological evidence. A map or a high overlap alone cannot select a universally preferable normalization.

**Known boundaries.** Pooling can yield invalid factors on sparse cohorts. The app refuses that fit. A later background map failure leaves the current graph available for an explicit retry or return. The feature-selection diagnostic uses scran APIs that emitted deprecation notices in this runtime. Their replacements require separate validation. This phase records deliberate holdouts separately but adds no new gene-withholding experiment.
