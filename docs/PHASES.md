# What can I do in this version?

For the quickest route, [choose a question about your cells](README.md). This checklist records when the app gained each capability. The release checks are in [Testing](TESTING.md).

## Completed development

- [x] **1 · Restore and inspect.** Recover parent counts, exclusions and manual decisions. Preserve 3D map interactions. [Evidence and replay](PHASE1-RESTORATION.md)
- [x] **2A · Compare normalization runs.** Keep applied graph choices and retire incompatible previews. [Guide](PHASE2A-COMPARISONS.md)
- [x] **2B · Switch and restore.** Adopt a normalization run and return to the previous fitted analysis. [Guide](PHASE2B-NORMALIZATION.md)
- [x] **2C · Explain the methods.** Trace log normalization, scran, Pearson residuals and SCTransform through measured examples. [Guide](PHASE2C-METHODS.md)
- [x] **2D · Inspect downstream effects.** Compare neighbors, clusters, markers and depth effects. [Evidence](PHASE2D-EVIDENCE.md)
- [x] **3A · Withhold a gene.** Follow GP9 in nine platelet-like cells and start a custom trial. [Guide](PHASE3A-WITHHOLDING.md)
- [x] **3B · Withhold panels.** Compare ranked and custom panels to random and matched controls. [Guide](PHASE3B-PANELS.md)
- [x] **3C · Follow sensitivity.** Explore removal order, seed variation, Ward cuts and changing cell identities. [Guide](PHASE3C-CURVES.md)

## Follow-on checks completed locally

- [x] **Independent measurements and targeted stress tests.** Follow sorted populations through QC, compare RNA neighborhoods to held-out surface proteins, and change reference sets on the same pancreatic cells. [Methods, limits and replay](INDEPENDENT-VALIDATION.md)
- [x] **QC and graph explanations through UMAP.** Inspect the depth plot, QC references, scree plot, directed weights, ties, graph pruning and map affinity for a chosen pair. [Worked examples](QC-GRAPH-REVIEW.md)
- [x] **Local release checks.** Test import, state changes, real optional backends, browser interactions, exports and an extracted application using the configured Mac runtime. [Scope and replay](LOCAL-RELEASE.md)
- [x] **First launch and optional tools.** Choose an installation plan, verify local tools and retrieve selected public datasets from their sources. [Setup and first example](SETUP.md#first-launch-on-a-mac)

## Research workflows in v0.3.0

[Compare runs](RESEARCH-ROADMAP.md) on the same cells. Keep the starting settings, change one decision and check who changed neighbors. The [normalization guide](RESEARCH-GUIDE.md) introduces four experiments. [Reduced capture](RESEARCH-SENSITIVITY.md) tests stability and independent evidence. [Differential expression](RESEARCH-DE.md) separates exploratory marker ranking from sample-level condition comparisons.

You can [keep a marker in PCA](RESEARCH-ROADMAP.md#keep-a-marker-in-pca) on any eligible matrix. The [two sample-level methods](RESEARCH-DE.md) are edgeR and DESeq2. The Mac installer adds a [small recovery archive](../packaging/release/README.md) for the seven new packages.

[Follow a population](POPULATIONS.md) from a plot, cell-type screen or original gene count into a separate analysis. Compare the same cells before and after Harmony. [Study other genes in those cells](RESEARCH-DE.md) with Wilcoxon ranks or MAST, or compare paired populations within donors. Use Save PNG for figures.

## Normalization Advisor and preview comparisons in v0.5.0

- [x] [Inspect the retained RNA matrix and compare stencils](NORMALIZATION-ADVISOR.md) using the existing normalization previews. Keep the experimental fit behind the Advanced research tools switch.

- [x] [Follow the observed and fitted count surfaces](NORMALIZATION-LANDSCAPE.md). Check the same blocks in 3D and from above, quantify movement including zeros, and separate gene-only estimation from the experimental scTerrain map.
- [ ] Demonstrate a consistent improvement in independent biological measurements before recommending automatic normalization. The preview does not adopt a method.

## Open research and release decisions

- [ ] Replicate the QC and marker-sensitivity findings in independent donors and chemistries, using a separate measurement of cell quality, before recommending changes to the defaults.
- [ ] Check installation on additional computers and browsers. A clean test library on one Mac can’t reproduce every operating system and configuration.
- [x] Record the seed used for SoupX estimation and count rounding. Keep the same cells, background droplets, groups and package versions when repeating that correction.
- [x] The source repository is public. Keep private captures, references, local libraries and generated reports outside the repository.
