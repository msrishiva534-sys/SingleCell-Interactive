# SingleCell Interactive phase checklist

This checklist counts tested milestones. It does not estimate a percentage of research or engineering effort.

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
- [x] **First launch and optional tools.** Choose an installation plan, verify local tools and retrieve selected public datasets from their sources. [Setup and first example](../README.md#first-launch-on-a-mac)

## Open research and release decisions

- [ ] Replicate the QC and marker-sensitivity findings in independent donors and chemistries, with orthogonal evidence of cell quality, before recommending changes to the defaults.
- [ ] Evaluate fresh-machine installation and additional browsers before claiming portability. Check whether the optional SoupX rounding path needs a reproducible seed for repeat fits.
- [ ] Public distribution remains a separate decision. The current prototype is intended for a private repository.
