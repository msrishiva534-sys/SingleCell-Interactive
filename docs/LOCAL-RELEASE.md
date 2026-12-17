# Local release check

## Scope

The local candidate passed **74 of 74 process-level cases**, with zero skipped or incomplete cases and 248 matching source fingerprints. Each case contains its own assertions. Counts from overlapping browser reruns and supplemental simulations are kept separate. The earlier [Phase 3C](PHASE3C-CURVES.md) snapshot passed 69 of 69 cases before this work began.

The reference environment is the existing Apple Silicon Mac, R 4.6.1, the private Pencil Lab packages, cached references, Python model environment and headless Chrome. The archived status.tsv records each case, exit code and elapsed seconds. The release runner checks positive completion markers and explicit skips, then compares SHA-256 hashes with the working directory. Screenshots, public validation downloads, environments and Git metadata stay outside the build. The bundled classroom and PBMC examples plus the existing import fixtures remain inside.

## Coverage

| Area | What was checked |
|---|---|
| Inputs and QC | Raw and filtered matrices, invalid and repeated calls, changing captures, reported reference IDs, aliased exports, missing MT measurements and a click on an observed depth/MT point |
| Restoration | Counts, QC decisions and export restoration after exclusions and corrections, including live scDblFinder, DecontX and SoupX branches |
| Models | Log normalization and Seurat comparisons, scran, Pearson residuals, SCTransform, feature selection, switching methods, restoring previous fits, SingleR and CellTypist |
| Graphs | Numerical edge checks, one-PC display, tied distances, cosine units, real 2D and 3D views, rotation, camera persistence and selecting partners on first opening |
| Withholding | Individual genes, ranked and custom panels, controls, cross-method comparisons, stepwise changes, cancellation and exports |
| Packaging | Clean extraction serves Shiny, followed by check.R, explore-next.R, the upload/export test and the pair lesson in the extracted app with outbound HTTP(S) proxies pointed at an unused local port |

The [independent validation replay](INDEPENDENT-VALIDATION.md) has a separate record. It produced 11 byte-identical result tables across two replays, including assignments. All seven logs agreed after accounting for the two output paths in the comparison log. The empirical protocol includes no pass condition for the direction of a biological effect.

## Repeating the checks

The full session record and machine-specific launcher are kept outside this repository. See the [test commands](../README.md#tests) and the [data validation protocol](INDEPENDENT-VALIDATION.md). The 248 fingerprints describe the tested local checkout. This snapshot has the same executable code, tests and bundled data, with introductory documents adapted for this repository.

## Remaining limits

- The extracted application used existing cached packages and models. The blocked proxy tests for HTTP dependencies without guaranteeing complete network isolation. Clean-machine installation, other operating systems, Safari and physical GPU drivers remain unverified.
- A single PC contains one axis of information. The explicit random start can produce a higher-dimensional layout, with a warning from uwot. The strip retains every ID. Some captions use the plural “PCs” at one component.
- Optional Bioconductor dependencies emitted deprecation warnings. Repeating a full upstream SoupX correction can involve stochastic rounding. The restoration test verifies exact recovery of the saved parent. It cannot guarantee that a new correction returns identical counts.
- The study-specific sparse conversion and memory allowance are confined to testing. Neither the 10,487-cell PDC101 run nor the two blood samples establish validity across donors, assay types or arbitrary uploads. No quality cutoff was changed.
