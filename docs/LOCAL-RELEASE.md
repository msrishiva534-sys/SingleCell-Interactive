# What did the earlier Mac installation checks cover?

These checks cover an earlier installation. The package totals below belong to that run. For the current version see [Setup](SETUP.md) and the [comparison between package versions](TESTING.md).

## Setup and version checks

The setup review used an Apple silicon Mac with R 4.6.1, Bioconductor 3.23 and CPython 3.9.6. It covered a new private R library on this Mac, which already had some system R packages and developer tools. A separate installer run recreated the private Python environment, fetched both immune models and the two SingleR references and verified all three public downloads. Repeated installations reused verified files. Full setup and offline verification were exercised through the background worker. A pristine installation on a different computer remains untested.

The [R lockfile](../renv.lock) was built with renv 1.3.1. An independent traversal of installed package descriptions matched 87 required packages for Basic and 277 for Full. The [Python constraints](../tools/requirements-macos-arm64-py39.txt) matched all 52 installed runtime packages. In a separate repair test, a deliberately outdated private copy of digest masked the system package. The normal launcher restored just digest 0.6.39 into the private override, preserved the original test copy and served Setup. This test covers a single CRAN repair. It does not establish that every older binary or source build will remain available.

For the [PDC101 example](INDEPENDENT-VALIDATION.md#try-both-pdc101-batches-in-explore), an independent conversion checked all 11,843,733 nonzero counts and their positions. Both batches completed PCA with 2,000 selected genes and 30 components. Estimated workspace was 290.6 and 392.0 MiB under the normal 512 MiB analysis threshold. These are calculations by the estimator, not measured peak RAM. A separate browser run checked both batch choices, QC context and returning to the bundled PBMC example. No sort labels enter the fitted model.

## Previous release scope

The preceding prototype passed **74 of 74 process-level cases**, with zero skipped or incomplete cases and 248 matching source fingerprints. Each case contains its own assertions. Counts from overlapping browser reruns and supplemental simulations are kept separate. The earlier [Phase 3C](PHASE3C-CURVES.md) snapshot passed 69 of 69 cases before this work began.

The reference environment is the existing Apple Silicon Mac, R 4.6.1, the private SingleCell Interactive packages, cached references, Python model environment and headless Chrome. The archived status.tsv records each case, exit code and elapsed seconds. The release runner checks positive completion markers and explicit skips, then compares SHA-256 hashes with the working directory. Generated test captures, optional public downloads, environments and Git metadata stay outside the build. Two illustrated README examples ship with the guide. The bundled classroom and PBMC examples plus the existing import fixtures remain inside.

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

The full session record and machine-specific launcher are kept outside this repository. See the [test commands](TESTING.md) and the [data validation protocol](INDEPENDENT-VALIDATION.md). The 248 fingerprints describe the tested local checkout. That record predates the installer, per-batch reader and package version tests described above.

## Remaining limits

- The extracted application used existing cached packages and models. The blocked proxy tests for HTTP dependencies without guaranteeing complete network isolation. Clean-machine installation, other operating systems, Safari and physical GPU drivers remain unverified.
- A single PC contains one axis of information. The explicit random start can produce a higher-dimensional layout, with a warning from uwot. The strip retains every ID. Some captions use the plural “PCs” at one component.
- Optional Bioconductor dependencies emitted deprecation warnings. Repeating a full upstream SoupX correction can involve stochastic rounding. The restoration test verifies exact recovery of the saved parent. It cannot guarantee that a new correction returns identical counts.
- The study-specific sparse conversion and memory allowance are confined to testing. Neither the 10,487-cell PDC101 run nor the two blood samples establish validity across donors, assay types or arbitrary uploads. No quality cutoff was changed.
