# What would you like to learn from your cells?

[Install or update the app](../README.md) · [See v0.5.0 in pictures](releases/v0.5.0.md) · [Open a matrix](WALKTHROUGHS.md#opening-your-own-data) · [Manage storage](SETUP.md#review-storage-and-uninstall-on-a-mac) · [Check the results](TESTING.md)

## Start with a biological question

At the start of each step, **Why this step?** explains the decision in front of you. Use **Assumptions & checks** for a way to challenge the reasoning. Switching explanations leaves your analysis and selections in place.

| I want to know… | Where to look |
|---|---|
| What did we measure in one cell? | [Trace one count back to the file](WALKTHROUGHS.md). Compare two cells before changing anything. |
| Did we lose a real population during filtering? | [Inspect the quality limits](QC-GRAPH-REVIEW.md) and [compare against independently sorted cells](INDEPENDENT-VALIDATION.md). |
| Why does this gene look higher in one cell? | [Compare a count, its share of the total and the count we expected](RESEARCH-GUIDE.md). |
| Which normalization should I try first? | [Answer three questions and compare the suggested stencils with raw counts](NORMALIZATION-ADVISOR.md). |
| How does the experimental fit change the count surface? | [Turn on Advanced research tools and follow a region in 3D](NORMALIZATION-LANDSCAPE.md). |
| Would the same cells group together after another normalization? | [Change one decision and follow the same cells](RESEARCH-ROADMAP.md). |
| Did a marker drive the grouping, or would we find these cells without it? | [Include a marker](RESEARCH-ROADMAP.md#keep-a-marker-in-pca), [leave one gene out](PHASE3A-WITHHOLDING.md) or [leave a panel out](PHASE3B-PANELS.md). |
| Will the group survive if we measure less RNA? | [Repeat the analysis after random molecule loss](RESEARCH-SENSITIVITY.md). |
| Which cells have high counts, and how do I study just those cells? | [Select cells from a plot, review quality patterns, try Harmony and save a figure](POPULATIONS.md). |
| Which gene differences repeat across donors? | [Choose between describing a cluster and comparing conditions](RESEARCH-DE.md). |
| Can I trust a cell type label? | [Check the markers and competing predictions](WALKTHROUGHS.md#can-we-trust-the-proposed-cell-type), then [compare with independent labels](EVALUATION-ZHENG.md). |

## Which example fits my question?

- **Learn** uses bags of pencils to explain how a count matrix works. Every value in this classroom is simulated.
- **Load PBMC example** opens 80 peripheral blood mononuclear cells and a panel of 230 genes. Try the arithmetic here. The panel leaves most genes out, which changes the meaning of a cell total.
- **Load PBMC 1k (all genes)** opens 1,222 blood cells before quality control. Explore more genes, test a method that needs many cells, or inspect background RNA with the matching empty droplets.
- **[Optional datasets in Setup](SETUP.md#optional-public-datasets)** add blood cells with antibody measurements, sorted blood cells and pancreatic cells. Each supports a different check. The two PDC101 batches are from one person. The pancreatic example in Explore opens one library. The separate four-donor software check uses artificial condition labels.
- **Your data** can follow the same steps. The example shortcuts pick cells for a demonstration. Use the gene and barcode controls to make your own comparisons.

## A few terms the app uses

A **barcode** is the column ID that lets you find the same cell again within a capture. A **capture** is one collection of droplets processed together. **Depth** here means how many RNA counts the matrix recorded across genes for one cell. A **UMI** tags a molecule so repeated reads can be counted together.

**Principal component analysis (PCA)** describes patterns of genes that vary together. A **neighbor** is a cell with a similar combination of those patterns under the settings you chose. A **cluster** is a group the algorithm finds. **UMAP** puts the relationships on a map. To check a grouping, follow the barcodes as well as the dots.

## Go deeper

- [See how the app switches methods and goes back](PHASE2B-NORMALIZATION.md). [Check the calculation for a single gene](PHASE2C-METHODS.md). [Follow an individual cell’s neighbors](PHASE2A-COMPARISONS.md). [Compare the groups and markers](PHASE2D-EVIDENCE.md).
- [Find a membership change that an unchanged score can hide](PHASE3C-CURVES.md). [See another example from a larger blood sample](PHASE1-EVIDENCE.md).
- [Review exclusion and count correction history](PHASE1-RESTORATION.md). [Read the graph design review](GRAPH-REVIEW.md).
- [Check the classroom against the original methods](LITERATURE.md). [Read the sources and package notes](SOURCES.md). [Inspect the calculations in code](API.md).

## Which checks are current?

[Testing for v0.5.0](TESTING.md) separates checks of the software from evidence for a biological conclusion. The [project checklist](PHASES.md) records earlier milestones and open questions.

The [first import checks](VALIDATION.md), [original implementation notes](IMPLEMENTATION.md), [Windows acceptance report](TEST-REPORT.md) and [earlier Mac setup checks](LOCAL-RELEASE.md) document specific runs. Their package counts, controls and example results can differ from the current version. For current installation instructions use [Setup](SETUP.md).
