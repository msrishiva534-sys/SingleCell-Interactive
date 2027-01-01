# SingleCell Interactive

You find a group of cells with high counts for a gene you care about. Do those cells express more of the gene, or did you happen to capture more RNA from them? If you account for that difference another way, do the same cells still group together?

SingleCell Interactive lets you follow a count from your original single-cell RNA sequencing matrix to the groups you see on a map. Pick a cell, inspect the calculation and change one decision. You can then check **which cells changed neighbors** and go back to the earlier analysis.

This R and Shiny prototype runs on your computer. Start with your own count matrix, a public dataset or a small classroom exercise.

[Download v0.5.0 for Mac](https://github.com/msrishiva534-sys/SingleCell-Interactive/releases/download/v0.5.0/SingleCell-Interactive-macOS-arm64.dmg) · [Download the R project](https://github.com/msrishiva534-sys/SingleCell-Interactive/archive/refs/tags/v0.5.0.zip) · [Read the guides](docs/README.md) · [See what changed in v0.5.0](docs/releases/v0.5.0.md)

## Install the Mac app

For **Apple silicon (M1 or newer) with macOS 14 or later**. The app includes R 4.6.1. You can use it without installing R or RStudio separately.

1. If you’re upgrading, export your work and quit the old app. Download the Mac disk image above. You can [check the download](docs/SETUP.md#check-the-mac-download) before opening it.
2. Open the DMG, drag **SingleCell Interactive** into **Applications**, then eject the disk image.
3. Open the app from **Applications**. Stay online the first time so the launcher can prepare the required packages. Keep the launcher open while you work in the browser.

**If macOS can’t verify the developer**

I promise I’m not distributing malware :)

I signed this prototype locally. Apple hasn’t notarized it. If you trust the copy you downloaded from this release and macOS can’t verify the developer, try opening the app once. Then go to **System Settings → Privacy & Security → Open Anyway** next to **SingleCell Interactive** and confirm. [Apple shows where to find this option](https://support.apple.com/en-us/102445).

## Run the R project

1. Install [R](https://cran.r-project.org/) 4.3 or later. We tested R 4.6.1 on Apple silicon. [RStudio](https://posit.co/download/rstudio-desktop/) is optional.
2. Extract the **entire** R project ZIP. In RStudio, open **SingleCell-Interactive.Rproj**, open `run.R` and click **Source**. If prompted, choose **Open App**. From a fresh R session in the project folder, the equivalent command is `source("run.R")`.
3. Use `run.R` the first time and after updates. It checks your packages before it opens Shiny. If you prefer **Run App** in `app.R`, [load the project’s packages first](docs/SETUP.md#opening-appr-in-rstudio).

## What do I need to install?

In **Setup**, choose **Basic** to try the examples or analyze your own matrix through clustering. Select **Custom → Analysis methods** for additional normalization methods, background correction, doublet detection, Harmony batch adjustment, MAST and comparisons between conditions. Choose **Full** if you also want SingleR and CellTypist to suggest cell types.

Click **Install selected**. You can pick **Continue to Explore** once setup finishes. Restart after adding methods. **Verify only** checks what you have. It downloads nothing. Optional [public datasets](docs/SETUP.md#optional-public-datasets) are a separate choice, even with Full.

The current Mac installation uses 94 R packages for Basic and 250 in total for Full. Setup can reuse compatible copies. If the usual download fails, it tries [verified backups](docs/SETUP.md#if-a-package-disappears). You can leave the archive files on GitHub.

## Start with two cells

**With your own data**, open **Explore my data**. Upload a gene-by-cell count table or the three 10x files. Confirm what the numbers measure and [review which cells to keep](docs/WALKTHROUGHS.md#opening-your-own-data). Click **Run through PCA**. Principal component analysis (PCA) summarizes patterns of gene expression that differ across cells.

1. Pick a **Gene** and a **Barcode** at the top. The barcode identifies cell A. In **Normalize**, choose a second cell under **Cell B**.
2. Switch from **Gene counts** to **Share of total (%)**. Each bar still represents the same cell. Now you’re comparing the fraction of its recorded counts that came from your gene. Open **How did we get these shares?** to see the original row and columns.
3. In **Counts & models**, compare the selected cell with the rest of the sample. The orange dot shows how far its count falls above or below what you’d expect if all cells had the same gene share. If no cell has a count for the gene, there’s no spread to measure. [Walk through the calculation](docs/RESEARCH-GUIDE.md).

**To see why that matters**, choose **Load PBMC example** in Explore. This is a small panel of human blood cells. In **Normalize**, choose **Try LYZ · cells 24 and 25**.

| Cell | Counts for LYZ | Counts across the 230 genes | Share from LYZ |
|---|---:|---:|---:|
| 24 | 49 | 231 | 21.21% |
| 25 | 98 | 463 | 21.17% |

We detected twice as many LYZ counts in cell 25. We also captured about twice as many counts overall. Both shares round to **21.2%**. We still don’t know how many molecules were inside either living cell.

The **Try LYZ** buttons just pick a gene and two cells for you in this example. The same comparison works with your own genes, including genes left out of PCA.

## Which normalization should I try first?

Choose **Explore my data → Load PBMC 1k (all genes) → Normalize**. The **Normalization Advisor** asks about your biological goal, sample and comparison, then checks the retained RNA counts. Its suggestions are starting points for exploration. The questionnaire has no prospective validation. Inspect one alternative at a time with the current fit fixed. **Try the research example** reveals precomputed successes and misses separately. [Follow a live preview, a GP9 check or an archived example](docs/NORMALIZATION-ADVISOR.md).

## Where does a fitted normalization change the counts?

In the Advisor, choose **See how this changes the data**. Rotate the 3D surfaces together or choose **Top down**. Select a region to follow its gold dot across raw counts and all suggested stencils. **How the matrix is split** and **Show the math** explain the selected block.

After PCA and the neighbor graph, use **Try another method → Preview → Inspect preview stencil** to [inspect a fitted method](docs/NORMALIZATION-ADVISOR.md#trying-your-own-method) such as scran or SCTransform v2. The active analysis stays in place. To switch, give the preview a name and click **Use for analysis**.

**Advanced research tools** starts off. Turn it on to run [a separate sensitivity check](docs/SCTERRAIN-GUIDE.md) or [fit the experimental scTerrain model](docs/NORMALIZATION-LANDSCAPE.md). Neither replaces your analysis.

## How do I investigate a group on my map?

After PCA, open **Neighbors → Build graph, maps and clusters**. In **UMAP**, switch **Colour by** to **Total counts**. If a whole region is dark blue, you captured more RNA there. Check whether the pattern follows a cell type, a sample or both.

- Draw around cells on a 2D map, choose a cluster or drag across a histogram. [Save two groups or analyze a subset](docs/POPULATIONS.md). You can return to the full analysis.
- In **Differential expression**, [choose a gene to define two groups](docs/RESEARCH-DE.md#when-i-detect-one-gene-which-others-tend-to-appear). Inspect another gene. Use Wilcoxon ranks or MAST to explore the cells. Use edgeR or DESeq2 to ask whether a difference repeats across independent donors.
- In **Select features**, see [which cells a quality rule would remove](docs/POPULATIONS.md#which-cells-would-a-quality-rule-remove). **Integrate batches** lets you [try Harmony on the same cells](docs/POPULATIONS.md#would-i-get-the-same-neighbors-after-adjusting-for-batch).
- Use **Save PNG** below a figure to keep the current view. Check visible labels before sharing. **Compare & export** also saves cell annotations as a table.

## Would a different analysis change my conclusion?

The graph connects each cell to others with similar expression patterns. UMAP draws a map of those relationships. A pair of dots can look close on the map even if the cells weren’t close in the original comparison.

- **Try a different normalization.** In **Normalize**, choose **Freeman–Tukey square root** and click **Preview**. The log analysis stays active. To switch, name the trial and choose **Use for analysis**. **Return to previous run** brings back the previous result.
- **Check the same cells.** In **Compare & export**, choose **Freeze baseline** to save your starting analysis. Repeat it first. Then change one setting and check which neighbors and group members changed. [Follow a cell through two runs](docs/RESEARCH-ROADMAP.md).
- **Keep a marker in PCA.** In **Select features**, select your gene, choose **Always include** and rerun PCA. Compare the groups with and without that gene. A marker you used to create a group can’t independently confirm its identity. [See how inclusion works](docs/RESEARCH-ROADMAP.md#keep-a-marker-in-pca).
- **Check a rare group.** [Simulate capturing less RNA](docs/RESEARCH-SENSITIVITY.md) or [withhold genes](docs/PHASE3A-WITHHOLDING.md). Look for the same cells after each change.
- **Compare conditions.** [Differential expression](docs/RESEARCH-DE.md) separates genes that distinguish two cell groups from changes that repeat across independent biological samples. Thousands of cells from one donor still represent one donor.

Export what you want to keep before switching datasets or closing the app. Save the original matrix, settings and software versions together. [What we checked and what’s still uncertain](docs/TESTING.md).

## Why we chose these datasets

A filter can work exactly as written and still throw away the cells you came to study. We chose studies where researchers had measured something else about the cells, or had changed how they handled the tissue. That gave us a prediction we could check. We also repeated the calculations directly from the original counts.

- **Could a filter remove the heart cells we care about?** In a [mouse heart sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3885058), we found 149 cells with counts for both Tnnt2 and Hcn4, two genes associated with heart muscle and pacemaker activity. Dropping cells with more than 5% mitochondrial RNA would leave just **21 of those 149**. A high percentage alone can’t tell us whether a cell is damaged.
- **Can eight genes tell us which cells are copying their DNA?** [Researchers sorted mouse stem cells by DNA content](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-2805) before measuring their RNA. We expected these genes to account for more RNA during DNA copying. They didn’t reliably separate those cells from the earlier stage. You can now see how many of the eight genes are in your data.
- **Could preparing a tissue change what we see?** In a [mouse kidney study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5665481/), we detected the stress-response gene Fos in fewer than 1% of cells from a cold preparation and about 75% after 30 minutes of warm processing. A difference between samples can start at the lab bench.

Try this in **Select features → Choose cells to keep or leave out**. Pick a pattern, set a percentage and click **Highlight matches**. Check which groups would shrink before you remove anything. [See the calculations, the tests that challenged our assumptions and how to repeat them](docs/TESTING.md#real-data-checks-you-can-repeat).

## Review storage and uninstall on a Mac

**Mac app** — Export your results. Use the launcher’s **SingleCell Interactive → Manage Storage → Stop and Review**. Select categories, preview removal and confirm only the items you want to remove. Then choose **Uninstall SingleCell Interactive → Move App to Trash**. Trashing the app alone leaves downloaded packages in place.

**RStudio on Apple silicon with R 4.6** — Stop Shiny, restart R, source `run.R` and choose **Manage Storage**. This menu removes eligible private R package copies. Your original R libraries, research matrices and exports stay in place. [Check what will be removed](docs/SETUP.md#review-storage-and-uninstall-on-a-mac).
