# SingleCell Interactive

Follow a single RNA count from the original matrix through quality control, normalization, PCA, neighbors, UMAP and clustering. Compare two runs on the same cells to see which conclusions depend on your choices. This R and Shiny prototype runs on your computer.

## Install the Mac app

**Apple silicon (M1 or newer) · macOS 14 or later.** The [v0.2.5 release](https://github.com/msrishiva534-sys/SingleCell-Interactive/releases/tag/v0.2.5) includes R 4.6.1. You can run the app without separately installing R, RStudio, Python or Xcode. Intel Macs need the [source installation](#first-launch-from-source-on-a-mac).

**New in v0.2.5** · When a gene has zero counts across retained cells, Counts & models keeps the count histogram and explains why the residual is undefined. Clusters identifies untested genes, and Ambient RNA explains empty selections. The RStudio launcher now offers [Manage Storage](#manage-storage-from-source) before startup.

1. Download the [Mac disk image](https://github.com/msrishiva534-sys/SingleCell-Interactive/releases/download/v0.2.5/SingleCell-Interactive-macOS-arm64.dmg) and [SHA-256 checksum](https://github.com/msrishiva534-sys/SingleCell-Interactive/releases/download/v0.2.5/SingleCell-Interactive-macOS-arm64.dmg.sha256) together. Use an empty folder so older files with the same names won’t get mixed in. If you saved both in Downloads, run the following in Terminal and check for **OK** before opening the image.

   ```sh
   cd "$HOME/Downloads" &&
   shasum -a 256 -c SingleCell-Interactive-macOS-arm64.dmg.sha256
   ```

2. If upgrading, export any open work and quit the old launcher. Open the DMG, drag **SingleCell Interactive** into **Applications**, then eject the disk image. Copying the app downloads no packages.
3. Open the app from Applications and stay online for first launch. The launcher prepares **Basic** before opening the browser. Keep the launcher open while you work. The analysis runs locally and stops when you quit.
4. In **Setup**, choose **Basic** for the smallest installation and leave the optional datasets unchecked, or choose **Full** for all tools. **Install selected** completes setup and adds your selections. **Verify only** checks the installation without downloading, installing or repairing anything. Restart after adding optional tools.
5. Select **Continue to Explore → Load PBMC example → Run through PCA** to [try the bundled example](#try-the-pbmc-example-offline).

The prototype is locally signed and has no Apple notarization. If macOS says it cannot verify the developer, first verify the download and its source. If you trust this copy, try opening it once, then use **System Settings → Privacy & Security → Open Anyway** for this app and confirm. Keep Gatekeeper enabled. If macOS reports damage, tampering or malware, stop and discard the download. See [Apple’s safe opening guide](https://support.apple.com/en-us/102445). Managed Macs may require administrator approval.

### First launch on a Mac

The launcher checks for verified local R packages before it downloads anything. The Mac package list contains **94 R packages for Basic** and **243 in total for Full**. These counts describe what the app needs. The number it downloads depends on your Mac.

- The launcher keeps matching versions already in the app's private library. For missing packages it checks earlier app libraries, the standard user and system R 4.6 libraries, and bundled R. If a conflicting private package blocks setup, the launcher asks you to move it aside before retrying.
- Before reusing an outside binary, the installer compares its version, filenames and file checksums with an [approved build](tools/macos-arm64-r46-reuse.tsv). It retrieves a verified replacement if no copy matches. The source-only celldex package follows the normal installation route.
- Setup reports how many Basic packages the launcher reused from other libraries and how many it retrieved. In one test on a Mac with existing R libraries, Basic reused 71 and retrieved 23. On a new Mac it may need all 94.

On APFS the app requests independent copies that can share disk space until a file changes. Other volumes may use regular copies. Updating a package in RStudio leaves the app's copy intact. Upgrading does not delete old libraries or reclaim space from copies already installed.

## First launch from source on a Mac

1. Install [R for macOS](https://cran.r-project.org/bin/macosx/) for your processor. The launcher requires R 4.3 or later. We tested R 4.6.1 on Apple silicon. [RStudio Desktop](https://posit.co/download/rstudio-desktop/) is optional.
2. Download the [tested v0.2.5 R source ZIP](https://github.com/msrishiva534-sys/SingleCell-Interactive/releases/download/v0.2.5/SingleCell-Interactive-v0.2.5.zip) and extract the entire folder, or clone the repository. Keep `R/`, `www/`, `tools/` and `data/` beside `run.R`.
3. Open **SingleCell-Interactive.Rproj** in RStudio, open **run.R** and click **Source**. If the Mac launcher asks, choose **Open App**. Keep R running. The launcher installs the core packages in private storage, then opens **Setup** in a browser. The first launch needs internet access if packages are missing.
4. Choose **Basic** for a first lesson. Leave the dataset boxes empty and click **Install selected**. Once setup completes, click **Continue to Explore → Load PBMC example → Run through PCA**. [Trace a real IL7R count](#try-the-pbmc-example-offline) or open **Learn** for the pencil classroom.
5. Use **Setup** again whenever you want more tools. After installing optional methods, stop the app, restart R and source **run.R** again. Subsequent launches open Learn after a successful setup. You can also use **Run App** in `app.R` once the core is installed.

**Terminal alternative** — From the extracted project folder, run `Rscript --vanilla run.R`. For a fixed port use `Rscript --vanilla run.R 3838` and open [the local app](http://127.0.0.1:3838/). Stop it with Ctrl+C in Terminal or Esc in RStudio. Export any results you want to keep before closing the session or replacing a dataset.

### Opening app.R in RStudio

Use `run.R` for the first launch and after an update so the launcher checks the installed versions. After Setup, open **SingleCell-Interactive.Rproj** in a fresh RStudio session. With the project root as the working directory, enter these lines in the R console.

```r
source("R/setup_plan.R")   # Locate the private library for this R version and processor.
pl_setup_environment()     # Make installed packages available before Shiny loads.
shiny::runApp("app.R")     # Start the same app from the source checkout.
```

You can also open `app.R` and click **Run App** after the first two lines. Stop with Esc. If Setup reports mismatched packages, restart R and source `run.R`. Direct launch does not bootstrap a new installation. The DMG already includes R and uses the same Setup wizard.

### Comparing runs across machines

- Keep the exported settings, input matrix and versions together. The Apple silicon package manifest and older source lock can select different dependencies. Use the same profile for a repeat analysis.
- After adopting a doublet exclusion, compare `doublet_calls.csv` by cell. `analysis.json` records the threshold, seed and versions. Aliases follow the QC table unless you explicitly export identifiers. Equal numbers of predicted doublets can still represent different cells. Predictions alone cannot establish which calls are correct.
- SoupX uses seed 42 for the estimation and random rounding of fractional counts. The child records the seed. Reproducibility also requires the same cells, background droplets, clusters and software.
- The pool explanation is verified for scuttle 1.22.0 and 1.24.0. Other versions retain the calculated factors but omit the unverified reconstruction.
- A solver warning during 3D initialization can change the positions on a UMAP. The app reports the full SVD retry and saves the solver in `after_pca.json`. Check neighbors and cluster membership before interpreting distances on the display.

[View the setup screen](docs/Setup.png) · [See the PBMC PCA example](docs/PBMC-PCA.png) · [Browse the project checklist](docs/PHASES.md)

## Choose an installation

| Plan | What it adds |
|---|---|
| **Basic** | Classroom, two bundled PBMC examples, matrix import, QC, basic normalization, PCA, graphs, UMAP, clustering and manual marker review |
| **Full** | Basic plus all three optional groups below |
| **Custom** | Basic plus only the groups you check |

- **Analysis methods** adds scran, SCTransform, SoupX, DecontX and scDblFinder with their dependencies.
- **SingleR** installs the R tools and caches two celldex references. Monaco supports broad and fine immune labels. The Human Primary Cell Atlas provides a broader tissue reference.
- **CellTypist** creates a private Python environment and downloads two immune models. On Apple silicon with macOS 14 or later, new installations fetch a private CPython 3.12.16 and 47 verified packages (about 159 MB combined download). An existing managed environment or an explicit working interpreter is reused. Other machines need [Python 3](https://docs.python.org/3/using/mac.html) with `venv` and `pip`.

On the older R dependency profile, when a compatible binary is unavailable, an Apple silicon source build for SingleR may also fetch a 3.9 MB [R for macOS OpenSSL archive](https://mac.r-project.org/bin/darwin23/arm64/). The installer verifies its SHA-256 and uses two static libraries temporarily, without changing the system.

Allow several GB for a new Full installation, including temporary files. Package sizes depend on what is already installed. The review panel shows available space and the additional dataset transfer separately. **Full leaves all datasets optional.** You can use Basic even if an optional tool is unavailable.

**Verify only** checks the current selection locally, without installing or marking setup complete. It checks packages, tests selected annotation methods on 80 bundled PBMCs, and checks selected archives. The analysis probe runs scran and SCTransform and checks that the artifact packages load. A successful probe checks that the software runs. Review gene overlap, tissue, species and independent markers before accepting a prediction.

## Optional public datasets

Select datasets in **Setup → Add public datasets** and click **Install selected**. The app requests the original archives over HTTPS, verifies their sizes and SHA-256 checksums, and reuses valid local copies. The three optional downloads total **53.2 MB**. The repository contains the small bundled examples and test fixtures. It excludes these three external archives, your uploads and the reference caches.

| Source | Download | How to use it |
|---|---:|---|
| [10x PBMC with surface proteins](https://www.10xgenomics.com/datasets/1-k-pbm-cs-from-a-healthy-donor-gene-expression-and-cell-surface-protein-3-standard-3-0-0) | 5.5 MB | Explore the 713 cells using RNA only. The separate validation uses 17 antibody features as independent measurements. |
| [Baron pancreas, GSE84133](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133) | 29.1 MB | The whole archive downloads. Explore opens the 600 cells from `human2_lib2` without author labels. Trace a gene to its CSV line and field. Mitochondrial mapping is unavailable. |
| [PDC101 sorted blood, GSE229791](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE229791) | 18.6 MB | One download gives two separate Explore choices. Batch 0 contains 3,927 cells and batch 1 contains 6,560 cells. |

In **Explore my data → Installed examples**, choose 10x, Baron or either PDC101 batch and click **Load selected example**. This menu appears only when an interactive archive passes verification. The two original PBMC buttons work without these downloads.

### What is a PDC101 batch?

The source file marks two groups of cells from **one donor**. A batch is a processing group. Each group contains several cell types. Six barcode sequences occur in both groups, so the app keeps the `-0` or `-1` endings to tell those cells apart. Sort labels stay out of the RNA analysis.

Open one batch and look at **Import report**. The default quality control (QC) rules retain 3,534 of 3,927 cells in batch 0 and 6,045 of 6,560 in batch 1. Each batch supplies its own reference distribution. In **Quality control**, examine how changing the upper limit on detected genes affects which cells are flagged. A high gene count alone can exclude genuine monocytes. The [independent validation](docs/INDEPENDENT-VALIDATION.md) compares the retained cells with the original sorting labels.

## How dependency repair works

Start with **run.R** or the desktop launcher. Setup selects one of two package lists. Use the same profile and save the package versions when comparing analyses.

- **New Apple silicon installations with the Sonoma build of R 4.6** use the [Mac package lock](tools/macos-arm64-r46.tsv) in a dedicated `macos-arm64-r46/` library. Setup checks SHA-256 before installation, checks versions after extraction and keeps previous installations until the new packages validate. The lock uses a [dated Posit CRAN snapshot](https://packagemanager.posit.co/cran/2026-12-16), CRAN fallback binaries, Bioconductor 3.24, two [Bioconductor release binaries](https://bioc-release.r-universe.dev) and the pure-R celldex source. All compiled dependencies arrive as binaries.
- **Earlier working installations** retain the original [renv lockfile](renv.lock) with 87 Basic and 277 Full packages on R 4.6.1 and Bioconductor 3.23. The lists differ because releases and their dependencies changed. Matching the new list does not establish that every analysis will reproduce an older release exactly.

- For the original R 4.6 profile, the launcher checks the core and Setup checks the groups you select. Missing packages are installed first. If versions differ, a separate R process uses [renv's transactional restore](https://rstudio.github.io/renv/reference/restore.html) in a private `resolved/` directory. It requests only the differing versions. Installed system packages stay in place. No edits to your R startup profile are needed.
- On a different R series, the installer uses packages compatible with that series and reports version differences to the R process. It does not force an incompatible Bioconductor release. Matching version numbers cannot guarantee identical results across systems. A missing historical build or system library can still prevent a repair. Read the failed step before interpreting a result.
- The new [Python 3.12 lock](tools/requirements-macos-arm64-py312.txt) pins the versions and wheel hashes used with the [private interpreter](https://github.com/astral-sh/python-build-standalone/releases/tag/20261215). When installing CellTypist into a managed CPython 3.9 environment on Apple silicon with macOS 14 or later, the installer applies [52 tested Python constraints](tools/requirements-macos-arm64-py39.txt). Other Python versions use the package resolver for CellTypist 1.7.1. Existing working interpreters are left in place. You can point `PENCIL_CELLTYPIST_PYTHON` to a working Conda interpreter if you already use one.
- **Verify only** performs local checks. For a strict comparison of all R dependencies on a fully configured machine, run `Rscript --vanilla tests/setup-versions.R` in the project directory. That script also checks the structure of the Python constraints. Model and dataset checksums are checked separately during setup.

## If a package disappears

If the usual repositories cannot supply a verified package, **v0.2.5 automatically tries the [v0.2.1 dependency archives](https://github.com/msrishiva534-sys/SingleCell-Interactive/releases/tag/v0.2.1)**. Both releases use the same pinned dependencies. The archives also cover the managed Python 3.12 interpreter and CellTypist wheels. Setup retrieves the required archive automatically. Even a single missing package can require the whole archive.

The backup downloads are about 122 MB for Basic, 247 MB for the remaining R packages, 23 MB for Python and 136 MB for the Python packages. Setup checks both the archive and the contained package hashes. If no verified copy is available it reports the failed step. An already installed, matching package does not require a download. The older renv profile, other platforms, reference data, classifier models and public demos remain separate.

Labs can also keep the four installer archives from v0.2.1 in a local folder. When starting from source, set `Sys.setenv(SCI_RELEASE_DIR = "/path/to/release-files")` before sourcing `run.R`. This replaces the GitHub fallback location only. Keep the original filenames and leave the files compressed. See the [archive list, tests and maintainer instructions](packaging/release/README.md).

## Storage and troubleshooting

### Review storage and uninstall on a Mac

**To remove the app and its installed tools, use Manage Storage first.** Moving the app to Trash by itself keeps packages and downloads for later use. The downloaded DMG is a separate file.

#### Check what is installed

In the browser, go to **Setup → On this computer → Review storage**. This read-only view shows the size of each category and how many items are removable or protected. Basic can show 95 items for 94 packages and one setup record. The category sizes include protected items. On APFS, files can share disk space, so the space you recover may be smaller than the total shown.

#### Remove selected tools or downloads

1. Export your results and close other sessions using the same installation, including RStudio sessions. Bring the small **SingleCell Interactive** launcher window to the front.
2. From the macOS menu bar, choose **SingleCell Interactive → Manage Storage… → Stop and Review**. This ends the current session in all its browser tabs. No files have been removed yet.
3. Select the categories you want to remove and click **Preview Removal**. Nothing is selected by default. Check the eligible item count and size. **Cancel** leaves the files in place. The session stays stopped.
4. Choose **Remove Permanently** only when you are ready. This cannot be undone. To keep using the app, quit and reopen it. The launcher prepares missing Basic packages again. You can reinstall optional tools and examples in Setup.

#### Move the app to Trash

If you also want to uninstall, stay in the launcher after cleanup. Reopening it can reinstall Basic packages. To remove only the app, export your results and skip the cleanup steps.

Use the installed copy in `/Applications` or `~/Applications`. Choose **SingleCell Interactive → Uninstall SingleCell Interactive… → Move App to Trash**. The launcher checks the installed path, signature and file inventory before moving that copy to Trash. It refuses to uninstall from a disk image or remove a modified bundle.

#### What stays protected

- **Upgrades from v0.2.2 or earlier** keep files without installation records. Matching a package name or version alone does not make a file removable.
- **Personal files and external libraries** stay outside cleanup. This includes your existing R packages, research matrices, exports, external Python environments, custom storage locations and the shared Gypsum cache. Only the app’s private copies of reused R packages are eligible.
- **Changed or untracked items** stay in place. Setup records new private packages, public demo archives, references, gene lists, models, private Python and the setup record. Before removal it checks file identity and SHA-256 again. Even one added file protects the whole package. Empty folders can remain.

Do not delete the entire Application Support folder. If an existing file blocks installation, inspect it and move it aside before retrying.

#### Manage storage from source

On Apple silicon with standard R 4.6, you can uninstall private R packages entirely from RStudio.

1. Export any results, stop Shiny with **Esc** and close other sessions using this installation, including the desktop app. Choose **Session → Restart R** to release loaded packages.
2. Open **run.R**, click **Source** and choose **Manage Storage**. This runs before installation. **Open App** checks Basic and can reinstall missing packages.
3. Select **Basic**, **Optional** or **All private R packages** and click **Preview Removal**. Only groups with verified packages are available. The size is the logical size of eligible files. APFS sharing can reduce the space freed.
4. Review the package count and choose **Remove Permanently** or **Cancel**. Both choices return to RStudio without launching Shiny. If a file changed, a package is in use or installation is running, resolve that condition and review again.

This menu removes only unchanged private R package copies with installation records, including copies reused from other libraries. It leaves the originals, the setup record, source project, Python, models, datasets, references and personal files in place. The source and desktop app can share these private packages. A protected count only covers items in the inventory. Original R libraries are outside that inventory.

From an open source session, **Setup → On this computer → Review storage** also lets you preview package removal. Loaded packages require the restart steps above. Otherwise **Stop and Confirm on Mac** ends the session and requires separate confirmation before removal. Opening **app.R** directly bypasses the source launcher.

For scripted maintenance, close all sessions and run the helper from the source project directory. The list columns are category, label, logical bytes, removable count and protected count. Use one or more of `basic`, `extra`, `references`, `python`, `models` and `demos`, separated by commas. The helper disables removal for custom runtimes. It does not need Shiny or an internet connection.

```sh
Rscript --vanilla tools/storage.R --list
Rscript --vanilla tools/storage.R --preview demos
```

To confirm, replace `TOKEN` with the first line of that preview and run `Rscript --vanilla tools/storage.R --remove demos TOKEN`. Use exactly the same categories. A changed selection requires another preview. The source checkout itself is never an uninstall target.

### Installation troubleshooting

- **Where are the files?** Expand **Setup → Storage locations**. New Mac installs use `~/Library/Application Support/SingleCellInteractive/runtime-r<major.minor>-<arch>/`. A matching earlier installation is reused in place. Packages, references, models and public archives persist across sessions. A new R series or processor architecture gets a separate runtime.
- **An install stopped.** Read the failed step, check the connection and disk space, and repeat just that selection. Verified downloads are reused. If a public archive fails its checksum, move it out of the dataset folder before retrying. Keep the original until the replacement verifies.
- **R cannot load a package.** Restart R, then source `run.R`. Check [Bioconductor compatibility](https://bioconductor.org/install/) with your R release. If R has to compile packages, consult the [Mac build tools guide](https://mac.r-project.org/tools/).
- **Python cannot be found.** On Apple silicon, open Setup and retry **Custom → CellTypist**. On other systems, in the R console check `Sys.which("python3")`. If necessary install Python, reopen RStudio, and retry **Custom → CellTypist**. A Terminal check is `python3 -c 'import venv, ensurepip'`.
- **Advanced configuration.** Before starting R, set `PENCIL_SETUP_HOME` to choose a runtime or `PENCIL_DEMO_DIR` for public archives. Existing `PENCIL_RUNTIME`, `PENCIL_CACHE`, `PENCIL_CELLTYPIST_MODELS` and `PENCIL_CELLTYPIST_PYTHON` settings remain supported. An explicit Python executable must already import CellTypist. The installer manages its own private environment only.

For scripted use, run these commands from the project root after launching once. The inventory can report missing components with a successful exit. The group checks fail if a requested backend is unavailable.

```sh
Rscript --vanilla tools/setup_annotation.R --check                 # Inventory only
Rscript --vanilla tools/setup_annotation.R --group=singler         # Install and test one group
Rscript --vanilla tools/setup_annotation.R --group=all --check     # Test optional methods offline
```

Supported groups are `analysis`, `singler`, `celltypist` and `all`. Omitting both flags installs and tests all optional groups. This command leaves the dataset selection to Setup.

## Guided experiments

- [Compare normalization methods](docs/PHASE2C-METHODS.md) and [trace downstream changes](docs/PHASE2D-EVIDENCE.md).
- [Trace QC thresholds, PC variance and a pair of cells through UMAP](docs/QC-GRAPH-REVIEW.md).
- [Withhold one gene](docs/PHASE3A-WITHHOLDING.md), [compare panels](docs/PHASE3B-PANELS.md) or [track a nine-cell group across removal orders](docs/PHASE3C-CURVES.md).
- [Review validation against sorted cells, surface proteins and pancreatic libraries](docs/INDEPENDENT-VALIDATION.md). External downloads and optional models are separate from this repository.

This prototype supports exploratory research and teaching. A stable cluster alone cannot establish cell identity or quality. Review [what was tested locally](docs/LOCAL-RELEASE.md) before interpreting a result.

## Where to start

- **Learn: the pencil classroom.** A 25-gene × 10-bag classroom where every UMI is a
  pencil. Six lessons cover the matrix, quality control, background RNA and doublets,
  review, expression, and compare/export. Every number is calculated live from the
  matrix and the decisions in the sidebar. Change one decision and watch which answers change.
- **Explore my data.** Open a single gene-by-barcode TSV or a 10x Matrix Market folder. Run the same QC and
  normalization, click any histogram bar to list its barcodes, and backtrack a plotted point:
  `ln(1+scaled)` → scaled → `× total / target` → the exact matrix entry it came from.

- **After PCA, inside Explore:** Artifacts (optional, upstream), Counts & models, Neighbors,
  UMAP (2D and 3D), Clusters (Leiden) and **Cell typing**. Cell typing runs SingleR and
  CellTypist on the same frozen cells, next to your own marker review, then lets you keep
  reviewed labels and export them side by side. Start with
  [the walkthroughs](docs/WALKTHROUGHS.md).
- **PCA** at the top of the window is the classroom simulation. The **PCA** tab inside **Explore my data** follows the cells in the currently selected matrix.
- **About** summarizes what the app calculates and what it leaves to other tools.

## Try the PBMC example offline

1. Choose **Explore my data → Load PBMC example**. This opens the 80-cell, 230-gene subset from SeuratObject. Keep the defaults to reproduce the [example screen](docs/PBMC-PCA.png). The example resets QC and PCA settings and clears the previous fit and reference. Export any run you want to keep before switching data.
2. Select **Run through PCA**, then **Normalize**. The starting cell `ATGCCAGAACGACT` has 5 IL7R counts among 70 counts in the supplied genes. Scaling gives 5 ÷ 70 × 10,000 ≈ 714.29. The logged value is ln(1 + 5 ÷ 70 × 10,000) ≈ 6.57268.
3. Open **PCA** inside Explore. Keep two PCs. On the right, the dashed line connects this cell's reconstruction to the original point in the standardized gene space. Its length is √(306.13866 − 14.73714) ≈ 17.07. Select **Show the math** for the calculation. Try increasing the number of PCs and watch the distance shrink.
4. Across the 80 cells, the first two PCs keep 60.2809 ÷ 230 × 100 ≈ 26.21% of total variance. The remaining 73.79% is the share left out. The 230 here is the sum of the sample variances of 230 standardized genes, each with variance 1.

The [bundled counts and their source](data/examples/README.md) are separate from the classroom data. No Seurat installation or external example download is required. See [Phase 1 evidence](docs/PHASE1-EVIDENCE.md) for limits on biological interpretation.

## Opening your own data

For CancerSCEM, use **Explore my data** and select the single `.tsv` or `.tsv.gz` instead of the 10x files in step 1. The first line lists barcodes, with an optional corner field. Each remaining line starts with a unique gene ID followed by tab-separated counts. Use one capture per analysis. When filtering history is uncertain, choose Unknown. The confirmation asks about count values. Check the source before confirming. See [the validation note](docs/VALIDATION.md) for scope and limitations.

1. Go to **Explore my data**. Choose the three files from Cell Ranger's
   `filtered_feature_bc_matrix/` folder (`matrix.mtx.gz`, `features.tsv.gz`,
   `barcodes.tsv.gz`), or upload the folder as one `.zip`. Older `genes.tsv` folders
   also work.
2. Say whether the matrix is filtered. A raw (unfiltered) matrix also needs the
   called-cell barcodes from upstream.
3. Tick the box confirming the values are raw UMI counts.
4. Check the mitochondrial prefix (`MT-` for human, `mt-` for mouse). If nothing
   matches, MT metrics are shown as *unavailable*, never as 0%.

Files stay on your computer. Uploads are copied to a temporary folder that is
deleted when the session ends, and exports leave barcodes out unless you opt in.
Bad files are rejected with the field and an example of the problem. That covers
corrupt gzip, mismatched dimensions, out-of-range or repeated coordinates, and
negative, fractional or non-finite values. It also covers duplicate barcodes or
feature IDs and missing sidecar files. Antibody and other non-RNA rows are set
aside before totals are computed.

Real data uses handbook defaults: top 20 genes and a target of 10,000. The
**Load classroom MTX** button switches the settings to the
classroom's top 5 and target 60.

## Methods

| Step | What the app computes | Source |
|---|---|---|
| QC | Unscaled MAD (`mad(x, constant = 1)`). A bag is flagged if ln(1+total), ln(1+genes) or the top-k share is more than 5 MADs from the median. The MT rule needs both: ln[(M+1)/(N+1)] above 3 MADs **and** raw MT share above 8%. A value equal to a bound passes. A zero MAD triggers a review, not an exclusion. | sc-best-practices QC chapter |
| Normalization | count / cell total × target, then natural `log1p`. The target is fixed or the median retained total. | Seurat `LogNormalize`; handbook shifted log |
| Background | Soup profile = pooled counts of droplets with total strictly inside (0, 100) ÷ pooled total. Contamination = (observed − owned marker) / marker share / group total. | SoupX `estimateSoup`, `autoEstCont` (simplified) |
| Doublets | Built by hand, by adding two columns. | scDblFinder (explained, not run) |

`docs/LITERATURE.md` has the source-by-source check, including where real tools
differ from the classroom:

- scDblFinder **adds** counts to build a doublet, it doesn't average them.
- scuttle uses log2 with mean-centered size factors.
- SoupX corrects every cell, not just Amy.
- Seurat's "scaling" means `ScaleData` z-scores.

After PCA, the app runs real packages. See [implementation notes](docs/IMPLEMENTATION.md) for
the exact layer and call for each method, and [sources](docs/SOURCES.md) for citations and
versions.

**Not in this release:** integration, trajectories, differential expression and
perturbation modeling. Never feed the displayed log values into a count model.

## Tests

Before running standalone tests on macOS, open Terminal in the project folder. Expose the libraries installed by Setup to this shell. The last two commands verify the three archives and run the four interactive examples through PCA. Select all three downloads first. If you changed the public dataset directory, supply a copy of the archives under a test runtime’s `data/` folder for that test.

```sh
# Use the project's installed packages, including private libraries in paths containing spaces.
export R_LIBS="$(Rscript --vanilla -e 'source("R/setup_plan.R"); pl_setup_environment(); cat(paste(.libPaths(), collapse=.Platform$path.sep))')"
runtime="$(Rscript --vanilla -e 'source("R/setup_plan.R"); cat(pl_setup_root())')"
Rscript --vanilla tests/setup-versions.R
Rscript --vanilla tests/setup-macos.R
Rscript --vanilla tests/setup-reuse.R
# On an Apple silicon development Mac with R 4.6 and Full installed
Rscript --vanilla tests/setup-lock.R
for case_file in tests/setup-storage*.R; do Rscript --vanilla "$case_file" || break; done
bash packaging/macos/test-uninstall.sh
Rscript --vanilla tests/setup-archives.R
Rscript --vanilla tests/setup-python-archive.R
Rscript --vanilla tests/setup-python.R
Rscript --vanilla tests/setup-brand.R
Rscript --vanilla tests/setup-plan.R
Rscript --vanilla tests/setup-backends.R
Rscript --vanilla tests/e2e/test-setup.R
Rscript --vanilla tests/setup-demos.R "$runtime"
Rscript --vanilla tests/setup-pdc.R "$runtime"
```

The smoke and Learn checks use bundled examples and the app’s dependencies. Run these commands from the project folder.

```sh
Rscript tests/phase-pbmc.R
Rscript tests/smoke.R
Rscript tests/learn-regression.R
```

To compare calculations with Seurat on your own data, supply an uncompressed, filtered gene-by-barcode count matrix in TSV format. This optional check requires Seurat, SeuratObject and data.table.

```sh
Rscript tests/validate-seurat.R "/path/to/counts.tsv"
```

For the unit tests, install testthat. The browser tests require shinytest2, chromote and a compatible Chrome browser. These development packages are separate from the app’s installation plans.

```sh
Rscript check.R              # page 34 acceptance checks (41) against tests/expected/
Rscript tests/testthat.R     # unit + edge-case tests (8 files)
Rscript tests/e2e/test-app.R # drives the real app in headless Edge/Chrome (29 checks)
```

Tests for the tabs after PCA (results in [docs/TEST-REPORT.md](docs/TEST-REPORT.md)):

```
Rscript --vanilla tests/acceptance/check-inputs.R   # supplied acceptance fixtures
Rscript --vanilla tests/graph-math.R      # C02–C06: kNN, uwot weights, UMAP, Leiden, markers
Rscript --vanilla tests/models.R          # B01–B05: count models, scran, Pearson, SCT, HVG
Rscript --vanilla tests/count-graphs.R    # zero, rare and constant genes, empty selections and marker ranks
Rscript --vanilla tests/annotate.R        # D01–D03, D06: joins, compatibility, review/undo
Rscript --vanilla tests/evaluate.R        # D05, D07 arithmetic
Rscript --vanilla tests/artifacts.R       # E01, E03, E04 + SoupX, DecontX, scDblFinder runs
Rscript --vanilla tests/explore-next.R    # server path PBMC 1k → cell typing → export (E06)
Rscript tests/e2e/test-next.R             # real browser clicks through the new tabs (20 checks)
Rscript tools/evaluate_zheng.R zheng8.rds # optional: FACS-sorted labels (data not shipped)
```

Optional backends that are not installed are reported as SKIP with a reason. They are never
silently replaced.

`check.R` and the unit tests compare the R code with `tests/expected/`. Those
values were computed independently in Python (`tools/make_expected.py`). The app
never loads them. `tests/fixtures/` holds one valid MEX folder and 13 others: some
with a single deliberate defect, plus edge cases such as a mixed panel and a zero
column. See `tests/fixtures/README.md`. To regenerate data and fixtures:

```
python -I tools/make_classroom.py && python -I tools/make_fixtures.py && python -I tools/make_expected.py
```

## Layout

```
app.R, run.R            UI wiring and launcher
R/setup_*.R             setup choices, verified downloads and functional checks
R/import.R              10x MEX / CSV reader and validation
R/qc.R                  metrics, MAD limits, flags
R/review.R              membership decisions and overrides
R/background.R          soup profile and contamination estimate
R/normalize.R           branches, targets, scaling, log1p, gene trace
R/bins.R, R/compare.R   histogram membership; run comparison
R/pipeline.R            one run = one set of decisions; export
R/mod_learn.R           Learn tab
R/mod_explore.R         Explore tab
R/ui_helpers.R          pencils, number cards, backtrace, QC explanation
R/graph_math.R, R/mod_graph.R          neighbors, UMAP, Leiden, markers
R/annotate_*.R, R/mod_annotate.R       cell typing, review, coarse mapping
R/norm_math.R, R/mod_models.R          count models and representation comparison
R/artifact_math.R, R/mod_artifacts.R   ambient RNA and doublets
R/jobs.R, R/ui_common.R, R/export_next.R
tools/setup_annotation.R, tools/celltypist_run.py, tools/make_pbmc1k.R, tools/evaluate_zheng.R
data/classroom/         the classroom (CSV + MEX) and background examples
data/examples/pbmc1k_v3 10x pbmc_1k_v3 called cells + its empty droplets (CC BY 4.0)
docs/API.md             function contract; docs/LITERATURE.md source check
```
