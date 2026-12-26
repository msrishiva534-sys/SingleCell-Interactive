# Set up SingleCell Interactive

[Open the app for the first time](../README.md#install-the-mac-app) · [Choose tools](#choose-an-installation) · [Download public data](#optional-public-datasets) · [Free up space](#review-storage-and-uninstall-on-a-mac) · [Troubleshoot](#installation-troubleshooting)

If you just want to explore a matrix, start with **Basic**. You can add individual methods later. Export anything you want to keep before you close a session. The app keeps your installed packages and selected downloads between sessions.

## Check the Mac download

Save the [DMG](https://github.com/msrishiva534-sys/SingleCell-Interactive/releases/download/v0.3.0/SingleCell-Interactive-macOS-arm64.dmg) and its [SHA-256 checksum](https://github.com/msrishiva534-sys/SingleCell-Interactive/releases/download/v0.3.0/SingleCell-Interactive-macOS-arm64.dmg.sha256) in the same folder. If you used Downloads, run this in Terminal.

```sh
cd "$HOME/Downloads" &&
shasum -a 256 -c SingleCell-Interactive-macOS-arm64.dmg.sha256
```

**OK** means your file matches the published copy. If the check fails, compare the filenames and download the files again from the same release before opening the disk image.

## First launch on a Mac

A package can be **reused** during installation and still appear as **removable**. Setup makes a private copy if it finds an approved package in another library. Removing the private copy leaves the original where it was. The Mac package list contains **94 R packages for Basic** and **250 in total for Full**. These counts describe what the app needs. The number it downloads depends on your Mac.

- The launcher keeps matching versions already in the app's private library. For missing packages it checks earlier app libraries, the standard user and system R 4.6 libraries, and bundled R. If a conflicting private package blocks setup, the launcher asks you to move it aside before retrying.
- Before reusing an outside binary, the installer compares its version, filenames and file checksums with an [approved build](../tools/macos-arm64-r46-reuse.tsv). It retrieves a verified replacement if no copy matches. The source-only celldex package follows the normal installation route.
- Setup reports how many Basic packages the launcher reused from other libraries and how many it retrieved. In one test on a Mac with existing R libraries, Basic reused 71 and retrieved 23. On a new Mac it may need all 94.

On APFS the app requests independent copies that can share disk space until a file changes. Other volumes may use regular copies. Updating a package in RStudio leaves the app's copy intact. Upgrading does not delete old libraries or reclaim space from copies already installed.

## First launch from source on a Mac

1. Install [R for macOS](https://cran.r-project.org/bin/macosx/) for your processor. The launcher requires R 4.3 or later. We tested R 4.6.1 on Apple silicon. [RStudio Desktop](https://posit.co/download/rstudio-desktop/) is optional.
2. Download the [tested v0.3.0 R source ZIP](https://github.com/msrishiva534-sys/SingleCell-Interactive/releases/download/v0.3.0/SingleCell-Interactive-v0.3.0.zip) and extract the entire folder, or clone the repository. Keep `R/`, `www/`, `tools/` and `data/` beside `run.R`.
3. Open **SingleCell-Interactive.Rproj** in RStudio, open **run.R** and click **Source**. If the Mac launcher asks, choose **Open App**. Keep R running. The launcher installs the core packages in private storage, then opens **Setup** in a browser. The first launch needs internet access if packages are missing.
4. Choose **Basic** for a first lesson. Leave the dataset boxes empty and click **Install selected**. Once setup completes, click **Continue to Explore → Load PBMC example → Run through PCA**. [Trace a real IL7R count](WALKTHROUGHS.md#how-much-of-one-cell-does-the-plot-show) or open **Learn** for the pencil classroom.
5. Use **Setup** again whenever you want more tools. After installing optional methods, stop the app, restart R and source **run.R** again. Subsequent launches open Learn after a successful setup. You can also use **Run App** in `app.R` once the core is installed.

In Terminal, from the extracted project folder, run `Rscript --vanilla run.R`. For a fixed port use `Rscript --vanilla run.R 3838` and open [the local app](http://127.0.0.1:3838/). Stop it with Ctrl+C in Terminal or Esc in RStudio. Export any results you want to keep before closing the session or replacing a dataset.

### Opening app.R in RStudio

Use `run.R` for the first launch and after an update so the launcher checks the installed versions. After Setup, open **SingleCell-Interactive.Rproj** in a fresh RStudio session. With the project root as the working directory, enter these lines in the R console.

```r
source("R/setup_plan.R")   # Locate the private library for this R version and processor.
pl_setup_environment()     # Make installed packages available before Shiny loads.
shiny::runApp("app.R")     # Start the same app from the source checkout.
```

You can also open `app.R` and click **Run App** after the first two lines. Stop with Esc. If Setup reports mismatched packages, restart R and source `run.R`. Direct launch does not bootstrap a new installation. The DMG already includes R and uses the same Setup wizard.

## Choose an installation

| Plan | What it adds |
|---|---|
| **Basic** | Classroom, two bundled PBMC examples, matrix import, QC, basic normalization, PCA, graphs, UMAP, clustering and manual marker review |
| **Full** | Basic plus all three optional groups below |
| **Custom** | Basic plus only the groups you check |

- **Analysis methods** adds edgeR and DESeq2 for donor comparisons, MAST for cell-level exploration, Harmony for batch comparisons, scran, SCTransform, SoupX, DecontX and scDblFinder with their dependencies.
- **SingleR** installs the R tools and caches two celldex references. Monaco supports broad and fine immune labels. The Human Primary Cell Atlas provides a broader tissue reference.
- **CellTypist** creates a private Python environment and downloads two immune models. On Apple silicon with macOS 14 or later, new installations fetch a private CPython 3.12.16 and 47 verified packages (about 159 MB combined download). An existing managed environment or an explicit working interpreter is reused. Other machines need [Python 3](https://docs.python.org/3/using/mac.html) with `venv` and `pip`.

On the older R dependency profile, when a compatible binary is unavailable, an Apple silicon source build for SingleR may also fetch a 3.9 MB [R for macOS OpenSSL archive](https://mac.r-project.org/bin/darwin23/arm64/). The installer verifies its SHA-256 and uses two static libraries temporarily, without changing the system.

Allow several GB for a new Full installation, including temporary files. Package sizes depend on what is already installed. The review panel shows available space and the additional dataset transfer separately. **Full leaves all datasets optional.** You can use Basic even if an optional tool is unavailable.

**Verify only** checks the current selection locally, without installing or marking setup complete. It checks packages, tests selected annotation methods on 80 bundled PBMCs, and checks selected archives. The analysis probe runs scran and SCTransform and checks that the artifact packages load. A successful probe checks that the software runs. Review gene overlap, tissue, species and independent markers before accepting a prediction.

## Optional public datasets

Select datasets in **Setup → Add public datasets** and click **Install selected**. The app downloads the original files and checks their size and contents. If the copy on your computer still matches, the app uses it again. The three optional downloads total **53.2 MB**. The repository contains the small bundled examples and test fixtures. It excludes these three external archives, your uploads and the reference caches.

| Source | Download | How to use it |
|---|---:|---|
| [10x PBMC with surface proteins](https://www.10xgenomics.com/datasets/1-k-pbm-cs-from-a-healthy-donor-gene-expression-and-cell-surface-protein-3-standard-3-0-0) | 5.5 MB | Explore the 713 cells using RNA only. The separate validation uses 17 antibody features as independent measurements. |
| [Baron pancreas, GSE84133](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133) | 29.1 MB | The whole archive downloads. Explore opens the 600 cells from `human2_lib2` without author labels. Trace a gene to its CSV line and field. Mitochondrial mapping is unavailable. |
| [PDC101 sorted blood, GSE229791](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE229791) | 18.6 MB | One download gives two separate Explore choices. Batch 0 contains 3,927 cells and batch 1 contains 6,560 cells. |

In **Explore my data → Installed examples**, choose 10x, Baron or either PDC101 batch and click **Load selected example**. This menu appears only when an interactive archive passes verification. The two original PBMC buttons work without these downloads.

### What is a PDC101 batch?

The source file marks two groups of cells from **one donor**. A batch is a processing group. Each group contains several cell types. Six barcode sequences occur in both groups, so the app keeps the `-0` or `-1` endings to tell those cells apart. Sort labels stay out of the RNA analysis.

Open one batch and look at **Import report**. The default quality control (QC) rules retain 3,534 of 3,927 cells in batch 0 and 6,045 of 6,560 in batch 1. Each batch supplies its own reference distribution. In **Quality control**, examine how changing the upper limit on detected genes affects which cells are flagged. A high gene count alone can exclude genuine monocytes. The [independent validation](INDEPENDENT-VALIDATION.md) compares the retained cells with the original sorting labels.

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

This menu removes only unchanged private R package copies with installation records, including copies reused from other libraries. It leaves the originals, the setup record, source project, Python, models, datasets, references and personal files in place. The source and desktop app can share these private packages. A protected count of zero is normal if every private copy passed the checks. Original R libraries are outside that inventory.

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

For scripted use, run these commands from the project root after launching once. The inventory tells you what’s available. To check whether a method runs, choose its group. The group check reports a failure if a required tool is missing.

```sh
Rscript --vanilla tools/setup_annotation.R --check                 # Inventory only
Rscript --vanilla tools/setup_annotation.R --group=singler         # Install and test one group
Rscript --vanilla tools/setup_annotation.R --group=all --check     # Test optional methods offline
```

Supported groups are `analysis`, `singler`, `celltypist` and `all`. Omitting both flags installs and tests all optional groups. This command leaves the dataset selection to Setup.

## Comparing runs across machines

- Save the exported settings, original matrix and software versions together. The Apple silicon package manifest and older source lock can select different dependencies. Use the same profile for a repeat analysis.
- After adopting a doublet exclusion, compare `doublet_calls.csv` by cell. `analysis.json` records the threshold, seed and versions. Aliases follow the QC table unless you explicitly export identifiers. Equal numbers of predicted doublets can still represent different cells. Predictions alone cannot establish which calls are correct.
- SoupX uses seed 42 for the estimation and random rounding of fractional counts. The corrected run records the seed. Reproducibility also requires the same cells, background droplets, clusters and software.
- The pool explanation is verified for scuttle 1.22.0 and 1.24.0. Other versions retain the calculated factors but omit the unverified reconstruction.
- If the first calculation of the starting 3D positions fails, the app can retry with a different calculation (full SVD). This can change where dots appear. It records the method in `after_pca.json`. Check neighbors and cluster membership before interpreting distances on the display.

[View the setup screen](Setup.png) · [See the PBMC PCA example](PBMC-PCA.png) · [Browse the project checklist](PHASES.md)

## How dependency repair works

Start with **run.R** or the desktop launcher. A lockfile records the exact versions used for a particular setup. Setup chooses which list to use for your R installation. Use the same profile and save the package versions when comparing analyses.

- **New Apple silicon installations with the Sonoma build of R 4.6** use the [Mac package lock](../tools/macos-arm64-r46.tsv) in a dedicated `macos-arm64-r46/` library. Setup checks SHA-256 before installation, checks versions after extraction and keeps previous installations until the new packages validate. The lock uses a [dated Posit CRAN snapshot](https://packagemanager.posit.co/cran/2026-12-16), CRAN fallback binaries, Bioconductor 3.24, two [Bioconductor release binaries](https://bioc-release.r-universe.dev) and the pure-R celldex source. All compiled dependencies arrive as binaries.
- **Earlier working installations** retain the original [renv lockfile](../renv.lock) with 87 Basic and 284 Full packages on R 4.6.1 and Bioconductor 3.23. The lists differ because releases and their dependencies changed. Matching the new list does not establish that every analysis will reproduce an older release exactly.
- For the original R 4.6 profile, the launcher checks the core and Setup checks the groups you select. Missing packages are installed first. If versions differ, a separate R process uses [renv's transactional restore](https://rstudio.github.io/renv/reference/restore.html) in a private `resolved/` directory. It requests only the differing versions. Installed system packages stay in place. No edits to your R startup profile are needed.
- On a different R series, the installer uses packages compatible with that series and reports version differences to the R process. It does not force an incompatible Bioconductor release. Matching version numbers cannot guarantee identical results across systems. A missing historical build or system library can still prevent a repair. Read the failed step before interpreting a result.
- The new [Python 3.12 lock](../tools/requirements-macos-arm64-py312.txt) pins the versions and wheel hashes used with the [private interpreter](https://github.com/astral-sh/python-build-standalone/releases/tag/20261215). When installing CellTypist into a managed CPython 3.9 environment on Apple silicon with macOS 14 or later, the installer applies [52 tested Python constraints](../tools/requirements-macos-arm64-py39.txt). Other Python versions use the package resolver for CellTypist 1.7.1. Existing working interpreters are left in place. You can point `PENCIL_CELLTYPIST_PYTHON` to a working Conda interpreter if you already use one.
- **Verify only** performs local checks. For a strict comparison of all R dependencies on a fully configured machine, run `Rscript --vanilla tests/setup-versions.R` in the project directory. That script also checks the structure of the Python constraints. Model and dataset checksums are checked separately during setup.

## If a package disappears

If the usual repositories cannot supply a verified package, **Setup automatically tries a verified backup**. The [v0.2.1 archives](https://github.com/msrishiva534-sys/SingleCell-Interactive/releases/tag/v0.2.1) still supply the original packages. The [v0.3.0 supplement](https://github.com/msrishiva534-sys/SingleCell-Interactive/releases/download/v0.3.0/R-de-macos-arm64-r46.tar) adds DESeq2, locfit, MAST, harmony, progress, hms and RhpcBLASctl. An intact 243-package Mac installation needs only those seven additions for Full. Basic stays at 94. The archives also cover the managed Python 3.12 interpreter and CellTypist wheels. Setup retrieves the required archive automatically. Even a single missing package can require the whole archive.

The backup downloads are about 122 MB for Basic, 247 MB for the original optional R packages, 32.7 MB for the seven additions, 23 MB for Python and 136 MB for the Python packages. Setup checks both the archive and the contained package hashes. If no verified copy is available it reports the failed step. An already installed, matching package does not require a download. The older renv profile, other platforms, reference data, classifier models and public demos remain separate.

Labs can also keep the four installer archives from v0.2.1 and the new v0.3.0 supplement in a local folder. When starting from source, set `Sys.setenv(SCI_RELEASE_DIR = "/path/to/release-files")` before sourcing `run.R`. This replaces the GitHub fallback location only. Keep the original filenames and leave the files compressed. See the [archive list, tests and maintainer instructions](../packaging/release/README.md).
