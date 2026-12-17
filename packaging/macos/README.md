# Building and checking the Apple silicon disk image

For end users, see [Install the Mac app](../../README.md#install-the-mac-app). These instructions are for maintainers building the desktop download. The web interface and analysis code remain the same in the source and disk-image installations.

## Build

Use an Apple silicon build Mac with macOS 14 or newer, the Apple command-line tools, and internet access. From a clean checkout, run the following commands. Keep the output outside the repository.

```sh
bash packaging/macos/build.sh ../SingleCell-build
cd ../SingleCell-build
shasum -a 256 -c SingleCell-Interactive-macOS-arm64.dmg.sha256
```

The builder checks the SHA-256 of the [official CRAN installer](https://cran.r-project.org/bin/macosx/sonoma-arm64/base/R-4.6.1-arm64.pkg) and [R source](https://cran.r-project.org/src/base/R-4/R-4.6.1.tar.gz). It checks the installer signature and uses `pkgutil --expand-full` to extract the runtime without installing it on the build machine. To reuse those exact inputs set `SCI_R_PKG` and `SCI_R_SOURCE` to their absolute paths. The same checks apply.

The original R executables and their signatures remain intact. [bundle-r.sh](bundle-r.sh) changes the location settings in the copied wrapper, library search paths and font configuration so the app can move. The app includes R's COPYING file, the matching source archive and the relocation script in `Contents/Resources/R-source`. The launcher reuses verified local binaries and fetches missing Basic packages. Setup prepares any selected extras. Use a clean checkout because files under `R/`, `www/` and `data/` go into the product. Keep any research data outside those folders.

The native launcher chooses a local port, waits for the Shiny page, opens it in the default browser and stops the local process group on quit. In the desktop build the launcher sets the R library path independently of an existing RStudio session. The app and source checkout can reuse the same private package library on disk.

## Storage management checks

The launcher verifies a signed inventory, including hidden entries and empty directories, before running the bundled storage helper or moving the installed app to Trash. The helper is independent of Shiny and reads only a fixed catalog in the standard runtime. It records ownership on new installation, previews eligible items and requires the same selection and files at confirmation. See [storage and uninstall instructions](../../README.md#review-storage-and-uninstall-on-a-mac).

Run `bash packaging/macos/test-uninstall.sh` for signed fixtures, changed bundles, unexpected paths and the simulated Trash callback. The disk image checks below also exercise the real launcher inventory and remove packages only from their temporary home, with planted user files that must survive. A manual release check should confirm the menu, Cancel buttons, warning about closing browser sessions and Finder Trash behavior on a disposable test Mac.

## Release checks

From the checkout, run the following in separate test sessions. The Basic check downloads the core packages. Full also installs optional tools, tests six methods on bundled cells and verifies all three public archives. Allow several GB of temporary space. Both checks copy the app from the disk image to a folder with spaces and use isolated homes. Cleanup runs on exit.

```sh
bash packaging/macos/test-dmg.sh ../SingleCell-build/SingleCell-Interactive-macOS-arm64.dmg
bash packaging/macos/test-dmg.sh ../SingleCell-build/SingleCell-Interactive-macOS-arm64.dmg --full
```

The test disables local R package discovery by default so packages on the builder cannot mask a failed download. Set `SCI_TEST_REUSE=1` to exercise discovery of the system framework in the temporary home. For development, `SCI_REUSE_R_PACKAGES=0` disables discovery when launching from source. Neither setting removes an existing private installation.

Run `Rscript --vanilla tests/setup-reuse.R` for offline checks of mixed installations, integrity, isolation and recovery. The app compares staged packages with `tools/macos-arm64-r46-reuse.tsv`. To regenerate it from the two verified R release archives and the alternate CRAN binaries in the input folder's `mirror/` directory, run `python3 packaging/release/build-reuse.py INPUT NEW-MANIFEST.tsv` from the project root. Each entry binds a package, version and pinned archive SHA-256 to the installed files. The generator checks both sets of builds and omits the source-only celldex package. Users do not need these build inputs.

The native tests run headlessly and leave the user's browser alone. Blocking the HTTP and HTTPS proxies during verification checks for attempted downloads through those proxies. It does not disable all possible network traffic. On a separate Mac, also test a Finder download, dragging to Applications, first launch, opening a second browser tab, reopening after closing the tab and quitting. Test each supported version of macOS before widening the compatibility claim.

Use **GitHub Releases** for the DMG and matching checksum. Publish the source, tests and builder in Git. The outer signature is ad hoc. Local signature verification checks the bundle's integrity. Developer ID signing and Apple notarization are separate steps for wider distribution. See [Apple’s guidance](https://support.apple.com/en-us/102445).

The [dependency archive guide](../release/README.md) covers the matching source files, archive pins and the fresh-install test with package repositories blocked.
