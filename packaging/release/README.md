# Publishing the dependency archives

Setup checks for verified local binaries, then tries the usual repositories. Keep the [v0.2.1 archives](https://github.com/msrishiva534-sys/SingleCell-Interactive/releases/tag/v0.2.1) and their hashes unchanged. The v0.3.0 Mac release adds one recovery archive for seven additional packages. Publish it alongside the DMG and checksums. Existing installations using the earlier renv profile keep that profile.

## Assets for the installer

| File | Contents | Download size |
| --- | --- | ---: |
| `R-basic-macos-arm64-r46.tar` | 94 packages required to start Shiny | 122 MB |
| `R-extra-macos-arm64-r46.tar` | 149 additional R packages for the Full and Custom options | 247 MB |
| `R-de-macos-arm64-r46.tar` | DESeq2, locfit, MAST, harmony, progress, hms and RhpcBLASctl with matching sources and licenses | 32.7 MB |
| `cpython-macos-arm64-py312.tar.gz` | Standalone CPython 3.12.16 | 23 MB |
| `Python-macos-arm64-py312.tar` | 47 pinned wheels for the managed CellTypist environment | 136 MB |

A single missing package can trigger a whole archive download. Only requested packages are installed. Setup verifies the release file against [the installed application's SHA-256 pins](../../R/setup_macos.R) and verifies the contained R packages or Python wheels against their locks. When neither route supplies trusted bytes, that installation step fails. Verify only does not fetch an archive.

The v0.3.0 supplement includes its [source manifest](r-de-sources.tsv) and [license notices](R-DE-NOTICES.txt). The original v0.2.1 release supplies [R sources and license information](R-NOTICES.txt) and [Python sources and notices](build-python.NOTICES.txt) in separate tar files. Keep both source archives with the distribution. Respect the upstream licenses, including package-specific conditions such as those for UCSC code in rtracklayer. The Python notices describe the available compiler source information.

SingleR references, CellTypist model files and example matrices still come from their own providers. They are outside these archives. A first-time Full installation needs access to those providers.

## Check the v0.3.0 supplement

Place the two unchanged R archives from v0.2.1 in `dist/`. To rebuild only the new supplement and check recovery without downloading Python or rebuilding previous releases, run the following from the project root.

```sh
Rscript --vanilla packaging/release/build-r.R dist --de-only
python3 packaging/release/verify.py dist --r-only
Rscript --vanilla packaging/release/test-recovery.R . dist --r-only
```

With the exact binaries already in `stage/binary/` and the matching sources in `stage/source/`, the offline build command is `python3 packaging/release/pack-r.py stage "$(R RHOME)/share/licenses" --de-only`. Use the Posit snapshot build of locfit. The new tar is written to `stage/`. Copy it into `dist/` for verification in place of the first command.

## Rehearse a release

Use a clean Apple silicon build environment with the R 4.6 Sonoma build, Python 3.9 or later, curl and the Mac development tools. From the project root, use an empty output directory.

```sh
mkdir dist
Rscript --vanilla packaging/release/build-r.R dist
python3 packaging/release/build-python.py dist
python3 packaging/release/verify.py dist
Rscript --vanilla tests/setup-archives.R
Rscript --vanilla tests/setup-python-archive.R
Rscript --vanilla packaging/release/test-recovery.R . dist
bash packaging/macos/build.sh dist
image="$PWD/dist/SingleCell-Interactive-macOS-arm64.dmg"
bash packaging/macos/test-dmg.sh "$image"
SCI_TEST_OUTAGE=1 SCI_RELEASE_DIR="$PWD/dist" bash packaging/macos/test-dmg.sh "$image" --full
(cd dist && shasum -a 256 *.dmg *.tar *.tar.gz > SHA256SUMS.txt && shasum -a 256 -c SHA256SUMS.txt)
```

The outage test uses an empty home and a proxy on an unused loopback port for the R repositories. It checks that those hosts cannot be reached and disables the pip index. The staged test uses local copies of the five release assets after the primary routes fail. Its allowlist permits the separate reference, model and example downloads. It verifies all 250 R package versions, six functional probes on 80 PBMCs, three public example archives and a restart with external proxies blocked. The tests leave system proxy settings unchanged.

Use the same source snapshot for all checks. When publishing a new set of dependency pins, include the DMG, its checksum, the new installer assets, corresponding sources and `SHA256SUMS.txt` on the tested release. Keep prior versions at their original URLs. For an installer-only update that reuses the same pins, publish the DMG and checksum and link back to the original dependency release. To exercise the actual public fallback, run the following with no local override after publication.

```sh
unset SCI_RELEASE_DIR
SCI_TEST_OUTAGE=1 bash packaging/macos/test-dmg.sh "$image" --full
```

For a subsequent dependency change, prepare a new release tag and a reviewed set of locks, manifests, tests and archive pins. Rebuild in a clean directory. Existing apps request a fixed release by tag, so replacing or deleting old assets can break recovery. The source builders deliberately reject bytes that differ from the pins. Preserve an independent copy of the release files if your lab needs long-term access.
