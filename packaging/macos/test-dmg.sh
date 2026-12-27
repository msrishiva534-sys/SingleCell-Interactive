#!/bin/bash
# First launch from a verified disk image without shell-installed tools or an existing R library.
# Pass --full for the larger end-to-end worker test. All working files belong to this test.
set -eu
export PATH=/usr/bin:/bin:/usr/sbin:/sbin
if [ "$#" -lt 1 ] || [ "$#" -gt 2 ] || [ "${2:---full}" != --full ]; then
  echo "Usage: bash test-dmg.sh path/to/SingleCell-Interactive-macOS-arm64.dmg [--full]" >&2
  exit 2
fi
here=$(cd "$(dirname "$0")" && pwd -P)
image=$(cd "$(dirname "$1")" && pwd -P)/$(basename "$1")
name=$(basename "$image")
expected=$(awk 'NR==1 {print $1}' "$image.sha256")
[ "$(shasum -a 256 "$image" | cut -d ' ' -f 1)" = "$expected" ]
hdiutil verify -quiet "$image"
root=$(mktemp -d "${TMPDIR:-/tmp}/singlecell-dmg.XXXXXXXX")
root=$(cd "$root" && pwd -P)
mount="$root/volume"
mounted=no
cleanup() {
  if [ "$mounted" = yes ]; then
    hdiutil detach "$mount" || { echo "Eject $mount before deleting $root." >&2; return 1; }
  fi
  rm -rf -- "$root"
}
trap cleanup EXIT
trap 'exit 1' HUP INT TERM
mkdir "$mount" "$root/Fresh Applications" "$root/home" "$root/tmp"
hdiutil attach -readonly -nobrowse -noautoopen -mountpoint "$mount" "$image"
mounted=yes
[ "$(readlink "$mount/Applications")" = /Applications ]
app="$root/Fresh Applications/SingleCell Interactive.app"
ditto "$mount/SingleCell Interactive.app" "$app"
hdiutil detach "$mount"
mounted=no
codesign --verify --deep --strict "$app"
# Keep the native launcher, controller and every worker on a new, empty home.
env=(/usr/bin/env -i "HOME=$root/home" "R_USER=$root/home" "TMPDIR=$root/tmp"
  "USER=$(id -un)" "LOGNAME=$(id -un)" "LANG=en_US.UTF-8" "LC_ALL=en_US.UTF-8"
  "XDG_CACHE_HOME=$root/home/.cache" "PIP_NO_CACHE_DIR=1" "PIP_CONFIG_FILE=/dev/null"
  "MPLCONFIGDIR=$root/home/mpl" "NUMBA_CACHE_DIR=$root/home/numba"
  # Ignore the build Mac's framework by default so a clean install cannot borrow its packages.
  "SCI_REUSE_R_PACKAGES=${SCI_TEST_REUSE:-0}" "NO_PROXY=127.0.0.1,localhost" "PATH=$PATH")
# The dead proxy applies only to this isolated test home. Permit model, reference and
# demonstration hosts independently of the R repositories. PyPI stays blocked as well.
if [ "${SCI_TEST_OUTAGE:-0}" = 1 ]; then
  allow=127.0.0.1,localhost,artifactdb.com,artifactdb.github.io,amazonaws.com,celltypist.cog.sanger.ac.uk,cf.10xgenomics.com,ftp.ncbi.nlm.nih.gov
  if [ -n "${SCI_RELEASE_DIR:-}" ]; then
    # Before publication, provide the exact release files without contacting GitHub.
    env+=("SCI_RELEASE_DIR=$(cd "$SCI_RELEASE_DIR" && pwd -P)")
  else
    # Once published, exercise the same release URLs that a researcher would use.
    allow="$allow,github.com,githubusercontent.com"
  fi
  env+=("https_proxy=http://127.0.0.1:1" "http_proxy=http://127.0.0.1:1"
        "NO_PROXY=$allow" "no_proxy=$allow" "PIP_NO_INDEX=1")
  # Confirm each package server is unreachable through the test environment.
  for host in cloud.r-project.org packagemanager.posit.co bioconductor.org cdn.r-universe.dev bioc-release.r-universe.dev; do
    if "${env[@]}" curl -q -s -I --max-time 8 "https://$host/" >/dev/null; then
      echo "Outage simulation failed for $host" >&2
      exit 1
    fi
  done
  echo "PASS blocked Posit, CRAN, Bioconductor and both R-universe routes"
fi
# Wait for real Shiny HTML and terminate the entire local server group when ready.
"${env[@]}" SCI_LAUNCHER_TEST=1 "$app/Contents/MacOS/SingleCellInteractive"
resources="$app/Contents/Resources"
cd "$resources/project"
"${env[@]}" RHOME="$resources/runtime" R_LIBS_USER=/dev/null R_LIBS_SITE=/dev/null \
  "$resources/runtime/bin/Rscript" --vanilla "$here/check-installed.R" "${2:---basic}"
# Reopen the same profile with downloads blocked. The bundle must remain unmodified.
blocked=http://127.0.0.1:1
"${env[@]}" http_proxy="$blocked" https_proxy="$blocked" NO_PROXY=127.0.0.1,localhost no_proxy=127.0.0.1,localhost SCI_RELEASE_DIR="" SCI_LAUNCHER_TEST=1 "$app/Contents/MacOS/SingleCellInteractive"
codesign --verify --deep --strict "$app"
echo "PASS $name fresh installation and offline restart"
# Only the disposable home created above can be a test removal target.
case "$root" in */singlecell-dmg.????????) ;; *) exit 1 ;; esac
private="$root/home/Library/Application Support/SingleCellInteractive/runtime-r4.6-arm64"
[ -d "$private/macos-arm64-r46" ] && [ "$(cd "$private" && pwd -P)" = "$private" ] || exit 1
mkdir -p "$private/data" "$private/user-rlib/shiny"
echo "study" > "$private/data/experiment.rds"
echo "original" > "$private/user-rlib/shiny/DESCRIPTION"
# Read through the actual signed launcher. No browser or simulated Trash is required.
list=$("${env[@]}" SCI_LAUNCHER_TEST=1 SCI_STORAGE_CHECK=1 "$app/Contents/MacOS/SingleCellInteractive")
echo "$list"
# 94 packages plus the Setup completion record. No unrecognized resources are counted.
grep -qx 'basic 95 0' <<<"$list"
groups=basic
if [ "${2:---basic}" = --full ]; then
  # Full verifies 250 pinned packages, of which 94 are basic.
  grep -qx 'extra 156 0' <<<"$list"
  grep -qx 'models 2 0' <<<"$list"
  grep -qx 'python 2 0' <<<"$list"
  grep -qx 'demos 3 0' <<<"$list"
  grep -Eq '^references 4 [01]$' <<<"$list"  # The third-party gypsum cache stays protected.
  groups=basic,extra,models,python,references,demos
fi
storage() {
  "${env[@]}" RHOME="$resources/runtime" R_LIBS_USER=/dev/null R_LIBS_SITE=/dev/null \
    http_proxy="$blocked" https_proxy="$blocked" "$resources/runtime/bin/Rscript" --vanilla tools/storage.R "$@"
}
preview=$(storage --preview "$groups")
echo "$preview"
token=$(head -1 <<<"$preview")
storage --remove "$groups" "$token"
remaining=$(storage --list)
if [ -n "$remaining" ]; then
  [ "$(echo "$remaining" | wc -l)" -eq 1 ]
  echo "$remaining" | awk -F '\t' '$1 != "references" || $4 != 0 || $5 != 1 {exit 1}'
fi
[ -z "$(ls -A "$private/macos-arm64-r46")" ]
[ ! -e "$private/setup-v1.txt" ] && [ ! -e "$private/setup.lock" ] || exit 1
[ "$(cat "$private/data/experiment.rds")" = study ]
[ "$(cat "$private/user-rlib/shiny/DESCRIPTION")" = original ]
echo "PASS removal in disposable home preserved adjacent data and existing user packages"
