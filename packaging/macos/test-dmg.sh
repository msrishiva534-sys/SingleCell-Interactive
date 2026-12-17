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
  "NO_PROXY=127.0.0.1,localhost" "PATH=$PATH")
# Wait for real Shiny HTML and terminate the entire local server group when ready.
"${env[@]}" SCI_LAUNCHER_TEST=1 "$app/Contents/MacOS/SingleCellInteractive"
resources="$app/Contents/Resources"
cd "$resources/project"
"${env[@]}" RHOME="$resources/runtime" R_LIBS_USER=/dev/null R_LIBS_SITE=/dev/null \
  "$resources/runtime/bin/Rscript" --vanilla "$here/check-installed.R" "${2:---basic}"
# Reopen the same profile with downloads blocked. The bundle must remain unmodified.
blocked=http://127.0.0.1:1
"${env[@]}" http_proxy="$blocked" https_proxy="$blocked" SCI_LAUNCHER_TEST=1 "$app/Contents/MacOS/SingleCellInteractive"
codesign --verify --deep --strict "$app"
echo "PASS $name fresh installation and offline restart"
