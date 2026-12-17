#!/bin/bash
# Build from the unpacked source tree with the Apple command-line tools.
# Use the optional SCI_R_PKG and SCI_R_SOURCE paths for already downloaded inputs.
set -eu
export PATH=/usr/bin:/bin:/usr/sbin:/sbin
here=$(cd "$(dirname "$0")" && pwd -P)
src=$(cd "$here/../.." && pwd -P)
out=${1:-"$src/../SingleCell-build"}
mkdir -p "$out"
out=$(cd "$out" && pwd -P)
image=SingleCell-Interactive-macOS-arm64.dmg
if [ -e "$out/$image" ] || [ -e "$out/$image.sha256" ]; then
  echo "Choose an empty output directory to keep the existing disk image." >&2
  exit 1
fi
# Limit cleanup to this unique temporary build directory.
temp=$(mktemp -d "${TMPDIR:-/tmp}/sci-build.XXXXXXXX")
trap 'rm -rf -- "$temp"' EXIT
trap 'exit 1' HUP INT TERM
export SWIFT_MODULECACHE_PATH="$temp/swift-cache" CLANG_MODULE_CACHE_PATH="$temp/clang-cache"
# Pin the exact CRAN installer and corresponding source, including recommended packages.
pkg=${SCI_R_PKG:-"$temp/R.pkg"}
sourcefile=${SCI_R_SOURCE:-"$temp/R-4.6.1.tar.gz"}
if [ -z "${SCI_R_PKG:-}" ]; then
  curl -fsSL --proto '=https' --max-time 300 --retry 2 -o "$pkg" https://cran.r-project.org/bin/macosx/sonoma-arm64/base/R-4.6.1-arm64.pkg
fi
if [ -z "${SCI_R_SOURCE:-}" ]; then
  curl -fsSL --proto '=https' --max-time 300 --retry 2 -o "$sourcefile" https://cran.r-project.org/src/base/R-4/R-4.6.1.tar.gz
fi
printf '%s  %s\n' 67f6eea4ced4ce48f0a0d4fa3a1cac43d1859a05a88993ee3dff7c52e7edbc4b "$pkg" \
   4da6e61d2c0aac5f14a2e7e432cb5fcc269efe83da4293050ba7f03dff4e2cf4 "$sourcefile" | shasum -a 256 -c -
pkgutil --check-signature "$pkg"
# Only unpack R. Nothing is installed in /Library, /usr/local or a user's R library.
pkgutil --expand-full "$pkg" "$temp/expanded"
volume="$temp/volume"
app="$volume/SingleCell Interactive.app"
resources="$app/Contents/Resources"
project="$resources/project"
mkdir -p "$app/Contents/MacOS" "$project/tools"
sh "$here/bundle-r.sh" "$temp/expanded/R-fw.pkg/Payload/R.framework/Versions/4.6/Resources" "$resources/runtime"
# Include the exact corresponding R source and relocation script with its license.
mkdir "$resources/R-source"
cp "$sourcefile" "$resources/R-source/R-4.6.1.tar.gz"
cp "$here/bundle-r.sh" "$resources/runtime/COPYING" "$resources/R-source/"
# Include application resources by name. No cache, user matrices or developer settings.
cp "$src/run.R" "$src/app.R" "$src/renv.lock" "$project/"
rsync -a --exclude=.DS_Store "$src/R" "$src/data" "$src/www" "$project/"
cp "$src/tools/"{storage.R,restore_versions.R,celltypist_run.py,phase_worker.R,macos-arm64-r46.tsv,macos-arm64-r46-reuse.tsv,requirements-macos-arm64-py39.txt,requirements-macos-arm64-py312.txt} "$project/tools/"
cp "$here/launch" "$resources/launch"
chmod 755 "$resources/launch"
cp "$here/Info.plist" "$app/Contents/Info.plist"
plutil -lint "$app/Contents/Info.plist"
swiftc -O -target arm64-apple-macosx14.0 -framework AppKit "$here/Launcher.swift" -o "$app/Contents/MacOS/SingleCellInteractive"
swift "$here/Icon.swift" "$temp/AppIcon.iconset"
iconutil -c icns "$temp/AppIcon.iconset" -o "$resources/AppIcon.icns"
# Seal a full inventory too. The signature alone can omit hidden or empty entries.
(cd "$app" && find Contents -print0 > Contents/Resources/BundlePaths)
# Preserve CRAN's Mach-O signatures and seal the outer prototype locally.
codesign --force --sign - --timestamp=none "$app"
codesign --verify --deep --strict --verbose=2 "$app"
ln -s /Applications "$volume/Applications"
cp "$here/Install.txt" "$volume/Install.txt"
hdiutil create -quiet -volname "SingleCell Interactive" -srcfolder "$volume" -fs HFS+ -format UDZO "$temp/$image"
hdiutil verify "$temp/$image"
mv "$temp/$image" "$out/$image"
cd "$out"
shasum -a 256 "$image" > "$image.sha256"
cat "$image.sha256"
