#!/bin/sh
# Build on macOS from CRAN's verified arm64 R 4.6 installer, after pkgutil --expand-full.
# Usage: bundle-r.sh /path/to/R.framework/Versions/4.6/Resources /path/to/Contents/Resources/runtime
# The app launcher must export RHOME="$resources/runtime" before running "$RHOME/bin/Rscript".
# Rscript reads RHOME before it calls bin/R. Keep both signed Mach-O executables intact.
set -eu
export PATH=/usr/bin:/bin:/usr/sbin:/sbin
die() { printf '%s\n' "$*" >&2; exit 1; }
[ "$#" = 2 ] || die "Expected the extracted R Resources directory and a new destination."
[ -n "$2" ] || die "Missing destination."
src=$(CDPATH= cd -P "$1" && pwd -P) || die "Cannot open the extracted R Resources directory."
for f in bin/R bin/Rscript bin/exec/R bin/qpdf lib/libR.dylib; do
    [ -x "$src/$f" ] || die "Missing R runtime file $f."
done
case $(plutil -extract CFBundleVersion raw "$src/Info.plist") in
    4.6.*) ;;
    *) die "This build requires R 4.6." ;;
esac
file "$src/bin/exec/R" | grep -q 'arm64' || die "Expected the Apple silicon build of R."
# Require a known wrapper format before replacing the fixed installation paths.
grep -q '^# Since this script can be called recursively' "$src/bin/R" || die "Unexpected R launcher."
[ ! -e "$2" ] && [ ! -L "$2" ] || die "Destination already exists."
parent=$(dirname "$2")
mkdir -p "$parent"
parent=$(CDPATH= cd -P "$parent" && pwd -P)
case "$parent/" in "$src/"*) die "Choose a destination outside the R source." ;; esac
# Copy to a sibling so a failed conversion cannot leave a partially installed runtime.
stage=$(mktemp -d "$parent/.bundle-r.XXXXXXXX")
trap 'rm -rf -- "$stage"' EXIT
trap 'exit 1' HUP INT TERM
out="$stage/runtime"
ditto "$src" "$out"
# Keep the stock argument parser. Resolve bin/R and R -> bin/R from the moved bundle.
cat > "$out/bin/R" <<'R_SHELL'
#!/bin/sh
# Relocated for SingleCell Interactive. This wrapper accompanies the unmodified CRAN executable.
here=$(CDPATH= cd -P "$(dirname "$0")" && pwd -P) || exit 1
if [ -L "$0" ] && [ "$(readlink "$0")" = bin/R ]; then
    R_HOME_DIR=$here
else
    R_HOME_DIR=$(CDPATH= cd -P "$here/.." && pwd -P) || exit 1
fi
export R_HOME="$R_HOME_DIR" RHOME="$R_HOME_DIR"
export R_SHARE_DIR="$R_HOME/share" R_INCLUDE_DIR="$R_HOME/include" R_DOC_DIR="$R_HOME/doc"
export R_QPDF="$R_HOME/bin/qpdf"
R_SHELL
sed -n '/^# Since this script can be called recursively/,$p' "$src/bin/R" >> "$out/bin/R"
chmod 755 "$out/bin/R"
# macOS can clear DYLD variables on entry to /bin/sh. bin/R sources this file immediately
# before exec, so R and every worker find the bundled BLAS, LAPACK, Fortran and OpenMP.
cat > "$out/etc/ldpaths" <<'R_PATHS'
export R_LD_LIBRARY_PATH="$R_HOME/lib"
export DYLD_LIBRARY_PATH="$R_HOME/lib"
export DYLD_FALLBACK_LIBRARY_PATH="$R_HOME/lib"
R_PATHS
# Remove system-framework paths from the copied runtime configuration.
sed -i '' 's|^R_QPDF=.*|R_QPDF=${R_QPDF-${R_HOME}/bin/qpdf}|' "$out/etc/Renviron"
sed -i '' 's|^LIBR = .*|LIBR = -L"$(R_HOME)/lib" -lR|' "$out/etc/Makeconf"
sed -i '' -e 's|^rhome=.*|rhome=${pcfiledir}/../..|' \
    -e 's|^rincludedir=.*|rincludedir=${rhome}/include|' "$out/lib/pkgconfig/libR.pc"
# Leave per-user font caches enabled. The application bundle may be read-only.
sed -i '' '/<cachedir>\/Library\/Frameworks\/R.framework/d' "$out/fontconfig/fonts/fonts.conf"
for link in "$out"/fontconfig/fonts/conf.d/*.conf; do
    [ -L "$link" ] || continue
    rel="../../fontconfig/conf.avail/$(basename "$link")"
    [ -f "$(dirname "$link")/$rel" ] || die "Missing font configuration for $link."
    ln -sfn "$rel" "$link"
done
# Verify executable bytes and wrapper syntax without invoking the host's R installation.
cmp "$src/bin/Rscript" "$out/bin/Rscript"
cmp "$src/bin/exec/R" "$out/bin/exec/R"
/bin/sh -n "$out/bin/R"
[ "$("$out/bin/R" RHOME)" = "$out" ] || die "R home did not relocate."
[ ! -e "$2" ] && [ ! -L "$2" ] || die "Destination appeared during build."
mv "$out" "$2"
