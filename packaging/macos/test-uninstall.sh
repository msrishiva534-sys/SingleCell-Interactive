#!/bin/bash
# Only signed, disposable fixtures. The test executable never opens a window,
# starts a server, calls Trash or invokes R.
set -eu
export PATH=/usr/bin:/bin:/usr/sbin:/sbin
here=$(cd "$(dirname "$0")" && pwd -P)
root=$(mktemp -d "${TMPDIR:-/tmp}/sci-uninstall.XXXXXXXX")
root=$(cd "$root" && pwd -P)
trap 'rm -rf -- "$root"' EXIT
trap 'exit 1' HUP INT TERM
export SWIFT_MODULECACHE_PATH="${SWIFT_MODULECACHE_PATH:-$root/swift-cache}" CLANG_MODULE_CACHE_PATH="${CLANG_MODULE_CACHE_PATH:-$root/clang-cache}"
name='SingleCell Interactive.app'
folder="$root/Test Applications"
app="$folder/$name"
resources="$app/Contents/Resources"
executable=Contents/MacOS/SingleCellInteractive
mkdir -p "$app/Contents/MacOS" "$resources/project/tools" "$resources/runtime/bin" "$root/home"
cp "$here/Info.plist" "$app/Contents/Info.plist"
# The test driver is compiled into the temporary fixture only.
cp "$here/Launcher.swift" "$root/main.swift"
cat >> "$root/main.swift" <<'SWIFT'

let folder = URL(fileURLWithPath: CommandLine.arguments[1], isDirectory: true)
let test = CommandLine.arguments[2]
do {
    let target = folder.appendingPathComponent(product + ".app")
    var moves = [URL]()
    try InstalledApp.moveToTrash(target, in: [folder]) { moves.append($0) }
    guard moves.count == 1, moves[0].path == target.path, test != "reject" else { exit(3) }
    do {
        try InstalledApp.moveToTrash(folder, in: [folder]) { _ in exit(4) }
        exit(4)
    } catch {}
    if test == "storage" {
        let storage = StorageCLI()
        let groups = try storage.list()
        guard groups.map(\.id) == ["basic", "demos"], groups[0].bytes == 123456789,
              groups[0].removable == 7, groups[0].protected == 3,
              groups[1].removable == 0, groups[1].protected == 1 else { exit(5) }
        let preview = try storage.preview(["basic"])
        guard preview.summary == "Preview\nKeep 3 files.",
              try storage.remove(["basic"], token: preview.token) == "Removed 7 packages." else { exit(6) }
        do { _ = try storage.preview(["../../project"]); exit(7) } catch {}
        do { _ = try storage.remove(["basic"], token: "short"); exit(8) } catch {}
        do { _ = try storage.preview(["python"]); exit(9) } catch {}
        do { _ = try storage.preview(["references"]); exit(10) }
        catch { guard error.localizedDescription.contains("preview failed") else { exit(11) } }
        do { _ = try storage.remove(["basic"], token: String(repeating: "0", count: 64)); exit(12) }
        catch { guard error.localizedDescription.contains("changed") else { exit(13) } }
        if setenv("SCI_FIXTURE_LIST", "empty", 1) != 0 { exit(14) }
        guard try storage.list().isEmpty else { exit(14) }
        if setenv("SCI_FIXTURE_LIST", "invalid", 1) != 0 { exit(15) }
        do { _ = try storage.list(); exit(15) } catch {}
        if setenv("SCI_FIXTURE_LIST", "duplicate", 1) != 0 { exit(16) }
        do { _ = try storage.list(); exit(16) } catch {}
    }
} catch {
    if test != "reject" { fputs(error.localizedDescription + "\n", stderr); exit(1) }
}
SWIFT
swiftc -D SCI_STORAGE_TEST -target arm64-apple-macosx14.0 -framework AppKit "$root/main.swift" -o "$app/$executable"
printf 'signed fixture\n' > "$resources/project/tools/storage.R"
cat > "$resources/runtime/bin/Rscript" <<'SH'
#!/bin/sh
set -eu
[ "$PWD" = "$RHOME/../project" ] || [ "$PWD" = "$(cd "$RHOME/../project" && pwd -P)" ]
[ "$R_LIBS" = /dev/null ] && [ "$R_LIBS_SITE" = /dev/null ] && [ "$R_LIBS_USER" = /dev/null ]
[ "$1" = --vanilla ] && [ "$2" = tools/storage.R ]
token=$(printf '%064x' 1)
case "$3" in
  --list)
    case "${SCI_FIXTURE_LIST:-}" in
      empty) exit 0 ;;
      invalid) printf 'unknown\\tUnrecognized\\t20\\t1\\t0\\n'; exit 0 ;;
      duplicate) printf 'basic\\tDuplicate\\t20\\t1\\t0\\n' ;;
    esac
    printf 'basic\tBasic R packages\t123456789\t7\t3\ndemos\tDemos\t8192\t0\t1\n' ;;
  --preview)
    case "$4" in
      basic) printf '%s\nPreview\nKeep 3 files.\n' "$token" ;;
      python) printf 'bad-token\nPreview\n' ;;
      references) printf 'preview failed\n' >&2; exit 1 ;;
      *) exit 1 ;;
    esac ;;
  --remove)
    [ "$4" = basic ]
    [ "$5" = "$token" ] || { printf 'files changed\n' >&2; exit 1; }
    printf 'Removed 7 packages.\n' ;;
  *) exit 1 ;;
esac
SH
chmod 755 "$resources/runtime/bin/Rscript"
ln -s bin/Rscript "$resources/runtime/R"
(cd "$app" && find Contents -print0 > Contents/Resources/BundlePaths)
codesign --force --sign - --timestamp=none "$app"
verify() {
  HOME="$root/home" "$1/$executable" "$folder" "$2"
}
verify "$app" storage
verify "$app" accept
mkdir -p "$root/Volumes/Installer"
ditto "$app" "$root/Volumes/Installer/$name"
verify "$root/Volumes/Installer/$name" reject
mv "$app" "$folder/Renamed.app"
verify "$folder/Renamed.app" reject
ln -s "$folder/Renamed.app" "$app"
verify "$app" reject
mv "$app" "$folder/symlink"
mv "$folder/Renamed.app" "$app"
for change in modified added hidden directory link foreign; do
  mv "$app" "$root/$change"
  ditto "$root/$change" "$app"
  case "$change" in
    modified) printf 'modified' >> "$resources/project/tools/storage.R" ;;
    added) printf 'research' > "$resources/project/study.rds" ;;
    hidden) printf 'hidden' > "$resources/.DS_Store" ;;
    directory) mkdir "$resources/Empty Folder" ;;
    link) ln -s "$root/home" "$resources/shortcut" ;;
    foreign)
      plutil -replace CFBundleIdentifier -string org.example.Other "$app/Contents/Info.plist"
      codesign --force --sign - --timestamp=none "$app" ;;
  esac
  verify "$app" reject
  mv "$app" "$root/$change-app"
  mv "$root/$change" "$app"
done
verify "$app" accept
echo "PASS signed app checks and isolated storage helper"
