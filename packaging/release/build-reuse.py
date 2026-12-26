"""Generate the Mac binary package fingerprints from pinned release inputs.

Run from the project root with Python 3.9 or later, using a new output path:
    python3 packaging/release/build-reuse.py <folder> <output-file>

Place the Basic, Extra and DE release tar files in <folder>. Put the alternate
CRAN binaries, named <package>_<version>.tgz, in <folder>/mirror/. No network
access, R installation or package execution is needed.
"""
import csv
import hashlib
import io
from pathlib import Path
import re
import sys
import tarfile


def tree_digest(package, binary):
    """Hash the installed file names and contents, ignoring modes and dates."""
    seen = set()
    files = {}
    with tarfile.open(fileobj=io.BytesIO(binary), mode="r:gz",
                      encoding="utf-8", errors="strict") as archive:
        for entry in archive:
            # Check the original components before any path normalization.
            # A newline would make two different file lists ambiguous.
            path = entry.name
            parts = path.split("/")
            if (parts[0] != package or any(p in ("", ".", "..") for p in parts)
                    or "\r" in path or "\n" in path or path in seen):
                raise ValueError(f"Invalid or repeated path in {package}: {path!r}")
            seen.add(path)
            if entry.isdir():
                continue
            if len(parts) < 2 or entry.type not in (tarfile.REGTYPE, tarfile.AREGTYPE):
                raise ValueError(f"Expected a regular file under {package}/: {path!r}")
            relative = "/".join(parts[1:]).encode("utf-8")
            digest = hashlib.sha256()
            with archive.extractfile(entry) as stream:
                for block in iter(lambda: stream.read(1024 * 1024), b""):
                    digest.update(block)
            files[relative] = digest.hexdigest().encode("ascii")
    if not files:
        raise ValueError(f"No files under {package}/")
    for path in seen:
        parts = path.split("/")[1:]
        if any("/".join(parts[:i]).encode("utf-8") in files for i in range(1, len(parts))):
            raise ValueError(f"File used as a directory: {path!r}")

    # Match the installer exactly: UTF-8 byte order, two spaces, a literal LF.
    tree = hashlib.sha256()
    for path in sorted(files):
        tree.update(files[path] + b"  " + path + b"\n")
    return tree.hexdigest()


def fingerprint(row, binary, pin):
    # Authenticate the archive itself before reading any inner tar entries.
    digest = hashlib.sha256(binary).hexdigest()
    if digest != pin:
        raise ValueError(f"Archive SHA-256 mismatch for {row['package']} {row['version']}")
    return row["package"], row["version"], digest, tree_digest(row["package"], binary)


def build(folder, output):
    with Path("tools/macos-arm64-r46.tsv").open(encoding="utf-8", newline="") as lock:
        rows = list(csv.DictReader(lock, delimiter="\t"))
    if not rows or len({row["package"] for row in rows}) != len(rows):
        raise ValueError("Empty package lock or repeated package")
    for row in rows:
        if (not re.fullmatch(r"[A-Za-z][A-Za-z0-9.]*", row["package"])
                or not re.fullmatch(r"[0-9][0-9.-]*", row["version"])
                or row["source"] not in ("cran", "bioc", "univ", "data")):
            raise ValueError("Invalid package lock entry")
    # celldex is installed from source. Its installed tree depends on the build.
    sources = {f"{r['package']}_{r['version']}.tar.gz" for r in rows if r["source"] == "data"}
    packages = {f"{r['package']}_{r['version']}.tgz": r for r in rows if r["source"] != "data"}
    builds = {}
    with Path("packaging/release/r-de-sources.tsv").open() as manifest:
        notices = {row["archive"] for row in csv.DictReader(manifest, delimiter="\t")}
    notices.update({"r-de-sources.tsv", "R-DE-NOTICES.txt", "GPL-2", "GPL-3", "LGPL-3"})
    for group in ("basic", "extra", "de"):
        with tarfile.open(folder / f"R-{group}-macos-arm64-r46.tar", "r:") as release:
            for entry in release:
                name = entry.name
                if (name in sources or (group == "de" and name in notices)) and entry.isfile():
                    continue
                if name not in packages or name in builds or not entry.isfile():
                    raise ValueError(f"Unexpected release member: {name!r}")
                row = packages[name]
                pin = row["snapshot"] if row["source"] == "cran" else row["sha256"]
                with release.extractfile(entry) as stream:
                    builds[name] = fingerprint(row, stream.read(), pin)

    # Preserve lock order. Each CRAN version has a snapshot and a mirror build.
    records = []
    for name, row in packages.items():
        if name not in builds:
            raise ValueError(f"Missing release binary: {name}")
        records.append(builds[name])
        if row["source"] == "cran":
            binary = (folder / "mirror" / name).read_bytes()
            records.append(fingerprint(row, binary, row["sha256"]))

    # Leave any previous manifest untouched if an input is incomplete or stale.
    with output.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("package", "version", "archive", "tree"))
        writer.writerows(records)
    print(f"{output}: {len(records)} verified builds for {len(packages)} packages")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("Usage: python3 packaging/release/build-reuse.py <folder> <output-file>")
    build(Path(sys.argv[1]), Path(sys.argv[2]))
