"""Build the immutable macOS arm64 runtime, wheel bundle and source companion.
Run python3 packaging/release/build-python.py DIR from the project root.
Requires Python 3.9+ and curl. Never imports or executes downloaded packages.
"""
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import runpy
import sys
import tempfile

# Use exactly the R builder's chunked checksums, HTTPS fetch and stable tar headers.
shared = runpy.run_path("packaging/release/pack-r.py")
fetch, pack, digest = (shared[key] for key in ("source_file", "pack", "digest"))
RUNTIME = "cpython-macos-arm64-py312.tar.gz"
WHEELS = "Python-macos-arm64-py312.tar"
SOURCES = "Python-sources-py312.tar"


def build(dest, stage):
    """Require matching wheel and source entries for every package in the pip lock."""
    files = (RUNTIME, WHEELS, SOURCES)
    if any((dest / asset).exists() for asset in files):
        raise FileExistsError("Move the existing Python release assets before rebuilding.")
    manifest = Path("packaging/release/build-python.tsv")
    with manifest.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    for row in rows:
        if (not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.+-]+", row["archive"]) or
                row["kind"] not in ("wheel", "source", "extra")):
            raise ValueError("Invalid Python manifest entry")
    wheels = [row for row in rows if row["kind"] == "wheel"]
    src = [row for row in rows if row["kind"] == "source"]
    # Compare in lock order. A missing, duplicate or changed wheel fails the build.
    pin = lambda row: row["name"] + "==" + row["version"]
    lock = Path("tools/requirements-macos-arm64-py312.txt").read_text().splitlines()
    if (len(wheels) != 47 or len(set(row["archive"] for row in rows)) != len(rows) or
            [pin(row) for row in wheels] != [pin(row) for row in src] or
            [pin(row) + " --hash=sha256:" + row["sha256"] for row in wheels] != lock):
        raise ValueError("Python sources and wheel pins must match the complete lock")
    # Read the immutable runtime location and digest directly from Setup.
    code = Path("R/setup_python.R").read_text()
    url, = re.findall(r'url <- "(https://github.com/astral-sh/[^"]+)"', code)
    sha, = re.findall(r'sha <- "([a-f0-9]{64})"', code)
    fetch(dict(archive=RUNTIME, sha256=sha, url=url), stage)
    # Bound parallel transfers and use a private directory on the output volume.
    with ThreadPoolExecutor(max_workers=6) as pool:
        list(pool.map(lambda row: fetch(row, stage), rows))
    pack([stage / row["archive"] for row in wheels], stage / WHEELS)
    notices = [manifest, manifest.with_name("build-python.NOTICES.txt")]
    pack([stage / row["archive"] for row in rows if row["kind"] != "wheel"] + notices, stage / SOURCES)
    # Do not publish bytes that would fail the installer's independent release pins.
    pins = dict(re.findall(r'"([^"]+)" = "([0-9a-f]{64})"', Path("R/setup_macos.R").read_text()))
    if any(digest(stage / name) != pins[name] for name in (RUNTIME, WHEELS)):
        raise ValueError("Rebuilt Python files differ from the pinned installer assets")
    for asset in files:
        (stage / asset).rename(dest / asset)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Pass one release output directory.")
    output = Path(sys.argv[1])
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output) as tmp:
        build(output, Path(tmp))
