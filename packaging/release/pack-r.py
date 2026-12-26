"""Build reproducible release tarballs from the exact locked R package files."""
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import pathlib
import subprocess
import sys
import tarfile

Path = pathlib.Path


def digest(path):
    # Read in chunks so the full release archive never needs to fit in RAM.
    sha = hashlib.sha256()
    with path.open('rb') as stream:
        for part in iter(lambda: stream.read(1024 * 1024), b''):
            sha.update(part)
    return sha.hexdigest()


def pack(files, destination):
    # Reject duplicate names or symlinks. Only intended, regular files belong here.
    if len(set(file.name for file in files)) != len(files):
        raise ValueError('Duplicate archive filenames')
    with tarfile.open(destination, 'x:', format=tarfile.USTAR_FORMAT) as archive:
        for file in sorted(files, key=lambda x: x.name):
            if not file.is_file() or file.is_symlink():
                raise ValueError(f'Expected a regular file: {file.name}')
            # New headers omit developer paths, local account IDs and timestamps.
            info = tarfile.TarInfo(file.name)
            info.size = file.stat().st_size
            info.mode = 0o644
            with file.open('rb') as stream:
                archive.addfile(info, stream)
    print(f'{digest(destination)}  {destination.name}  {len(files)} files  {destination.stat().st_size} bytes')


def source_file(row, folder):
    # A source is never installed or executed by the packer. Verify the full file.
    path = folder / row['archive']
    if not path.exists():
        subprocess.run(['curl', '-q', '--proto', '=https', '--proto-redir', '=https',
                        '--retry', '3', '--max-time', '240', '-fsSL', '-o', path,
                        row['url']], check=True)
    if digest(path) != row['sha256']:
        raise ValueError(f'Source digest mismatch: {path.name}')
    return path


def build(cache, licenses, de_only=False):
    # R computes the transitive Basic set directly from the application's package plan.
    core = set() if de_only else set((cache / 'basic.txt').read_text().splitlines())
    groups = {'basic': [], 'extra': [], 'de': []}
    de_names = {'DESeq2', 'locfit', 'MAST', 'progress', 'hms', 'harmony', 'RhpcBLASctl'}
    expected_sources = {'original': set(), 'de': set()}
    with Path('tools/macos-arm64-r46.tsv').open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            # Preserve the existing release and its source manifest byte for byte.
            de = row['package'] in de_names
            if de_only and not de:
                continue
            key = 'de' if de else 'original'
            expected_sources[key].add(row['package'] + '_' + row['version'] + '.tar.gz')
            suffix = '.tar.gz' if row['source'] == 'data' else '.tgz'
            file = cache / 'binary' / (row['package'] + '_' + row['version'] + suffix)
            # Prefer the dated CRAN snapshot for byte-for-byte repeatability.
            expected = row['snapshot'] if row['source'] == 'cran' else row['sha256']
            if digest(file) != expected:
                raise ValueError(f'Package differs from release input: {file.name}')
            group = 'de' if de else ('basic' if row['package'] in core else 'extra')
            groups[group].append(file)
    if len(groups['de']) != 7 or (not de_only and [len(groups[g]) for g in ('basic', 'extra')] != [94, 149]):
        raise ValueError('Recheck the package sets before changing the release lock')
    # Keep the new binaries, matching sources and license texts together in one small tar.
    release = Path('packaging/release')
    extras = source_pack(cache, release / 'r-de-sources.tsv', expected_sources['de'])
    extras += [release / 'R-DE-NOTICES.txt', licenses / 'GPL-2', licenses / 'GPL-3', licenses / 'LGPL-3', licenses / 'AGPL-3', licenses / 'MIT']
    pack(groups.pop('de') + extras, cache / 'R-de-macos-arm64-r46.tar')
    if de_only:
        return
    sources = source_pack(cache, release / 'r-sources.tsv', expected_sources['original'])
    texts = ['AGPL-3', 'Apache-2.0', 'Artistic-2.0', 'BSD_2_clause', 'BSD_3_clause',
             'GPL-2', 'GPL-3', 'LGPL-2', 'LGPL-2.1', 'LGPL-3', 'MIT']
    pack(sources + [release / 'R-NOTICES.txt'] + [licenses / x for x in texts],
         cache / 'R-sources-macos-arm64-r46.tar')
    for name, files in groups.items():
        pack(files, cache / f'R-{name}-macos-arm64-r46.tar')


def source_pack(cache, manifest, expected_sources):
    with manifest.open() as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    if len(rows) != len(expected_sources) or {row['archive'] for row in rows} != expected_sources:
        raise ValueError('Every package must have exactly one matching source')
    folder = cache / 'source'
    folder.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=6) as pool:
        sources = list(pool.map(lambda row: source_file(row, folder), rows))
    return sources + [manifest]


if __name__ == '__main__':
    if len(sys.argv) != 3 and not (len(sys.argv) == 4 and sys.argv[3] == '--de-only'):
        raise SystemExit('Usage: pack-r.py <staging> <licenses> [--de-only]')
    build(Path(sys.argv[1]), Path(sys.argv[2]), len(sys.argv) == 4)
