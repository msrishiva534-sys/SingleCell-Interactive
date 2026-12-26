"""Check pinned artifacts and embedded package versions without executing third-party code."""
import csv
import hashlib
import io
from email.parser import BytesParser
from pathlib import Path
import re
import sys
import tarfile
import zipfile


def require(condition, item):
    # Keep the safety checks enabled even when Python is invoked with -O.
    if not condition:
        raise ValueError(f"Failed artifact verification: {item}")


def contents(path, expected_count):
    # Check the complete table of contents before reading individual files in memory.
    with tarfile.open(path, 'r:') as archive:
        members = archive.getmembers()
        require(len(members) == len(set(m.name for m in members)) == expected_count, path)
        for item in members:
            require(item.isfile() and Path(item.name).name == item.name and
                    item.name not in ('', '.', '..') and not item.uname and not item.gname, item.name)
            yield item.name, archive.extractfile(item).read()


def verify_r(folder):
    # Every package must occur exactly once across Basic and the additional tools.
    with open('tools/macos-arm64-r46.tsv') as records:
        expected = {}
        for row in csv.DictReader(records, delimiter='\t'):
            suffix = '.tar.gz' if row['source'] == 'data' else '.tgz'
            expected[row['package'] + '_' + row['version'] + suffix] = row
    require(len(expected) == 250, 'R lock')
    # Each supplemental package ships with its corresponding source.
    manifest = Path('packaging/release/r-de-sources.tsv')
    with manifest.open() as records:
        extras = {row['archive']: row['sha256'] for row in csv.DictReader(records, delimiter='\t')}
    for notice in (manifest, manifest.with_name('R-DE-NOTICES.txt')):
        extras[notice.name] = hashlib.sha256(notice.read_bytes()).hexdigest()
    extras.update(dict.fromkeys(('GPL-2', 'GPL-3', 'LGPL-3', 'AGPL-3', 'MIT')))
    for group, count in [('basic', 94), ('extra', 149), ('de', 7)]:
        path = folder / f'R-{group}-macos-arm64-r46.tar'
        for name, raw in contents(path, count + (len(extras) if group == 'de' else 0)):
            if group == 'de' and name in extras:
                digest = extras.pop(name)
                require(bool(raw) and (digest is None or hashlib.sha256(raw).hexdigest() == digest), name)
                continue
            row = expected.pop(name)
            digest = row['snapshot'] if row['source'] == 'cran' else row['sha256']
            require(hashlib.sha256(raw).hexdigest() == digest, name)
            # Read the actual DESCRIPTION, rather than inferring the version from a filename.
            with tarfile.open(fileobj=io.BytesIO(raw), mode='r:gz') as package:
                desc = package.extractfile(row['package'] + '/DESCRIPTION').read().decode('utf-8', 'replace')
                for field in ('Package', 'Version'):
                    value = re.search(r'^' + field + r':\s+(\S+)', desc, flags=re.M)
                    require(value and value.group(1) == row[field.lower()], name)
        print('PASS', group, count, 'R packages')
    require(not expected and not extras, 'remaining R packages or source files')


def normalized(name):
    return re.sub('[-_.]+', '-', name.lower())


def verify_python(folder):
    # Compare the published wheel metadata to the exact Python lock used by pip.
    expected = {}
    for line in Path('tools/requirements-macos-arm64-py312.txt').read_text().splitlines():
        package, version = line.split()[0].split('==')
        expected[normalized(package), version] = line.split('sha256:')[1]
    require(len(expected) == 47, 'Python lock')
    for name, raw in contents(folder / 'Python-macos-arm64-py312.tar', 47):
        require(name.endswith('.whl'), name)
        with zipfile.ZipFile(io.BytesIO(raw)) as wheel:
            metadata, = [n for n in wheel.namelist() if n.endswith('.dist-info/METADATA')]
            fields = BytesParser().parsebytes(wheel.read(metadata))
            digest = expected.pop((normalized(fields['Name']), fields['Version']))
            require(hashlib.sha256(raw).hexdigest() == digest, name)
    require(not expected, 'remaining Python packages')
    print('PASS 47 wheels with matching hashes, package names and versions')


if __name__ == '__main__':
    output = Path(sys.argv[1])
    verify_r(output)
    if sys.argv[2:] != ['--r-only']:
        verify_python(output)
