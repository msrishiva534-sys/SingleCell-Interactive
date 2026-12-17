"""Stream the pinned GEO PDC101 counts into sparse coordinates for the R acceptance check."""
import gzip
import hashlib
import re
import sys
from pathlib import Path

import numpy as np

# Accept only the reviewed public object. The tabular layout is specific to this release.
source, output = map(Path, sys.argv[1:])
assert hashlib.sha256(source.read_bytes()).hexdigest() == "7262a00ed4ef8fe06b2bf8f52fc15d4a6cd163877e15e787929c23ca6eee9aaa"
output.mkdir(exist_ok=False)
# These eight hashes denote the sort populations in GSM7177809, not inferred RNA classes.
classes = ("cd4_n", "cd4_cm", "cd4_em", "cd8_n", "cd8_cm", "cd8_em", "cd8_emra", "monocyte")
with gzip.open(source, "rb") as data, (output / "cells.tsv").open("w") as cells:
    fields = data.readline().decode().rstrip().split("\t")
    assert fields[:2] == ["accession", "gene"]
    n = len(fields) - 2
    cells.write("barcode\tlane\ttruth\n")
    keys = set()
    for label in fields[2:]:
        # Strip the hash and label from the expression key but keep the lane suffix.
        match = re.fullmatch(r"([ACGT]{16})-([01])\.HTO([1-8])\.([a-z0-9_]+)", label)
        assert match, label
        sequence, lane, tag, truth = match.groups()
        assert classes[int(tag) - 1] == truth
        key = sequence + "-" + lane
        assert key not in keys
        keys.add(key)
        cells.write(f"{key}\t{lane}\t{truth}\n")
    # Keep one row in memory. Write one-based gene, cell, UMI triplets as little-endian integers.
    totals = np.zeros(n, dtype=np.int64)
    seen = set()
    with (output / "genes.tsv").open("wb") as genes, (output / "counts.bin").open("wb") as counts:
        for i, line in enumerate(data, 1):
            accession, symbol, raw = line.rstrip(b"\r\n").split(b"\t", 2)
            assert accession not in seen and accession and symbol
            seen.add(accession)
            genes.write(accession + b"\t" + symbol + b"\n")
            values = np.fromstring(raw, dtype=np.int32, sep="\t")
            assert values.size == n and np.all(values >= 0)
            totals += values
            keep = np.flatnonzero(values)
            if keep.size:
                triples = np.empty((len(keep), 3), dtype="<i4")
                triples[:, 0] = i
                triples[:, 1] = keep + 1
                triples[:, 2] = values[keep]
                counts.write(triples.tobytes())
    # The R reader recomputes these totals independently on its sparse matrix.
    np.savetxt(output / "totals.txt", totals, fmt="%d")
    print("PASS pinned source,", len(seen), "features,", n, "labeled cells,", totals.sum(), "UMIs")
