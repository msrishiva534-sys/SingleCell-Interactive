"""Replay the PDC101 QC rules on the source RNA matrix, separately for each lane.

Run as python audit-qc.py INPUT.gz OUTDIR [pdc101.R results directory].
Output is aggregated by sorted subset, without barcode, RNA or antibody matrices.
"""
import csv
import gzip
import hashlib
import sys
from pathlib import Path

import numpy as np

source, out = map(Path, sys.argv[1:3])
out.mkdir(exist_ok=True, parents=True)
assert hashlib.sha256(source.read_bytes()).hexdigest() == "7262a00ed4ef8fe06b2bf8f52fc15d4a6cd163877e15e787929c23ca6eee9aaa"

# Recompute directly from the RNA deposit. Never reconstruct cells from the app's QC output.
with gzip.open(source, "rb") as f:
    fields = f.readline().decode().rstrip().split("\t")[2:]
    ids, tags, names = map(np.asarray, zip(*(s.split(".") for s in fields)))
    lanes = np.array([s.split("-")[1] for s in ids])
    n = len(fields)
    assert n == len(set(ids)) == 10487
    assert len(set(tags)) == len(set(names)) == len(set(zip(tags, names))) == 8
    depth = np.zeros(n, dtype="int64")
    detected = np.zeros_like(depth)
    mito = np.zeros_like(depth)
    # Maintain the largest 20 observations so far, including zeros for empty slots.
    top = np.zeros((20, n), dtype="int64")
    nmt = 0
    for row, line in enumerate(f, 1):
        _, symbol, raw = line.split(b"\t", 2)
        counts = np.fromstring(raw, dtype=np.int64, sep="\t")
        assert len(counts) == n and counts.min() >= 0
        depth += counts
        detected += counts > 0
        if symbol.startswith(b"MT-"):
            mito += counts
            nmt += 1
        pos = np.flatnonzero(counts)
        if pos.size:
            # Keep the largest twenty observations by dropping one minimum from each column.
            update = np.vstack((top[:, pos], counts[pos]))
            top[:, pos] = np.partition(update, 1, axis=0)[1:, :]
    assert row == 60725 and nmt == 37 and depth.sum() == 42259137 and depth.min() > 0

# As in Explore, 5 unscaled MADs on log1p totals, log1p detected genes and raw top20 percent.
# Mitochondrial counts need both a log-odds outlier above 3 unscaled MADs AND raw share over 8%.
top20 = 100 * top.sum(axis=0) / depth
mt = 100 * mito / depth
metrics = {"depth": np.log1p(depth), "genes": np.log1p(detected), "top20": top20,
           "mito": np.log((mito + 1) / (depth - mito + 1))}
limits, summary, combinations = [], [], []
for lane in sorted(set(lanes)):
    here = lanes == lane
    flags = {}
    for key, value in metrics.items():
        # Learn thresholds once on the whole lane before looking at the sorted labels.
        center = np.median(value[here])
        mad = np.median(np.abs(value[here] - center))
        assert mad > 0
        width = (3 if key == "mito" else 5) * mad
        lo, hi = center - width, center + width
        if key == "mito":
            flags["mito_high"] = (value > hi) & (mt > 8)
        else:
            flags[key + "_low"] = value < lo
            flags[key + "_high"] = value > hi
        limits.append(dict(lane=lane, metric=key, center=center, mad=mad, low=lo if key != "mito" else "NA", high=hi,
                           low_native=np.expm1(lo) if key in ("depth","genes") else lo if key == "top20" else "NA",
                           high_native=np.expm1(hi) if key in ("depth","genes") else hi if key == "top20" else "NA"))
    num_flags = np.sum(list(flags.values()), axis=0)
    paper = (depth >= 1000) & (detected >= 200) & (mt <= 10)
    kept = num_flags == 0
    pattern = np.array(["+".join(key for key, test in flags.items() if test[i]) or "pass" for i in range(n)])
    for label in sorted(set(names)) + ["All_T", "All"]:
        mask = here if label == "All" else (here & (names != "monocyte")) if label == "All_T" else (here & (names == label))
        # The first group of flag counts overlap. Each 'only' count is the gain if that check alone were disabled.
        d = dict(lane=lane, truth=label, supplied=mask.sum(), default=(mask & kept).sum(),
                 paper_cutoffs=(mask & paper).sum(), both=(mask & kept & paper).sum(),
                 paper_only=(mask & ~kept & paper).sum(), default_only=(mask & kept & ~paper).sum(),
                 median_depth=np.median(depth[mask]), median_genes=np.median(detected[mask]),
                 median_top20=np.median(top20[mask]), median_mt=np.median(mt[mask]),
                 excluded=(mask & ~kept).sum(), multiple=(mask & (num_flags >= 2)).sum())
        for key, test in flags.items():
            d[key] = (mask & test).sum()
            d[key + "_only"] = (mask & test & (num_flags == 1)).sum()
        assert d["excluded"] == d["multiple"] + sum(d[k + "_only"] for k in flags)
        summary.append(d)
        for reason in sorted(set(pattern[mask])):
            pick = mask & (pattern == reason)
            combinations.append(dict(lane=lane, truth=label, reason=reason, cells=pick.sum(),
                                     paper_cutoffs=(pick & paper).sum(), median_depth=np.median(depth[pick]),
                                     median_genes=np.median(detected[pick]), median_top20=np.median(top20[pick]),
                                     median_mt=np.median(mt[pick])))
        if label in ("monocyte","All_T","All"):
            print(lane, label, "retained", d["default"], "/", d["supplied"], "excluded", d["excluded"],
                  "multiple", d["multiple"], "paper only", d["paper_only"])
            print("Flags, overlapping counts", ", ".join(key + "=" + str(d[key]) for key in flags))

for filename, rows in (("limits", limits), ("coverage", summary), ("combinations", combinations)):
    with (out / ("qc-" + filename + ".tsv")).open("w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
print("PASS direct aggregation of 60,725 rows, 37 MT- genes, 10,487 cells, two independently estimated lane thresholds.")
if len(sys.argv) > 3:
    for lane in ("0", "1"):
        with (Path(sys.argv[3]) / ("coverage-" + lane + ".tsv")).open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        assert len(rows) == 8
        for row in rows:
            d, = [d for d in summary if d["lane"] == lane and d["truth"] == row["truth"]]
            for k in ("supplied", "default", "paper_cutoffs", "both", "median_depth"):
                assert d[k] == float(row[k]), (lane, row["truth"], k, d[k], row[k])
    print("PASS agreement on 16 lane-by-sort default, published-rule and shared denominators and medians.")
