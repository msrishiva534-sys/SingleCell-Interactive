"""Generate the bad/edge MEX fixtures in singlecell-interactive/tests/fixtures/.

Run:  python -I tools/make_fixtures.py
Each fixture is derived from the classroom (tools/make_classroom.py) with ONE defect.
Re-runnable: each fixture folder is deleted and rewritten; gzip mtime is 0 so output is
byte-identical between runs.
"""

import gzip
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.dont_write_bytecode = True  # keep tools/ free of __pycache__
sys.path.insert(0, HERE)  # -I does not add the script dir; we only import our own module
import make_classroom as mc  # noqa: E402

ROOT = mc.ROOT
FIX = os.path.join(ROOT, "tests", "fixtures")


def features_text(rows=mc.ROWS, ids=None):
    ids = ids or [r[0] for r in rows]
    return "".join(f"{i}\t{r[1]}\tGene Expression\n" for i, r in zip(ids, rows))


def barcodes_text(barcodes=mc.BARCODES):
    return "".join(f"{b}\n" for b in barcodes)


def base_mtx_lines():
    return mc.mtx_text().splitlines()


def fixture(name, matrix=None, features=None, barcodes=None, raw_matrix_bytes=None):
    d = os.path.join(FIX, name)
    if os.path.isdir(d):
        shutil.rmtree(d)
    os.makedirs(d)
    if raw_matrix_bytes is not None:
        with open(os.path.join(d, "matrix.mtx.gz"), "wb") as fh:
            fh.write(raw_matrix_bytes)
    elif matrix is not None:
        mc.write_gz(os.path.join(d, "matrix.mtx.gz"), matrix)
    if features is not None:
        mc.write_gz(os.path.join(d, "features.tsv.gz"), features)
    if barcodes is not None:
        mc.write_gz(os.path.join(d, "barcodes.tsv.gz"), barcodes)
    return d


def replace_entry(lines, old, new):
    """Replace exactly one coordinate line `old` with `new`."""
    idx = [k for k, ln in enumerate(lines) if ln == old]
    assert len(idx) == 1, (old, idx)
    lines = list(lines)
    lines[idx[0]] = new
    return lines


def join(lines):
    return "\n".join(lines) + "\n"


def main():
    os.makedirs(FIX, exist_ok=True)
    ok_mtx = mc.mtx_text()
    feats = features_text()
    bcs = barcodes_text()
    lines = base_mtx_lines()
    assert lines[2] == "25 10 77"

    # 1. exact copy of the classroom MEX (copy the bytes written by make_classroom.py)
    d = fixture("mex_ok")
    src = mc.MEX
    for f in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"):
        shutil.copyfile(os.path.join(src, f), os.path.join(d, f))

    # 2. corrupt gzip: valid gzip header + truncated deflate stream + garbage bytes
    good = gzip.compress(ok_mtx.encode(), mtime=0)
    corrupt = good[: len(good) // 3] + bytes((i * 37 + 11) % 256 for i in range(64))
    try:
        gzip.decompress(corrupt)
        decompressed = True
    except Exception:  # BadGzipFile / zlib.error / EOFError
        decompressed = False
    assert not decompressed, "corrupt gzip unexpectedly decompressed"
    fixture("mex_corrupt_gzip", raw_matrix_bytes=corrupt, features=feats, barcodes=bcs)

    # 3. header says 26 rows, features has 25
    l3 = list(lines)
    l3[2] = "26 10 77"
    fixture("mex_dim_mismatch", join(l3), feats, bcs)

    # 4. one coordinate has row 30 (Empty's red: "1 10 1" -> "30 10 1"; still column-sorted)
    fixture("mex_out_of_range", join(replace_entry(lines, "1 10 1", "30 10 1")), feats, bcs)

    # 5. repeated coordinate: Bob/G01 "1 1 2" appears twice; nnz header 78 matches line count
    l5 = list(lines)
    k = l5.index("1 1 2")
    l5.insert(k + 1, "1 1 2")
    l5[2] = "25 10 78"
    fixture("mex_repeated_coord", join(l5), feats, bcs)

    # 6. negative value: Bob/G02 3 -> -1
    fixture("mex_negative", join(replace_entry(lines, "2 1 3", "2 1 -1")), feats, bcs)

    # 7. fractional value: Bob/G02 3 -> 1.5, header field real
    l7 = replace_entry(lines, "2 1 3", "2 1 1.5")
    l7[0] = "%%MatrixMarket matrix coordinate real general"
    fixture("mex_fractional", join(l7), feats, bcs)

    # 8. non-finite value: Bob/G02 3 -> NaN, header field real
    l8 = replace_entry(lines, "2 1 3", "2 1 NaN")
    l8[0] = "%%MatrixMarket matrix coordinate real general"
    fixture("mex_nonfinite", join(l8), feats, bcs)

    # 9. duplicate barcode: Joe replaced by Bob
    fixture("mex_dup_barcode", ok_mtx, feats,
            barcodes_text(["Bob", "Bob"] + mc.BARCODES[2:]))

    # 10. duplicate feature id: G03's id replaced by G02 (name stays Orange)
    ids = [r[0] for r in mc.ROWS]
    ids[2] = "G02"
    fixture("mex_dup_feature", ok_mtx, features_text(ids=ids), bcs)

    # 11. mixed panel: 27 features; AB01, AB02 Antibody Capture rows 26, 27
    ab_rows = list(mc.ROWS) + [
        ("AB01", "CD3_TotalSeqB", None, [5, 3, 0, 0, 0, 0, 0, 0, 0, 0]),
        ("AB02", "CD19_TotalSeqB", None, [2, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
    ]
    mixed_mtx = mc.mtx_text(rows=ab_rows)
    assert mixed_mtx.splitlines()[2] == "27 10 80"
    mixed_feats = feats + "AB01\tCD3_TotalSeqB\tAntibody Capture\n" \
                          "AB02\tCD19_TotalSeqB\tAntibody Capture\n"
    fixture("mex_mixed_panel", mixed_mtx, mixed_feats, bcs)

    # 12. zero column: 11 barcodes, Ghost has no entries
    zero_mtx = mc.mtx_text(ncol=11)
    assert zero_mtx.splitlines()[2] == "25 11 77"
    fixture("mex_zero_column", zero_mtx, feats, barcodes_text(mc.BARCODES + ["Ghost"]))

    # 13. matrix only
    fixture("mex_matrix_only", ok_mtx)

    # 14. uncompressed, 10x v2 style: matrix.mtx, genes.tsv (2 columns), barcodes.tsv
    d = fixture("mex_uncompressed")
    with open(os.path.join(d, "matrix.mtx"), "w", newline="\n", encoding="utf-8") as fh:
        fh.write(ok_mtx)
    with open(os.path.join(d, "genes.tsv"), "w", newline="\n", encoding="utf-8") as fh:
        fh.write("".join(f"{r[0]}\t{r[1]}\n" for r in mc.ROWS))
    with open(os.path.join(d, "barcodes.tsv"), "w", newline="\n", encoding="utf-8") as fh:
        fh.write(bcs)

    print(f"fixtures written to {FIX}")


if __name__ == "__main__":
    sys.exit(main())
