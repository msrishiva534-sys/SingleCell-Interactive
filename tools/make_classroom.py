"""Generate singlecell-interactive/data/classroom/ from the PDF (pages 4, 14, 15).

Run from anywhere:  python -I tools/make_classroom.py
Re-runnable: every file is rewritten byte-for-byte identically (gzip mtime = 0).
Standard library only.
"""

import csv
import gzip
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "data", "classroom")
MEX = os.path.join(OUT, "mex")

BARCODES = ["Bob", "Joe", "Amy", "Mia", "Lee", "Sam", "Nora", "Tess", "BagX", "Empty"]

# PDF page 4, transcribed row by row.
# (feature_id, color name, hex, counts in BARCODES order)
ROWS = [
    ("G01", "Red",      "#D9453B", [2, 4, 2, 0, 0, 2, 0, 2, 2, 1]),
    ("G02", "White",    "#FFFFFF", [3, 6, 0, 0, 1, 1, 1, 3, 3, 0]),
    ("G03", "Orange",   "#F28A2E", [0, 0, 1, 0, 0, 1, 0, 1, 0, 0]),
    ("G04", "Amber",    "#F2AE2E", [0, 0, 1, 0, 0, 0, 0, 1, 0, 0]),
    ("G05", "Yellow",   "#F2D541", [0, 0, 1, 0, 0, 1, 0, 1, 0, 0]),
    ("G06", "Lime",     "#A8C94A", [0, 0, 0, 0, 1, 0, 0, 1, 0, 0]),
    ("G07", "Green",    "#5E9A44", [0, 0, 0, 1, 1, 0, 0, 1, 1, 0]),
    ("G08", "Emerald",  "#1F8A65", [0, 0, 0, 1, 1, 0, 0, 1, 1, 0]),
    ("G09", "Teal",     "#167A73", [0, 0, 1, 1, 0, 0, 0, 1, 1, 0]),
    ("G10", "Cyan",     "#36B6C9", [0, 0, 1, 1, 1, 0, 0, 1, 1, 0]),
    ("G11", "Sky blue", "#8EC5E8", [0, 0, 0, 1, 0, 0, 0, 1, 1, 0]),
    ("G12", "Blue",     "#3A72B8", [0, 0, 0, 1, 0, 1, 0, 1, 1, 0]),
    ("G13", "Indigo",   "#45509A", [0, 0, 1, 0, 0, 0, 0, 1, 0, 0]),
    ("G14", "Violet",   "#7B55C2", [0, 0, 0, 0, 1, 0, 0, 1, 0, 0]),
    ("G15", "Purple",   "#7D3AA8", [0, 0, 0, 1, 0, 0, 0, 1, 1, 0]),
    ("G16", "Magenta",  "#B8337E", [0, 0, 1, 0, 0, 0, 0, 1, 0, 0]),
    ("G17", "Pink",     "#F0A6CA", [0, 0, 0, 0, 1, 0, 0, 1, 0, 0]),
    ("G18", "Rose",     "#D23C64", [0, 0, 0, 0, 0, 0, 0, 1, 0, 0]),
    ("G19", "Coral",    "#EF7058", [0, 0, 0, 0, 0, 0, 0, 1, 0, 0]),
    ("G20", "Brown",    "#8A5230", [0, 0, 1, 0, 0, 0, 0, 1, 0, 0]),
    ("G21", "Gray",     "#8F959A", [0, 0, 0, 0, 1, 0, 0, 1, 0, 0]),
    ("G22", "Black",    "#1E2A36", [0, 0, 0, 0, 0, 0, 0, 1, 0, 0]),
    ("MT01", "Lavender", "#C3B1E1", [1, 2, 0, 0, 0, 1, 2, 1, 1, 0]),
    ("MT02", "Mauve",    "#C584B4", [0, 0, 0, 1, 0, 0, 0, 1, 1, 0]),
    ("MT03", "Plum",     "#7A3E6A", [0, 0, 0, 0, 1, 0, 0, 1, 0, 0]),
]

# Page 14 practice run.
BG_PRACTICE_TOTALS = [("A", 3500), ("B", 5200), ("C", 12), ("D", 23),
                      ("E", 4100), ("F", 8), ("G", 31)]
BG_PRACTICE_GENES = [  # feature_id, C, D, F, G
    ("G01", 6, 10, 4, 17),
    ("G03", 3, 8, 2, 9),
    ("G12", 2, 3, 1, 3),
    ("G07", 1, 2, 1, 2),
]
# Page 15 classroom background bags.
BG_CLASSROOM = [  # feature_id, Empty, Bag2, Bag3, Bag4
    ("G01", 1, 3, 2, 4),
    ("G03", 0, 2, 3, 5),
]
# Page 15 Class A.
CLASS_A = [("Amy", 10, 1), ("David", 12, 2), ("Sarah", 8, 0), ("Alex", 11, 1),
           ("John", 9, 1), ("Emma", 10, 2), ("James", 13, 1), ("Lisa", 7, 0),
           ("Henry", 10, 1), ("Grace", 10, 1)]

MTX_COMMENT = "% SingleCell Interactive synthetic classroom (PDF page 4). Rows = features, columns = barcodes."


def col(name):
    j = BARCODES.index(name)
    return {fid: r[j] for fid, _, _, r in ROWS}


def verify():
    ids = [r[0] for r in ROWS]
    assert ids == [f"G{i:02d}" for i in range(1, 23)] + ["MT01", "MT02", "MT03"]
    assert all(len(r[3]) == 10 for r in ROWS)
    allv = [v for r in ROWS for v in r[3]]
    assert sum(allv) == 98, sum(allv)
    assert sum(1 for v in allv if v) == 77
    totals = [sum(r[3][j] for r in ROWS) for j in range(10)]
    assert totals == [6, 12, 10, 8, 9, 7, 3, 28, 14, 1], totals
    nz = lambda c: {k: v for k, v in c.items() if v}
    bob, joe, amy, mia, lee, sam, nora, tess, bagx, empty = (col(b) for b in BARCODES)
    # Page 5 column descriptions.
    assert nz(bob) == {"G01": 2, "G02": 3, "MT01": 1}
    assert joe == {k: 2 * v for k, v in bob.items()}
    assert amy["G01"] == 2 and sorted(v for k, v in nz(amy).items() if k != "G01") == [1] * 8
    assert sorted(nz(amy)) == sorted(["G01", "G03", "G04", "G05", "G09", "G10", "G13", "G16", "G20"])  # page 17
    assert sorted(nz(mia)) == sorted(["G07", "G08", "G09", "G10", "G11", "G12", "G15", "MT02"])  # page 18
    assert set(nz(mia).values()) == {1}
    assert len(nz(lee)) == 9 and set(nz(lee).values()) == {1}
    assert nz(sam) == {"G01": 2, "G02": 1, "G03": 1, "G05": 1, "G12": 1, "MT01": 1}  # page 7 drawing
    assert nz(nora) == {"G02": 1, "MT01": 2}
    assert tess["G01"] == 2 and tess["G02"] == 3
    assert all(v == 1 for k, v in tess.items() if k not in ("G01", "G02"))
    assert not (set(nz(bob)) & set(nz(mia)))
    assert bagx == {k: bob[k] + mia[k] for k in bob}
    assert nz(empty) == {"G01": 1}
    # Page 5 "colors seen" column.
    assert [len(nz(c)) for c in (bob, joe, amy, mia, lee, sam, nora, tess, bagx, empty)] == \
        [3, 3, 9, 8, 9, 6, 2, 25, 11, 1]
    # Page 14/15 internal sums.
    for (d, t), j in zip([x for x in BG_PRACTICE_TOTALS if x[0] in "CDFG"], range(1, 5)):
        assert sum(g[j] for g in BG_PRACTICE_GENES) == t
    assert sum(t for _, t, _ in CLASS_A) == 100 and sum(o for _, _, o in CLASS_A) == 10
    assert [sum(r[j] for r in BG_CLASSROOM) for j in range(1, 5)] == [1, 5, 5, 9]
    # Page 15's "Page 4 bag" column must match the Empty column of the matrix.
    assert [r[1] for r in BG_CLASSROOM] == [empty["G01"], empty["G03"]]


def write_csv(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def write_gz(path, text):
    with open(path, "wb") as fh:
        fh.write(gzip.compress(text.encode("utf-8"), mtime=0))


def mtx_text(rows=ROWS, ncol=10, header_field="integer", comment=MTX_COMMENT):
    entries = []
    for j in range(ncol):
        for i, r in enumerate(rows):
            v = r[3][j] if j < len(r[3]) else 0
            if v:
                entries.append((i + 1, j + 1, v))
    lines = [f"%%MatrixMarket matrix coordinate {header_field} general", comment,
             f"{len(rows)} {ncol} {len(entries)}"]
    lines += [f"{i} {j} {v}" for i, j, v in entries]
    return "\n".join(lines) + "\n"


def main():
    verify()
    os.makedirs(MEX, exist_ok=True)

    write_csv(os.path.join(OUT, "counts.csv"), ["feature_id"] + BARCODES,
              [[fid] + r for fid, _, _, r in ROWS])
    write_csv(os.path.join(OUT, "features.csv"), ["feature_id", "name", "type", "is_mt", "hex"],
              [[fid, name, "Gene Expression", "TRUE" if fid.startswith("MT") else "FALSE", hx]
               for fid, name, hx, _ in ROWS])
    write_csv(os.path.join(OUT, "labels.csv"),
              ["barcode", "known_empty", "known_doublet", "known_simulated_loss"],
              [[b, "TRUE" if b == "Empty" else "FALSE", "TRUE" if b == "BagX" else "FALSE",
                "TRUE" if b == "Nora" else "FALSE"] for b in BARCODES])
    write_csv(os.path.join(OUT, "background_practice.csv"), ["droplet", "total"], BG_PRACTICE_TOTALS)
    write_csv(os.path.join(OUT, "background_practice_genes.csv"), ["feature_id", "C", "D", "F", "G"],
              BG_PRACTICE_GENES)
    write_csv(os.path.join(OUT, "background_classroom.csv"), ["feature_id", "Empty", "Bag2", "Bag3", "Bag4"],
              BG_CLASSROOM)
    write_csv(os.path.join(OUT, "class_a.csv"), ["cell", "total", "orange"], CLASS_A)

    write_gz(os.path.join(MEX, "matrix.mtx.gz"), mtx_text())
    write_gz(os.path.join(MEX, "features.tsv.gz"),
             "".join(f"{fid}\t{name}\tGene Expression\n" for fid, name, _, _ in ROWS))
    write_gz(os.path.join(MEX, "barcodes.tsv.gz"), "".join(f"{b}\n" for b in BARCODES))
    print(f"classroom written to {OUT}: 25 x 10, sum 98, 77 nonzeros")


if __name__ == "__main__":
    sys.exit(main())
