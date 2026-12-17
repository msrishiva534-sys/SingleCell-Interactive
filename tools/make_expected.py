"""Compute independent expected values into singlecell-interactive/tests/expected/.

Run:  python -I tools/make_expected.py
Everything is computed from data/classroom/*.csv (written by make_classroom.py), not
copied from the PDF. Floats are written with repr() (shortest round-trip, full double
precision). After writing, the script compares the computed values with the numbers
printed in the PDF (pages 7-26 and 34) at the PDF's printed precision and prints
MATCH / MISMATCH for each. Exit status is 1 if any check mismatches.
"""

import csv
import math
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data", "classroom")
OUT = os.path.join(ROOT, "tests", "expected")

TOP_K = 5
NMADS = {"total": 5, "genes": 5, "topk": 5, "mt": 3}
MT_PCT_MIN = 8
TARGET = 60
RETAINED = ["Bob", "Joe", "Amy", "Mia", "Lee", "Sam", "Tess"]
METRIC_COLUMN = {"total": "log1p_total", "genes": "log1p_genes", "topk": "topk_pct", "mt": "mt_logodds"}
METRIC_SIDE = {"total": "both", "genes": "both", "topk": "both", "mt": "upper"}


# ---------------------------------------------------------------- io helpers
def read_csv(name):
    with open(os.path.join(DATA, name), newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def fmt(v):
    if v is None:
        return "NA"
    if isinstance(v, bool):
        return "TRUE" if v else "FALSE"
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        if math.isnan(v):
            return "NaN"
        return repr(v)
    return str(v)


def write(name, header, rows):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        for r in rows:
            vals = [r[h] for h in header] if isinstance(r, dict) else list(r)
            w.writerow([fmt(v) for v in vals])


# ---------------------------------------------------------------- load
def load():
    counts_rows = read_csv("counts.csv")
    barcodes = [c for c in counts_rows[0].keys() if c != "feature_id"]
    genes = [r["feature_id"] for r in counts_rows]
    X = {b: {r["feature_id"]: int(r[b]) for r in counts_rows} for b in barcodes}
    feats = {r["feature_id"]: r for r in read_csv("features.csv")}
    is_mt = {g: feats[g]["is_mt"] == "TRUE" for g in genes}
    labels = {r["barcode"]: r for r in read_csv("labels.csv")}
    return genes, barcodes, X, is_mt, labels


def median(xs):
    return statistics.median(xs)  # odd n here: the middle sorted value, exact


def mad1(xs):
    m = median(xs)
    return median([abs(x - m) for x in xs])  # stats::mad(x, constant = 1)


# ---------------------------------------------------------------- qc
def qc_metrics(genes, cols, X, is_mt):
    out = []
    for b in cols:
        v = [X[b][g] for g in genes]
        total = sum(v)
        ng = sum(1 for x in v if x > 0)
        mt = sum(X[b][g] for g in genes if is_mt[g])
        other = total - mt
        topk = sum(sorted(v, reverse=True)[:TOP_K])
        scorable = total > 0
        out.append({
            "barcode": b, "total": total, "genes": ng, "mt": mt, "other": other,
            "mt_pct": 100 * mt / total if scorable else None,
            "topk_sum": topk,
            "topk_pct": 100 * topk / total if scorable else None,
            "log1p_total": math.log1p(total),
            "log1p_genes": math.log1p(ng),
            "mt_logodds": math.log((mt + 1) / (other + 1)) if scorable else None,
            "scorable": scorable,
        })
    return out


def qc_limits(metrics, nmads):
    rows = []
    ref = [m for m in metrics if m["scorable"]]
    for metric in ("total", "genes", "topk", "mt"):
        col = METRIC_COLUMN[metric]
        xs = [m[col] for m in ref]
        med, mad = median(xs), mad1(xs)
        k = nmads[metric]
        rows.append({
            "metric": metric, "column": col, "side": METRIC_SIDE[metric],
            "median": med, "mad": mad, "nmads": k,
            "lower": None if metric == "mt" else med - k * mad,
            "upper": med + k * mad,
            "n_ref": len(xs), "zero_mad": mad == 0,
        })
    return rows


def qc_flags(metrics, limits):
    L = {r["metric"]: r for r in limits}
    out = []
    for m in metrics:
        reasons = []
        f = {}
        needs_review = False
        for metric in ("total", "genes", "topk", "mt"):
            lim = L[metric]
            x = m[lim["column"]]
            if lim["zero_mad"]:
                f[metric] = False
                needs_review = True
                reasons.append(f"{lim['column']}: MAD is zero, review instead of flagging")
                continue
            lo, hi = lim["lower"], lim["upper"]
            below = lo is not None and x < lo
            above = x > hi
            f[metric] = below or above
            if below:
                reasons.append(f"{lim['column']} {x:.6f} below lower {lim['nmads']}-MAD limit {lo:.6f}")
            if above:
                reasons.append(f"{lim['column']} {x:.6f} above upper {lim['nmads']}-MAD limit {hi:.6f}")
        flag_mt_pct = m["mt_pct"] > MT_PCT_MIN
        flag_mt = f["mt"] and flag_mt_pct
        if f["mt"]:
            reasons.append(f"mt_pct {m['mt_pct']:.2f} {'above' if flag_mt_pct else 'not above'} {MT_PCT_MIN}")
        out.append({
            "barcode": m["barcode"],
            "flag_total": f["total"], "flag_genes": f["genes"], "flag_topk": f["topk"],
            "flag_mt_relative": f["mt"], "flag_mt_pct": flag_mt_pct, "flag_mt": flag_mt,
            "flagged": f["total"] or f["genes"] or f["topk"] or flag_mt,
            "needs_review": needs_review,
            "reasons": "; ".join(reasons),
        })
    return out


# ---------------------------------------------------------------- branches / normalization
def make_branch(X, retained, amy_example):
    B = {b: dict(X[b]) for b in retained}
    if amy_example:
        B["Amy"]["G01"] -= 1
        B["Amy"]["G03"] -= 1
    return B


def hist_bins(named_values, lo, hi, width):
    """named_values: list of (name, value) in matrix order. Breaks like R seq(lo, hi, by=width)."""
    n = round((hi - lo) / width)
    breaks = [lo + k * width for k in range(n + 1)]
    breaks[-1] = float(hi) if isinstance(hi, float) else hi
    rows = []
    for k in range(n):
        a, b = breaks[k], breaks[k + 1]
        last = k == n - 1
        mem = [nm for nm, v in named_values if (a <= v < b) or (last and v == b)]
        rows.append({"lower": a, "upper": b, "count": len(mem), "members": ",".join(mem)})
    assert sum(r["count"] for r in rows) == len(named_values), "value outside bin range"
    return rows


# ---------------------------------------------------------------- main
def main():
    genes, barcodes, X, is_mt, labels = load()
    candidates = [b for b in barcodes if labels[b]["known_empty"] != "TRUE"]

    # ---- qc
    metrics = qc_metrics(genes, candidates, X, is_mt)
    mcols = ["barcode", "total", "genes", "mt", "other", "mt_pct", "topk_sum", "topk_pct",
             "log1p_total", "log1p_genes", "mt_logodds", "scorable"]
    write("qc_metrics.csv", mcols, metrics)

    lcols = ["metric", "column", "side", "median", "mad", "nmads", "lower", "upper", "n_ref", "zero_mad"]
    limits = qc_limits(metrics, NMADS)
    write("qc_limits.csv", lcols, limits)
    limits3 = qc_limits(metrics, dict(NMADS, total=3))
    write("qc_limits_total3.csv", lcols, limits3)

    fcols = ["barcode", "flag_total", "flag_genes", "flag_topk", "flag_mt_relative", "flag_mt_pct",
             "flag_mt", "flagged", "needs_review", "reasons"]
    flags = qc_flags(metrics, limits)
    write("qc_flags.csv", fcols, flags)
    flags3 = qc_flags(metrics, limits3)

    # ---- trace
    branches = {"observed": make_branch(X, RETAINED, False),
                "amy_example": make_branch(X, RETAINED, True)}
    trace = []
    norm = {}
    for run, B in branches.items():
        totals = {b: sum(B[b].values()) for b in RETAINED}
        for g in genes:
            for b in RETAINED:
                x = B[b][g]
                scaled = x / totals[b] * TARGET
                row = {"run": run, "barcode": b, "feature_id": g, "observed": X[b][g], "input": x,
                       "total": totals[b], "multiplier": TARGET / totals[b],
                       "scaled": scaled, "logged": math.log1p(scaled)}
                trace.append(row)
                norm[(run, b, g)] = row
    assert len(trace) == 350
    write("cell_trace.csv", ["run", "barcode", "feature_id", "observed", "input", "total",
                             "multiplier", "scaled", "logged"], trace)

    # ---- plot bins
    bins = []

    def add(plot, named, lo, hi, w):
        for r in hist_bins(named, lo, hi, w):
            bins.append(dict(r, plot=plot))

    add("G01_observed", [(b, norm[("observed", b, "G01")]["input"]) for b in RETAINED], 0, 5, 1)
    add("G01_amy_example", [(b, norm[("amy_example", b, "G01")]["input"]) for b in RETAINED], 0, 5, 1)
    add("G01_amy_example_scaled", [(b, norm[("amy_example", b, "G01")]["scaled"]) for b in RETAINED], 0, 25, 5)
    add("G01_amy_example_logged", [(b, norm[("amy_example", b, "G01")]["logged"]) for b in RETAINED], 0.0, 3.5, 0.5)
    add("qc_total", [(m["barcode"], m["total"]) for m in metrics], 0, 40, 4)
    add("qc_log1p_total", [(m["barcode"], m["log1p_total"]) for m in metrics], 0.0, 4.0, 0.4)
    write("plot_bins.csv", ["plot", "lower", "upper", "count", "members"], bins)

    # ---- background
    bgp = {r["droplet"]: int(r["total"]) for r in read_csv("background_practice.csv")}
    bgg = read_csv("background_practice_genes.csv")
    bgc = read_csv("background_classroom.csv")
    cla = read_csv("class_a.csv")
    bg = []

    def soup(section, setting, totals, gene_rows, lo, hi):
        sel = [d for d in totals if lo < totals[d] < hi]
        pooled = sum(totals[d] for d in sel)
        bg.append([section, setting, "", "selected", ",".join(sel)])
        bg.append([section, setting, "", "pooled_total", pooled])
        res = {}
        for r in gene_rows:
            s = sum(int(r[d]) for d in sel)
            bg.append([section, setting, r["feature_id"], "gene_sum", s])
            bg.append([section, setting, r["feature_id"], "share", s / pooled])
            res[r["feature_id"]] = (s, s / pooled)
        return sel, pooled, res

    p100 = soup("soup_practice", "range=(0,100)", bgp, bgg, 0, 100)
    p25 = soup("soup_practice", "range=(0,25)", bgp, bgg, 0, 25)
    ctot = {d: sum(int(r[d]) for r in bgc) for d in ("Empty", "Bag2", "Bag3", "Bag4")}
    pc = soup("soup_classroom", "range=(0,100)", ctot, bgc, 0, 100)
    orange_share = pc[2]["G03"][1]
    obs_orange = sum(int(r["orange"]) for r in cla)
    group_total = sum(int(r["total"]) for r in cla)
    contam = {}
    for owned in (0, 2, 4, 6, 8, 10):
        att = obs_orange - owned
        bt = att / orange_share
        fr = bt / group_total
        s = f"owned_orange={owned}"
        for q, v in (("observed_marker", obs_orange), ("owned_marker", owned), ("marker_share", orange_share),
                     ("group_total", group_total), ("attributed", att), ("background_total", bt),
                     ("fraction", fr)):
            bg.append(["contamination_class_a", s, "G03", q, v])
        contam[owned] = (att, bt, fr)
    write("background.csv", ["section", "setting", "feature_id", "quantity", "value"], bg)

    # ---- targets
    tg = []
    tvals = {}
    for run, B in branches.items():
        totals = [sum(B[b].values()) for b in RETAINED]
        for rule in ("fixed", "median"):
            t = TARGET if rule == "fixed" else median(totals)
            bob = B["Bob"]["G01"] / sum(B["Bob"].values()) * t
            joe = B["Joe"]["G01"] / sum(B["Joe"].values()) * t
            tg.append([run, rule, ",".join(str(x) for x in totals), t, B["Bob"]["G01"],
                       sum(B["Bob"].values()), bob, joe])
            tvals[(run, rule)] = (t, bob, joe)
    write("targets.csv", ["run", "rule", "retained_totals", "target", "bob_red_input", "bob_total",
                          "bob_scaled_red", "joe_scaled_red"], tg)

    # ================================================================ PDF comparison
    results = []

    def chk(page, what, computed, printed, dp=None):
        if dp is None:
            ok = computed == printed
        else:
            ok = abs(round(computed, dp) - printed) < 0.5 * 10 ** -dp + 1e-12
        results.append((ok, page, what, computed, printed))

    M = {m["barcode"]: m for m in metrics}
    Lm = {r["metric"]: r for r in limits}
    allv = [X[b][g] for b in barcodes for g in genes]
    chk(4, "matrix sum", sum(allv), 98)
    chk(4, "nonzeros", sum(1 for v in allv if v), 77)
    chk(6, "candidate counts", sum(m["total"] for m in metrics), 97)
    p7 = {"Bob": (6, 3, 1, 16.7, 6, 100.0), "Joe": (12, 3, 2, 16.7, 12, 100.0), "Amy": (10, 9, 0, 0.0, 6, 60.0),
          "Mia": (8, 8, 1, 12.5, 5, 62.5), "Lee": (9, 9, 1, 11.1, 5, 55.6), "Sam": (7, 6, 1, 14.3, 6, 85.7),
          "Nora": (3, 2, 2, 66.7, 3, 100.0), "Tess": (28, 25, 3, 10.7, 8, 28.6), "BagX": (14, 11, 2, 14.3, 8, 57.1)}
    for b, (T, G, Mt, sh, t5, t5s) in p7.items():
        m = M[b]
        chk(7, f"{b} T/G/M/top5", (m["total"], m["genes"], m["mt"], m["topk_sum"]), (T, G, Mt, t5))
        chk(7, f"{b} MT share %", m["mt_pct"], sh, 1)
        chk(7, f"{b} top5 share %", m["topk_pct"], t5s, 1)
    chk(8, "ln(1+6)", M["Bob"]["log1p_total"], 1.945910, 6)
    p9 = {"Nora": (1.386294, 0.916291, 8), "Bob": (1.945910, 0.356675, 6), "Sam": (2.079442, 0.223144, 4),
          "Mia": (2.197225, 0.105361, 3), "Lee": (2.302585, 0.000000, 1), "Amy": (2.397895, 0.095310, 2),
          "Joe": (2.564949, 0.262364, 5), "BagX": (2.708050, 0.405465, 7), "Tess": (3.367296, 1.064711, 9)}
    med = Lm["total"]["median"]
    dist = {b: abs(M[b]["log1p_total"] - med) for b in M}
    rank = {b: i + 1 for i, b in enumerate(sorted(dist, key=dist.get))}
    for b, (lv, d, rk) in p9.items():
        chk(9, f"{b} ln(1+T)", M[b]["log1p_total"], lv, 6)
        chk(9, f"{b} distance", dist[b], d, 6)
        chk(9, f"{b} distance rank", rank[b], rk)
    chk(9, "5 x MAD", 5 * Lm["total"]["mad"], 1.311821, 6)
    chk(9, "log lower", Lm["total"]["lower"], 0.990764, 6)
    chk(9, "log upper", Lm["total"]["upper"], 3.614406, 6)
    chk(9, "count lower", math.expm1(Lm["total"]["lower"]), 1.693, 3)
    chk(9, "count upper", math.expm1(Lm["total"]["upper"]), 36.129, 3)
    chk(10, "ln 2", math.log(2), 0.693, 3)
    p11 = {"Bob": (1, 5, 16.67, -1.0986, 0.2877), "Joe": (2, 10, 16.67, -1.2993, 0.0870),
           "Amy": (0, 10, 0.00, -2.3979, 1.0116), "Mia": (1, 7, 12.50, -1.3863, 0.0000),
           "Lee": (1, 8, 11.11, -1.5041, 0.1178), "Sam": (1, 6, 14.29, -1.2528, 0.1335),
           "Nora": (2, 1, 66.67, 0.4055, 1.7918), "Tess": (3, 25, 10.71, -1.8718, 0.4855),
           "BagX": (2, 12, 14.29, -1.4663, 0.0800)}
    mmed = Lm["mt"]["median"]
    for b, (Mt, N, raw, lo, d) in p11.items():
        chk(11, f"{b} M/N", (M[b]["mt"], M[b]["other"]), (Mt, N))
        chk(11, f"{b} raw MT %", M[b]["mt_pct"], raw, 2)
        chk(11, f"{b} ln(odds)", M[b]["mt_logodds"], lo, 4)
        chk(11, f"{b} distance", abs(M[b]["mt_logodds"] - mmed), d, 4)
    chk(11, "MT median", mmed, -1.386294, 6)
    chk(11, "MT MAD", Lm["mt"]["mad"], 0.133531, 6)
    chk(11, "MT upper (3 MAD)", Lm["mt"]["upper"], -0.9857, 4)
    chk(11, "MT upper (2 MAD)", mmed + 2 * Lm["mt"]["mad"], -1.1192, 4)
    chk(11, "Bob exceeds 2-MAD limit", M["Bob"]["mt_logodds"] > mmed + 2 * Lm["mt"]["mad"], True)
    chk(11, "Joe passes 2-MAD limit", M["Joe"]["mt_logodds"] > mmed + 2 * Lm["mt"]["mad"], False)
    chk(11, "bags above 8% (all but Amy)", sorted(b for b in M if M[b]["mt_pct"] > 8),
        sorted(b for b in M if b != "Amy"))
    chk(12, "Amy top5 %", M["Amy"]["topk_pct"], 60.0, 2)
    chk(12, "Tess top5 %", M["Tess"]["topk_pct"], 28.57, 2)
    p12 = {"total": (2.3026, 0.2624, 0.9908, 3.6144), "genes": (2.1972, 0.2877, 0.7588, 3.6356),
           "topk": (62.5000, 23.2143, -53.5714, 178.5714), "mt": (-1.3863, 0.1335, None, -0.9857)}
    for k, (md, ma, lo, up) in p12.items():
        r = Lm[k]
        chk(12, f"{k} median", r["median"], md, 4)
        chk(12, f"{k} MAD", r["mad"], ma, 4)
        if lo is not None:
            chk(12, f"{k} lower", r["lower"], lo, 4)
        chk(12, f"{k} upper", r["upper"], up, 4)
    tess20 = sum(sorted(X["Tess"].values(), reverse=True)[:20])
    chk(12, "Tess top-20 sum", tess20, 23)
    p13 = {"Bob": (1.3863, 0.8109, 100.00, 37.5000), "Joe": (1.3863, 0.8109, 100.00, 37.5000),
           "Amy": (2.3026, 0.1054, 60.00, 2.5000), "Mia": (2.1972, 0.0000, 62.50, 0.0000),
           "Lee": (2.3026, 0.1054, 55.56, 6.9444), "Sam": (1.9459, 0.2513, 85.71, 23.2143),
           "Nora": (1.0986, 1.0986, 100.00, 37.5000), "Tess": (3.2581, 1.0609, 28.57, 33.9286),
           "BagX": (2.4849, 0.2877, 57.14, 5.3571)}
    gmed, tmed = Lm["genes"]["median"], Lm["topk"]["median"]
    for b, (lg, d, sh, dpp) in p13.items():
        chk(13, f"{b} ln(1+G)", M[b]["log1p_genes"], lg, 4)
        chk(13, f"{b} genes distance", abs(M[b]["log1p_genes"] - gmed), d, 4)
        chk(13, f"{b} top5 %", M[b]["topk_pct"], sh, 2)
        chk(13, f"{b} top5 distance pp", abs(M[b]["topk_pct"] - tmed), dpp, 4)
    chk(13, "genes median ln(9)", gmed, 2.197225, 6)
    chk(13, "genes MAD", Lm["genes"]["mad"], 0.287682, 6)
    gd = {b: abs(M[b]["log1p_genes"] - gmed) for b in M}
    srt = sorted(gd.values())
    fifth_owner = sorted(b for b in gd if gd[b] == srt[4])
    chk(13, "owner of 5th genes distance (PDF says Sam)", fifth_owner, ["Sam"])
    chk(13, "top5 MAD", Lm["topk"]["mad"], 23.2143, 4)
    chk(13, "3-MAD total lower", limits3[0]["lower"], 1.5155, 4)
    chk(13, "3-MAD total upper", limits3[0]["upper"], 3.0897, 4)
    chk(13, "3-MAD total flags", sorted(f["barcode"] for f in flags3 if f["flag_total"]), ["Nora", "Tess"])
    chk(14, "selected (0,100)", p100[0], ["C", "D", "F", "G"])
    chk(14, "pooled (0,100)", p100[1], 74)
    for g, pr in (("G01", 50.00), ("G03", 29.73), ("G12", 12.16), ("G07", 8.11)):
        chk(14, f"{g} share %", 100 * p100[2][g][1], pr, 2)
    chk(14, "red sum", p100[2]["G01"][0], 37)
    chk(15, "classroom bg orange share", orange_share, 0.5, 6)
    chk(15, "Class A total / orange", (group_total, obs_orange), (100, 10))
    for owned, (att, bt, fr) in {0: (10, 20, 0.20), 2: (8, 16, 0.16), 4: (6, 12, 0.12), 6: (4, 8, 0.08),
                                 8: (2, 4, 0.04), 10: (0, 0, 0.0)}.items():
        chk(16, f"owned {owned} attributed/bg/fraction", (contam[owned][0], round(contam[owned][1], 9),
                                                          round(contam[owned][2], 9)), (att, bt, fr))
    chk(17, "2 x 22/74", 2 * 22 / 74, 0.595, 3)
    chk(17, "selected (0,25)", p25[0], ["C", "D", "F"])
    chk(17, "pooled (0,25) / red", (p25[1], p25[2]["G01"][0]), (43, 20))
    chk(17, "red share (0,25) %", 100 * p25[2]["G01"][1], 46.51, 2)
    obs_tot = {b: sum(branches["observed"][b].values()) for b in RETAINED}
    amy_tot = {b: sum(branches["amy_example"][b].values()) for b in RETAINED}
    nz = lambda B: sum(1 for b in B for g in B[b] if B[b][g])
    chk(20, "retained observed counts", sum(obs_tot.values()), 80)
    chk(20, "Amy example counts", sum(amy_tot.values()), 78)
    chk(20, "retained nonzeros", nz(branches["observed"]), 63)
    chk(20, "Amy example nonzeros", nz(branches["amy_example"]), 62)
    chk(20, "excluding Tess too", sum(obs_tot.values()) - obs_tot["Tess"], 52)
    p21 = {"Bob": (2, 6, 10.0, 20.0), "Joe": (4, 12, 5.0, 20.0), "Amy": (1, 8, 7.5, 7.5),
           "Mia": (0, 8, 7.5, 0.0), "Lee": (0, 9, 6.6667, 0.0), "Sam": (2, 7, 8.5714, 17.1429),
           "Tess": (2, 28, 2.1429, 4.2857)}
    for b, (inp, tot, mu, sc) in p21.items():
        r = norm[("amy_example", b, "G01")]
        chk(21, f"{b} input/total", (r["input"], r["total"]), (inp, tot))
        chk(21, f"{b} multiplier", r["multiplier"], mu, 4)
        chk(21, f"{b} scaled red", r["scaled"], sc, 4)
    chk(22, "median target observed", tvals[("observed", "median")][0], 9)
    chk(22, "median target amy_example", tvals[("amy_example", "median")][0], 8)
    chk(22, "Bob scaled at 9", tvals[("observed", "median")][1], 3.0, 6)
    chk(22, "Bob scaled at 8", tvals[("amy_example", "median")][1], 2.667, 3)
    chk(23, "ln 2", math.log1p(1), 0.6931, 4)
    chk(23, "ln 21", math.log1p(20), 3.0445, 4)
    chk(23, "ln 22", math.log1p(21), 3.0910, 4)
    chk(23, "gap 20->21", math.log1p(21) - math.log1p(20), 0.0465, 4)
    chk(23, "sum of Bob logs", sum(norm[("observed", "Bob", g)]["logged"] for g in genes), 8.8764, 4)
    chk(23, "ln 61", math.log1p(sum(norm[("observed", "Bob", g)]["scaled"] for g in genes)), 4.1109, 4)
    chk(24, "Amy logged (on)", norm[("amy_example", "Amy", "G01")]["logged"], 2.1401, 4)
    chk(24, "Amy scaled (off)", norm[("observed", "Amy", "G01")]["scaled"], 12.0, 6)
    chk(24, "Amy logged (off)", norm[("observed", "Amy", "G01")]["logged"], 2.5649, 4)
    exp_bins = {"G01_observed": [2, 0, 4, 0, 1], "G01_amy_example": [2, 1, 3, 0, 1],
                "G01_amy_example_scaled": [3, 1, 0, 1, 2], "G01_amy_example_logged": [2, 0, 0, 1, 1, 1, 2],
                "qc_total": [1, 2, 3, 2, 0, 0, 0, 1, 0, 0],
                "qc_log1p_total": [0, 0, 0, 1, 1, 4, 2, 0, 1, 0]}
    for p, cnts in exp_bins.items():
        chk(24 if p.startswith("G01") else 8, f"bins {p}", [r["count"] for r in bins if r["plot"] == p], cnts)
    chk(25, "ln 11", math.log1p(10), 2.3979, 4)
    chk(25, "ln 41", math.log1p(40), 3.7136, 4)
    for b, lg in {"Bob": 3.0445, "Joe": 3.0445, "Amy": 2.1401, "Mia": 0.0, "Lee": 0.0,
                  "Sam": 2.8983, "Tess": 1.6650}.items():
        chk(26, f"{b} logged red", norm[("amy_example", b, "G01")]["logged"], lg, 4)
    a_off, a_on = norm[("observed", "Amy", "G04")]["scaled"], norm[("amy_example", "Amy", "G04")]["scaled"]
    chk(26, "Amy amber off/on", (a_off, a_on), (6.0, 7.5))
    chk(26, "Amy amber relative change", (a_on - a_off) / a_off, 0.25, 6)
    chk(27, "Amy amber logged on/off", (round(math.log1p(a_on), 4), round(math.log1p(a_off), 4)), (2.1401, 1.9459))
    # page 34
    chk(34, "Sam scaled red", norm[("observed", "Sam", "G01")]["scaled"], 17.142857, 6)
    chk(34, "log1p(20)", math.log1p(20), 3.044522438, 9)
    chk(34, "only Nora flagged (flag_mt)", [f["barcode"] for f in flags if f["flagged"]], ["Nora"])
    chk(34, "Nora flagged by MT only", [k for k in ("flag_total", "flag_genes", "flag_topk", "flag_mt")
                                        if [f for f in flags if f["barcode"] == "Nora"][0][k]], ["flag_mt"])
    chk(34, "candidate totals", [m["total"] for m in metrics], [6, 12, 10, 8, 9, 7, 3, 28, 14])
    chk(34, "Bob/Joe at median 8", tvals[("amy_example", "median")][1:], (8 / 3, 8 / 3))
    others_changed = [b for b in RETAINED if b != "Amy" and
                      norm[("observed", b, "G04")]["scaled"] != norm[("amy_example", b, "G04")]["scaled"]]
    chk(34, "no other barcode changes amber at fixed 60", others_changed, [])

    # Known errors in the PDF's prose (the computed value is right; the PDF text is wrong).
    # p13: sorted ln(1+G) distances are 0 (Mia), 0.1054 (Amy), 0.1054 (Lee), 0.2513 (Sam),
    # 0.2877 (BagX), so the 5th distance 0.287682 belongs to Bag X, not Sam. The value is right.
    known = {(13, "owner of 5th genes distance (PDF says Sam)")}
    bad = [r for r in results if not r[0]]
    unexpected = [r for r in bad if (r[1], r[2]) not in known]
    print(f"expected files written to {OUT}")
    print(f"PDF checks: {len(results) - len(bad)} match, {len(bad)} mismatch "
          f"({len(bad) - len(unexpected)} known PDF text errors)")
    for ok, page, what, c, p in bad:
        tag = "KNOWN PDF ERROR" if (page, what) in known else "MISMATCH"
        print(f"  {tag} p{page}: {what}: computed {c!r}, PDF {p!r}")
    return 1 if unexpected else 0


if __name__ == "__main__":
    sys.exit(main())
