# SingleCell Interactive — internal API contract

Plain R scripts (not a package). `R/*.R` are sourced by `app.R`, `check.R` and
`tests/testthat/helper-source.R`. Dependencies: `Matrix`, `shiny`, `ggplot2`,
`DT`, `jsonlite`, `testthat`. All math lives in `R/`; `app.R` only wires inputs
to these functions.

## Data layout (`data/classroom/`)

| File | Contents |
|---|---|
| `counts.csv` | 25 × 10 matrix from PDF page 4. First column `feature_id`, then one column per barcode. |
| `features.csv` | `feature_id, name, type, is_mt, hex` — ids `G01`..`G22`, `MT01`..`MT03`; type `Gene Expression`. |
| `labels.csv` | `barcode, known_empty, known_doublet, known_simulated_loss` (logical). Empty = TRUE for `Empty`; doublet = TRUE for `BagX`; loss = TRUE for `Nora`. |
| `mex/` | `matrix.mtx.gz`, `features.tsv.gz` (id, name, type; no header), `barcodes.tsv.gz` — same classroom as `counts.csv`. |
| `background_practice.csv` | Page 14: `droplet, total` for A,B,C,D,E,F,G (3500, 5200, 12, 23, 4100, 8, 31). |
| `background_practice_genes.csv` | Page 14 gene counts for C,D,F,G: `feature_id, C, D, F, G` (G01, G03, G12, G07). |
| `background_classroom.csv` | Page 15: `feature_id, Empty, Bag2, Bag3, Bag4` for G01 (1,3,2,4), G03 (0,2,3,5). |
| `class_a.csv` | Page 15: `cell, total, orange` for the 10 Class A cells. |

Barcode order (matrix order): `Bob, Joe, Amy, Mia, Lee, Sam, Nora, Tess, BagX, Empty`.

## Functions

Import (`R/import.R`). On failure, call `stop()` with a condition of class
`pencil_import_error` whose message names the field and gives an example.

- `read_counts_csv(path, features_path = NULL)` → `list(counts, features, barcodes)`.
  `counts` is a `dgCMatrix`, genes × barcodes, with dimnames.
- `read_counts_mex(dir, mt_ids = NULL, gene_expression_only = TRUE)` → same shape.
  If `mt_ids` is NULL, `features$is_mt` is `NA` (unavailable, **never** FALSE by guess).
  Rejects corrupt gzip, mismatched dimensions (header vs sidecars), out-of-range coordinates,
  repeated coordinates, negative/fractional/non-finite values, and duplicate barcodes or feature IDs.
  Keeps only `Gene Expression` rows when `gene_expression_only` is TRUE.
- `classroom_data(dir = "data/classroom")` → `list(counts, features, barcodes, labels,
  bg_practice_totals, bg_practice_genes, bg_classroom, class_a)`.

QC (`R/qc.R`)

- `qc_metrics(counts, is_mt, top_k = 5)` → data.frame, one row per column:
  `barcode, total, genes, mt, other, mt_pct, topk_sum, topk_pct, log1p_total, log1p_genes,
  mt_logodds, scorable`. `mt_logodds = log((mt + 1) / (other + 1))`. Columns with total 0 get
  `scorable = FALSE` and `NA` ratios. If `is_mt` is all NA, MT columns are `NA`.
- `qc_limits(metrics, nmads = c(total = 5, genes = 5, topk = 5, mt = 3))` → data.frame:
  `metric, column, side ("both"|"upper"), median, mad, nmads, lower, upper, n_ref, zero_mad`.
  MAD is `stats::mad(x, constant = 1)` over scorable rows. For `mt`, `lower = NA`.
- `qc_flags(metrics, limits, mt_pct_min = 8)` → data.frame: `barcode, flag_total, flag_genes,
  flag_topk, flag_mt_relative, flag_mt_pct, flag_mt, flagged, needs_review, reasons`.
  A value **equal** to a bound passes (`x < lower | x > upper`). `flag_mt = flag_mt_relative &
  flag_mt_pct` (`mt_pct > mt_pct_min`). `flagged = flag_total | flag_genes | flag_topk | flag_mt`.
  If a metric has `zero_mad`, its flag is FALSE and `needs_review` is TRUE, with the reason recorded.
  `reasons` is a "; "-joined human-readable string ("" if none).

Review (`R/review.R`)

- `review_cells(flags, labels, overrides = NULL, exclude_flagged = TRUE)` → data.frame:
  `barcode, keep, reasons`. Excludes flagged rows, `known_doublet`, and unscorable rows.
  `overrides` is a data.frame `barcode, keep, reason` that wins over everything else.

Background (`R/background.R`)

- `soup_profile(totals, gene_counts, range = c(0, 100))` → `list(selected, pooled_total,
  gene_sums, share)`. Selects droplets with `range[1] < total < range[2]` (endpoints excluded,
  like SoupX `estimateSoup`).
- `estimate_contamination(observed_marker, owned_marker, marker_share, group_total)` →
  `list(attributed, background_total, fraction)`. `attributed = observed - owned`;
  `background_total = attributed / marker_share`; `fraction = background_total / group_total`.

Branches and normalization (`R/normalize.R`)

- `make_branch(counts, retained, amy_example = FALSE)` → counts restricted to the `retained`
  columns. If `amy_example`, subtract 1 from `Amy` at `G01` and `G03` (classroom only;
  stop if `Amy` is not present).
- `scale_target(counts, rule = c("fixed", "median"), fixed = 60)` → numeric target.
- `normalize_counts(counts, target)` → `list(totals, multipliers, scaled, logged)`;
  `scaled = t(t(counts) / totals) * target`, `logged = log1p(scaled)`. Stops if any total is 0.
- `trace_gene(counts, gene, target)` → data.frame: `barcode, input, total, multiplier,
  scaled, logged`.

Bins and comparison (`R/bins.R`, `R/compare.R`)

- `hist_bins(values, breaks)` → data.frame `lower, upper, count, members`. Left-closed
  intervals, last bin also includes its right edge. `members` is a "," joined string of names.
- `compare_runs(a, b)` → `list(shared, added, removed, changed)` where `a`, `b` are named
  numeric vectors (names = barcode IDs).
