# Run from SingleCell Interactive with Rscript --vanilla tests/teaching.R.
# Use the production functions. The five PC rows and the map coordinates below are synthetic.
suppressPackageStartupMessages(library(shiny))
for (file in list.files("R", "[.]R$", full.names = TRUE)) source(file)
failures <- character()
check <- function(label, expr) {
  # A missing helper should leave the independent plotting and QC checks runnable.
  tryCatch({ force(expr); cat("PASS", label, "\n") }, error = function(e) {
    failures <<- c(failures, label)
    cat("FAIL", label, conditionMessage(e), "\n")
  })
}
same <- function(x, y) isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = 1e-10))

# A and B coincide. C and D are both five units from A. The earlier row, C, gets the final slot.
s <- as.matrix(read.delim("tests/acceptance/fixtures/scores.tsv", row.names = 1))
g <- pl_graph(s, 2L, 2L)
check("the existing graph includes B and C but only links D to A in reverse", {
  m <- pl_pair(g, s, "A", "D")
  stopifnot(identical(g$ids[g$idx[1, ]], c("B", "C")), m$distance == 5, m$rank == 3,
            !m$in_list, m$directed == 0, m$reverse > 0, m$union == m$reverse)
  cat("A nearest", min(g$dist[1, ]), "rho", m$rho, "sum", g$weight_sums[1],
      "target", g$target_sum, "A to D kernel", exp(-max(0, m$distance - m$rho) / m$sigma),
      "applied", m$directed, "reverse", m$reverse, "\n")
})
check("the explanation distinguishes the nearest duplicate, fitted offset and infeasible target", {
  m <- pl_pair_lesson(g, s, "A", "B")
  # Each listed distance at or below rho forces one full unit of weight, regardless of sigma.
  stopifnot(same(m$nearest, 0), same(m$rho, 5), same(m$min_sum, 2), same(m$weight_sum, 2),
            same(m$target_sum, log2(3)), m$min_sum > m$target_sum)
})
check("tied PC gaps, kernel and directed membership are distinct in both directions", {
  ad <- pl_pair_lesson(g, s, "A", "D")
  da <- pl_pair_lesson(g, s, "D", "A")
  stopifnot(same(ad$terms$squared, c(16, 9)), same(ad$distance, 5), same(ad$rank, 3),
            same(ad$kernel, 1), isFALSE(ad$in_list), isTRUE(ad$reverse_in_list),
            same(ad$directed, 0), same(ad$reverse, g$W["D", "A"]), same(ad$union, ad$reverse),
            isTRUE(da$in_list), isFALSE(da$reverse_in_list), same(da$directed, ad$reverse),
            same(da$reverse, 0), same(da$union, g$G["D", "A"]))
})
check("the same pair uses all fitted map axes for distance and low-dimensional affinity", {
  # Use a 3-4-5 triangle in the plane and a 5-12-13 triangle in three dimensions.
  xyz <- cbind(s, PC3 = c(0, 1, 2, 12, 4))
  for (d in 2:3) {
    u <- list(coords = xyz[, seq_len(d)], ab = c(a = 2, b = 0.75), dims = d, ids = g$ids, prune_cut = 0.01)
    m <- pl_pair_lesson(g, s, "A", "D", u)
    distance <- if (d == 2L) 5 else 13
    stopifnot(same(m$map_distance, distance), same(m$affinity, 1 / (1 + 2 * distance^1.5)),
              same(m$distance, 5), same(m$directed, 0))
  }
})

# Check the barcode payload sent to Plotly, excluding overlays, which have no picking IDs.
points_for <- function(p, field) unlist(lapply(p$x$data, function(trace)
  if (length(trace$customdata)) trace[[field]]), use.names = FALSE)
check("a single PC preserves every barcode and displays no fictional second component", {
  axis <- s[, 1, drop = FALSE]
  colour <- list(type = "numeric", values = setNames(1:5, g$ids), label = "Value")
  p <- pl_map_figure(axis, colour, "map", "rank-one")
  ids <- points_for(p, "customdata")
  y <- points_for(p, "y")
  stopifnot(identical(sort(ids), sort(g$ids)), same(points_for(p, "x"), axis[ids, 1]),
            length(y) == length(ids), all(is.finite(y)), length(unique(y)) == 1L,
            !any(grepl("PC2", unlist(p$x$layout$yaxis$title), fixed = TRUE)))
})
# Test both sides of the eight-category boundary, including faded traces and shuffled label order.
other <- function(n) {
  coords <- matrix(seq_len(n * 2L), n, 2L, dimnames = list(letters[seq_len(n)], c("PC1", "PC2")))
  ids <- rownames(coords)
  labels <- setNames(c("Other", LETTERS[2:n]), ids)
  p <- pl_map_figure(coords, list(type = "category", values = rev(labels)), "map", "label",
                     highlight = ids[1], rings = ids[2], set = ids[1:3])
  seen <- points_for(p, "customdata")
  cat("Expected", paste(ids, collapse = ","), "rendered", paste(seen, collapse = ","), "\n")
  stopifnot(identical(sort(seen), sort(ids)), same(points_for(p, "x"), coords[seen, 1]),
            grepl("Other", points_for(p, "text")[match(ids[1], seen)], fixed = TRUE))
}
check("a literal Other category keeps its cell", other(4L))
check("a literal Other category coexists with rare categories without duplicates", other(10L))

# Use measured public counts. Their restricted gene panel has no identified mitochondrial rows.
pb <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")
pb$labels <- blank_labels(pb$barcodes)
nmads <- c(total = 4.5, genes = 2.5, topk = 1.5, mt = 3.5)
r <- run_pipeline(pb, list(nmads = nmads, top_k = 20L))
stopifnot(nrow(r$metrics) == 80, all(is.na(r$metrics$mt_pct)), sum(r$metrics$scorable) == 80)
check("the methods report preserves the separate applied MAD multipliers", {
  # Distinct non-integer values cannot be confused with the count of cells, top-k or retained IDs.
  lines <- methods_summary(r)
  numbers <- regmatches(lines, gregexpr("[0-9]+([.][0-9]+)?", lines))
  missing <- setdiff(nmads[1:3], as.numeric(unlist(numbers)))
  if (length(missing)) stop("Missing applied multipliers ", paste(missing, collapse = ", "))
})
references <- function(limits, ids) {
  # The denominator and list of eligible IDs must agree separately for each metric.
  for (i in seq_len(nrow(limits))) {
    observed <- strsplit(limits$ref_ids[i], ",", fixed = TRUE)[[1]]
    expected <- ids[r$metrics$scorable & !is.na(r$metrics[[limits$column[i]]])]
    if (length(observed) != limits$n_ref[i] || !identical(observed, expected))
      stop(limits$metric[i], " reports n_ref=", limits$n_ref[i], " with ", length(observed), " IDs")
  }
}
check("unavailable mitochondrial QC has no contributing barcodes", references(r$limits, r$candidates))
check("anonymous QC export maps only the IDs contributing to each metric", {
  # R removes this temporary output with its session. No files go into the checkout.
  out <- tempfile("qc-evidence-")
  export_run(r, out, gene = "GP9", include_ids = FALSE, source_path = NA_character_)
  limits <- read.csv(file.path(out, "qc_limits.csv"), colClasses = c(ref_ids = "character"))
  references(limits, paste0("bag", seq_along(r$candidates)))
  payload <- paste(readLines(file.path(out, "qc_limits.csv")), collapse = " ")
  stopifnot(!any(vapply(r$candidates, grepl, logical(1), x = payload, fixed = TRUE)))
})
# A zero weight need not mean a missing reverse neighbor. The last point forces exponential underflow.
check("a zero reverse weight need not indicate an absent neighbor", {
  x <- matrix(c(0, 0, 0, 1, 10000), dimnames = list(letters[1:5], "PC1"))
  full <- pl_graph(x, 1L, 4L)
  zero <- sum(as.numeric(full$W[cbind(as.vector(full$idx), rep(seq_len(5), 4))]) == 0)
  cat("All 20 reverse IDs present,", zero, "reverse weights numerically zero.\n")
  stopifnot(zero > 0, grepl("zero reverse weight", pl_reverse_note(full), fixed = TRUE))
})
check("only Euclidean distances carry PC units", {
  stopifnot(grepl("unitless", pl_distance_axis("cosine")), grepl("PC units", pl_distance_axis("euclidean")))
})
if (length(failures)) stop(length(failures), " teaching regressions failed.")
