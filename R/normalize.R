# Normalization and log transform.
#
# Biological question: "What share of each captured sample was this gene?"
# scaled = count / bag total * target, then logged = ln(1 + scaled).
# This is Seurat's LogNormalize with scale.factor = target [14], and the
# handbook's shifted logarithm when target = median depth [8].
# Normalized values are no longer observed molecule counts.

make_branch <- function(counts, retained, amy_example = FALSE) {
  if (!amy_example && identical(retained, colnames(counts))) return(counts)
  out <- counts[, retained, drop = FALSE]
  if (amy_example) {
    if (!"Amy" %in% colnames(out)) {
      stop("The scripted Amy example applies only to the built-in classroom with Amy retained.")
    }
    # Illustration from p.17: one expected red and one expected orange from the floor.
    out["G01", "Amy"] <- out["G01", "Amy"] - 1
    out["G03", "Amy"] <- out["G03", "Amy"] - 1
    out <- Matrix::drop0(out)
  }
  out
}

scale_target <- function(counts, rule = c("fixed", "median"), fixed = 60) {
  rule <- match.arg(rule)
  if (rule == "fixed") fixed else stats::median(Matrix::colSums(counts))
}

normalize_counts <- function(counts, target) {
  totals <- Matrix::colSums(counts)
  if (any(totals == 0)) {
    stop(sprintf("Cannot normalize: %s has zero total counts, so there is no defined multiplier.",
                 paste(names(totals)[totals == 0], collapse = ", ")))
  }
  multipliers <- target / totals
  scaled <- counts %*% Matrix::Diagonal(x = multipliers)
  dimnames(scaled) <- dimnames(counts)
  logged <- scaled
  logged@x <- log1p(logged@x)  # log1p(0) = 0, so sparsity is preserved
  list(totals = totals, multipliers = multipliers, scaled = scaled, logged = logged)
}

trace_gene <- function(counts, gene, target) {
  totals <- Matrix::colSums(counts)
  input <- as.numeric(counts[gene, ])
  mult <- target / totals
  scaled <- input * mult
  data.frame(barcode = colnames(counts), input = input, total = as.numeric(totals),
             multiplier = as.numeric(mult), scaled = as.numeric(scaled),
             logged = log1p(as.numeric(scaled)), stringsAsFactors = FALSE, row.names = NULL)
}
