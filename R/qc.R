# Quality control: describe each bag, then ask whether it is unusual.
#
# Biological question: "Did this barcode capture an intact cell?"
# Every metric is computed on the ORIGINAL counts, before normalization,
# because rescaling would erase the depth differences we want to inspect (p.7).
# Following the sc-best-practices handbook [3], spread is the unscaled MAD:
# median(|x - median(x)|), i.e. stats::mad(x, constant = 1) [4].

qc_metrics <- function(counts, is_mt, top_k = 5) {
  totals <- Matrix::colSums(counts)
  # A positive compressed column already records the number of detected genes.
  # Explicit zeros may occur in MEX files or after correction.
  genes <- if (inherits(counts, "dgCMatrix") && (!length(counts@x) || min(counts@x) > 0))
    diff(counts@p) else Matrix::colSums(counts > 0)
  mt_known <- !all(is.na(is_mt))
  mt <- if (mt_known) Matrix::colSums(counts[which(is_mt %in% TRUE), , drop = FALSE]) else rep(NA_real_, ncol(counts))
  # Sum of the k largest entries; zeros fill the open places if fewer than k genes.
  # Read each column's nonzero values straight from the sparse slots.
  cs <- methods::as(counts, "CsparseMatrix")
  p <- cs@p
  topk_sum <- vapply(seq_len(ncol(cs)), function(j) {
    if (p[j + 1] == p[j]) return(0)
    v <- cs@x[(p[j] + 1):p[j + 1]]
    sum(sort(v, decreasing = TRUE)[seq_len(min(top_k, length(v)))])
  }, numeric(1))
  scorable <- totals > 0
  ratio <- function(x) ifelse(scorable, x, NA_real_)
  other <- totals - mt
  data.frame(
    barcode = colnames(counts),
    total = as.numeric(totals),
    genes = as.numeric(genes),
    mt = as.numeric(mt),
    other = as.numeric(other),
    mt_pct = ratio(100 * mt / totals),
    topk_sum = topk_sum,
    topk_pct = ratio(100 * topk_sum / totals),
    log1p_total = log1p(as.numeric(totals)),
    log1p_genes = log1p(as.numeric(genes)),
    # Smoothed log odds: one temporary count on each side (p.10).
    mt_logodds = ratio(log((mt + 1) / (other + 1))),
    scorable = scorable,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

QC_METRICS <- data.frame(
  metric = c("total", "genes", "topk", "mt"),
  column = c("log1p_total", "log1p_genes", "topk_pct", "mt_logodds"),
  side = c("both", "both", "both", "upper"),
  label = c("ln(1 + total counts)", "ln(1 + detected genes)",
            "share of counts in top k genes (%)", "MT log odds ln[(M+1)/(N+1)]"),
  stringsAsFactors = FALSE
)

# A barcode contributes only when this particular measurement exists and depth is positive.
qc_reference <- function(metrics, column) metrics$scorable & !is.na(metrics[[column]])

qc_limits <- function(metrics, nmads = c(total = 5, genes = 5, topk = 5, mt = 3)) {
  rows <- lapply(seq_len(nrow(QC_METRICS)), function(k) {
    m <- QC_METRICS[k, ]
    # Use one mask for the values, reference size and ID list, including the unmapped MT case.
    eligible <- qc_reference(metrics, m$column)
    x <- metrics[[m$column]][eligible]
    n <- unname(nmads[m$metric])
    if (!length(x)) {
      return(data.frame(metric = m$metric, column = m$column, side = m$side, median = NA_real_,
                        mad = NA_real_, nmads = n, lower = NA_real_, upper = NA_real_,
                        n_ref = 0L, zero_mad = FALSE, ref_ids = ""))
    }
    med <- stats::median(x)
    mad <- stats::mad(x, center = med, constant = 1)
    data.frame(metric = m$metric, column = m$column, side = m$side, median = med, mad = mad,
               nmads = n,
               lower = if (m$side == "upper") NA_real_ else med - n * mad,
               upper = med + n * mad,
               n_ref = length(x), zero_mad = mad == 0,
               ref_ids = paste(metrics$barcode[eligible], collapse = ","))
  })
  do.call(rbind, rows)
}

qc_flags <- function(metrics, limits, mt_pct_min = 8) {
  lim <- function(name) limits[limits$metric == name, ]
  outside <- function(name) {
    l <- lim(name)
    x <- metrics[[l$column]]
    if (is.na(l$median) || l$zero_mad) return(rep(FALSE, length(x)))
    lower <- if (is.na(l$lower)) -Inf else l$lower
    # A value equal to either bound passes.
    out <- x < lower | x > l$upper
    out[is.na(out)] <- FALSE
    out
  }
  f <- data.frame(barcode = metrics$barcode, stringsAsFactors = FALSE)
  f$flag_total <- outside("total")
  f$flag_genes <- outside("genes")
  f$flag_topk <- outside("topk")
  f$flag_mt_relative <- outside("mt")
  f$flag_mt_pct <- !is.na(metrics$mt_pct) & metrics$mt_pct > mt_pct_min
  # Both MT conditions are required: relative to the class AND above an absolute share.
  f$flag_mt <- f$flag_mt_relative & f$flag_mt_pct
  f$flagged <- f$flag_total | f$flag_genes | f$flag_topk | f$flag_mt

  reasons <- vector("list", nrow(f))
  for (r in seq_len(nrow(f))) reasons[[r]] <- character(0)
  add <- function(idx, text) for (r in which(idx)) reasons[[r]] <<- c(reasons[[r]], text)
  fmt <- function(v) formatC(v, digits = 4, format = "f")
  for (name in c("total", "genes", "topk")) {
    l <- lim(name)
    add(f[[paste0("flag_", name)]],
        sprintf("%s outside %s-MAD limits [%s, %s]", QC_METRICS$label[QC_METRICS$metric == name],
                l$nmads, fmt(l$lower), fmt(l$upper)))
  }
  l <- lim("mt")
  add(f$flag_mt, sprintf("MT log odds above %s-MAD limit %s and MT share above %s%%",
                         l$nmads, fmt(l$upper), mt_pct_min))
  f$needs_review <- FALSE
  for (name in QC_METRICS$metric) {
    l <- lim(name)
    if (isTRUE(l$zero_mad)) {
      # Any departure from the median would be "infinitely many MADs" away.
      # Ask for review of the departing bags instead of excluding them.
      x <- metrics[[l$column]]
      differs <- !is.na(x) & x != l$median
      f$needs_review[differs] <- TRUE
      add(differs, sprintf("%s has zero MAD: no automatic flag, review manually",
                           QC_METRICS$label[QC_METRICS$metric == name]))
    }
  }
  unscorable <- !metrics$scorable
  f$needs_review[unscorable] <- TRUE
  add(unscorable, "no RNA counts: unscorable")
  f$reasons <- vapply(reasons, paste, character(1), collapse = "; ")
  f
}
