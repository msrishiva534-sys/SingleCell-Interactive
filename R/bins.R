# Histogram bins with explicit membership.
#
# Intervals are left-closed [lower, upper); the final bin also includes its
# right edge. Bar heights must sum to the number of plotted bags (p.26).

hist_bins <- function(values, breaks) {
  nb <- length(breaks) - 1
  ids <- names(values)
  if (is.null(ids)) ids <- as.character(seq_along(values))
  rows <- lapply(seq_len(nb), function(b) {
    lo <- breaks[b]
    hi <- breaks[b + 1]
    inside <- values >= lo & (values < hi | (b == nb & values <= hi))
    data.frame(lower = lo, upper = hi, count = sum(inside),
               members = paste(ids[inside], collapse = ","), stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# Evenly spaced breaks of a given width covering [from, to] (and any value beyond).
make_breaks <- function(values, width, from = 0, to = NULL) {
  hi <- max(c(to, values), na.rm = TRUE)
  lo <- min(c(from, values), na.rm = TRUE)
  start <- floor(lo / width) * width
  end <- ceiling(hi / width) * width
  if (end <= start) end <- start + width
  # Round to suppress floating error (e.g. 0.4 * 3 = 1.2000000000000002).
  round(seq(start, end, by = width), 10)
}
