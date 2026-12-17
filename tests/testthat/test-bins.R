# Histogram bins (pages 8, 20, 24, 26, 34)
#
# Every bin includes its lower edge and excludes its upper edge, except the
# last bin, which includes both. Bar heights must add up to the number of
# plotted bags, and zeros are plotted bags too.

testthat::local_edition(3)

# Members of the bin whose lower edge is `lower` (compared to 1e-9).
members_at <- function(bins, lower) {
  i <- which(abs(bins$lower - lower) < 1e-9)
  if (length(i) != 1L) stop("no unique bin starting at ", lower)
  split_members(bins$members[i])[[1]]
}

nine_totals <- function() by_barcode(classroom_qc()$metrics, "total")

# Exact multiples of the bin width, so 2.0 is the literal 2.
log_breaks <- round((0:10) * 0.4, 10)

# ---------------------------------------------------------------------------
# The bin convention
# ---------------------------------------------------------------------------

test_that("hist_bins returns one row per interval with lower, upper, count and members", {
  b <- hist_bins(c(a = 1, b = 2, c = 3), breaks = c(0, 2, 4))
  expect_true(all(c("lower", "upper", "count", "members") %in% names(b)))
  expect_identical(nrow(b), 2L)
  expect_identical(as.numeric(b$lower), c(0, 2))
  expect_identical(as.numeric(b$upper), c(2, 4))
})

test_that("bins are left-closed: a value on an inner edge belongs to the bin it starts", {
  b <- hist_bins(c(a = 0, b = 2, c = 3.999), breaks = c(0, 2, 4))
  expect_setequal(members_at(b, 0), "a")
  expect_setequal(members_at(b, 2), c("b", "c"))
})

test_that("the last bin also includes its right edge", {
  b <- hist_bins(c(a = 1, top = 4), breaks = c(0, 2, 4))
  expect_setequal(members_at(b, 2), "top")
  expect_identical(as.numeric(b$count), c(1, 1))
})

test_that("zeros are counted, and bar heights sum to the number of values", {
  v <- c(Mia = 0, Lee = 0, Bob = 2, Joe = 4, Tess = 2)
  b <- hist_bins(v, breaks = 0:5)
  expect_identical(sum(as.numeric(b$count)), 5)
  expect_setequal(members_at(b, 0), c("Mia", "Lee"))
  # Each bar's height is the number of names it lists.
  expect_identical(as.integer(b$count), lengths(split_members(b$members)))
})

test_that("empty bins have count 0 and no members", {
  b <- hist_bins(c(a = 0.5, b = 3.5), breaks = 0:4)
  expect_identical(as.numeric(b$count), c(1, 0, 0, 1))
  expect_identical(lengths(split_members(b$members)), c(1L, 0L, 0L, 1L))
})

# ---------------------------------------------------------------------------
# Page 8: totals and log totals for the nine candidates
# ---------------------------------------------------------------------------

test_that("totals in bins four counts wide: [8, 12) holds Mia (8), Lee (9) and Amy (10)", {
  b <- hist_bins(nine_totals(), breaks = seq(0, 40, by = 4))
  expect_identical(sum(as.numeric(b$count)), 9)
  expect_setequal(members_at(b, 8), c("Mia", "Lee", "Amy"))
  # Joe's 12 starts the next bin, where Bag X (14) joins him.
  expect_setequal(members_at(b, 12), c("Joe", "BagX"))
  expect_setequal(members_at(b, 0), "Nora")
})

test_that("log totals in bins 0.4 wide: [2.0, 2.4) holds Sam, Mia, Lee and Amy", {
  lt <- by_barcode(classroom_qc()$metrics, "log1p_total")
  b <- hist_bins(lt, breaks = log_breaks)
  expect_identical(sum(as.numeric(b$count)), 9)
  expect_setequal(members_at(b, 2.0), c("Sam", "Mia", "Lee", "Amy"))
  expect_identical(as.numeric(b$count[abs(b$lower - 2.0) < 1e-9]), 4)
})

# ---------------------------------------------------------------------------
# Page 20: before and after review
# ---------------------------------------------------------------------------

test_that("review moves Nora out of [0, 4) and Bag X out of [12, 16), leaving Joe there alone", {
  breaks <- seq(0, 40, by = 4)
  before <- hist_bins(nine_totals(), breaks)
  after <- hist_bins(nine_totals()[retained7], breaks)
  expect_identical(sum(as.numeric(before$count)), 9)
  expect_identical(sum(as.numeric(after$count)), 7)
  expect_setequal(members_at(before, 0), "Nora")
  expect_identical(members_at(after, 0), character(0))
  expect_setequal(members_at(after, 12), "Joe")
})

# ---------------------------------------------------------------------------
# Pages 24 and 26: red through four views
# ---------------------------------------------------------------------------

red_logged <- function(branch) {
  tr <- trace_gene(branch, "G01", 60)
  stats::setNames(tr$logged, tr$barcode)
}

test_that("panel D: the last bin [3, 3.5] holds Bob and Joe at ln(21), and the first holds Mia and Lee", {
  for (branch in list(obs_branch(), amy_branch())) {
    b <- hist_bins(red_logged(branch), breaks = seq(0, 3.5, by = 0.5))
    expect_identical(sum(as.numeric(b$count)), 7)
    expect_setequal(members_at(b, 3), c("Bob", "Joe"))
    expect_setequal(members_at(b, 0), c("Mia", "Lee"))
  }
})

test_that("panel D: Amy sits in [2.5, 3) observed (ln 13) and in [2, 2.5) with the example (ln 8.5)", {
  obs <- hist_bins(red_logged(obs_branch()), breaks = seq(0, 3.5, by = 0.5))
  amy <- hist_bins(red_logged(amy_branch()), breaks = seq(0, 3.5, by = 0.5))
  expect_true("Amy" %in% members_at(obs, 2.5))
  expect_true("Amy" %in% members_at(amy, 2.0))
})

test_that("panels A and B: in one-count bins four bags sit at 2 observed, and Amy alone moves to 1", {
  obs_red <- gene_row(obs_branch(), "G01")
  amy_red <- gene_row(amy_branch(), "G01")
  a <- hist_bins(obs_red, breaks = 0:5)
  b <- hist_bins(amy_red, breaks = 0:5)
  expect_setequal(members_at(a, 2), c("Bob", "Amy", "Sam", "Tess"))
  expect_setequal(members_at(b, 2), c("Bob", "Sam", "Tess"))
  expect_setequal(members_at(b, 1), "Amy")
  expect_setequal(members_at(a, 0), c("Mia", "Lee"))
  expect_identical(sum(as.numeric(a$count)), 7)
  expect_identical(sum(as.numeric(b$count)), 7)
})

test_that("panel C: in bins five units wide, Bob and Joe share [20, 25)", {
  tr <- trace_gene(obs_branch(), "G01", 60)
  b <- hist_bins(stats::setNames(tr$scaled, tr$barcode), breaks = seq(0, 25, by = 5))
  expect_setequal(members_at(b, 20), c("Bob", "Joe"))
  expect_setequal(members_at(b, 15), "Sam")
  expect_setequal(members_at(b, 10), "Amy")
  expect_setequal(members_at(b, 0), c("Mia", "Lee", "Tess"))
})

# ---------------------------------------------------------------------------
# expected/plot_bins.csv
# ---------------------------------------------------------------------------

test_that("every saved histogram in expected/plot_bins.csv is internally consistent", {
  skip_if_not(file.exists(expected_path("plot_bins.csv")),
              "tests/expected/plot_bins.csv is not present")
  ex <- expected("plot_bins.csv")
  expect_true(all(c("lower", "upper", "count", "members") %in% names(ex)))

  # Columns that identify one histogram (as opposed to one bin within it).
  key_cols <- intersect(c("run", "branch", "plot", "histogram", "panel",
                          "layer", "stage", "metric", "values", "gene",
                          "feature_id", "page"), names(ex))
  skip_if(length(key_cols) == 0L,
          "plot_bins.csv has no column identifying each histogram")
  key <- do.call(paste, c(ex[key_cols], sep = "|"))
  for (k in unique(key)) {
    g <- ex[key == k, , drop = FALSE]
    g <- g[order(g$lower), , drop = FALSE]
    n_members <- lengths(split_members(g$members))
    # A bar's height is the number of bags listed in it.
    expect_identical(as.integer(g$count), as.integer(n_members), label = k)
    # Each histogram plots either the nine candidates or the seven retained bags.
    expect_true(sum(g$count) %in% c(7, 9), label = k)
    # Bins tile the axis without gaps.
    if (nrow(g) > 1) {
      expect_equal(g$lower[-1], g$upper[-nrow(g)], tolerance = tol, label = k)
    }
  }
})

test_that("hist_bins reproduces the red-gene histograms saved in expected/plot_bins.csv", {
  skip_if_not(file.exists(expected_path("plot_bins.csv")),
              "tests/expected/plot_bins.csv is not present")
  ex <- expected("plot_bins.csv")
  # The fixture generator names each histogram in one `plot` column, e.g.
  # "G01_observed" or "G01_amy_example_scaled"; split that into gene/run/layer.
  if ("plot" %in% names(ex) && !"run" %in% names(ex)) {
    ex <- ex[grepl("^G\\d+_", ex$plot), , drop = FALSE]
    ex$gene <- sub("_.*$", "", ex$plot)
    ex$run <- ifelse(grepl("amy_example", ex$plot), "amy_example", "observed")
    ex$layer <- ifelse(grepl("_scaled$", ex$plot), "scaled", ifelse(grepl("_logged$", ex$plot), "logged", "input"))
  }
  run_col <- intersect(c("run", "branch"), names(ex))[1]
  layer_col <- intersect(c("layer", "panel", "values", "stage"), names(ex))[1]
  gene_col <- intersect(c("gene", "feature_id", "feature"), names(ex))[1]
  skip_if(any(is.na(c(run_col, layer_col, gene_col))),
          "plot_bins.csv has no run/layer/gene columns to recompute from")

  values_for <- function(run, layer, gene) {
    branch <- if (grepl("amy|adjust", run, ignore.case = TRUE)) amy_branch() else obs_branch()
    tr <- trace_gene(branch, gene, 60)
    l <- tolower(layer)
    col <- if (grepl("log", l)) "logged" else if (grepl("scal", l)) "scaled" else
      if (grepl("input|observ|count|raw|adjust", l)) "input" else NA
    if (is.na(col)) return(NULL)
    stats::setNames(as.numeric(tr[[col]]), tr$barcode)
  }

  checked <- 0L
  groups <- unique(ex[c(run_col, layer_col, gene_col)])
  for (i in seq_len(nrow(groups))) {
    run <- groups[[run_col]][i]
    layer <- groups[[layer_col]][i]
    gene <- groups[[gene_col]][i]
    if (!gene %in% classroom_gene_ids) next
    v <- values_for(run, layer, gene)
    if (is.null(v)) next
    want <- ex[ex[[run_col]] == run & ex[[layer_col]] == layer &
                 ex[[gene_col]] == gene, , drop = FALSE]
    want <- want[order(want$lower), , drop = FALSE]
    breaks <- c(want$lower, want$upper[nrow(want)])
    got <- hist_bins(v, breaks)
    label <- paste(run, layer, gene)
    expect_identical(as.integer(got$count), as.integer(want$count), label = label)
    got_m <- lapply(split_members(got$members), sort)
    want_m <- lapply(split_members(want$members), sort)
    expect_identical(got_m, want_m, label = label)
    checked <- checked + 1L
  }
  if (checked == 0L) skip("no gene-level histograms in plot_bins.csv to recompute")
})
