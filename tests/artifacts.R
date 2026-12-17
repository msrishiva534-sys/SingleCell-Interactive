# Run at the project root: Rscript --vanilla tests/artifacts.R
# Acceptance E01, E03, E04 and the ambient tester arithmetic. Package runs
# (SoupX, DecontX, scDblFinder) use the bundled PBMC 1k cells and its own empty
# droplets. A missing package is reported as SKIP, never replaced.
user_lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_lib) && dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
suppressPackageStartupMessages(library(shiny))
for (file in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(file)
fx <- function(name) utils::read.delim(file.path("tests", "acceptance", "fixtures", name), stringsAsFactors = FALSE)
near <- function(a, b, tol = 1e-12) isTRUE(all(abs(a - b) < tol))
skip <- function(what, why) cat("SKIP", what, "·", why, "\n")

# E01 · trade-off arithmetic from fixtures.
sig <- fx("signal.tsv"); cor <- fx("corrections.tsv")
on <- c("on_1", "on_2"); off <- c("off_1", "off_2")
m <- sig$feature_id == "marker"
before_on <- sum(sig[m, on]); before_off <- sum(sig[m, off])
sel <- cor[cor$scenario == "selective", ]; agg <- cor[cor$scenario == "aggressive", ]
# Corrections describe the marker after correction; "on" cells express it, "off" cells should not.
t_sel <- pl_tradeoff(before_on, sum(sel[, on]), before_off, sum(sel[, off]))
t_agg <- pl_tradeoff(before_on, sum(agg[, on]), before_off, sum(agg[, off]))
stopifnot(near(t_sel$off_drop, 1 - 2 / 10), near(t_sel$on_retained, 98 / 100),
          near(t_agg$off_drop, 1), near(t_agg$on_retained, 10 / 100))
stopifnot(is.na(pl_tradeoff(0, 0, 0, 0)$off_drop), is.na(pl_tradeoff(0, 0, 0, 0)$on_retained))
cat("PASS E01 selective 80% off-target drop / 98% retention, aggressive 100% / 10%, zero baseline undefined\n")

# Ambient tester: rho from markers, absent-from-background marker, preview never exceeds observed.
cnt <- Matrix::Matrix(c(10, 0, 90, 0, 5, 95, 0, 0), 4, 2, sparse = TRUE,
                      dimnames = list(c("mk", "gA", "gB", "absent"), c("c1", "c2")))
bg <- Matrix::Matrix(c(1, 0, 9, 0, 2, 1, 7, 0), 4, 2, sparse = TRUE, dimnames = list(rownames(cnt), c("e1", "e2")))
soup <- pl_soup_profile(bg)
stopifnot(soup$droplets == 2L, near(soup$share[["mk"]], 3 / 20))
e <- pl_rho_from_markers(cnt, "c1", "mk", soup)
stopifnot(near(e$rho, 10 / (0.15 * 100)))
stopifnot(is.na(pl_rho_from_markers(cnt, "c1", "absent", soup)$rho))
pv <- pl_ambient_preview(cnt, soup, 0.2)
stopifnot(all(pv >= 0), all(pv <= cnt), near(pv["mk", "c1"], 10 - 0.15 * 0.2 * 100))
stopifnot(identical(pl_soup_proxy(cnt)$droplets, 0L), grepl("proxy", pl_soup_proxy(cnt)$source))
stopifnot(inherits(try(pl_ambient_preview(cnt, soup, 1), silent = TRUE), "try-error"))
cat("PASS ambient tester: rho = 10 / (0.15 × 100), absent marker gives no estimate, preview floored and capped, proxy labelled\n")

# E03 · detector evaluation with and without truth.
d <- fx("doublets.tsv")
a <- pl_detector_eval(d$method_A == 1, d$truth == 1); b <- pl_detector_eval(d$method_B == 1, d$truth == 1)
stopifnot(a$flagged == 2L, b$flagged == 2L, a$precision == 1, a$recall == 1, b$precision == 0, b$recall == 0)
nt <- pl_detector_eval(d$method_A == 1)
stopifnot(is.null(nt$precision), is.null(nt$recall), nt$flagged == 2L)
cat("PASS E03 both flag 2/10; with truth A precision = recall = 2/2, B 0/2; without truth no precision or recall\n")

# E04 · simulated doublet records parents and counts; unknown chemistry gives no vendor curve.
x <- read_counts_mex("data/examples/pbmc1k_v3/filtered_feature_bc_matrix")
counts <- x$counts
dbl <- pl_simulate_doublet(counts, colnames(counts)[1], colnames(counts)[2])
stopifnot(identical(dbl$parents, colnames(counts)[1:2]), dbl$total == sum(dbl$parent_totals),
          dbl$detected <= sum(dbl$parent_detected), identical(ncol(counts), 1222L))
stopifnot(inherits(try(pl_simulate_doublet(counts, "a", "a"), silent = TRUE), "try-error"))
ex <- pl_expected_multiplets(1222, "10x 3' v3")
stopifnot(near(ex$rate, 0.008 + (0.016 - 0.008) * 222 / 1000, 1e-12))
stopifnot(is.na(pl_expected_multiplets(1222, "Unknown")$rate), is.na(pl_expected_multiplets(20000, "10x 3' v3")$rate))
cat(sprintf("PASS E04 parents recorded, total = parent sum, simulation never added to the matrix; v3 rate at 1,222 cells = %.4f%%; unknown chemistry has no curve\n",
            100 * ex$rate))

# Package runs on PBMC 1k with its matched empty droplets.
bgx <- read_counts_mex("data/examples/pbmc1k_v3/background_droplets_1_99")$counts
stopifnot(identical(rownames(bgx), rownames(counts)))
keep <- Matrix::colSums(counts) > 0
# Fix the input partition as well as the independent rounding seed.
set.seed(42L)
cl <- stats::setNames(as.character(stats::kmeans(log1p(t(as.matrix(counts[order(-Matrix::rowSums(counts))[1:500], ]))),
                                                 8, nstart = 3, iter.max = 50)$cluster), colnames(counts))
if (requireNamespace("SoupX", quietly = TRUE)) {
  # The correction should not consume the session's random stream.
  set.seed(317L)
  previous <- .Random.seed
  s <- pl_run_soupx(counts, bgx, cl)
  stopifnot(identical(previous, .Random.seed), identical(s$settings$seed, 42L))
  # Even after an unrelated random draw, replaying the recorded seed must restore every entry.
  invisible(runif(3L))
  again <- pl_run_soupx(counts, bgx, cl, seed = s$settings$seed)
  stopifnot(identical(again$corrected, s$corrected), identical(again$rho, s$rho))
  stopifnot(is.finite(s$rho), s$rho >= 0, s$rho < 1, identical(dimnames(s$corrected), dimnames(counts)),
            all(s$corrected@x >= 0), sum(s$corrected) <= sum(counts))
  stopifnot(inherits(try(pl_run_soupx(counts, NULL, cl), silent = TRUE), "try-error"))
  cat(sprintf("PASS SoupX %s autoEstCont rho = %.4f, counts never increase, cell-only input refused\n", s$versions, s$rho))
} else skip("SoupX", "package not installed (tools/setup_annotation.R)")
if (requireNamespace("decontX", quietly = TRUE)) {
  dx <- pl_run_decontx(counts, bgx, cl)
  stopifnot(length(dx$contamination) == ncol(counts), all(dx$contamination >= 0 & dx$contamination <= 1),
            identical(dimnames(dx$corrected), dimnames(counts)))
  cat(sprintf("PASS DecontX %s with background: median contamination %.2f%%\n", dx$versions, 100 * stats::median(dx$contamination)))
} else skip("DecontX", "package not installed (tools/setup_annotation.R)")
if (requireNamespace("scDblFinder", quietly = TRUE)) {
  db <- pl_run_scdblfinder(counts, rep("capture1", ncol(counts)))
  stopifnot(identical(names(db$class), colnames(counts)), all(db$class %in% c("singlet", "doublet")), is.finite(db$threshold))
  # Reject a detector result that would attach another cell's score to an exclusion.
  stale <- db
  stale$score <- rev(stale$score)
  stopifnot(inherits(try(pl_doublet_child(list(id = "parent", retained = colnames(counts)),
    "misaligned", stale, "old"), silent = TRUE), "try-error"))
  cat(sprintf("PASS scDblFinder %s by capture: %d of %d called doublet, threshold %.3f\n", db$versions, sum(db$class == "doublet"),
              ncol(counts), db$threshold))
} else skip("scDblFinder", "package not installed (tools/setup_annotation.R)")

# Child run: parent unchanged, name required.
ch <- pl_child_run("parent-run", "minus doublets", "removal", remove = colnames(counts)[1:3])
stopifnot(identical(ch$parent, "parent-run"), length(ch$remove) == 3L, ncol(counts) == 1222L)
stopifnot(inherits(try(pl_child_run("p", " ", "removal"), silent = TRUE), "try-error"))
cat("PASS child run records parent and removals; an unnamed child is refused\n")
