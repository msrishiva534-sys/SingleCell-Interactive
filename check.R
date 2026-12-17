# Independent numerical check of PDF page 34.   Run:  Rscript check.R
# Recomputes everything from data/classroom with the app's R functions and
# compares it with tests/expected/ (computed separately, in Python).
# Tolerance 1e-8 absolute; counts and IDs must match exactly.

user_lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_lib) && dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f)

tol <- 1e-8
n_ok <- 0; n_fail <- 0
check <- function(desc, cond) {
  if (isTRUE(cond)) { n_ok <<- n_ok + 1; cat("  ok    ", desc, "\n") }
  else { n_fail <<- n_fail + 1; cat("  FAIL  ", desc, "\n") }
}
near <- function(a, b) isTRUE(all(abs(a - b) < tol))
ex <- function(f) utils::read.csv(file.path("tests", "expected", f), stringsAsFactors = FALSE)

cls <- classroom_data("data/classroom")
mt_ids <- cls$features$feature_id[cls$features$is_mt]

cat("\nLoad both formats\n")
mex <- read_counts_mex("data/classroom/mex", mt_ids = mt_ids)
check("CSV and gzipped MEX agree by ID", identical(dimnames(cls$counts), dimnames(mex$counts)) &&
        identical(as.matrix(cls$counts), as.matrix(mex$counts)))
check("shape 25 x 10, sum 98, 77 nonzeros", identical(dim(cls$counts), c(25L, 10L)) && sum(cls$counts) == 98 &&
        Matrix::nnzero(cls$counts) == 77)

cat("\nBackground pool\n")
g <- cls$bg_practice_genes; gm <- as.matrix(g[, -1]); rownames(gm) <- g$feature_id
s100 <- soup_profile(cls$bg_practice_totals, gm, c(0, 100))
s25 <- soup_profile(cls$bg_practice_totals, gm, c(0, 25))
check("(0, 100): C, D, F, G give 37 / 74 red", identical(sort(s100$selected), c("C", "D", "F", "G")) &&
        s100$gene_sums[["G01"]] == 37 && s100$pooled_total == 74)
check("(0, 25): C, D, F give 20 / 43", identical(sort(s25$selected), c("C", "D", "F")) &&
        s25$gene_sums[["G01"]] == 20 && s25$pooled_total == 43)
share <- sum(cls$bg_classroom[cls$bg_classroom$feature_id == "G03", -1]) / sum(cls$bg_classroom[, -1])
ca <- cls$class_a
check("Class A: 20% with no owned orange, 12% with four",
      near(estimate_contamination(sum(ca$orange), 0, share, sum(ca$total))$fraction, 0.20) &&
        near(estimate_contamination(sum(ca$orange), 4, share, sum(ca$total))$fraction, 0.12))

cat("\nVerify candidate set\n")
run <- run_pipeline(cls)
tot <- Matrix::colSums(cls$counts)
check("nine candidates, 97 counts", length(run$candidates) == 9 && sum(tot[run$candidates]) == 97)
check("totals 6, 12, 10, 8, 9, 7, 3, 28, 14 in matrix order", identical(unname(tot[run$candidates]), c(6, 12, 10, 8, 9, 7, 3, 28, 14)))
el <- ex("qc_limits.csv")
for (k in seq_len(nrow(run$limits))) {
  m <- run$limits$metric[k]; e <- el[el$metric == m, ]
  check(sprintf("limits for %-5s agree with unrounded expected values", m),
        near(run$limits$median[k], e$median) && near(run$limits$mad[k], e$mad) &&
          (is.na(run$limits$lower[k]) && is.na(e$lower) || near(run$limits$lower[k], e$lower)) && near(run$limits$upper[k], e$upper))
}
em <- ex("qc_metrics.csv")
check("per-bag QC metrics match expected", all(vapply(c("total", "genes", "mt", "topk_sum", "log1p_total", "log1p_genes", "mt_logodds", "topk_pct", "mt_pct"),
                                                      function(c) near(run$metrics[[c]], em[[c]]), logical(1))))

cat("\nCheck decisions\n")
fl <- run$flags
check("Nora alone satisfies the MT rule", identical(fl$barcode[fl$flag_mt], "Nora"))
check("no other metric flags a candidate", !any(fl$flag_total | fl$flag_genes | fl$flag_topk))
check("Bag X passes numeric QC but has a known doublet label", !fl$flagged[fl$barcode == "BagX"] &&
        !run$review$keep[run$review$barcode == "BagX"] && grepl("doublet", run$review$reasons[run$review$barcode == "BagX"]))

cat("\nCheck retained data\n")
amy <- run_pipeline(cls, list(amy_example = TRUE))
check("seven columns, 80 original counts", identical(run$retained, c("Bob", "Joe", "Amy", "Mia", "Lee", "Sam", "Tess")) && sum(run$branch) == 80)
check("Amy's demonstration gives 78 counts and 62 nonzero entries", sum(amy$branch) == 78 && Matrix::nnzero(amy$branch) == 62)
check("restoring observed data returns all original entries", identical(as.matrix(run_pipeline(cls)$branch), as.matrix(cls$counts[, run$retained])))

cat("\nFollow red\n")
red <- trace_gene(run$branch, "G01", 60); red_a <- trace_gene(amy$branch, "G01", 60)
v <- function(t, b, col = "scaled") t[[col]][t$barcode == b]
check("Bob and Joe both reach 20", near(v(red, "Bob"), 20) && near(v(red, "Joe"), 20))
check("Sam reaches 17.142857", near(v(red, "Sam"), 120 / 7) && abs(v(red, "Sam") - 17.142857) < 1e-6)
check("Amy toggles between 12 and 7.5", near(v(red, "Amy"), 12) && near(v(red_a, "Amy"), 7.5))
check("natural log1p of 20 is 3.044522438", abs(v(red, "Bob", "logged") - 3.044522438) < 1e-9)

cat("\nFollow amber\n")
amb <- trace_gene(run$branch, "G04", 60); amb_a <- trace_gene(amy$branch, "G04", 60)
check("Amy's amber count stays 1 while normalized value moves 6 -> 7.5",
      v(amb, "Amy", "input") == 1 && v(amb_a, "Amy", "input") == 1 && near(v(amb, "Amy"), 6) && near(v(amb_a, "Amy"), 7.5))
check("no other barcode changes with fixed target 60", identical(compare_runs(stats::setNames(amb$scaled, amb$barcode),
                                                                         stats::setNames(amb_a$scaled, amb_a$barcode))$changed, "Amy"))

cat("\nChange the target\n")
med_o <- run_pipeline(cls, list(target_rule = "median")); med_a <- run_pipeline(cls, list(target_rule = "median", amy_example = TRUE))
check("median targets 9 (observed) and 8 (Amy example)", med_o$target == 9 && med_a$target == 8)
ra <- trace_gene(med_a$branch, "G01", med_a$target)
check("at adjusted median depth 8, Bob and Joe each reach 8 / 3", near(v(ra, "Bob"), 8 / 3) && near(v(ra, "Joe"), 8 / 3))
s60 <- normalize_counts(amy$branch, 60)$scaled; s8 <- normalize_counts(med_a$branch, 8)$scaled
check("recomputing the median changes every nonzero value", all(abs(s60@x - s8@x) > tol))

cat("\nCheck distributions\n")
eb <- ex("plot_bins.csv")
same_bins <- function(name, values, breaks) {
  b <- hist_bins(values, breaks); e <- eb[eb$plot == name, ]
  nrow(b) == nrow(e) && near(b$lower, e$lower) && identical(as.integer(b$count), as.integer(e$count)) &&
    identical(ifelse(is.na(e$members), "", e$members), b$members)
}
sv <- function(t, col) stats::setNames(t[[col]], t$barcode)
check("QC totals (width 4) members and counts sum to 9", same_bins("qc_total", stats::setNames(run$metrics$total, run$metrics$barcode), seq(0, 40, 4)))
check("QC log totals (width 0.4) members and counts sum to 9", same_bins("qc_log1p_total", stats::setNames(run$metrics$log1p_total, run$metrics$barcode), seq(0, 4, 0.4)))
check("red observed (width 1) sums to 7", same_bins("G01_observed", sv(red, "input"), 0:5))
check("red after Amy's adjustment (width 1)", same_bins("G01_amy_example", sv(red_a, "input"), 0:5))
check("red scaled to 60 (width 5)", same_bins("G01_amy_example_scaled", sv(red_a, "scaled"), seq(0, 25, 5)))
check("red log transformed (width 0.5), zeros included", same_bins("G01_amy_example_logged", sv(red_a, "logged"), seq(0, 3.5, 0.5)))

cat("\nHandle edge cases\n")
x <- c(a = 1, b = 2, c = 3, d = 4, e = 5)
m <- stats::median(x); d <- stats::mad(x, constant = 1)
check("an exact cutoff passes", !(5 > m + 2 * d) && !(1 < m - 2 * d))
check("one MT condition alone does not flag", !any(fl$flag_mt & !(fl$flag_mt_relative & fl$flag_mt_pct)) &&
        any(fl$flag_mt_pct & !fl$flag_mt))
z <- Matrix::Matrix(c(rep(c(5, 0), 8), 9, 0), 2, 9, sparse = TRUE, dimnames = list(c("G1", "M1"), paste0("c", 1:9)))
zm <- qc_metrics(z, c(FALSE, TRUE)); zf <- qc_flags(zm, qc_limits(zm))
check("zero MAD prompts review instead of automatic exclusion", !any(zf$flagged) && zf$needs_review[9])
check("a zero-total column cannot be normalized", inherits(try(normalize_counts(Matrix::Matrix(c(1, 0, 0, 0), 2, 2, sparse = TRUE,
                                                                        dimnames = list(c("G1", "G2"), c("ok", "zero"))), 60), silent = TRUE), "try-error"))

cat("\nReplay and compare\n")
r2 <- run_pipeline(cls)
check("same source and settings give identical IDs, flags, distributions and traces",
      identical(run$retained, r2$retained) && identical(run$flags, r2$flags) && identical(run$limits, r2$limits) &&
        identical(trace_gene(run$branch, "G01", 60), trace_gene(r2$branch, "G01", 60)))
cmp <- compare_runs(sv(trace_gene(cls$counts[, run$candidates], "G01", 60), "scaled"), sv(red, "scaled"))
check("removed barcode is distinguished from a retained zero", "Nora" %in% cmp$removed && "Mia" %in% cmp$shared && v(red, "Mia") == 0)

cat("\nGene trace: 25 genes x 7 bags x 2 runs\n")
ct <- ex("cell_trace.csv")
mine <- do.call(rbind, lapply(list(observed = run, amy_example = amy), function(r) {
  do.call(rbind, lapply(rownames(cls$counts), function(gn) cbind(feature_id = gn, trace_gene(r$branch, gn, 60))))
}))
mine$run <- rep(c("observed", "amy_example"), each = 25 * 7)
key <- function(d) paste(d$run, d$feature_id, d$barcode)
ct <- ct[match(key(mine), key(ct)), ]
check("350 rows", nrow(mine) == 350 && !anyNA(ct$scaled))
check("inputs, totals, scaled and logged values all match", identical(as.numeric(mine$input), as.numeric(ct$input)) &&
        near(mine$total, ct$total) && near(mine$scaled, ct$scaled) && near(mine$logged, ct$logged))

cat(sprintf("\n%d checks passed, %d failed\n", n_ok, n_fail))
if (n_fail) quit(status = 1)
