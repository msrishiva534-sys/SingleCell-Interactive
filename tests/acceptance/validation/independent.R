# Independent reference checker, written in base R. No application functions, caches, or optional packages.
# Rscript --vanilla independent.R input.tsv [output_prefix]
# Rscript --vanilla independent.R --self-test
# Input has one row per cell and scenario, with literal NA for unknown truth or cluster.
# Restrict both partitions to the same labeled cells. Report all excluded rows for auditing.
options(digits = 16, stringsAsFactors = FALSE)

# Validate a complete file before producing any scores. Use character identifiers, preserving leading zeros.
validate <- function(d) {
  required <- c("scenario", "barcode", "truth", "cluster")
  if (!nrow(d) || anyDuplicated(names(d)) || !all(required %in% names(d)))
    stop("Expected at least one row and unique scenario, barcode, truth, cluster columns.")
  for (field in required) {
    value <- d[[field]]
    if (!is.character(value) || any(!nzchar(trimws(value[!is.na(value)]))))
      stop("Use text in ", field, ". Use NA for unknown truth or cluster.")
  }
  if (anyNA(d$scenario) || anyNA(d$barcode)) stop("Missing scenario or barcode.")
  if (anyDuplicated(d[c("scenario", "barcode")])) stop("Repeated barcode within a scenario.")
  invisible(TRUE)
}

# Construct a sparse contingency table. Each occupied bin is one truth-class and predicted-cluster pair.
# Bins with no shared cells cannot maximize Jaccard because each scored class has at least one member.
agreement <- function(d) {
  known <- !is.na(d$truth)
  assigned <- !is.na(d$cluster)
  score <- known & assigned
  n <- sum(score)
  truth <- d$truth[score]
  cluster <- d$cluster[score]
  classes <- unique(truth)                                             # Sort-free labels from the observed set.
  groups <- unique(cluster)
  i <- match(truth, classes)
  j <- match(cluster, groups)
  row_n <- tabulate(i, length(classes))                                 # Counts of evaluated cells in each true class.
  col_n <- tabulate(j, length(groups))                                  # Counts of evaluated cells in each cluster.
  tag <- if (n) paste(i, j, sep = "/") else character()                 # Integer pairs preserve punctuation in labels.
  first <- !duplicated(tag)
  count <- tabulate(match(tag, tag[first]), sum(first))                 # The nonzero entries of the contingency table.
  stopifnot(sum(count) == n, sum(row_n) == n, sum(col_n) == n)

  # Count unordered pairs by how the two partitions place them. Double precision prevents integer overflow.
  pairs <- function(size) sum(as.double(size) * (size - 1) / 2)
  total <- pairs(n)
  a <- pairs(count)                                                     # Together in both.
  b <- pairs(row_n) - a                                                 # Together only in truth.
  c_only <- pairs(col_n) - a                                            # Together only in fitted clusters.
  apart <- total - a - b - c_only                                       # Different groups in both.
  # Algebraic pair-count form of the Hubert-Arabie ARI. A zero denominator provides no adjusted range.
  den <- (a + b) * (b + apart) + (a + c_only) * (c_only + apart)
  ari <- if (den > 0) 2 * (a * apart - b * c_only) / den else NA_real_

  # Keep every group attaining the best overlap for its class. One cluster may be best for several classes.
  r <- i[first]
  k <- j[first]
  union <- row_n[r] + col_n[k] - count
  jac <- count / union
  keep <- if (n) jac == ave(jac, r, FUN = max) else logical()
  r <- r[keep]
  k <- k[keep]
  multiplicity <- tabulate(r, length(classes))
  stopifnot(all(multiplicity >= 1))
  shared <- count[keep]
  label <- d$scenario[1L]
  # Full-cohort totals separate unknown labels from known nonmembers when computing precision.
  class_n <- tabulate(match(d$truth, classes), length(classes))
  group_n <- tabulate(match(d$cluster, groups), length(groups))
  detail <- data.frame(scenario = rep(label, length(r)), truth = classes[r], cluster = groups[k],
    ties = multiplicity[r], tied = multiplicity[r] > 1L, truth_total = class_n[r], cluster_total = group_n[k],
    n_truth = row_n[r], n_cluster = col_n[k], shared = shared, union = union[keep],
    jaccard = jac[keep], precision = shared / col_n[k], recall = shared / row_n[r])
  # Give each class one vote. Ties share that vote and remain identifiable in the detailed table.
  macro <- function(x, reducer = mean) {
    if (!length(classes)) return(NA_real_)
    mean(vapply(split(x, r), reducer, numeric(1L)))
  }
  summary <- data.frame(scenario = label, n_total = nrow(d), n_known = sum(known), n_assigned = sum(assigned),
    unknown_truth = sum(!known), unknown_cluster = sum(!assigned), unknown_both = sum(!known & !assigned),
    n_scored = n, coverage = n / nrow(d), classes = length(classes), clusters = length(groups),
    classes_unscored = length(unique(d$truth[known])) - length(classes),
    clusters_unscored = length(unique(d$cluster[assigned])) - length(groups),
    total_pairs = total, truth_pairs = a + b, cluster_pairs = a + c_only, shared_pairs = a,
    ari = ari, tied_classes = sum(multiplicity > 1L), macro_jaccard = macro(detail$jaccard),
    macro_precision = macro(detail$precision), macro_recall = macro(detail$recall),
    macro_precision_min = macro(detail$precision, min), macro_precision_max = macro(detail$precision, max),
    macro_recall_min = macro(detail$recall, min), macro_recall_max = macro(detail$recall, max))
  # Component bounds describe possible tie choices separately. Their endpoints need not be jointly attainable.
  list(summary = summary, classes = detail)
}

# Run scenarios independently. Callers who compare two analyses must separately confirm matched cohorts.
evaluate <- function(d) {
  validate(d)
  groups <- split(seq_len(nrow(d)), match(d$scenario, unique(d$scenario)))
  result <- lapply(groups, function(rows) agreement(d[rows, , drop = FALSE]))
  combine <- function(key) do.call(rbind, lapply(result, "[[", key))
  list(summary = combine("summary"), classes = combine("classes"))
}

# Small hand-checkable fixtures. These are implementation checks and contain no empirical measurements.
self_test <- function() {
  case <- function(name, truth, cluster) data.frame(scenario = name, barcode = sprintf("%03d", seq_along(truth)),
    truth = truth, cluster = cluster)
  equal <- function(x, value) stopifnot(isTRUE(all.equal(unname(x), value, tolerance = 1e-13)))
  clean <- case("renamed", c("a","a","b","b"), c("y","y","x","x"))
  crossed <- case("crossed", clean$truth, c("x","y","x","y"))
  x <- evaluate(rbind(clean, crossed))
  equal(x$summary$ari, c(1, -0.5))                                    # Four pairs disagreed out of six total.
  equal(x$summary$macro_jaccard, c(1, 1/3))
  stopifnot(nrow(x$classes) == 6L, all(x$classes$tied[x$classes$scenario == "crossed"]))
  cat("PASS renamed and crossed partitions, including negative ARI and both two-way ties\n")

  # A ties between the one-cell and five-cell candidates. For B, only the five-cell candidate wins.
  mixed <- case("tie", c("a","a","a","b","b","b","b"), c("1","2","2","2","2","2","3"))
  x <- evaluate(mixed)
  a <- subset(x$classes, truth == "a")
  equal(a$shared, c(1L, 2L))
  equal(a$union, c(3L, 6L))
  equal(a$precision, c(1, 2/5))
  equal(a$recall, c(1/3, 2/3))
  s <- x$summary
  equal(s$ari, -4/73)                                               # Pair counts 4 together, 5 truth-only, 6 fitted-only, 6 apart.
  equal(s$macro_jaccard, 5/12)                                       # Average of 1/3 and 1/2.
  equal(s$macro_precision, 13/20)                                    # Average of (1+2/5)/2 and 3/5.
  equal(s$macro_recall, 5/8)                                         # Average of (1/3+2/3)/2 and 3/4.
  equal(c(s$macro_precision_min, s$macro_precision_max), c(1/2, 4/5))
  equal(c(s$macro_recall_min, s$macro_recall_max), c(13/24, 17/24))
  cat("PASS tied Jaccard, unequal numerators, one vote per class and separate precision/recall bounds\n")

  # Unknown labels and missing assignments must not create fictitious classes or false positives.
  missing <- case("missing", c("a","a","b","b",NA,"c",NA), c("1","1","2","2","1",NA,NA))
  x <- evaluate(missing)
  stopifnot(x$summary$n_scored == 4, x$summary$unknown_truth == 2, x$summary$unknown_cluster == 2,
            x$summary$unknown_both == 1, x$summary$classes_unscored == 1,
            x$classes$cluster_total[1L] == 3, x$classes$n_cluster[1L] == 2)
  equal(x$summary$coverage, 4/7)
  equal(x$summary$ari, 1)
  equal(x$summary$macro_precision, 1)
  cat("PASS known-label denominator, cluster coverage and missing-value accounting\n")

  na <- case("na", NA_character_, "x")
  one <- case("one", "a","x")
  flat <- case("flat", c("a","a"), c("x","x"))
  singleton <- case("singletons", c("a","b"), c("x","y"))
  merged <- case("merged", clean$truth, rep("x", 4))
  x <- evaluate(rbind(na, one, flat, singleton, merged))
  stopifnot(all(is.na(x$summary$ari[1:4])), is.na(x$summary$macro_jaccard[1]), x$summary$ari[5] == 0,
            x$summary$macro_precision[5] == 1/2, x$summary$macro_recall[5] == 1,
            nrow(evaluate(na)$classes) == 0)
  cat("PASS undefined adjusted ranges, no labels and total merger\n")
  reject <- function(y) stopifnot(inherits(try(evaluate(y), silent = TRUE), "try-error"))
  reject(rbind(clean, clean[1L, ]))
  reject(transform(clean, barcode = NA_character_))
  reject(transform(clean, cluster = " "))
  cat("PASS duplicate barcodes, missing keys and empty labels rejected\n")
}

args <- commandArgs(trailingOnly = TRUE)
if (identical(args, "--self-test")) {
  self_test()
} else {
  if (!length(args) || length(args) > 2L) stop("Usage: Rscript --vanilla independent.R input.tsv [output_prefix]")
  d <- read.delim(args[1L], header = TRUE, check.names = FALSE, colClasses = "character", fill = FALSE,
                  na.strings = "NA", quote = "\"", comment.char = "", fileEncoding = "UTF-8")
  x <- evaluate(d)
  prefix <- if (length(args) == 2L) args[2L] else sub("[.]tsv$", "", args[1L], ignore.case = TRUE)
  for (key in c("summary", "classes")) {
    target <- paste0(prefix, "-", key, ".tsv")
    write.table(x[[key]], target, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    cat("Wrote", nrow(x[[key]]), "rows to", target, "\n")
  }
  print(x$summary[c("scenario", "n_scored", "ari", "macro_jaccard", "macro_precision", "macro_recall")],
        row.names = FALSE, digits = 8)
}
