# Run Rscript --vanilla tests/normalization-overlap.R from the application root.
# Synthetic edge cases are separate from the final package check on real PBMC observations.
for (file in list.files("R", "[.]R$", full.names = TRUE)) source(file)
failures <- character()
check <- function(label, expr) {
  # Keep the other independent tests running if one assertion fails.
  tryCatch({ force(expr); cat("PASS", label, "\n") }, error = function(e) {
    failures <<- c(failures, label)
    cat("FAIL", label, conditionMessage(e), "\n")
  })
}
reject <- function(expr, pattern) {
  # Require the intended rejection. Missing code or an unrelated error is a failure.
  msg <- tryCatch({ force(expr); "" }, error = conditionMessage)
  if (!grepl(pattern, msg, ignore.case = TRUE)) stop("Expected ", pattern, ", got ", msg)
}

# Each graph stores neighbor positions in its own barcode order.
a <- list(ids = c("A","B","C","D"), idx = rbind(c(2,3),c(1,4),c(4,1),c(1,3)), k = 2L)
b <- list(ids = c("D","B","C","A"), idx = rbind(c(4,2),c(1,4),c(4,2),c(2,1)), k = 2L)
check("directed links preserve IDs across row and rank changes", {
  x <- pl_link_changes(a, b)
  # A keeps B. B keeps A and D despite the swapped rank. C and D each keep A.
  stopifnot(x$links == 8, x$after_links == 8, x$kept == 5, identical(x$rows$barcode, a$ids),
            all(x$rows$kept == c(1,2,1,1)), all(x$rows$before == 2), all(x$rows$after == 2),
            identical(x$lost$A, "C"), identical(x$gained$A, "D"), identical(x$retained$B, c("A","D")))
  # A single total cannot tell us which neighbors changed.
  y <- pl_link_changes(b, a)
  stopifnot(y$kept == x$kept, identical(y$lost$A, "D"), identical(y$gained$A, "C"))
  reversed <- a
  reversed$idx <- a$idx[,2:1]
  stopifnot(pl_link_changes(a, reversed)$kept == 8)
})
check("changed cohort separates unmatched cells from changed links", {
  other <- b
  other$ids[1] <- "E"                                        # D left and E entered the cohort.
  x <- pl_link_changes(a, other)
  stopifnot(identical(x$only_before, "D"), identical(x$only_after, "E"),
            identical(x$rows$barcode, c("A","B","C")), x$links == 4, x$after_links == 4,
            x$kept == 3, !length(x$lost$B), !length(x$gained$A), identical(x$gained$C, "B"))
  other$ids <- letters[1:4]                                # No shared barcodes means no eligible links.
  x <- pl_link_changes(a, other)
  stopifnot(x$kept == 0, x$links == 0, nrow(x$rows) == 0)
})
check("bad source and neighbor identities cannot inflate retention", {
  bad <- a
  bad$ids[1] <- "D"
  reject(pl_link_changes(a, bad), "unique")
  for (invalid in list(c(2,2), c(1,2), c(NA,2), c(0,2), c(5,2), c(2.5,3))) {
    bad <- a
    bad$idx[1,] <- invalid                                 # Duplicate, self, missing, out of range or fractional.
    reject(pl_link_changes(a, bad), "neighbor|link")
  }
})

# The label text is deliberately reused after changing which cells belong together.
old <- c(a = "1", b = "1", c = "2", d = "2")
new <- c(d = "2", a = "1", b = "2", c = "1")
check("splits, mergers, all tied best Jaccard matches and negative ARI", {
  x <- pl_group_changes(old, new)
  t <- x$pairs
  # All four intersections have one cell, each union has three. No pair stays together.
  stopifnot(nrow(t) == 4L, all(t$shared == 1), all(t$union == 3), all(t$jaccard == 1/3),
            all(t$n_before == 2), all(t$n_after == 2), all(t$split & t$merge & t$tied & t$best),
            !x$renaming_only, abs(x$ari + 0.5) < 1e-12)
  # A third group with one cell has a unique best match even when other groups split.
  z <- pl_group_changes(c(old, e = "3"), c(new, e = "extra"))
  e <- z$pairs[z$pairs$before == "3", ]
  stopifnot(nrow(e) == 1, e$best, !e$tied, !e$split, !e$merge, e$jaccard == 1)
})
check("renaming, partial cohorts, empty intersections and undefined agreement", {
  renamed <- c(d = "x", c = "x", b = "y", a = "y")
  x <- pl_group_changes(old, renamed)
  stopifnot(x$renaming_only, x$ari == 1, nrow(x$pairs) == 2L, all(x$pairs$jaccard == 1))
  x <- pl_group_changes(old, c(renamed[-1], e = "z"))
  stopifnot(identical(x$only_before, "d"), identical(x$only_after, "e"),
            length(x$common) == 3, sum(x$pairs$shared) == 3)
  x <- pl_group_changes(old, c(e = "a", f = "b"))
  stopifnot(!nrow(x$pairs), !x$renaming_only, is.na(x$ari))
  singleton <- c(a = "p", b = "q")
  stopifnot(is.na(pl_group_changes(singleton, singleton)$ari),
            is.na(pl_group_changes(old[1], old)$ari), is.na(pl_group_changes(old[1:2], old[1:2])$ari))
  reject(pl_group_changes(old, c(a = "C1", a = "C2")), "unique")
  reject(pl_group_changes(old, c(a = "C1", b = NA)), "membership|cluster|group")
  reject(pl_group_changes(NULL, new), "membership|partition")
})
check("linear partition storage and explicit memory limits", {
  local({
    previous <- options(pencil.phase.max_mib = 16)            # Dense 5000 x 5000 overlaps would exceed this budget.
    on.exit(options(previous))
    m <- setNames(as.character(1:5000), paste0("id", 1:5000))
    stopifnot(nrow(pl_group_changes(m, rev(m))$pairs) == length(m))
    options(pencil.phase.max_mib = 0.0001)
    reject(pl_link_changes(a, b), "memory|MiB")
    reject(pl_group_changes(old, new), "memory|MiB")
  })
})

check("PBMC graph repeat varies only the Leiden seed and preserves session randomness", {
  # Follow the same public count import, feature fit and weighted neighborhood graph as Explore.
  pb <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")
  pb$labels <- blank_labels(pb$barcodes)
  e <- pl_expression(run_pipeline(pb, list(top_k = 20, target_fixed = 10000)))
  f <- pl_features(e, 50)
  fit <- pl_fit(e, f$gene[f$selected], 10L)
  g <- pl_graph(fit$scores, npcs = 5, k = 5, metric = "cosine")
  x <- pl_link_changes(g, g)
  stopifnot(x$links == 400, x$kept == 400, all(lengths(x$lost) == 0L))
  p <- pl_leiden(g, resolution = 0.7, seed = 41L, n_iterations = 3L, beta = 0.02)
  q <- pl_leiden(g, resolution = 0.7, seed = 42L, n_iterations = 3L, beta = 0.02)
  set.seed(26L)
  rng <- .Random.seed
  r <- pl_seed_check(g, p)
  # Independent adjusted Rand calculation from a dense table on this small panel.
  count <- table(p$membership, q$membership)
  np <- sum(choose(rowSums(count), 2))
  nq <- sum(choose(colSums(count), 2))
  expected <- np * nq / choose(sum(count), 2)
  ari <- (sum(choose(count, 2)) - expected) / ((np + nq) / 2 - expected)
  stopifnot(identical(rng, .Random.seed), r$seed == 41, r$repeat_seed == 42, abs(r$ari - ari) < 1e-12,
            r$groups == length(p$sizes), r$repeat_groups == length(q$sizes))
  reject(pl_seed_check(g, NULL), "partition|Leiden")
  p$membership <- p$membership[-1]                            # An incomplete partition cannot anchor a repeat.
  reject(pl_seed_check(g, p), "barcode|member|partition")
})
if (length(failures)) stop(length(failures), " normalization overlap checks failed.", call. = FALSE)
