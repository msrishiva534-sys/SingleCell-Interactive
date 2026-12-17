# Run at the project root: Rscript --vanilla tests/graph-math.R
# Acceptance C02-C06 for the graph layer. Requires uwot and igraph.
user_lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_lib) && dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
suppressPackageStartupMessages(library(shiny))
for (file in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(file)
if (!requireNamespace("uwot", quietly = TRUE) || !requireNamespace("igraph", quietly = TRUE)) {
  cat("SKIP graph layer: uwot or igraph unavailable\n"); quit(status = 0)
}
fx <- function(...) file.path("tests", "acceptance", ...)
read_tsv <- function(name) utils::read.delim(fx("fixtures", name), stringsAsFactors = FALSE, check.names = FALSE)
read_ref <- function(name) utils::read.csv(fx("from-runner", name), stringsAsFactors = FALSE, check.names = FALSE)
near <- function(x, y, tol = 1e-8) stopifnot(length(x) == length(y), max(abs(x - y)) < tol)

# C02 · exact search, self excluded by position, zero distance kept, input-order ties.
s <- read_tsv("scores.tsv")
x <- as.matrix(s[, -1]); rownames(x) <- s$barcode
nn <- pl_knn(x, 2)
stopifnot(identical(s$barcode[nn$idx[1, ]], c("B", "C")), nn$dist[1, 1] == 0, nn$dist[1, 2] == 5,
          length(nn$idx) == 10L, "A" %in% nn$boundary_ties)
big <- pl_knn(x, 99)
stopifnot(big$k == 4L, big$requested == 99L)
stopifnot(inherits(try(pl_knn(x, 2, "cosine"), silent = TRUE), "try-error"))
cat("PASS C02 exact neighbors, zero distance, ties, effective k\n")

# C03 · classroom recorded scores and weights.
cs <- read_ref("classroom-scores.csv")
ce <- read_ref("classroom-neighbors.csv")
cx <- as.matrix(cs[, -1]); rownames(cx) <- cs$barcode
g <- pl_graph(cx, ncol(cx), 3)
e <- pl_graph_edges(g)
stopifnot(nrow(e) == 21L, identical(e$neighbor[e$barcode == "Amy"], c("Tess", "Sam", "Lee")))
near(sum(e$directed[e$barcode == "Amy"]), 2, 1e-4)
m <- merge(e, ce, by = c("barcode", "neighbor"), suffixes = c("", ".ref"))
stopifnot(nrow(m) == 21L)
near(m$distance, m$distance.ref, 1e-6); near(m$directed, m$directed.ref, 1e-5)
near(m$union, m$union.ref, 1e-5)
cat("PASS C03 classroom: 21 directed links, Amy -> Tess, Sam, Lee, weights sum to 2\n")

# C04 · PBMC recorded runner: 80 x 15, nearest neighbor and union a + b - ab.
ps <- read_ref("pbmc-scores.csv")
pe <- read_ref("pbmc-neighbors.csv")
px <- as.matrix(ps[, -1]); rownames(px) <- ps$barcode
g <- pl_graph(px, ncol(px), 15)
e <- pl_graph_edges(g)
stopifnot(nrow(e) == 1200L, all(e$barcode != e$neighbor))
first <- e[e$barcode == "ATGCCAGAACGACT" & e$rank == 1, ]
stopifnot(first$neighbor == "GCAGCTCTGTTTCT", round(first$distance, 4) == 15.9352)
pair <- pl_pair(g, px, "ATGCCAGAACGACT", "GCAGCTCTGTTTCT")
stopifnot(nrow(pair$terms) == 30L, pair$rank == 1L)
near(sqrt(sum(pair$terms$squared)), first$distance, 1e-10)
m <- merge(e, pe, by = c("barcode", "neighbor"), suffixes = c("", ".ref"))
stopifnot(nrow(m) == 1200L)
near(m$distance, m$distance.ref, 1e-6); near(m$directed, m$directed.ref, 1e-5)
near(m$reverse, m$reverse.ref, 1e-5); near(m$union, m$union.ref, 1e-5)
near(e$union, e$directed + e$reverse - e$directed * e$reverse, 1e-12)
cat("PASS C04 PBMC: 1,200 links match the recorded runner, one pair rebuilt from 30 gaps\n")

# C05 · 2D and 3D from the same graph, seeds, min_dist, k.
# Simulate the irlba warning without relying on a particular BLAS or package release.
bad_solve <- "did not converge--results might be invalid!; try increasing maxit or work"
attempts <- character()
solver <- function(method) {
  attempts <<- c(attempts, method)      # Count attempts and verify their order.
  if (method == "auto") warning(bad_solve)
  method                               # Only the second result may be retained.
}
recovered <- pl_umap_start(solver, "spectral", 1)
stopifnot(identical(attempts, c("auto", "svd")), identical(recovered$fit, "svd"),
          identical(recovered$pca_method, "svd"), identical(recovered$warning, bad_solve))
# A second warning, an unrelated error or a budget that forbids SVD must stop the fit.
failed_solve <- function(method) warning(bad_solve)
rejected <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(rejected(pl_umap_start(failed_solve, "spectral", 1)),
          rejected(pl_umap_start(function(method) stop("bad input"), "spectral", 1)),
          rejected(pl_umap_start(solver, "spectral", Inf)),
          rejected(pl_umap_start(solver, "random", 1)))
# The successful default uses the original solver and records no retry.
u2 <- pl_umap_fit(g, px, 2, seed = 42)
u2b <- pl_umap_fit(g, px, 2, seed = 42)
u3 <- pl_umap_fit(g, px, 3, seed = 42)
u43 <- pl_umap_fit(g, px, 2, seed = 43)
u5 <- pl_umap_fit(g, px, 2, seed = 42, min_dist = 0.5)
stopifnot(identical(u2$settings$pca_method, "auto"), is.null(u2$settings$initialization_warning),
          identical(u2$coords, u2b$coords), ncol(u3$coords) == 3L, all(is.finite(u3$coords)),
          identical(rownames(u3$coords), g$ids), !identical(u2$coords, u43$coords),
          !identical(u2$coords, u5$coords), all(u2$shared >= 0 & u2$shared <= 15))
mn <- pl_map_neighbors(g, u2, "ATGCCAGAACGACT")
stopifnot(mn$shared == u2$shared[["ATGCCAGAACGACT"]], nrow(mn$graph) == 15L)
g10 <- pl_graph(px, ncol(px), 10)
ov <- pl_link_overlap(g, g)
stopifnot(ov$total == 1200L, inherits(try(pl_link_overlap(g, pl_graph(px[-1, ], 30, 15)), silent = TRUE), "try-error"))
cat(sprintf("PASS C05 2D/3D fits on one graph · seed 42 local overlap %.1f%% · 3D %.1f%% · pruned %d of %d edges\n",
            100 * sum(u2$shared) / 1200, 100 * sum(u3$shared) / 1200, u2$pruned, u2$edges))

# C06 · Leiden resolutions, renaming, removed cell.
p1 <- pl_leiden(g, 1)
p05 <- pl_leiden(g, 0.5)
p1b <- pl_leiden(g, 1)
stopifnot(identical(p1$membership, p1b$membership), p1$objective == "modularity")
ren <- p1$membership
lv <- unique(ren)
ren[] <- paste0("Z", match(ren, rev(lv)))
cmp <- pl_partition_compare(p1$membership, ren)
stopifnot(cmp$renaming_only, !length(cmp$splits), !length(cmp$merges))
drop <- p1$membership[-1]
cmp2 <- pl_partition_compare(p1$membership, drop)
stopifnot(identical(cmp2$only_a, g$ids[1]), length(cmp2$common) == 79L)
cmp3 <- pl_partition_compare(p05$membership, p1$membership)
o <- pl_group_overlap(c("A", "B", "C"), c("B", "C", "D"))
stopifnot(o$shared == 2L, o$union == 4L)
# A layout change cannot alter the partition: Leiden reads only the saved graph.
stopifnot(identical(pl_leiden(g, 1)$membership, p1$membership))
cat(sprintf("PASS C06 Leiden: %d groups at 1.0, %d at 0.5 · splits %s · renaming detected\n",
            length(p1$sizes), length(p05$sizes), paste(cmp3$merges, collapse = ",")))

# Markers · compare with stats::wilcox.test on one gene, including zeros.

pb <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")
pb$labels <- blank_labels(pb$barcodes); pb$features$is_mt <- NA
run <- run_pipeline(pb, list(top_k = 20, target_fixed = 10000))
ex <- pl_expression(run)
grp <- names(p1$membership)[p1$membership == "C1"]
mk <- pl_markers(ex$log, grp)
gene <- mk$gene[1]
v <- as.numeric(ex$log[gene, ])
names(v) <- colnames(ex$log)
w <- suppressWarnings(stats::wilcox.test(v[grp], v[setdiff(names(v), grp)], exact = FALSE, correct = TRUE))
near(mk$p[1], w$p.value, 1e-10)
near(mk$U[1], unname(w$statistic), 1e-8)
dots <- pl_dot_stats(ex$counts, ex$log, p1$membership[colnames(ex$counts)], c(gene, "IL7R"))
d1 <- dots[dots$gene == gene & dots$group == "C1", ]
near(d1$mean_log, mean(v[grp]), 1e-12)
near(d1$fraction, mean(as.numeric(ex$counts[gene, grp]) > 0), 1e-12)
cat(sprintf("PASS markers: %s Wilcoxon p = %.6g matches wilcox.test; dot mean includes zeros\n", gene, mk$p[1]))
# Every tested gene, not just the top one.
rest <- setdiff(colnames(ex$log), grp)
ref <- vapply(mk$gene, function(id) {
  y <- as.numeric(ex$log[id, ]); names(y) <- colnames(ex$log)
  suppressWarnings(stats::wilcox.test(y[grp], y[rest], exact = FALSE, correct = TRUE)$p.value)
}, numeric(1))
near(mk$p, unname(ref), 1e-10)
cat(sprintf("PASS markers: all %d tested genes match wilcox.test p-values\n", nrow(mk)))
