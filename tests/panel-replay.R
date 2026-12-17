# From SingleCell Interactive run Rscript --vanilla tests/panel-replay.R.
# Public data replay of a post hoc sensitivity exercise. No external files or biological truth labels.
for (f in list.files("R", "[.]R$", full.names = TRUE)) source(f)

# Start from the original TSV independently of the app's count reader and ranking.
path <- "data/examples/pbmc_small.tsv.gz"
raw <- as.matrix(read.delim(path, row.names = 1, check.names = FALSE))
stopifnot(identical(dim(raw), c(230L, 80L)), sum(raw) == 19633)
base <- raw[!rownames(raw) %in% c("PPBP", "PF4"), , drop = FALSE]
anchor <- "ATCATCTGACACCA"
scores <- function(omit) {
  x <- base[!rownames(base) %in% omit, , drop = FALSE]         # Remove rows before any library depths.
  logged <- log1p(sweep(x, 2L, 10000 / colSums(x), "*"))       # The historical fit uses a fixed 10,000 target.
  stopifnot(all(apply(logged, 1L, sd) > 0))                    # Every remaining row fits the 2,000-gene budget.
  prcomp(t(logged), scale. = TRUE, rank. = 30L)$x              # Base R SVD provides an independent geometry.
}
ward <- function(z) cutree(hclust(dist(z), method = "ward.D2"), k = 5L)
ref <- scores(character())
groups <- ward(ref)
nine <- names(groups)[groups == groups[anchor]]                # Freeze IDs before any single-gene refit.
others <- setdiff(colnames(base), nine)
stopifnot(length(nine) == 9L, sum(base[, nine]) == 1438)
gap <- function(id) {
  z <- scores(id)                                             # Each trial gets its own PCA basis.
  sqrt(sum((colMeans(z[nine, ]) - colMeans(z[others, ]))^2))   # Compare centroids within that basis.
}
gaps <- vapply(rownames(base), gap, numeric(1))
ranked <- rownames(base)[order(gaps, seq_along(gaps))]          # Original matrix order settles ties.
panel <- head(ranked, 42L)
stopifnot(identical(panel, pl_platelet_panel()))
cat("PASS 228 separate PCA fits recover all 42 historical IDs in order\n")

# Build the actual application parent, then compare outcomes against independent fits below.
source_data <- read_counts_tsv(path)
source_data$labels <- blank_labels(source_data$barcodes)
run <- run_pipeline(source_data, list(top_k = 20L, target_fixed = 10000))
settings <- list(n = 2000L, npc = 30L, scale = TRUE, seed = 42L)
s <- pl_snapshot(run, pl_identity(source_data), settings, pl_versions())
a <- c(s, pl_compute(pl_payload(s)))
g <- pl_graph(a$fit$scores, 30L, 15L, fit_key = a$key)
p <- pl_leiden(g)
replay <- function(k, draws) {
  args <- pl_panel_args(a, g, p, head(ranked, k), p$membership[[anchor]], TRUE, draws, 42L, 0.1)
  do.call(pl_withhold_study, args)
}

# Direct distance ordering, package fuzzy union and explicit Leiden objective check the production graph.
leiden <- function(z) {
  d <- as.matrix(dist(z))
  diag(d) <- Inf                                               # A cell cannot choose itself as a neighbor.
  idx <- t(apply(d, 1L, function(row) head(order(row, seq_along(row)), 15L)))
  distances <- t(vapply(seq_len(nrow(d)), function(i) d[i, idx[i, ]], numeric(15)))
  nn <- list(idx = cbind(seq_len(nrow(d)), idx), dist = cbind(0, distances))
  sim <- uwot::similarity_graph(nn_method = nn, set_op_mix_ratio = 1, local_connectivity = 1,
                                verbose = FALSE, ret_extra = c("rho", "sigma"))$similarity
  dimnames(sim) <- list(rownames(z), rownames(z))
  graph <- igraph::graph_from_adjacency_matrix(sim, mode = "undirected", weighted = TRUE, diag = FALSE)
  set.seed(42L)
  fit <- igraph::cluster_leiden(graph, objective_function = "modularity", resolution = 1,
                                weights = igraph::E(graph)$weight, beta = 0.01, n_iterations = 2L)
  setNames(as.integer(igraph::membership(fit)), rownames(z))
}
overlap <- function(groups) {
  # Score every group, using stable barcodes even when the best label changes.
  max(vapply(split(names(groups), groups), function(ids)
    length(intersect(nine, ids)) / length(union(nine, ids)), numeric(1)))
}
for (k in c(16L, 17L, 41L, 42L)) {
  x <- replay(k, if (k == 42L) 100L else 1L)                  # Only the final panel needs the full historical controls.
  z <- scores(head(ranked, k))
  direct <- leiden(z)
  stopifnot(setequal(nine, x$members), identical(x$panel$ids, head(ranked, k)),
            identical(x$after, colSums(base[!rownames(base) %in% x$panel$ids, , drop = FALSE])),
            max(x$matches$jaccard) == overlap(direct), max(x$panel$ward$jaccard) == overlap(ward(z)),
            overlap(direct) == (if (k < 17L) 1 else 9 / 19), overlap(ward(z)) == (if (k < 42L) 1 else 9 / 17),
            setequal(names(x$trial)[x$trial == x$trial[[anchor]]], names(direct)[direct == direct[[anchor]]]))
}
stopifnot(sum(x$after[nine]) == 237, x$after[[anchor]] == 10, x$links$kept == 862L)
cat("PASS prefixes 16, 17, 41 and 42 reproduce different Ward and Leiden sensitivity\n")

# Test all 100 actual refits. Equal length allows overlap and can leave much more signal in the nine.
controls <- x$panel$controls$summary
random <- subset(controls, strategy == "random")
remaining <- 1438 - random$removed_in
stopifnot(nrow(random) == 100L, all(random$status == "ok"), all(random$ward == 1), all(random$jaccard == 1),
          min(remaining) == 827, median(remaining) == 1172, max(remaining) == 1386,
          min(random$overlap) == 3L, median(random$overlap) == 8, max(random$overlap) == 16L)
cat("PASS 100 seeded size controls recover all nine but leave 827 to 1,386 counts\n")

# Even the entire disjoint pool cannot remove as many counts as this target at 10% tolerance.
disjoint <- subset(controls, strategy == "matched")
pool <- setdiff(rownames(base), panel)
stopifnot(sum(base[panel, nine]) == 1201, sum(base[pool, nine]) == 237, nrow(disjoint) == 100L,
          all(disjoint$status == "unmatched"), all(disjoint$overlap == 0L),
          all(is.na(disjoint$jaccard)), all(is.na(disjoint$ward)))
cat("PASS impossible disjoint panels remain unmatched without invented overlap scores\n")
