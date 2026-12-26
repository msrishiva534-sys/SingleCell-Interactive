# Explore graph layer: exact neighbors, uwot local weights, UMAP fits, Leiden
# partitions, map overlap, partition comparison and marker rankings.
# Every object is keyed by stable barcode IDs. No Shiny dependencies.

pl_pkg_version <- function(p) {
  if (nzchar(system.file(package = p))) as.character(utils::packageVersion(p)) else "unavailable"
}
pl_graph_versions <- function() {
  c(R = as.character(getRversion()), vapply(c("Matrix", "uwot", "igraph"), pl_pkg_version, character(1)))
}

# Keep library randomness local to one fit. Restore the caller's RNG stream.
pl_with_seed <- function(seed, expr) {
  previous <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (!is.null(previous)) assign(".Random.seed", previous, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  })
  set.seed(seed)
  expr
}

# Exact k nearest other rows. Self is excluded by position, never by distance,
# so a distinct cell at distance zero stays a neighbor. Ties keep input order.
# Candidates come from a blocked cross-product. Each candidate distance is then
# recomputed from the squared component gaps used in the drill-down.
pl_knn <- function(scores, k, metric = c("euclidean", "cosine")) {
  metric <- match.arg(metric)
  x <- as.matrix(scores)
  storage.mode(x) <- "double"
  n <- nrow(x)
  ids <- rownames(x)
  pl_check_ids(ids, "barcodes")
  if (n < 2L) stop("Neighbors need at least two retained cells.")
  if (!ncol(x) || any(!is.finite(x))) stop("Neighbor search needs finite score columns.")
  requested <- pl_integer(k, "Neighbors per cell")
  k <- min(requested, n - 1L)
  if (metric == "cosine") {
    len <- sqrt(rowSums(x^2))
    if (any(len == 0))
      stop(sprintf("Cosine distance needs nonzero score vectors. %s sits at the origin of these PCs.",
                   ids[which(len == 0)[1L]]))
    x <- x / len
  }
  block <- max(8L, min(1024L, floor(pl_memory_limit() * 2^20 / (24 * n))))
  if (n > getOption("pencil.graph.max_cells", 60000))
    stop(sprintf("Exact neighbor search is limited to %s cells in this release.",
                 format(getOption("pencil.graph.max_cells", 60000), big.mark = ",")))
  sq <- rowSums(x^2)
  idx <- matrix(0L, n, k)
  dist <- matrix(0, n, k)
  tie <- logical(n)
  for (start in seq.int(1L, n, by = block)) {
    rows <- start:min(n, start + block - 1L)
    approx <- outer(sq[rows], sq, "+") - 2 * tcrossprod(x[rows, , drop = FALSE], x)
    for (r in seq_along(rows)) {
      i <- rows[r]
      a <- approx[r, ]
      a[i] <- Inf
      kth <- sort(a, partial = k)[k]
      tol <- 1e-9 * (sq[i] + max(sq) + 1)
      cand <- which(a <= kth + tol)
      cand <- cand[cand != i]
      gaps <- x[cand, , drop = FALSE] - rep(x[i, ], each = length(cand))
      exact <- rowSums(gaps^2)
      o <- order(exact, cand)
      take <- o[seq_len(k)]
      idx[i, ] <- cand[take]
      dist[i, ] <- exact[take]
      if (length(o) > k) tie[i] <- exact[o[k + 1L]] == exact[o[k]]
    }
  }
  # Cosine distance on unit vectors is half the squared Euclidean distance.
  dist <- if (metric == "cosine") dist / 2 else sqrt(dist)
  list(idx = idx, dist = dist, ids = ids, k = k, requested = requested, metric = metric,
       boundary_ties = ids[tie], search = "exact, all pairs, input order breaks ties")
}

# Build the directed membership strengths and their fuzzy union. uwot fits the
# per-cell scale. Recompute the weights from its rho and sigma for display.
pl_graph <- function(scores, npcs, k, metric = "euclidean", fit_key = NULL) {
  if (!requireNamespace("uwot", quietly = TRUE))
    stop("The neighbor graph needs the uwot package. Install it locally, then rerun.")
  npcs <- pl_integer(npcs, "PCs used for neighbors")
  if (npcs > ncol(scores)) stop(sprintf("This fit has %d PCs. Choose at most %d for neighbors.", ncol(scores), ncol(scores)))
  # A blocked search still stores every ordered link and the sparse graph weights.
  cells <- as.double(nrow(scores))                        # Avoid overflow when a user requests k near the cell count.
  links <- cells * min(pl_integer(k, "Neighbors per cell"), cells - 1)
  # Reserve indices, distances, directed strengths, fuzzy union and intermediate sparse copies.
  estimate <- (160 * links + 24 * cells * npcs) / 2^20
  if (estimate > pl_memory_limit())                       # Check before allocating the n by k output matrices.
    stop(sprintf("Graph workspace estimate %.1f MiB exceeds %.1f MiB. Request fewer neighbors or cells.",
                 estimate, pl_memory_limit()))
  x <- as.matrix(scores[, seq_len(npcs), drop = FALSE])
  nn <- pl_knn(x, k, metric)
  n <- nrow(x)
  k <- nn$k
  input <- list(idx = cbind(seq_len(n), nn$idx), dist = cbind(0, nn$dist))
  sim <- uwot::similarity_graph(nn_method = input, set_op_mix_ratio = 1, local_connectivity = 1,
                                ret_extra = c("sigma", "rho"), verbose = FALSE)
  rho <- sim$rho
  sigma <- sim$sigma
  i <- rep(seq_len(n), times = k)
  j <- as.vector(nn$idx)
  d <- as.vector(nn$dist)
  w <- exp(-pmax(0, d - rho[i]) / sigma[i])
  W <- Matrix::sparseMatrix(i = i, j = j, x = w, dims = c(n, n), dimnames = list(nn$ids, nn$ids))
  Wt <- Matrix::t(W)
  G <- W + Wt - W * Wt
  G <- Matrix::drop0(methods::as(G, "CsparseMatrix"))
  pkg <- sim$similarity
  dimnames(pkg) <- dimnames(G)
  check <- max(abs(pkg - G))
  if (!is.finite(check) || check > 1e-6)
    stop("The recomputed local weights disagree with uwot. Check the installed uwot version.")
  sums <- as.numeric(Matrix::rowSums(W))
  list(ids = nn$ids, idx = nn$idx, dist = nn$dist, k = k, requested = nn$requested,
       settings = list(npcs = npcs, k = nn$requested, metric = metric), metric = metric,
       rho = stats::setNames(rho, nn$ids), sigma = stats::setNames(sigma, nn$ids),
       W = W, G = G, uwot_difference = check, weight_sums = stats::setNames(sums, nn$ids),
       target_sum = log2(k + 1), boundary_ties = nn$boundary_ties, search = nn$search,
       fit_key = fit_key, versions = pl_graph_versions())
}

pl_graph_key <- function(fit_key, settings) pl_hash(fit_key, settings, pl_graph_versions(), "graph-v1")

# One row per directed link, ordered by cell then rank.
pl_graph_edges <- function(g, rows = seq_along(g$ids)) {
  k <- g$k
  i <- rep(rows, each = k)
  j <- as.vector(t(g$idx[rows, , drop = FALSE]))
  d <- as.vector(t(g$dist[rows, , drop = FALSE]))
  w <- as.numeric(g$W[cbind(i, j)])
  rev <- as.numeric(g$W[cbind(j, i)])
  data.frame(barcode = g$ids[i], neighbor = g$ids[j], rank = rep(seq_len(k), length(rows)),
             distance = d, rho = unname(g$rho[i]), sigma = unname(g$sigma[i]),
             directed = w, reverse = rev, union = w + rev - w * rev,
             stringsAsFactors = FALSE)
}

# Position of one other cell among all n - 1 distances from the selected cell.
pl_pair <- function(g, scores, a, b) {
  ia <- match(a, g$ids)
  ib <- match(b, g$ids)
  if (is.na(ia) || is.na(ib) || ia == ib) stop("Choose two different cells from this graph.")
  x <- as.matrix(scores[g$ids, seq_len(g$settings$npcs), drop = FALSE])
  if (g$metric == "cosine") x <- x / sqrt(rowSums(x^2))
  gaps <- x[ia, ] - x[ib, ]
  terms <- data.frame(component = colnames(x), selected = x[ia, ], other = x[ib, ],
                      gap = gaps, squared = gaps^2, row.names = NULL, stringsAsFactors = FALSE)
  all <- rowSums((x - rep(x[ia, ], each = nrow(x)))^2)
  all[ia] <- Inf
  dist <- sum(terms$squared)
  dist <- if (g$metric == "cosine") dist / 2 else sqrt(dist)
  scale <- if (g$metric == "cosine") all / 2 else sqrt(all)
  rank <- sum(scale < dist) + sum(scale == dist & seq_along(scale) < ib) + 1L
  pos <- match(ib, g$idx[ia, ])
  rho <- unname(g$rho[ia])
  sigma <- unname(g$sigma[ia])
  w <- if (is.na(pos)) 0 else exp(-max(0, dist - rho) / sigma)
  rev <- as.numeric(g$W[ib, ia])
  list(a = a, b = b, terms = terms, distance = dist, rank = rank, others = length(g$ids) - 1L,
       in_list = !is.na(pos), rho = rho, sigma = sigma, directed = w, reverse = rev,
       union = w + rev - w * rev, graph = as.numeric(g$G[ia, ib]), metric = g$metric)
}

# In uwot 0.2.4 and 0.2.5 a disconnected spectral graph can start from scaled PCA.
# irlba may still return numbers when its iterative approximation fails to converge.
pl_umap_start <- function(run, init, svd_mib) {
  # Unwind the failed attempt immediately, before UMAP can optimize unreliable coordinates.
  attempt <- function(method) withCallingHandlers(run(method), warning = function(w) {
    reason <- conditionMessage(w)
    # Leave unrelated package warnings visible to the caller.
    if (!grepl("did not converge|didn't converge|failed to converge", reason, ignore.case = TRUE)) return()
    # Only this known irlba failure can justify retrying the PCA start with a different solver.
    if (method == "auto" && init == "spectral" && startsWith(reason, "did not converge--results might be invalid!"))
      stop(errorCondition(reason, class = "pl_umap_retry"))
    # A second failure or a different convergence warning invalidates the layout.
    stop("UMAP stopped. ", reason, call. = FALSE)
  })
  first <- tryCatch(attempt("auto"), pl_umap_retry = identity) # Preserve the usual successful path.
  if (!inherits(first, "pl_umap_retry")) return(list(fit = first, pca_method = "auto"))
  # Bound the dense retry using the same matrix-copy and workspace allowance as pl_layer_plan.
  if (svd_mib > pl_memory_limit())
    stop("UMAP initialization did not converge. A full SVD exceeds the memory limit. Try Random under Start.")
  # Preserve the reason for the retry even when a background worker owns the console.
  list(fit = attempt("svd"), pca_method = "svd", warning = conditionMessage(first))
}

# Each layout reuses the saved neighbor list, so uwot rebuilds the identical graph.
# uwot then zeroes graph weights below max / n_epochs before optimization. The
# saved graph keeps every edge. Report how many are skipped by the layout only.
pl_umap_fit <- function(g, scores, dims = 2L, seed = 42L, min_dist = 0.1, spread = 1,
                        n_epochs = 500L, init = "spectral") {
  if (!requireNamespace("uwot", quietly = TRUE)) stop("UMAP needs the uwot package.")
  dims <- pl_integer(dims, "Map dimensions", 2L)
  if (!dims %in% 2:3) stop("Choose 2 or 3 map dimensions.")
  seed <- pl_integer(seed, "Seed", 0L)
  n_epochs <- pl_integer(n_epochs, "Epochs")
  if (!is.numeric(min_dist) || !is.numeric(spread) || !is.finite(min_dist) || !is.finite(spread) ||
      spread <= 0 || min_dist < 0 || min_dist > spread)
    stop("Use spread > 0 and 0 ≤ min_dist ≤ spread.")
  if (!init %in% c("spectral", "random")) stop("Choose spectral or random initialization.")
  x <- as.matrix(scores[g$ids, seq_len(g$settings$npcs), drop = FALSE])
  n <- nrow(x)
  if (n < 4L) stop("UMAP needs at least four retained cells.")
  nn <- list(idx = cbind(seq_len(n), g$idx), dist = cbind(0, g$dist))
  # Each attempt starts from the same seed and changes only the solver available for PCA initialization.
  run <- function(method) pl_with_seed(seed, uwot::umap(x, nn_method = nn, n_neighbors = g$k + 1L, n_components = dims,
    init = init, pca_method = method, n_epochs = n_epochs, min_dist = min_dist, spread = spread, seed = seed,
    n_threads = 1L, n_sgd_threads = 1L, set_op_mix_ratio = 1, local_connectivity = 1,
    ret_extra = c("fgraph"), verbose = FALSE))
  # Estimate full SVD memory on the selected PCs, never on the much larger expression matrix.
  svd_mib <- 8 * (10 * as.double(length(x)) + 6 * min(dim(x))^2 + sum(dim(x)) * dims) / 2^20
  start <- pl_umap_start(run, init, svd_mib)
  fit <- start$fit                                    # Only a successful fit reaches the graph checks.
  coords <- fit$embedding
  attr(coords, "scaled:center") <- NULL
  dimnames(coords) <- list(g$ids, paste0("UMAP", seq_len(dims)))
  if (any(!is.finite(coords))) stop("UMAP returned non-finite coordinates. Try another seed or fewer epochs.")
  # uwot returns its graph after pruning. Compare with the same pruning of the saved graph.
  cut <- max(g$G@x) / n_epochs
  kept <- g$G
  kept@x[kept@x < cut] <- 0
  fg <- fit$fgraph
  dimnames(fg) <- dimnames(g$G)
  if (max(abs(Matrix::drop0(fg) - Matrix::drop0(kept))) > 1e-6)
    stop("uwot rebuilt a different graph from the saved neighbors.")
  upper <- Matrix::triu(g$G)
  map_nn <- pl_knn(coords, g$k, "euclidean")
  shared <- vapply(seq_len(n), function(i) length(intersect(g$idx[i, ], map_nn$idx[i, ])), integer(1))
  list(coords = coords, dims = dims, ids = g$ids, k = g$k,
       # after_pca.json exports these settings for each map, including any discarded attempt.
       settings = list(dims = dims, seed = seed, min_dist = min_dist, spread = spread,
                       n_epochs = n_epochs, init = init, pca_method = start$pca_method,
                       initialization_warning = start$warning, irlba_version = pl_pkg_version("irlba")),
       ab = uwot:::find_ab_params(spread, min_dist), prune_cut = cut,
       pruned = sum(upper@x < cut), edges = length(upper@x),
       map_idx = map_nn$idx, map_dist = map_nn$dist, shared = stats::setNames(shared, g$ids),
       versions = pl_graph_versions())
}

# A changed solver version or retry policy invalidates cached maps without invalidating the graph.
pl_umap_key <- function(graph_key, settings) pl_hash(graph_key, settings, pl_graph_versions(), pl_pkg_version("irlba"), "umap-v2")

# Rank every other point by map distance, then compare to the graph list.
pl_map_neighbors <- function(g, u, cell) {
  i <- match(cell, g$ids)
  if (is.na(i)) stop("Choose a cell from this map.")
  y <- u$coords
  md <- sqrt(rowSums((y - rep(y[i, ], each = nrow(y)))^2))
  md[i] <- Inf
  ord <- order(md, seq_along(md))
  map_rank <- integer(length(md))
  map_rank[ord] <- seq_along(ord)
  graph <- data.frame(rank = seq_len(g$k), neighbor = g$ids[g$idx[i, ]], distance = g$dist[i, ],
                      weight = as.numeric(g$W[cbind(i, g$idx[i, ])]),
                      map_distance = md[g$idx[i, ]], map_rank = map_rank[g$idx[i, ]],
                      stringsAsFactors = FALSE)
  graph$in_map <- graph$map_rank <= g$k
  list(graph = graph, map = g$ids[ord[seq_len(g$k)]], shared = sum(graph$in_map), k = g$k)
}

# Directed link retention between two graphs on the same cells.
pl_link_overlap <- function(a, b) {
  if (!identical(a$ids, b$ids)) {
    common <- intersect(a$ids, b$ids)
    stop(sprintf("Compare graphs on identical cells. %d shared, %d only in one graph.",
                 length(common), length(union(a$ids, b$ids)) - length(common)))
  }
  shared <- vapply(seq_along(a$ids), function(i) length(intersect(a$idx[i, ], b$idx[i, ])), integer(1))
  list(shared = stats::setNames(shared, a$ids), total = sum(shared), links = length(a$idx),
       ka = a$k, kb = b$k, none = sum(shared == 0))
}

pl_neighbor_change <- function(a, b, cell) {
  i <- match(cell, a$ids)
  old <- a$ids[a$idx[i, ]]
  new <- b$ids[b$idx[match(cell, b$ids), ]]
  list(shared = intersect(old, new), lost = setdiff(old, new), gained = setdiff(new, old),
       union = union(old, new))
}

# Leiden on the weighted, undirected union graph. The objective is explicit:
# igraph's own default is CPM, which would make the resolution a different quantity.
pl_leiden <- function(g, resolution = 1, seed = 42L, n_iterations = 2L, beta = 0.01) {
  if (!requireNamespace("igraph", quietly = TRUE)) stop("Leiden clustering needs the igraph package.")
  if (!is.numeric(resolution) || length(resolution) != 1L || !is.finite(resolution) || resolution <= 0)
    stop("Resolution must be a positive number.")
  seed <- pl_integer(seed, "Seed", 0L)
  n_iterations <- as.integer(n_iterations)
  G <- g$G
  ig <- igraph::graph_from_adjacency_matrix(G, mode = "undirected", weighted = TRUE, diag = FALSE)
  if (!identical(igraph::V(ig)$name, g$ids)) stop("Graph vertices lost their barcode order.")
  cl <- pl_with_seed(seed, igraph::cluster_leiden(ig, objective_function = "modularity",
    weights = igraph::E(ig)$weight, resolution = resolution, beta = beta, n_iterations = n_iterations))
  raw <- as.integer(igraph::membership(cl))
  sizes <- table(raw)
  first <- tapply(seq_along(raw), raw, min)
  ord <- order(-as.integer(sizes), first[names(sizes)])
  name <- stats::setNames(paste0("C", seq_along(ord)), names(sizes)[ord])
  m <- stats::setNames(unname(name[as.character(raw)]), g$ids)
  q <- igraph::modularity(ig, raw, weights = igraph::E(ig)$weight, resolution = resolution)
  list(membership = m, sizes = table(factor(m, levels = unname(name))), resolution = resolution,
       seed = seed, n_iterations = n_iterations, beta = beta, objective = "modularity",
       quality = q, backend = paste("igraph", pl_pkg_version("igraph"), "cluster_leiden"),
       ids = g$ids)
}

pl_partition_key <- function(graph_key, settings) pl_hash(graph_key, settings, pl_graph_versions(), "leiden-v1")

# Match groups by shared IDs. Cluster names are arbitrary software labels.
pl_partition_compare <- function(a, b) {
  stopifnot(!is.null(names(a)), !is.null(names(b)), !anyDuplicated(names(a)), !anyDuplicated(names(b)))
  common <- intersect(names(a), names(b))
  tab <- table(A = a[common], B = b[common])
  sa <- rowSums(tab)
  sb <- colSums(tab)
  jac <- tab / (outer(sa, sb, "+") - tab)
  hits_a <- rowSums(tab > 0)
  hits_b <- colSums(tab > 0)
  list(table = tab, jaccard = jac, common = common,
       only_a = setdiff(names(a), names(b)), only_b = setdiff(names(b), names(a)),
       renaming_only = all(hits_a == 1L) && all(hits_b == 1L),
       splits = names(hits_a)[hits_a > 1L], merges = names(hits_b)[hits_b > 1L])
}

# Group-of-cell overlap = shared / distinct cells in either group (plan p. 64).
pl_group_overlap <- function(x, y) {
  s <- length(intersect(x, y))
  u <- length(union(x, y))
  list(shared = s, union = u, overlap = if (u) s / u else NA_real_)
}

# Wilcoxon rank-sum per gene on the log layer, including zeros. Ranks are taken
# over the cells in either group. Normal approximation with tie and continuity
# corrections, matching stats::wilcox.test(exact = FALSE, correct = TRUE).
pl_markers <- function(logged, group, rest = NULL) {
  if (!inherits(logged, "dgCMatrix")) logged <- methods::as(logged, "CsparseMatrix")
  ids <- colnames(logged)
  if (is.null(rest)) rest <- setdiff(ids, group)
  if (length(intersect(group, rest))) stop("A cell cannot be in both comparison groups.")
  if (!length(group) || !length(rest)) stop("Both comparison groups need at least one cell.")
  if (!all(c(group, rest) %in% ids)) stop("Some cells are missing from this layer.")
  cells <- c(group, rest)
  # Explicit zeros in Matrix Market files must share ranks with implicit zeros.
  # Drop only stored zero entries in this comparison, preserving the original matrix.
  a <- Matrix::drop0(Matrix::t(logged[, cells, drop = FALSE]))
  n1 <- length(group)
  n2 <- length(rest)
  n <- n1 + n2
  # Two groups of 47,000 cells form 2,209,000,000 possible pairs. Convert before multiplying.
  pairs <- as.double(n1) * n2
  ing <- c(rep(TRUE, n1), rep(FALSE, n2))
  genes <- colnames(a)
  nzj <- diff(a@p)
  keep <- which(nzj > 0)
  res <- data.frame(gene = genes[keep], stringsAsFactors = FALSE)
  # All genes at once. Zeros share the lowest tied rank. Nonzero entries are
  # sorted within each gene and tied runs receive their average rank.
  jj <- rep(seq_along(nzj), nzj)
  v <- a@x
  g <- ing[a@i + 1L]
  o <- order(jj, v)
  jj <- jj[o]; v <- v[o]; g <- g[o]
  n0 <- (n - nzj)[jj]
  pos <- seq_along(v) - a@p[jj]
  # With no detected genes there is no first run of tied values.
  run <- if (length(v)) cumsum(c(TRUE, jj[-1] != jj[-length(jj)] | v[-1] != v[-length(v)])) else integer()
  len <- if (length(run)) tabulate(run) else integer()
  first <- pos[!duplicated(run)]
  rk <- n0 + first[run] + (len[run] - 1) / 2
  by <- function(x, w = NULL) {
    s <- numeric(length(nzj))
    t <- rowsum(if (is.null(w)) x else x * w, jj, reorder = TRUE)
    s[as.integer(rownames(t))] <- t[, 1]
    s
  }
  nz_in <- by(as.numeric(g))
  r1 <- (n1 - nz_in) * ((n - nzj) + 1) / 2 + by(rk, g)
  starts <- !duplicated(run)
  tie_runs <- numeric(length(nzj))
  tr <- rowsum(len^3 - len, jj[starts], reorder = TRUE)
  tie_runs[as.integer(rownames(tr))] <- tr[, 1]
  zeros <- n - nzj
  tie <- tie_runs + zeros^3 - zeros
  U_all <- r1 - n1 * (n1 + 1) / 2
  sd <- sqrt(pairs / 12 * ((n + 1) - tie / (n * (n - 1))))
  centre <- U_all - pairs / 2
  z_all <- ifelse(sd > 0, (centre - sign(centre) * 0.5) / sd, 0)
  sum_in <- by(v, g)
  sum_all <- by(v)
  det_in <- (nz_in / n1)[keep]
  det_out <- ((nzj - nz_in) / n2)[keep]
  mean_in <- (sum_in / n1)[keep]
  mean_out <- ((sum_all - sum_in) / n2)[keep]
  U <- U_all[keep]
  z <- z_all[keep]
  m <- length(keep)
  p <- 2 * stats::pnorm(-abs(z))
  res$detected_group <- det_in
  res$detected_rest <- det_out
  res$mean_group <- mean_in
  res$mean_rest <- mean_out
  res$difference <- mean_in - mean_out
  res$auc <- U / pairs
  res$U <- U
  res$z <- z
  res$p <- p
  res$p_bh <- stats::p.adjust(p, "BH")
  res <- res[order(-res$auc, -res$difference, res$gene, method = "radix"), , drop = FALSE]
  rownames(res) <- NULL
  attr(res, "groups") <- c(group = n1, rest = n2, untested = ncol(a) - m)
  res
}

# Dot plot statistics. Detection = count above zero / all cells in the group.
# Mean uses the log layer over all cells in the group, including zeros.
pl_dot_stats <- function(counts, logged, groups, genes) {
  stopifnot(identical(colnames(counts), colnames(logged)), identical(names(groups), colnames(counts)))
  genes <- genes[genes %in% rownames(counts)]
  lv <- sort(unique(groups))
  rows <- list()
  for (gene in genes) {
    y <- as.numeric(counts[gene, ])
    v <- as.numeric(logged[gene, ])
    for (h in lv) {
      cells <- groups == h
      rows[[length(rows) + 1L]] <- data.frame(gene = gene, group = h, cells = sum(cells),
        detected = sum(y[cells] > 0), fraction = sum(y[cells] > 0) / sum(cells),
        log_sum = sum(v[cells]), mean_log = sum(v[cells]) / sum(cells), stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) return(data.frame(gene = character(), group = character(), cells = integer(),
    detected = integer(), fraction = numeric(), log_sum = numeric(), mean_log = numeric()))
  do.call(rbind, rows)
}
