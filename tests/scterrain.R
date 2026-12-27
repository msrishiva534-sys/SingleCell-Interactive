# Rscript --vanilla tests/scterrain.R from the application root.
suppressPackageStartupMessages(library(shiny))
for (f in list.files("R","[.]R$",full.names=TRUE)) source(f)
# Tiny deterministic regression for an environment where scterrain.R is loaded.
# Run pl_scterrain_smoke() after sourcing both files. No writes or package attaches.
pl_scterrain_smoke <- function() {
  search0 <- search()
  had_rng <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_rng) initial_rng <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  # Synthetic counts. Gene 18 occurs in a single cell and 19 is always absent.
  x <- outer(1:19, 1:98, function(i, j) (i^2 + 3*j + i*j) %% 11 * ((i+j) %% 3))
  x[18:19, ] <- 0
  x[18, 1] <- 4
  x[, c(5,21)] <- 0
  x[1,21] <- 1
  dimnames(x) <- list(paste0("g",1:19), paste0("c",1:98))
  # Only this tiny test forms the full matrix to verify the efficient operator.
  operator <- function(w, m) {
    a <- 1 - w
    if (sum(a * m) == 0) return(diag(length(w)))
    diag(w) + tcrossprod(a * m / sum(a * m), a)
  }
  n <- ncol(x)
  visited <- integer(n)
  discrepancy <- 0
  difference <- 0
  got <- function(b) {
    ix <- b$index
    visited[ix] <<- visited[ix] + 1L
    stopifnot(length(ix) <= 7L, b$mode == "conserve", all(b$terrain >= 0),
              identical(dimnames(b$share), list(colnames(x)[ix], rownames(x))),
              max(abs(rowSums(b$terrain)-1)) < 1e-12, all(b$terrain[,19] == 0),
              all(b$adjustment == b$weight - b$weight0),
              all(b$delta == b$terrain - b$ordinary))
    if (1L %in% ix) stopifnot(b$terrain[ix==1L,18] == b$share[ix==1L,18])
    for (j in seq_along(ix)) {
      y <- x[, ix[j]] / sum(x[, ix[j]])
      V <- (diag(y) - tcrossprod(y)) / (sum(x[, ix[j]]) - 1)
      base <- operator(b$weight0[j, ], b$mean)
      full <- operator(b$weight1[j, ], b$mean)
      actual <- (1 - b$alpha) * base + b$alpha * full
      p <- as.vector(actual %*% y)
      risk <- sum((p-y)^2) + 2*sum(diag(actual %*% V)) - sum(diag(V))
      difference <<- max(difference, abs(p - operator(b$weight[j, ], b$mean) %*% y))
      discrepancy <<- max(discrepancy, abs(p - b$terrain[j, ]),
                          abs(base %*% y - b$ordinary[j, ]), abs(risk - b$risk[j]),
                          abs(sum((1-b$weight[j, ]) * (y-b$mean)) - b$offset[j]))
    }
  }
  fit <- pl_scterrain_fit(x, mode = "conserve", callback = got, block_size = 7L)
  ordinary <- pl_scterrain_fit(methods::as(x, "CsparseMatrix"), mode = "project")
  same <- pl_scterrain_fit(x, mode = "conserve", folds = fit$folds, block_size = 1L)
  stopifnot(discrepancy < 1e-12, difference > 1e-8,
            identical(fit$excluded, c(5L,21L)),
            all(visited[fit$eligible] == 1L), all(visited[fit$excluded] == 0L),
            identical(fit$folds, ordinary$folds), identical(fit$folds, same$folds),
            identical(fit$settings$available_modes, c("project", "conserve")),
            fit$plan[[fit$folds[1]]]$genes[18] == 0L)
  for (j in 1:6) {
    stopifnot(max(abs(ordinary$plan[[j]]$terrain - fit$plan[[j]]$terrain)) < 1e-12,
              abs(same$plan[[j]]$alpha - fit$plan[[j]]$alpha) < 1e-12)
  }
  constant <- matrix(rep(c(3,1,2,1,2,1,2,4,0),48L), nrow = 9L)
  flat <- pl_scterrain_fit(constant, mode = "conserve",
                           callback = function(b) stopifnot(all(b$terrain == b$share)))
  stopifnot(all(vapply(flat$plan, function(k) k$negative == 8L &&
                          k$absent == 1L && k$alpha == 0 && all(k$map == 0), logical(1))))
  stopifnot(identical(search0, search()),
            identical(had_rng, exists(".Random.seed", envir = globalenv(), inherits = FALSE)),
            !had_rng || identical(initial_rng, get(".Random.seed", envir = globalenv(), inherits = FALSE)))
  invisible(list(cells = fit$n, excluded = length(fit$excluded), max_error = discrepancy,
                 difference_from_naive_blend = difference))
}

# Exercise the complete app path and compare the displayed reductions with
# ungrouped cell-by-gene estimates, reusing exactly the same held cells.
smoke <- pl_scterrain_smoke()
stopifnot(smoke$cells == 96L, smoke$excluded == 2L)
cat("PASS weight, multinomial risk, held cells and conservation checks\n")
y <- outer(1:43, 1:111, function(g,i) ((i*i+g+i*g) %% 9) * ((2*i+g) %% 5))
y[,1L] <- 0; y[1,1] <- 1
y[41:43,] <- 0; y[42,2:3] <- c(82,40)
dimnames(y) <- list(paste0("private-gene",1:43), paste0("private-cell",1:111))
s <- methods::as(Matrix::Matrix(y,sparse=TRUE),"dgCMatrix")
r <- list(branch=s,retained=colnames(s),settings=list(units="umi",correction="no",input_mode="filtered"))
reject <- function(expr,key) {
  why <- tryCatch({ force(expr); "" },error=function(e) conditionMessage(e))
  stopifnot(grepl(key,why,fixed=TRUE))
}
reject(pl_landscape(r,terrain=TRUE,cap=40L),"48 cells")
reject(pl_landscape(r,terrain=TRUE,demo=TRUE),"verified UMI")
bad <- r;bad$settings$units <- "unknown"
reject(pl_landscape(bad,terrain=TRUE),"verified UMI")
bad$settings$units <- "umi";bad$settings$correction <- "yes"
reject(pl_landscape(bad,terrain=TRUE),"observed counts")
stopifnot(is.null(pl_landscape(r)$terrain))
p <- pl_landscape_prepare(r,terrain=TRUE)
stopifnot(is.null(colnames(p$x)),is.null(rownames(p$x)),nrow(p$x)==43L,all(p$d==colSums(y)[-1L]),
          identical(unname(p$display),which(unname(rowSums(y[,-1L] > 0))>=5)))
z <- pl_landscape_compute(p)
expect <- list()
take <- function(u) {
  for (k in c("share","ordinary","terrain","weight","weight0","adjustment")) {
    if (is.null(expect[[k]])) expect[[k]] <<- matrix(0,ncol(p$x),nrow(p$x))
    expect[[k]][u$index,] <<- u[[k]]
  }
}
fit <- pl_scterrain_fit(p$x,callback=take,mode="conserve")
stopifnot(identical(fit$version,z$terrain$version),identical(fit$folds,pl_scterrain_folds(p$d,z$seed)),
          length(z$terrain$alpha)==6L,all(abs(rowSums(expect$terrain)-1)<1e-12),
          abs(mean(rowSums(expect$terrain*(expect$share==0)))-z$terrain$zeroMass)<1.e-12)
check <- function(x,y) stopifnot(all(is.finite(x)),length(x)==length(y),max(abs(x-y))<2e-11)
d <- p$d
ranked <- function(v,order) {
  res <- seq_along(v)
  pos <- if (order) base::order(v, res) else res
  res[pos] <- ((res-1L)*z$b) %/% length(res)+1L
  res
}
for (key in names(z$orders)) {
  out <- z$orders[[key]]
  rows <- ranked(d,key %in% c("both","cells"))
  cols <- ranked(p$totals,key %in% c("both","genes"))
  area <- function(mat) {
    vapply(seq_len(z$b^2),function(i)
      mean(mat[rows==(i-1L) %/% z$b+1L,p$display[cols==(i-1L) %% z$b+1L]]),numeric(1))
  }
  check(out$values$Terrain,area(d*expect$terrain))
  check(out$values$TerrainLog,area(log1p(10000*expect$terrain)))
  check(out$values$GeneFit,area(d*expect$ordinary))
  check(out$raw,area(d*expect$share))
  check(out$fit$geneShare,area(expect$ordinary))
  check(out$fit$fitShare,area(expect$terrain))
  check(out$fit$weight,area(expect$weight))
  check(out$fit$weight0,area(expect$weight0))
  check(out$fit$weightChanged,area(abs(expect$adjustment)>1.e-12))
  check(out$fit$givenZero,area(d*expect$terrain*(expect$share==0)))
  check(out$fit$geneZero,area(d*expect$ordinary*(expect$share==0)))
  stopifnot(all(out$fit$givenZero <= out$values$Terrain + 1e-12),
            all(out$fit$geneZero <= out$values$GeneFit + 1e-12))
  check(out$fit$movement,area(d*abs(expect$terrain-expect$share)))
  check(out$fit$geneMovement,area(d*abs(expect$ordinary-expect$share)))
  check(out$fit$mapMovement,area(d*abs(expect$terrain-expect$ordinary)))
  stopifnot(all(out$fit$movement+1.e-12>=abs(out$values$Terrain-out$raw)))
}
payload <- as.character(pl_landscape_view(z))
stopifnot(!grepl("private-",payload,fixed=TRUE),grepl("Fit",payload,fixed=TRUE),
          identical(r$branch,s),identical(colnames(r$branch),r$retained))
cat("PASS 14 raw and fitted summaries in all four orders, no barcode or gene export\n")
