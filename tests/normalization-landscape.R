# Run from the project root with Rscript --vanilla tests/normalization-landscape.R.
# Independent enumeration of all possible molecule draws, including implicit zeros.
for (path in list.files("R", "[.]R$", full.names = TRUE)) source(path)
near <- function(x, y, tol = 2e-10)
  stopifnot(identical(dim(x), dim(y)), length(x) == length(y), all(is.finite(x)),
            all(abs(x - y) <= tol * (1 + abs(y))))
reject <- function(expr, message) {
  err <- tryCatch({force(expr); ""}, error = conditionMessage)
  stopifnot(grepl(message, err, fixed = TRUE))
}

# Synthetic stress case. The final gene is seen once, but belongs in the denominator.
a <- rbind(c(0,1,1,1,1,2,3,9,0,2,3,4), c(2,4,4,4,5,4,2,1,0,2,0,1),
           c(0,1,5,6,7,1,2,3,1,1,1,4), c(8,1,1,1,1,1,1,1,1,1,1,1),
           c(1,rep(0,11)), rep(0,12))
dimnames(a) <- list(paste0("private-g",1:6), paste0("private-b",1:12))
make_run <- function(x) list(branch = x, retained = colnames(x), target = 10000,
  settings = list(units = "umi", correction = "no", input_mode = "filtered"))
run <- make_run(methods::as(Matrix::Matrix(a, sparse = TRUE), "dgCMatrix"))
z <- pl_landscape(run)
modes <- c("Log1k", "Log10k", "Log100k", "FT", "Pearson10", "Pearson100")
stopifnot(z$genes == 4L, z$n == 12L, z$total == sum(a), z$technical,
          !grepl("private-", as.character(jsonlite::toJSON(z, auto_unbox = TRUE))),
          all(c("both", "genes", "cells", "file") %in% names(z$orders)))

# Independent, direct expressions. Clip at sqrt(sample size), holding proportions fixed.
one <- function(h, d, share, n) {
  q <- h / d
  v <- d * share
  clamp <- function(t) max(-sqrt(n), min(sqrt(n), (h-v) / sqrt(v + v*v/t)))
  c(log(1 + 1000*q), log(1 + 10000*q), log(1 + 100000*q),
    sqrt(10000*q) + sqrt(1 + 10000*q) - 1, clamp(10), clamp(100))
}
d <- colSums(a)
p <- rowSums(a) / sum(a)
scores <- matrix(0,4,6)
spread <- matrix(0,7,3)
for (g in 1:4) {
  out <- matrix(0, 6, 4)
  baseline <- centers <- noise <- matrix(0,7,length(d))
  for (i in seq_along(d)) {
    x <- a[g,i]
    m <- floor(d[i]/2)
    h <- max(0, x+m-d[i]):min(x,m)
    w <- choose(x,h) * choose(d[i]-x,m-h) / choose(d[i],m)
    value <- one(x,d[i],p[g],length(d))
    post <- vapply(h, one, numeric(6), m, p[g], length(d))
    out <- out + cbind(value, value^2, post %*% w, (post^2) %*% w)
    baseline[,i] <- c(x/d[i], value)
    possibilities <- rbind(h/m, post)
    centers[,i] <- possibilities %*% w
    noise[,i] <- ((possibilities - centers[,i])^2) %*% w
  }
  spread <- spread + cbind(apply(baseline,1,var), apply(centers,1,var), rowMeans(noise)) / 4
  out <- out / length(d)
  gap <- (out[,1] - out[,3])^2
  scores[g,] <- gap / (gap + 2*(out[,2] - out[,1]^2 + out[,4] - out[,3]^2))
}
near(z$risk[modes], 100 * colMeans(scores))
for (j in 1:7) {
  s <- z$spread[[c("Equal",modes)[j]]]
  near(c(s$initial,s$centers,s$added),spread[j,])
}
same <- a[1:2,rep(1L,12L),drop=FALSE] + 1
colnames(same) <- paste0("b",1:12)
flat <- pl_landscape(make_run(same))
stopifnot(flat$spread$Equal$initial == 0, flat$spread$Equal$added > 0)
cat("PASS variance of expected heights and new sampling variance for seven settings\n")
for (map in z$orders) for (method in modes)
  near(sum(map$contribution[[method]]), z$risk[[method]])
cat("PASS six technical effects and exact decomposition under all four orders\n")

# Exhaustive label permutations test the reference variance with fixed margins.
s <- rbind(c(2,0,1,1,1,0), c(0,1,1,1,1,1))
dimnames(s) <- list(c("a","b"), as.character(1:6))
draws <- combn(sum(s),sum(s[1,]), FUN=function(j)
  tabulate(rep(1:6,colSums(s))[j], nbins=6) - colSums(s)*sum(s[1,])/sum(s))
near(pl_landscape_reference(colSums(s), .5, sum(s)), mean(apply(draws,2,var)))
cat("PASS depth reference vs every allocation of a fixed gene total\n")

# Real blood panel. Use every retained gene for totals even when the map omits a gene.
x <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")$counts
blood <- make_run(x)
obs <- pl_landscape(blood)
stopifnot(obs$total == 19633, obs$n == 80L)
keep <- which(Matrix::rowSums(x > 0) >= 5L)
depth <- Matrix::colSums(x)
v <- as.matrix(x[keep,,drop=FALSE])
pr <- pl_pearson_residuals(x, rownames(v), theta=100)
for (key in names(obs$orders)) {
  z1 <- obs$orders[[key]]
  group <- function(tot, sorted) {
    k <- seq_along(tot)
    if (sorted) k <- order(tot, seq_along(tot))
    split(k, floor(((seq_along(k)-1L)/length(k))*obs$b))
  }
  rows <- group(depth, key %in% c("both","cells"))
  cols <- group(rowSums(v), key %in% c("both","genes"))
  tile <- function(f) unlist(lapply(rows, function(i) vapply(cols, function(j) f(i,j), numeric(1))))
  # The math panel uses displayed pairs, while each input to a transform
  # uses depth from all measured genes. Check both on the original panel.
  near(z1$sums$raw, tile(function(i,j) sum(v[j,i,drop=FALSE])))
  near(z1$example, tile(function(i,j) {
    low <- min(i[depth[i]==min(depth[i])])
    candidates <- v[j,low]
    if (1 %in% candidates) 1 else max(candidates)
  }))
  stopifnot(sum(z1$sums$raw) == sum(v), sum(z1$sums$raw) < obs$total)
  # Recover the exact displayed observation by its global ordered positions.
  for (i in seq_along(rows)) for (j in seq_along(cols)) {
    k <- (i-1L)*obs$b+j
    ci <- unlist(rows)[z1$cellPosition[i]]
    gj <- unlist(cols)[z1$genePosition[k]]
    stopifnot(ci %in% rows[[i]], gj %in% cols[[j]], v[gj,ci]==z1$example[k],
              depth[ci]==z1$depth[[i]][1], z1$geneTotal[k]==sum(v[gj,]))
  }
  for (target in c(1000, 10000, 100000)) {
    name <- paste0("Log",target/1000,"k")
    near(z1$sums[[name]], tile(function(i,j)
      sum(log1p(target*sweep(v[j,i,drop=FALSE],2,depth[i],"/")))))
    near(z1$onesSum[[name]], tile(function(i,j)
      sum(colSums(v[j,i,drop=FALSE]==1)*log1p(target/depth[i]))))
  }
  near(z1$onesSum$Equal,tile(function(i,j) sum(colSums(v[j,i,drop=FALSE]==1)/depth[i])))
  near(z1$onesSum$FT,tile(function(i,j)
    sum(colSums(v[j,i,drop=FALSE]==1)*(sqrt(10000/depth[i])+sqrt(1+10000/depth[i])-1))))
  near(z1$sums$FT,tile(function(i,j) {
    q <- 10000*sweep(v[j,i,drop=FALSE],2,depth[i],"/")
    sum(sqrt(q)+sqrt(1+q)-1)
  }))
  near(z1$sums$Pearson100,tile(function(i,j) sum(pr[j,i,drop=FALSE])))
  # Rebuild both signed decompositions independently over all measured depths.
  mu <- outer(rowSums(v) / sum(x), depth)
  same <- outer(rowSums(v), depth) == v * sum(x)
  mu[same] <- v[same]
  for (theta in c(10,100)) {
    name <- paste0("Pearson",theta)
    unbounded <- (v-mu) / sqrt(mu+mu^2/theta)
    r <- pmax(pmin(unbounded,sqrt(ncol(v))),-sqrt(ncol(v)))
    direct <- function(m) tile(function(i,j) sum(m[j,i,drop=FALSE]))
    near(z1$above, direct(r > 0))
    near(z1$below, direct(r < 0))
    near(z1$zerosSum[[name]], direct(r * (v == 0)))
    near(z1$onesSum[[name]], direct(r * (v == 1)))
    near(z1$positiveSum[[name]], direct(pmax(r,0)))
    near(z1$negativeSum[[name]], direct(pmin(r,0)))
    near(z1$positiveSum[[name]] + z1$negativeSum[[name]], z1$sums[[name]])
    near(z1$clipped[[name]], direct(abs(unbounded) > sqrt(ncol(v))))
  }
  near(z1$raw, tile(function(i,j) mean(v[j,i,drop=FALSE])))
  near(z1$detected, tile(function(i,j) sum(v[j,i,drop=FALSE] > 0)))
  near(z1$single, tile(function(i,j) sum(v[j,i,drop=FALSE] == 1)))
  stopifnot(all(z1$single <= z1$detected), sum(z1$detected) == sum(v > 0))
  near(z1$values$Equal, tile(function(i,j) mean(sweep(v[j,i,drop=FALSE],2,depth[i],"/"))))
  near(z1$values$Pearson100, tile(function(i,j) mean(pr[j,i,drop=FALSE])))
  near(z1$variance, tile(function(i,j) mean(apply(v[j,i,drop=FALSE],1,var))))
  near(z1$deviation, tile(function(i,j) {
    y <- v[j,i,drop=FALSE] - outer(rowSums(v)[j]/sum(x),depth[i])
    mean(apply(y,1,var))
  }))
}
stopifnot(obs$risk["Log1k"] < obs$risk["Log10k"], obs$risk["Log10k"] < obs$risk["Log100k"])
cat("PASS raw, log, square-root and residual sums for the displayed pairs in all four orders\n")
cat("PASS real blood panel means, variance, selected gene totals, residual signs, clipping and raw-count subtotals in each ordering\n")
# No ones, equal fitted and observed counts. A zero mean residual is well-defined.
uniform <- matrix(2, nrow=9, ncol=12, dimnames=list(paste0("g",1:9),paste0("b",1:12)))
flat <- pl_landscape(make_run(methods::as(Matrix::Matrix(uniform,sparse=TRUE),"dgCMatrix")))
for (m in flat$orders)
  stopifnot(all(m$single==0),all(m$above==0),all(m$below==0),all(m$values$Pearson100==0),
            all(m$clipped$Pearson100==0),all(unlist(m$onesSum)==0))
cat("PASS zero signed averages at expectation on a uniform matrix without singletons\n")
# Exact proportions can still have inexact floating point products.
shares <- uniform
shares[] <- rep(c(1,2,3,4,5,6,7,8,13), ncol(shares))
stopifnot(all(colSums(shares)==49))
equal <- pl_landscape(make_run(methods::as(Matrix::Matrix(shares,sparse=TRUE),"dgCMatrix")))
for (m in equal$orders) stopifnot(all(m$above==0),all(m$below==0),
     all(m$values$Pearson100==0),all(m$values$Pearson10==0))
cat("PASS exact 1/49 share stays at expectation in every display order\n")

# Keep adopted values on their exact gene and barcode IDs, including a subset of genes.
fit <- list(expr = list(counts=x, values=pr[1:22,,drop=FALSE], method="pearson"))
active <- pl_landscape(blood, fit)
stopifnot(active$genes == 22L, active$total == sum(x), active$signed)
near(active$orders$both$values$Active, active$orders$both$values$Pearson100)
fit$expr$values <- pr[1:22,rev(seq_len(ncol(pr))),drop=FALSE]
reject(pl_landscape(blood, fit), "barcode")
fit$expr$counts <- 2*x
reject(pl_landscape(blood, fit), "count")
cat("PASS adopted stencil and mismatch checks\n")

unknown <- blood
unknown$settings$correction <- "unknown"
stopifnot(!pl_landscape(unknown)$technical, is.null(pl_landscape(unknown)$risk), is.null(pl_landscape(unknown)$spread),
          !pl_landscape(blood, demo=TRUE)$technical)
unknown$settings$artifact <- list(layer="corrected")
reject(pl_landscape(unknown), "observed")
bad <- run
bad$branch[1,1] <- .25
reject(pl_landscape(bad), "whole")
bad <- run
bad$retained <- rev(bad$retained)
reject(pl_landscape(bad), "barcode")
options(pencil.phase.max_mib=0.01)
reject(pl_landscape(blood), "budget")
options(pencil.phase.max_mib=NULL)
set.seed(84)
prior <- .Random.seed
sampled <- pl_landscape(blood, cap=40L)
stopifnot(identical(prior,.Random.seed), sampled$n == 40L, sampled$eligible == 80L,
          identical(sampled, pl_landscape(blood, cap=40L)))
cat("PASS provenance, privacy, memory, repeatability, RNG and identity guards\n")

# Link every worked example, including a sampled map, to the original matrix.
# Barcode order before QC is deliberately different from the retained order.
local({
  r <- blood
  r$raw <- x[rev(seq_len(nrow(x))),rev(seq_len(ncol(x))),drop=FALSE]
  for (cap in c(40L,80L)) {
    pane <- pl_landscape_prepare(r,cap=cap,keep_index=TRUE)
    key <- pane$index
    pane$index <- NULL
    map <- pl_landscape_compute(pane)
    stopifnot(identical(map,if(cap==40L) sampled else obs),is.null(map$index))
    for (ord in names(map$orders)) {
      m <- map$orders[[ord]]
      cg <- group(Matrix::colSums(x[,key$cells,drop=FALSE]),ord %in% c("both","cells"))
      gg <- group(Matrix::rowSums(x[key$genes,key$cells,drop=FALSE]),ord %in% c("both","genes"))
      for (b in seq_len(map$b^2)) {
        d <- pl_map_entry(r,map,key,ord,b,"Log1k")
        cells <- key$cells[cg[[(b-1L)%/%map$b+1L]]]
        genes <- key$genes[gg[[(b-1L)%%map$b+1L]]]
        example_cell <- cells[which.min(Matrix::colSums(x[,cells,drop=FALSE]))]
        values <- as.numeric(x[genes,example_cell])
        example_gene <- genes[match(1,values,nomatch=which.max(values))]
        stopifnot(d$cell_column==example_cell,d$gene_row==example_gene,
          identical(d$columns,cells),identical(d$rows,genes),
          d$count==r$raw[d$gene,d$barcode],d$count==m$example[b],
          d$cell_total==sum(r$raw[,d$barcode]),d$gene_total==sum(x[d$gene,key$cells]),
          d$total==sum(x[genes,cells,drop=FALSE]),sum(d$cell_sums)==d$total,sum(d$gene_sums)==d$total)
      }
    }
    selection <- list(run=r,d=d)
    g <- pl_map_rows(selection,"genes")
    c <- pl_map_rows(selection,"cells")
    total <- pl_map_rows(selection,"total")
    stopifnot(identical(rownames(r$raw)[g[["Imported row"]]],g$Gene),
              identical(colnames(r$raw)[c[["Imported column"]]],c$Barcode),
              sum(g[["Block counts"]])==d$total,sum(c[["Block counts"]])==d$total,
              tail(total[["Running total"]],1)==d$cell_total)
    reject(pl_map_entry(r,map,key,"file",0,"raw"),"Choose a block")
    reject(pl_map_entry(r,map,key,"cells",1.2,"raw"),"Choose a block")
    reject(pl_map_entry(r,map,key,"other",1L,"raw"),"Choose a block")
    reject(pl_map_entry(r,map,key,"genes",1L,"Active"),"current count")
    bad <- r
    bad$raw[d$gene,d$barcode] <- d$count+1
    reject(pl_map_entry(bad,map,key,ord,b,"Log1k"),"no longer linked")
  }
})
cat("PASS 512 full and sampled block examples in all four orders, import coordinates, totals and stale links\n")

# A dense control originally exceeded the estimate. Size the draw before choosing any
# cells, so a cell's chance of inclusion cannot depend on how many genes it expresses.
bytes <- 512*nrow(x) + 64*ncol(x) + 32*Matrix::nnzero(x)
options(pencil.phase.max_mib=96 + bytes / 2^20)
bounded <- pl_landscape_prepare(blood)
options(pencil.phase.max_mib=NULL)
stopifnot(bounded$info$n < ncol(blood$branch), bounded$info$n >= 4L,
          bounded$info$eligible == ncol(blood$branch),
          bounded$info$n == length(bounded$d), !length(rownames(bounded$x)), !length(colnames(bounded$x)))
cat("PASS memory-limited sampling before selection and anonymous local worker input\n")

# Use a new matrix larger than the display cap. The map must use the exact
# sample for both the group boundaries and the displayed map denominator.
set.seed(392)
wide <- matrix(rpois(23*1603,1.3),nrow=23)
wide <- rbind(wide,c(rep(2,3),rep(0,1600)),0)
dimnames(wide) <- list(paste0("fake-g",seq_len(nrow(wide))),paste0("fake-c",seq_len(ncol(wide))))
wide_run <- make_run(methods::as(Matrix::Matrix(wide,sparse=TRUE),"dgCMatrix"))
cap_map <- pl_landscape(wide_run)
set.seed(20261226L)
indices <- sort(sample.int(ncol(wide),1536L))
original <- wide[,indices,drop=FALSE]
display <- original[rowSums(original>0)>=5,,drop=FALSE]
stopifnot(cap_map$n==1536L,cap_map$retained==1603L,cap_map$genes==23L,cap_map$measured==25L,
          cap_map$total==sum(original),sum(display)<cap_map$total)
for (m in cap_map$orders) {
  near(sum(m$sums$raw),sum(display))
  near(sum(m$sums$Log1k),sum(log1p(1000*sweep(display,2,colSums(original),"/"))))
  stopifnot(sum(m$cells)==1536L,sum(m$genes)==23L,
            sum(m$single)==sum(display==1),sum(m$detected)==sum(display>0))
}
cat("PASS 1,603-cell sample cap, rare gene denominator and sampled map totals\n")
