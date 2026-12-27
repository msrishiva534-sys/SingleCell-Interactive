# Run with Full from the project root. Check saved stencils against live fitted layers.
suppressPackageStartupMessages(library(shiny))
for (f in list.files("R","[.]R$",full.names=TRUE)) source(f)
x <- read_counts_mex("data/examples/pbmc1k_v3/filtered_feature_bc_matrix")
x$features$is_mt <- startsWith(x$features$name,"MT-")
x$labels <- blank_labels(x$barcodes)
run <- run_pipeline(x, list(top_k=20L, target_fixed=10000, input_mode="filtered",
                            correction="no", units="umi"))
settings <- list(n=100L,npc=10L,scale=TRUE,seed=42L)
s <- pl_snapshot(run,pl_identity(x),settings,pl_versions())
base <- c(s,pl_compute(pl_payload(s)))
graph <- pl_graph(base$fit$scores,5L,5L,"cosine",fit_key=base$key)
stopifnot(ncol(run$branch)==1064L)

inspect <- function(active, expected, label) {
  # Recreate the sample independently. Gene eligibility uses this sample, depths keep all genes.
  set.seed(20261226L)
  j <- sort(sample.int(ncol(run$branch),128L))
  y <- run$branch[,j,drop=FALSE]
  ids <- rownames(y)[Matrix::rowSums(y>0)>=5]
  ids <- ids[ids %in% rownames(expected)]
  z <- pl_landscape(run,active,cap=128L)
  stopifnot(z$technical, z$total==sum(y), z$genes==length(ids), identical(z$active,label),
            identical(z$signed,label %in% c("pearson","sct")))
  # Compare equal rank blocks with direct means of the saved method output.
  group <- function(t) split(order(t,seq_along(t)),floor((seq_along(t)-1)*8/length(t)))
  r <- group(Matrix::colSums(y))
  c <- group(Matrix::rowSums(y[ids,,drop=FALSE]))
  expect <- expected[ids,j,drop=FALSE]
  means <- unlist(lapply(r,function(i) vapply(c,function(k)
    mean(as.matrix(expect[k,i,drop=FALSE])),numeric(1))))
  stopifnot(length(means)==64L,max(abs(means-z$orders$both$values$Active))<1e-9)
  # Each range is checked against the actual sampled cells and overlapping genes, including ties.
  stopifnot(identical(z$measured, nrow(y)),z$n == 128L, z$n < z$eligible)
  check_ranges <- function(v, idx, shown) {
    expect <- unlist(lapply(idx,function(k) range(v[k])),use.names=FALSE)
    stopifnot(identical(as.numeric(expect),as.numeric(unlist(shown))))
  }
  check_ranges(Matrix::colSums(y),r,z$orders$both$depth)
  check_ranges(Matrix::rowSums(y[ids,,drop=FALSE]),c,z$orders$both$totals)
  html <- as.character(pl_landscape_view(z))
  msg <- paste0("Showing 128 sampled from ",format(z$eligible,big.mark=",",trim=TRUE)," eligible cells")
  if (!grepl(msg,html,fixed=TRUE)) stop("The size message must say ", msg)
  stopifnot(grepl("eligible genes present in the saved layer",html,fixed=TRUE))
  stopifnot(grepl("Fitted",html,fixed=TRUE), !grepl(colnames(y)[1],html,fixed=TRUE),
            !grepl(rownames(y)[1],html,fixed=TRUE))
  cat("PASS saved", label, "matches all 64 blocks on", z$genes, "available genes\n")
}

inspect(base,base$expr$log,"target_fixed")
for (method in c("target_median","freeman_tukey","pearson","scran","sct","wagner")) {
  trial <- pl_representation(run$branch,base$fit$scores,method,n_genes=100L,
    baseline_graph=graph, baseline_genes=base$fit$genes, keep_fit=TRUE)
  active <- pl_adopt_preview(base,graph,trial,paste("Inspect",method))
  inspect(active,trial$values,if(method=="wagner") "freeman_tukey" else method)
  rm(active,trial)
  gc()
}
