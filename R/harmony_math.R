# Harmony changes a copy of the cell coordinates used for neighbors. Only the chosen
# batch field enters the solver. Cell type and condition are independent checks.
pl_harmony_plan <- function(scores,g,meta,field="batch",theta=2,seed=42L) {
  ids <- g$ids
  n <- length(ids)
  pl_check_ids(ids,"graph barcodes")
  if (n < 30L) stop("Use at least 30 retained cells for this comparison.")
  if (length(field)!=1L || !field %in% c("batch","sample","donor"))
    stop("Choose the batch, sample or donor field. Keep treatment separate.")
  if (!is.data.frame(meta) || !field %in% names(meta))
    stop("Add the chosen column to the sample sheet in Differential expression.")
  pl_check_ids(meta$barcode,"sample sheet barcodes")
  pl_check_ids(rownames(scores),"PCA barcodes")
  if (!all(ids %in% meta$barcode) || !all(ids %in% rownames(scores)))
    stop("A retained barcode is missing from the sample sheet or PCA.")
  if (!is.numeric(theta) || length(theta)!=1L || !is.finite(theta) || theta<0 || theta>5)
    stop("Choose a mixing penalty between 0 and 5.")
  seed <- pl_integer(seed,"Harmony seed",0L)
  # Match by ID even when the spreadsheet has been sorted independently.
  m <- meta[match(ids,meta$barcode),,drop=FALSE]
  info <- data.frame(barcode=ids,batch=trimws(as.character(m[[field]])),stringsAsFactors=FALSE)
  for (key in intersect(c("condition","cell_type"),names(m))) info[[key]] <- trimws(as.character(m[[key]]))
  if (anyNA(info) || any(vapply(info,function(v) any(!nzchar(v)),logical(1))))
    stop("Fill missing labels for every cell or remove the incomplete optional column.")
  freq <- table(info$batch)
  if (length(freq)<2L) stop("This field needs at least two batches among retained cells.")
  if (min(freq)<5) stop("Keep at least five cells per batch for this comparison. Check sample labels and subsets.")
  # Components reveal even partial confounding, such as an isolated third treatment.
  # A sparse graph avoids allocating an n-cell by n-label design matrix.
  if (length(unique(info$condition))>1L) {
    edges <- unique(cbind(paste0("b",info$batch),paste0("c",info$condition)))
    if (!igraph::is_connected(igraph::graph_from_edgelist(edges,directed=FALSE)))
      stop("Treatment and batch are confounded. The sheet cannot distinguish their effects. Keep the original map.")
  }
  if (!is.null(info$cell_type) && !anyDuplicated(unique(info[c("batch","cell_type")])$cell_type))
    stop("There is no shared cell type in the recorded labels. Aligning unrelated populations can hide biology.")
  d <- g$settings$npcs
  if (d < 2L || d > ncol(scores)) stop("Build the graph with at least two available PCs.")
  # Count the main dense working copies and the two graphs before starting a worker.
  nc <- max(2L,min(round(n/30),100L))
  estimate <- (8*n*(10*d+8*nc+2*length(freq))+320*as.double(n)*g$k+64*length(freq)^2)/2^20
  if (estimate > pl_memory_limit()) stop("This comparison exceeds the memory budget. Use fewer cells, batches or neighbors.")
  x <- as.matrix(scores[ids,seq_len(d),drop=FALSE])
  if (any(!is.finite(x)) || any(!is.finite(rowSums(x^2)))) stop("Harmony requires finite PC scores.")
  if (any(rowSums(x^2)==0)) stop("A cell has a zero PC vector. Include more components or inspect that cell.")
  if (nrow(unique(x)) < nc) stop("Too few distinct profiles to initialize Harmony.")
  list(scores=x,info=info,field=field,theta=theta,seed=seed,nclust=as.integer(nc),
       graph=g$settings,versions=c(pl_graph_versions(),harmony=pl_pkg_version("harmony"),
                                  irlba=pl_pkg_version("irlba")))
}

# Repeat the same graph, map and cluster settings. A different seed for each
# original step stays attached to that step when rebuilding the trial.
pl_harmony_fit <- function(plan,map,part) {
  if (!requireNamespace("harmony",quietly=TRUE)) stop("Install Full in Setup to use Harmony.")
  x <- plan$scores
  meta <- data.frame(batch=plan$info$batch,row.names=plan$info$barcode)
  stopifnot(identical(rownames(x),rownames(meta)))
  notes <- character()
  y <- withCallingHandlers(pl_with_seed(plan$seed,harmony::RunHarmony(
      data_mat=x,meta_data=meta,vars_use="batch",theta=plan$theta,nclust=plan$nclust,
      max_iter=10,ncores=1,verbose=FALSE)),warning=function(w) {
        notes <<- unique(c(notes,conditionMessage(w)))
        invokeRestart("muffleWarning")
      })
  if (!identical(dimnames(x),dimnames(y)) || any(!is.finite(y)))
    stop("Harmony did not return finite scores in the original cell and PC order.")
  g <- do.call(pl_graph,c(list(scores=y,fit_key=pl_hash(plan)),plan$graph))
  u <- do.call(pl_umap_fit,c(list(g=g,scores=y,dims=2L),map))
  p <- do.call(pl_leiden,c(list(g=g),part))
  # Separate IDs prevent a coincidentally numbered group from implying a match.
  p$membership <- setNames(sub("^C","H",p$membership),names(p$membership))
  names(p$sizes) <- sub("^C","H",names(p$sizes))
  list(scores=y,graph=g,map=u,part=p,warnings=notes)
}

# Each row follows one cell. Compare actual directed neighbor IDs in PC space,
# independent of any stretching, rotation or crowding introduced by a 2D map.
pl_harmony_diagnostics <- function(a,b,info) {
  stopifnot(identical(a$ids,b$ids),identical(info$barcode,a$ids),identical(a$k,b$k))
  n <- length(a$ids)
  share <- function(g,v) {
    if (is.null(v)) return(rep(NA_real_,n))
    rowMeans(matrix(v[g$idx],nrow=n)==v)
  }
  shared <- vapply(seq_len(n),function(i) sum(a$idx[i,] %in% b$idx[i,]),integer(1))
  data.frame(barcode=a$ids,shared=shared,cross_before=1-share(a,info$batch),
             cross_after=1-share(b,info$batch),type_before=share(a,info$cell_type),
             type_after=share(b,info$cell_type))
}

# Export only on explicit opt-in. Private inputs contain barcodes and study labels.
pl_harmony_export <- function(file,plan,g,trial,map,part,private=FALSE,baseline=NULL) {
  if (!isTRUE(private)) stop("Enable private export to include cell identifiers.")
  out <- tempfile("harmony-"); dir.create(out)
  on.exit(unlink(out,recursive=TRUE),add=TRUE)
  saveRDS(list(plan=plan,map=map,part=part),file.path(out,"inputs.rds"))
  d <- pl_harmony_diagnostics(g,trial$graph,plan$info)
  d$harmony_group <- trial$part$membership[d$barcode]
  if (!is.null(baseline)) d$original_group <- baseline[d$barcode]
  write.csv(cbind(d,trial$map$coords,trial$scores),file.path(out,"cells.csv"),row.names=FALSE)
  saveRDS(list(original=g$idx,integrated=trial$graph$idx,barcodes=g$ids),file.path(out,"neighbors.rds"))
  # Bundle only the calculation functions. Replaying needs R and the recorded packages.
  dump(c("pl_with_seed","pl_hash","pl_pkg_version","pl_graph_versions","pl_integer","pl_memory_limit",
         "pl_check_ids","pl_knn","pl_graph","pl_umap_start","pl_umap_fit","pl_leiden","pl_harmony_fit"),
       file=file.path(out,"calculation.R"),envir=environment(pl_harmony_fit))
  writeLines(c("source('calculation.R',local=TRUE)","x <- readRDS('inputs.rds')",
    "versions <- c(pl_graph_versions(),harmony=pl_pkg_version('harmony'),irlba=pl_pkg_version('irlba'))",
    "stopifnot(identical(versions,x$plan$versions))","trial <- do.call(pl_harmony_fit,x)",
    "stopifnot(identical(trial$graph$idx,readRDS('neighbors.rds')$integrated))",
    "saveRDS(trial,'replayed.rds')"),file.path(out,"replay.R"))
  writeLines(c("Private cell IDs and labels. Keep this folder local.",
      "From this folder, run Rscript --vanilla replay.R in the original R environment.",
      "This starts with retained PC scores. Counts, prior PCA and donor tests stay separate.",
      paste("Adjusted field",plan$field,"· theta",plan$theta,"· seed",plan$seed),
      paste(names(plan$versions),plan$versions),trial$warnings),file.path(out,"README.txt"))
  zip::zip(file,files=list.files(out),root=out)
}
