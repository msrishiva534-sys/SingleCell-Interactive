# An exploratory comparison. All summaries cover exactly the same rows and genes.
# Neither the optional measurement nor any barcode is sent to the browser in a result.
pl_terrain_guide_capture <- function(run) {
  id <- run$settings$capture
  if (length(id)==1L && !is.na(id) && nzchar(id)) as.character(id) else "current"
}

pl_terrain_guide_template <- function(run) {
  data.frame(capture=pl_terrain_guide_capture(run), barcode=unname(run$retained), measurement="",
             stringsAsFactors=FALSE, check.names=FALSE)
}

pl_terrain_guide_read <- function(path,run) {
  if (length(path)!=1L || !file.exists(path)) stop("Attach a completed measurement table first.")
  if (file.info(path)$size > min(16,pl_memory_limit()/16)*2^20)
    stop("The measurement table exceeds the size limit. Use just the retained cells and required columns.")
  header <- readLines(path,n=1L,warn=FALSE)
  if (!length(header) || length(strsplit(header,"\t",fixed=TRUE)[[1L]])>14L)
    stop("Use capture, barcode and 1 to 12 numeric measurement columns.")
  known <- colnames(run$raw)
  if (!length(known)) known <- run$retained
  z <- utils::read.delim(path,colClasses="character",quote="",fill=FALSE,check.names=FALSE,
                         row.names=NULL,na.strings=NULL,nrows=length(known)+1L)
  if (!nrow(z) || ncol(z)<3L || ncol(z)>14L || anyDuplicated(names(z)) ||
      any(!nzchar(trimws(names(z)))) || !identical(names(z)[1:2],c("capture","barcode")))
    stop("Start with capture and barcode, followed by 1 to 12 uniquely named numeric columns. Separate with tabs.")
  if (any(z$capture!=pl_terrain_guide_capture(run))) stop("This capture does not match the current counts. Download a fresh template.")
  if (anyDuplicated(z$barcode) || any(!nzchar(trimws(z$barcode)))) stop("Barcodes must be unique and nonempty.")
  if (any(!z$barcode %in% known)) stop("Unknown barcode in the table. Check the capture and barcode suffixes.")
  at <- match(run$retained,z$barcode)
  if (anyNA(at)) stop(sum(is.na(at))," retained barcodes are missing. Fill the template for all retained cells.")
  y <- unname(as.matrix(z[at,-(1:2),drop=FALSE]))
  suppressWarnings(storage.mode(y) <- "double")
  if (any(!is.finite(y))) stop("Enter finite numeric measurements for every retained cell.")
  y
}

pl_terrain_guide_design <- function(spec,run,sample,ids) {
  if (!spec$goal %in% c("loss","assay","amount")) stop("Choose a comparison question.")
  opt <- list(goal=spec$goal,adjust=FALSE,omitted=0L,sct=isTRUE(spec$sct),rank=0L)
  if (spec$goal=="assay") {
    if (is.null(spec$path)) stop("Attach the completed measurement table first.")
    y <- pl_terrain_guide_read(spec$path,run)[sample$use,,drop=FALSE]
    omit <- unique(trimws(unlist(strsplit(if (is.null(spec$omit)) "" else spec$omit,"[,\n]"))))
    omit <- omit[nzchar(omit)]
    if (any(!omit %in% rownames(run$branch))) stop("Unknown RNA gene ID. Use the exact row ID from the count matrix.")
    keep <- !rownames(run$branch)[ids] %in% omit
    opt$omitted <- sum(!keep)
    ids <- ids[keep]
    opt$adjust <- isTRUE(spec$adjust)
    n <- nrow(y)
    # Center and scale the supplied measurement columns before checking numerical rank.
    y <- sweep(y,2,colMeans(y),"-")
    sizes <- sqrt(colSums(y^2))
    if (!all(is.finite(sizes))) stop("Rescale very large measurements before comparing.")
    if (!any(sizes>0)) stop("The measurement has no variation in the sampled cells.")
    if (any(sizes==0)) stop("Remove measurement columns without variation in the sampled cells.")
    y <- sweep(y,2,sizes,"/")
    base <- matrix(1/sqrt(n),n,1)
    if (opt$adjust) {
      h <- log(sample$depth)
      if (max(h)>min(h)) base <- cbind(base,(h-mean(h))/sqrt(sum((h-mean(h))^2)))
    }
    u <- svd(y-base%*%crossprod(base,y),nv=0L)
    opt$rank <- sum(u$d>1e-10)
    if (opt$rank<1L) stop("No independent variation remains after adjusting for depth.")
    if (n<=ncol(base)+opt$rank+1L) stop("Too few cells for this many measurements.")
    opt$base <- unname(base)
    opt$q <- unname(u$u[,seq_len(opt$rank),drop=FALSE])
    opt$columns <- ncol(y)
  }
  list(ids=ids,opt=opt)
}

# Reduction in residual mean square, including the degrees-of-freedom penalty.
# The response is a gene's normalized profile across the *same* cells in every fit.
pl_terrain_guide_association <- function(y,opt) {
  residual <- y-opt$base%*%crossprod(opt$base,y)
  den <- colSums(residual^2)
  used <- colSums(crossprod(opt$q,residual)^2)
  df <- nrow(y)-ncol(opt$base)
  good <- den>pmax(1e-23,1e-12*colSums((y-rep(colMeans(y),each=nrow(y)))^2))
  out <- numeric(ncol(y))
  out[good] <- 100*(1-pmax(0,1-used[good]/den[good])*df/(df-opt$rank))
  if (!all(is.finite(out))) stop("The measured association could not be verified.")
  out
}

# A real, optional SCT v2 fit. Its gene parameters depend on the fitted sample.
# Do not pass its residuals through the fixed-Pearson loss formula.
pl_terrain_guide_sct <- function(x,ids) {
  if (!requireNamespace("sctransform",quietly=TRUE)) stop("SCTransform requires the optional sctransform package.")
  # Match the native v2 layer budget. The package fits genes with >=5 detected cells.
  pl_residual_budget(x,sum(Matrix::rowSums(x > 0)>=5L),3)
  dimnames(x) <- list(paste0("g",seq_len(nrow(x))),paste0("c",seq_len(ncol(x))))
  v <- pl_with_seed(42L,sctransform::vst(x,vst.flavor="v2",min_cells=5L,
                     n_genes=min(2000L,nrow(x)),verbosity=0))
  if (!all(rownames(x)[ids] %in% rownames(v$y)) || !setequal(colnames(x),colnames(v$y)))
    stop("SCTransform could not score this exact sample. Rerun without it.")
  unname(v$y[rownames(x)[ids],colnames(x),drop=FALSE])
}

pl_terrain_guide_summary <- function(opt,loss,association,groups,d) {
  summarize <- function(take) {
    cost <- colMeans(loss[take,,drop=FALSE])
    score <- if (!is.null(association)) colMeans(association[take,,drop=FALSE])
    allowed <- names(cost)
    if (!is.null(score)) allowed <- allowed[score[allowed]>=score[["Log10k"]]-1e-9]
    tied <- allowed[cost[allowed]<=min(cost[allowed])+1e-9]
    # Keep the reference on a tie. No unsupported biological ranking for total RNA.
    pick <- if (opt$goal=="amount") NULL else if ("Log10k" %in% tied) "Log10k" else tied[1L]
    list(genes=sum(take),loss=as.list(cost),association=if (length(score)) as.list(score),
         pick=pick,ties=length(tied))
  }
  high <- groups==max(groups)
  c(opt[c("goal","adjust","omitted","rank","sct")],
    list(median=stats::median(d),all=summarize(rep(TRUE,length(groups))),
         upper=summarize(high),lower=summarize(!high)))
}
