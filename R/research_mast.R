# MAST estimates two different associations with group A. These are cell-level comparisons.
# The fitted model has no donor term. Use the paired sample workflow for population inference.
pl_de_mast <- function(raw,logged,a,b,exclude=character(),adjust=FALSE) {
  if (!requireNamespace("MAST",quietly=TRUE))
    stop("MAST is missing. In Setup install Analysis methods and restart R. Wilcoxon remains available.")
  ids <- c(a,b)
  if (anyNA(ids) || anyDuplicated(ids) || !all(ids %in% colnames(logged)))
    stop("Select two groups of distinct cells in the current analysis.")
  if (min(length(a),length(b))<8L)
    stop("Use at least eight cells in each group for this MAST screen. Wilcoxon can describe smaller groups.")
  if (!identical(dimnames(raw),dimnames(logged)) || anyDuplicated(rownames(logged)))
    stop("The count and log tables need the same gene and cell IDs in the same order.")
  if (pl_sparse_mib(logged)*3 > pl_memory_limit())
    stop("The sparse expression layer exceeds the memory budget. Select fewer cells.")
  # Keep the same observation order even when the source columns were shuffled.
  layer <- logged[,ids,drop=FALSE]
  entries <- if (inherits(layer,"dgCMatrix")) layer@x else layer
  if (any(!is.finite(entries)) || any(entries<0))
    stop("MAST needs finite, nonnegative log expression including zero counts.")
  # Do not fit separate slopes without observations on both sides of the detection boundary.
  yesA <- Matrix::rowSums(layer[,a,drop=FALSE]>0)
  yesB <- Matrix::rowSums(layer[,b,drop=FALSE]>0)
  good <- yesA>=5L & yesB>=5L & length(a)-yesA>=2L & length(b)-yesB>=2L
  keep <- rownames(layer)[good & !rownames(layer) %in% exclude]
  if (length(keep)<4L)
    stop("Fewer than four genes are eligible. Each needs five detections and two zeros per group. Try Wilcoxon.")
  # Only eligible rows enter a dense model. Account for normalization, the fit and its reduced model.
  memory <- 8*as.double(length(keep))*length(ids)*7/2^20 + pl_sparse_mib(layer)*2
  if (!is.finite(memory) || memory > pl_memory_limit())
    stop("A full MAST fit here would exceed the memory budget. Narrow the population or use Wilcoxon.")
  design <- data.frame(wellKey=ids,inA=as.integer(ids %in% a),row.names=ids)
  formula <- ~ inA
  if (isTRUE(adjust)) {
    # Standardizing the number of detected genes is equivalent to standardizing their fraction.
    design$detected <- as.numeric(scale(Matrix::colSums(layer>0)))
    if (any(!is.finite(design$detected)) || qr(cbind(1,design$inA,design$detected))$rank<3L)
      stop("Detection rate is constant or separates these groups exactly. Turn off detection adjustment.")
    formula <- ~ inA + detected
  }
  # Convert the existing natural log to log base two. Preserve exact zeros for the detection model.
  y <- as.matrix(layer[keep,,drop=FALSE])/log(2)
  sc <- MAST::FromMatrix(y,cData=design,fData=data.frame(primerid=keep))
  fit <- MAST::zlm(formula,sc,parallel=FALSE)
  joint <- MAST::lrTest(fit,"inA",parallel=FALSE)
  # Keep only two-part tests with both components estimated. Never call a failed fit a null hit.
  ans <- pl_de_marker(raw,logged,a,b,exclude)
  ans <- ans[ans$gene %in% keep,,drop=FALSE]
  g <- ans$gene
  ans$detection_log_odds <- fit@coefD[g,"inA"]
  ans$positive_log2 <- fit@coefC[g,"inA"]
  ans$cell_p <- joint[g,"hurdle","Pr(>Chisq)"]
  ok <- rowSums(fit@converged[g,,drop=FALSE])==2L & joint[g,"hurdle","df"]==2L &
    is.finite(ans$detection_log_odds) & is.finite(ans$positive_log2) &
    is.finite(ans$cell_p) & ans$cell_p>=0 & ans$cell_p<=1
  ok[is.na(ok)] <- FALSE
  if (!any(ok)) stop("No stable two-part fit. Inspect the detections or use Wilcoxon.")
  ans[!ok,c("cell_p","positive_log2","detection_log_odds")] <- NA_real_
  ans$cell_BH <- NA_real_
  ans$cell_BH[ok] <- stats::p.adjust(ans$cell_p[ok],"BH")
  ans <- ans[order(ans$cell_p,ans$gene,na.last=TRUE),,drop=FALSE]
  attr(ans,"mast") <- list(version=as.character(utils::packageVersion("MAST")),adjust=adjust,
    detection=design,unfit=setdiff(rownames(layer),keep),formula=paste(deparse(formula),collapse=" "))
  ans
}
