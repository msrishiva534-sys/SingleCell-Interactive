# RNA composition is a reason to inspect a cell. It cannot establish its identity or viability.
pl_screen_choices <- c("Cell type only"="type","Mitochondrial RNA"="mt",
  "Cytosolic ribosomal proteins"="ribo","Hemoglobin"="hb","Nuclear RNA · MALAT1 and NEAT1"="nucleus",
  "Stress response"="stress","DNA copying genes (S)"="s","Cell division genes (G2/M)"="g2m")

# The picker, numerator and coverage message use the same two lists.
pl_cycle_panels <- list(s=c("MCM2","MCM4","MCM5","PCNA","TYMS","RRM2","CDC45","GINS2"),
                        g2m=c("MKI67","TOP2A","CCNB1","UBE2C","CDC20","NUSAP1","CENPF","BIRC5"))

# Read a symbol once per row, falling back to the feature ID when names are absent.
pl_screen_symbols <- function(f) {
  nm <- as.character(f$name)
  if (!length(nm)) nm <- f$feature_id
  empty <- is.na(nm) | !nzchar(nm)
  nm[empty] <- f$feature_id[empty]
  toupper(trimws(nm))
}

# Count distinct targets in the input even if some have zero observed reads.
pl_cycle_coverage <- function(r,signal) {
  targets <- pl_cycle_panels[[signal]]
  if (is.null(targets)) return(NULL)
  n <- sum(targets %in% pl_screen_symbols(r$features))
  paste0("Your matrix contains ",n," of ",length(targets)," gene names in this list.",
    if (n==0L) " We cannot measure this share." else if (n<length(targets))
      " Missing genes may change which cells stand out." else "")
}

# Match common human and mouse symbols exactly. Never identify a kinase from its RPS prefix.
# These short cycle panels measure fractions, not Seurat scores or assigned phases.
pl_screen_features <- function(r,signal) {
  f <- r$features
  nm <- pl_screen_symbols(f)
  mask <- switch(signal,
    mt=if (any(f$is_mt %in% TRUE)) f$is_mt %in% TRUE else startsWith(nm,"MT-"),
    ribo=grepl("^RP(S([2-9]|[12][0-9]|30|3A|4X|4Y1?|4Y2|15A|23|26|27A|27L|A)|L([3-9]|[12][0-9]|3[0-9]|4[01]|3L|7A|10A|10L|13A|18A|22L1|23A|26L1|27A|35A|36A|36AL|37A|39L|P[012]))$",nm),
    hb=nm %in% c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ",
                 "HBA-A1","HBA-A2","HBA-X","HBB-B1","HBB-B2","HBB-BH1","HBB-BS","HBB-BT","HBB-Y"),
    nucleus=nm %in% c("MALAT1","NEAT1"),
    stress=nm %in% c("FOS","FOSB","JUN","JUNB","HSPA1A","HSPA1B","ATF3","EGR1"),
    s=nm %in% pl_cycle_panels$s,
    g2m=nm %in% pl_cycle_panels$g2m,
    stop("Select an RNA pattern."))
  f[which(mask),,drop=FALSE]
}

pl_screen_values <- function(r,signal) {
  f <- pl_screen_features(r,signal)
  if (!nrow(f)) stop("No matching symbols here. Check the species and gene names. We cannot measure this share.")
  ids <- r$candidates
  pos <- match(ids,colnames(r$raw))
  if (anyNA(pos) || anyDuplicated(f$feature_id) || !all(f$feature_id %in% rownames(r$raw)))
    stop("The measurements must match the imported cells and genes.")
  # Use original RNA totals including genes outside the PCA panel. Never count ADT features.
  totals <- if (identical(r$metrics$barcode,ids)) r$metrics$total else Matrix::colSums(r$raw)[pos]
  measured <- r$raw[f$feature_id,pos,drop=FALSE]
  counts <- Matrix::colSums(measured)
  if (any(!is.finite(totals)) || any(!is.finite(counts)) || any(totals<0 | counts<0 | counts>totals))
    stop("The original RNA measurements must be finite, nonnegative counts.")
  share <- rep(NA_real_,length(ids))
  ok <- totals>0
  share[ok] <- 100*counts[ok]/totals[ok]
  tab <- data.frame(barcode=ids,total=as.numeric(totals),count=as.numeric(counts),percent=share,
                    retained=ids %in% r$retained)
  attr(tab,"features") <- f$feature_id
  attr(tab,"signal") <- signal
  tab
}

# Link each proposed change to the exact displayed IDs and cutoffs. An excluded cell
# stays outside the comparison even if its RNA measurements fall inside a chosen range.
pl_screen_plan <- function(r,values,labels=NULL,types=NULL,donors=NULL,direction=NULL,cutoff=NULL) {
  ids <- r$candidates
  link <- function(x,missing) {
    if (is.null(x)) return(rep(missing,length(ids)))
    if (anyDuplicated(names(x)) || is.null(names(x)) || !all(r$retained %in% names(x)))
      stop("Match one label to every retained barcode before filtering.")
    out <- as.character(x[ids])
    out[is.na(out) | !nzchar(out)] <- "Unavailable"
    out
  }
  kind <- link(labels,"All cells")
  donor <- link(donors,"Unknown")
  if (is.null(labels) && is.null(values)) stop("Choose a cell type source or an RNA pattern.")
  if (!is.null(labels) && (!length(types) || !all(types %in% kind)))
    stop("Choose current cell types to include in the screen.")
  within <- if (is.null(labels)) rep(TRUE,length(ids)) else kind %in% types
  if (!is.null(values)) {
    if (!identical(values$barcode,ids)) stop("These observations have changed. Review this screen again.")
    if (!is.numeric(cutoff) || length(cutoff)!=1L || !is.finite(cutoff) || cutoff<0 || cutoff>100)
      stop("Enter the percentage you want to check, from 0 to 100.")
    ok <- is.finite(values$percent)
    seen <- values$percent
    within <- within & ok & switch(direction,atleast=seen>=cutoff,atmost=seen<=cutoff,
                                    stop("Choose at least or at most."))
  }
  retained <- ids %in% r$retained
  matched <- retained & within
  summary <- function(group) {
    index <- match(group,unique(group))
    n <- max(index)
    out <- data.frame(label=unique(group),input=tabulate(index,n),
                      retained=tabulate(index[retained],n),matched=tabulate(index[matched],n))
    out$after_exclusion <- out$retained-out$matched
    out
  }
  # No study labels enter public exports. The hash detects changes to these private inputs.
  list(ids=ids[matched],rest=ids[retained & !matched],by_type=summary(kind),by_donor=summary(donor),
       matched=matched,type=kind,donor=donor,
       key=pl_hash(r$id,ids,kind,types,donor,values,direction,cutoff))
}
