# Store the actual plotted coordinates with barcode IDs. Missing values stay unselectable.
# x and y are in measurement units, including on log axes (Shiny reverses the display scaling).
pl_region_points <- function(ids,x,y=NULL,label,genes=character()) {
  if (length(ids)!=length(x) || (!is.null(y) && length(ids)!=length(y)) || anyNA(ids))
    stop("The plotted observations must match the cell identifiers.")
  df <- data.frame(barcode=as.character(ids),x=as.numeric(x),stringsAsFactors=FALSE)
  if (!is.null(y)) df$y <- as.numeric(y)
  attr(df,"label") <- label
  attr(df,"genes") <- genes
  df
}

pl_region_key <- function(points,run) pl_hash(run,points)

pl_region_ids <- function(points,region) {
  in_bounds <- function(values,lo,hi) {
    if (length(lo)!=1L || length(hi)!=1L || !is.numeric(lo) || !is.numeric(hi) ||
        !is.finite(lo) || !is.finite(hi)) return(rep(FALSE,length(values)))
    is.finite(values) & values>=min(lo,hi) & values<=max(lo,hi)
  }
  hit <- in_bounds(points$x,region$xmin,region$xmax)
  if (!is.null(points$y)) hit <- hit & in_bounds(points$y,region$ymin,region$ymax)
  unique(points$barcode[hit])
}

# barplot uses its own spacing. Share that geometry instead of assuming x is the UMI count.
pl_count_locations <- function(ids,counts,bins,label="Observed count bars",genes=character()) {
  centers <- as.numeric(graphics::barplot(bins$observed,plot=FALSE))
  which_bar <- pmin(counts,max(bins$x))+1L
  pl_region_points(ids,centers[which_bar],label=label,genes=genes)
}

# The right triangle's squared hypotenuse is the sum of squared adjusted gene values.
# Process at most about 2 MiB of dense values at once, even when the original matrix is sparse.
pl_pca_totals <- function(expr,fit) {
  x <- pl_input_values(expr)
  ids <- rownames(fit$scores)
  genes <- fit$genes
  center <- fit$center[genes]
  scale <- fit$scale[genes]
  size <- max(1L,floor(2*1024^2/(8*length(genes))))
  out <- setNames(numeric(length(ids)),ids)
  for (start in seq(1L,length(ids),by=size)) {
    j <- seq.int(start,min(length(ids),start+size-1L))
    values <- as.matrix(x[genes,ids[j],drop=FALSE])
    adjusted <- (values-center)/scale
    out[j] <- colSums(adjusted^2)
  }
  out
}

# Compare the first k scores to the full distance. A cell at the mean has no percentage.
pl_pca_percent <- function(fit,total,k) {
  if (!identical(names(total),rownames(fit$scores))) stop("Match PCA totals to the fitted cells first.")
  k <- pl_integer(k,"Components to keep")
  if (k>ncol(fit$scores)) stop("Select a fitted component count.")
  kept <- rowSums(fit$scores[,seq_len(k),drop=FALSE]^2)
  share <- rep(NA_real_,length(total))
  names(share) <- names(total)
  ok <- is.finite(total) & total>0
  share[ok] <- 100*kept[ok]/total[ok]
  if (any(!is.finite(share[ok]) | share[ok]>100+1e-6)) stop("Distances disagree with the active PCA. Refit before selecting.")
  share[ok] <- pmin(100,share[ok])
  share
}

# For a directed distance, select the cell whose neighbor list contains that distance.
# For a symmetric edge the two stored directions identify both cells. Avoid a long link table.
pl_link_ids <- function(graph,event,directed) {
  inside <- function(v) is.finite(v) & v>=event$xmin & v<=event$xmax
  if (length(event$xmin)!=1 || length(event$xmax)!=1 || !all(is.finite(c(event$xmin,event$xmax))))
    return(character())
  keep <- rep(FALSE,length(graph$ids))
  if (directed) {
    for (j in seq_len(ncol(graph$dist))) keep <- keep | inside(graph$dist[,j])
  } else {
    # Sparse matrix row indices start at zero. A symmetric pair can appear twice.
    keep[graph$G@i[inside(graph$G@x)]+1L] <- TRUE
  }
  graph$ids[keep]
}

# Attach a selection to the exact image that supplied the coordinates. A delayed brush
# after the gene, group or fit changes must never silently select a new population.
pl_brush <- function(ns,key,direction="xy") {
  shiny::brushOpts(id=ns(paste0(key,"_brush")),direction=direction,delay=180,resetOnNew=TRUE)
}

pl_region_output <- function(input,key,ctx,draw,points,resolve=pl_region_ids) {
  rows <- shiny::reactive(points())
  identity <- shiny::reactive({
    p <- rows()
    if (!is.null(p)) pl_region_key(p,if (is.function(ctx$run)) ctx$run()$id else NULL)
  })
  shiny::observeEvent(input[[paste0(key,"_brush")]],{
    event <- input[[paste0(key,"_brush")]]
    p <- rows()
    if (is.null(p) || !is.function(ctx$set_focus)) return()
    if (!identical(event$population_key,identity()))
      return(shiny::showNotification("The plot changed. Draw again on the current plot.",type="message"))
    ids <- resolve(p,event)
    if (is.function(ctx$run)) {
      selected <- length(ids)
      ids <- intersect(ids,ctx$run()$retained)
      if (length(ids) && selected>length(ids))
        shiny::showNotification(paste(selected-length(ids),"cells outside the current analysis were left out."),type="message")
    }
    if (!length(ids)) {
      ctx$set_focus(NULL)
      return(shiny::showNotification("No retained cells in this range. The previous highlight is clear.",type="message"))
    }
    ctx$set_focus(ids,attr(p,"label"),"plot",attr(p,"genes"))
    shiny::showNotification(paste(fmt(length(ids)),"cells highlighted. See the controls above the tabs."),type="message")
  })
  function(...) {
    image <- draw(...)
    if (length(image$coordmap$panels)) {
      image$coordmap$panels[[1L]]$panel_vars$population_key <- identity()
    }
    image
  }
}
