# Keep one small, exportable record per click. History never holds a second copy of the fit.
pl_preview_history <- function(output, session, ctx) {
  log <- reactiveVal(list())
  observeEvent(ctx$source_token(), log(list()), ignoreInit=TRUE, priority=75)
  start <- function(key, method, a, graph, value=NULL) {
    rows <- isolate(log())
    version <- c(a$versions, graph$versions, vapply(c("sctransform","scran","glmGamPoi"),pl_pkg_version,""))
    # Capture actual settings here. Reading editable controls later would change the past.
    rows[[key]] <- data.frame(Attempt=length(rows)+1L, Method=method, Status="Running",
      When=format(Sys.time(),tz="UTC",usetz=TRUE), Cells=length(a$run$retained),
      Starting_target=pl_or(a$expr$target,NA_real_), Parameter=pl_or(value,NA_real_),
      Target=NA_real_, Genes=NA_integer_, PCs=pl_or(graph$settings$npcs,NA_integer_),
      Markers_requested=length(a$settings$include_genes),
      Marker_IDs=paste(a$settings$include_genes,collapse=" | "),
      Standardized=pl_or(a$settings$scale,NA), Metric=pl_or(graph$settings$metric,""),
      Neighbors=pl_or(graph$k,NA_integer_), Seed=pl_or(a$fit$seed,NA_integer_),
      Shared_links=NA_integer_, Total_links=NA_integer_, Cells_losing_links=NA_integer_,
      Packages=paste(names(version),version,collapse=" · "),
      Capture=pl_or(a$capture,""), Fit=pl_or(a$key,""), Name="", Note="")
    log(rows)
  }
  finish <- function(key, status, fit=NULL, note="", name="") {
    rows <- isolate(log())
    if (!length(key) || is.null(rows[[key]])) return(invisible())
    d <- rows[[key]]
    # A failed job remains failed when a different method is selected.
    if (d$Status!="Running" && status!="Adopted") return(invisible())
    d$Status <- status
    d$Name <- name
    if (nzchar(note)) d$Note <- note
    if (!is.null(fit)) {
      d$Genes <- length(fit$genes)
      d$Target <- if (fit$change %in% c(pl_depth_methods,"wagner")) pl_or(fit$target,NA_real_) else NA_real_
      d$Standardized <- fit$scale
      d$PCs <- fit$npcs
      d$Metric <- fit$metric
      d$Shared_links <- sum(fit$shared)
      d$Total_links <- fit$links
      d$Cells_losing_links <- sum(fit$shared < fit$k)
      d$Note <- paste(unique(c(fit$info$warnings, fit$info$messages)),collapse=" · ")
    }
    rows[[key]] <- d
    log(rows)
  }
  rows <- reactive({
    d <- do.call(rbind,unname(req(log())))
    rownames(d) <- NULL
    d
  })
  output$rp_history <- DT::renderDT({
    DT::datatable(rows(),rownames=FALSE,escape=TRUE,selection="none",
      options=list(scrollX=TRUE,pageLength=5,order=list()))
  })
  output$rp_history_csv <- downloadHandler("preview-history.csv",function(file) {
    d <- rows()
    if (!isTRUE(ctx$private())) d[c("Capture","Fit","Name","Note","Marker_IDs")] <- NULL
    utils::write.csv(d,file,row.names=FALSE,na="")
  })
  list(start=start,finish=finish)
}
