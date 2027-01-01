# Keep one small, exportable record per click. History never holds a second copy of the fit.
pl_preview_history <- function(output, session, ctx) {
  log <- reactiveVal(list())
  configurations <- reactiveVal(list())
  observeEvent(ctx$source_token(), { log(list()); configurations(list()) }, ignoreInit=TRUE, priority=75)
  start <- function(key, method, a, graph, value=NULL, draft=method, reference=NULL) {
    rows <- isolate(log())
    version <- c(a$versions, graph$versions, vapply(c("sctransform","scran","glmGamPoi"),pl_pkg_version,""))
    # Keep IDs in session for private export only. No second copy of RNA or PCA values.
    spec <- pl_preview_spec(draft)
    source <- if (!is.null(spec$fixed)) "explicit fixed" else switch(method,
      target_fixed="sidebar fixed", target_median=, wagner="retained median",
      freeman_tukey=paste("active", a$run$settings$target_rule), "none")
    target <- if (!is.null(spec$fixed)) spec$fixed else switch(method,
      target_fixed=value, target_median=, wagner=stats::median(a$expr$totals),
      freeman_tukey=a$expr$target, NULL)
    cfg <- isolate(configurations())
    cfg[[key]] <- list(schema="normalization-preview-1", reference=reference, fit=a$key, run=a$run$id,
      source=a$source, mask=a$mask, cohort="QC-retained cells of this capture", cells=length(a$run$retained),
      ordered_barcodes=pl_hash(a$run$retained), ordered_rows=pl_hash(rownames(a$expr$counts)),
      totals=pl_hash(a$expr$totals), active_method=a$expr$method, active_target=a$expr$target,
      active_target_rule=a$run$settings$target_rule, draft=draft, method=method,
      requested_target=target, target_source=source, theta=if (method %in% c("pearson","pearson_genes")) 100,
      clip=if (method %in% c("pearson","pearson_genes")) sqrt(length(a$run$retained)),
      baseline_features=a$fit$genes, baseline_ranking=pl_or(a$normalization$info$feature_rule,"deviance"),
      top_positive_plus_ties=a$settings$n, always_include=a$settings$include_genes,
      scaled=a$settings$scale, fitted_PCs=ncol(a$fit$scores), seed=a$fit$seed,
      graph=graph$settings, search=graph$search, packages=as.list(version[!duplicated(names(version))]),
      memory_limit_mib=pl_memory_limit())
    configurations(cfg)
    # Capture actual settings here. Reading editable controls later would change the past.
    rows[[key]] <- data.frame(Attempt=length(rows)+1L, Method=method, Draft=draft, Status="Running",
      Target_source=source, Theta=pl_or(cfg[[key]]$theta,NA_real_), Clip=pl_or(cfg[[key]]$clip,NA_real_),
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
      cfg <- isolate(configurations())
      z <- cfg[[key]]
      z$mode <- fit$mode
      z$target <- if (fit$change %in% c(pl_depth_methods,"wagner")) fit$target
      z$ranking <- fit$info$feature_rule
      z$features <- fit$genes
      z$scaled <- fit$scale
      z$fitted_PCs <- pl_or(fit$info$pca$fitted, fit$fitted_pcs)
      z$graph <- fit$trial_graph$settings
      z$solver <- fit$info$solver
      z$pca_solver <- fit$info$pca$solver
      z$backend <- as.list(fit$info$versions)
      z$theta <- fit$info$theta
      z$clip <- fit$info$clip
      cfg[[key]] <- z
      configurations(cfg)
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
  manifest <- function(private=FALSE) {
    events <- log()
    cfg <- configurations()
    unname(lapply(names(events),function(key) {
      d <- events[[key]]
      z <- cfg[[key]]
      z$status <- d$Status
      z$attempt <- d$Attempt
      z$availability_reason <- if (d$Status %in% c("Failed","Blocked","Cancelled"))
        if (private) d$Note else "See local attempt details for the reason."
      if (!private) {
        z$ordered_features <- pl_hash(z$features)
        z$ordered_baseline_features <- pl_hash(z$baseline_features)
        z[c("features","baseline_features","always_include","source")] <- NULL
      }
      z
    }))
  }
  output$rp_manifest <- downloadHandler("preview-settings.json",function(file) {
    jsonlite::write_json(manifest(isTRUE(ctx$private())),file,auto_unbox=TRUE,pretty=TRUE,
                         digits=NA,null="null",na="null")
  })
  list(start=start,finish=finish,log=log,configurations=configurations,manifest=manifest)
}
