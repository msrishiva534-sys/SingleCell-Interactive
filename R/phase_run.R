# Session-local snapshots. The upload and QC object never leave the parent R process.
pl_or <- function(x, default) if (is.null(x) || !length(x)) default else x
# Server-side selectize sends only the first 1,000 choices, so selected values must lead.
pl_select <- function(session, id, choices, selected) {
  first <- unname(choices) %in% selected
  shiny::updateSelectizeInput(session, id, choices = c(choices[first], choices[!first]), selected = selected, server = TRUE)
}
pl_hash <- function(...) digest::digest(list(...),algo="sha256")
pl_identity <- function(x) {
  # Hash the files and *ordered* axes once. Symbols are display labels only.
  h <- pl_hash(x$source_md5,rownames(x$counts),colnames(x$counts),x$features$type)
  list(hash=h, capture=paste0("Capture-",substr(h,1,8)))
}
pl_versions <- function() {
  p <- c("Matrix","shiny","irlba","plotly","DT","digest")
  c(R=as.character(getRversion()),vapply(p,function(x) if (length(find.package(x,quiet=TRUE)))
    as.character(utils::packageVersion(x)) else "unavailable",character(1)))
}
pl_snapshot <- function(r,source,settings,versions) {
  stopifnot(identical(r$retained,colnames(r$branch)) || !length(r$retained),
            identical(rownames(r$branch),r$features$feature_id),
            !anyDuplicated(r$retained),!anyDuplicated(r$features$feature_id))
  capture <- source$capture
  cells <- data.frame(capture=rep(capture,length(r$retained)), barcode=r$retained)
  mask <- pl_hash(source$hash,cells,r$settings$amy_applied,versions)
  # The same ordered cells can carry different counts. Include the layer in every downstream key.
  if (!is.null(r$settings$artifact)) mask <- pl_hash(mask,r$settings$artifact$fingerprint)
  qc <- pl_hash(mask,r$settings[setdiff(names(r$settings),c("target_rule","target_fixed"))],r$candidates)
  expression <- pl_hash(mask,r$target,"log1p-v1")
  # Empty requests leave the previous default identifiers unchanged. Never reuse a different marker set.
  settings$include_genes <- pl_include_ids(settings$include_genes, rownames(r$branch))
  feature <- pl_hash(mask,settings$n,"deviance-v1")
  if (length(settings$include_genes)) feature <- pl_hash(feature, settings$include_genes)
  key <- pl_hash(qc,expression,feature,r$settings$target_rule,r$settings$target_fixed,settings,"phase-1.0")
  list(key=key,id=paste0("fit-",substr(key,1L,10L)),mask=mask,qc=qc,expression=expression,
       feature=feature,source=source$hash,capture=capture,cells=cells,settings=settings,versions=versions,run=r)
}

pl_payload <- function(snapshot,previous=NULL) {
  r <- snapshot$run
  # A baseline fit must never inherit an adopted matrix or its method-specific feature mask.
  same <- function(name) !is.null(previous) && is.null(previous$normalization) &&
    identical(snapshot[[name]], previous[[name]])
  # Pass only the target rule to the worker. Review notes stay in the session.
  input <- r[c("branch","totals","retained","target")]
  input$settings <- list(target_rule = r$settings$target_rule)
  list(run=input,settings=snapshot$settings,
       expr=if(same("expression"))previous$expr, features=if(same("feature"))previous$features,
       limit=getOption("pencil.phase.max_mib",512),libs=.libPaths())
}
pl_compute <- function(payload,step=function(x) NULL) {
  r <- payload$run
  s <- payload$settings
  step("Scaling each retained column")
  x <- if (is.null(payload$expr)) pl_expression(r) else payload$expr
  # The numerical target can coincide while the rule for choosing it has changed.
  x$method <- if (identical(r$settings$target_rule, "median")) "target_median" else "target_fixed"
  step("Ranking genes from retained counts")
  f <- if (is.null(payload$features)) pl_features(x,s$n,s$include_genes) else payload$features
  if (!is.null(payload$features) && is.null(payload$expr)) {
    f$zero_variance <- unname(pl_moments(Matrix::t(x$log))$sd == 0)
    if (length(s$include_genes)) {
      f$marker_added <- f$marker_requested & !f$deviance_selected & !f$zero_variance
      f$selected <- f$deviance_selected | f$marker_added
    }
  }
  stopifnot(identical(f$gene,rownames(x$log)),identical(colnames(x$log),r$retained))
  step("Fitting principal components")
  fit_error <- NULL
  fit <- tryCatch(pl_fit(x,f$gene[f$selected],npc=s$npc,scale=s$scale,seed=s$seed),
    error=function(e) {fit_error <<- conditionMessage(e); NULL})
  if (!is.null(fit)) stopifnot(identical(rownames(fit$scores),r$retained))
  list(expr=x,features=f,fit=fit,fit_error=fit_error)
}
# Local Rscript for substantial work. Directory removal invalidates a task. A solver
# already inside BLAS may finish, but cannot commit or write into another session.
pl_start <- function(payload,project) {
  folder <- tempfile("pencil-job-")
  if (!dir.create(folder,mode="0700")) stop("No writable temporary folder.")
  started <- FALSE
  on.exit(if(!started) unlink(folder,recursive=TRUE))
  saveRDS(payload,file.path(folder,"data.rds"),compress=FALSE)
  script <- file.path(project,"tools","phase_worker.R")
  # Keep the redirected streams beside the folder. Windows cannot remove a
  # folder while the worker holds an open log inside it, so Cancel would fail.
  status <- system2(file.path(R.home("bin"),"Rscript"),
    c("--vanilla",shQuote(script),shQuote(folder),shQuote(project)),
    wait=FALSE,stdout=paste0(folder,".log"),stderr=paste0(folder,".errors"))
  if (!identical(as.integer(status),0L)) stop("Could not launch the local R worker.")
  started <- TRUE
  folder
}
pl_result <- function(folder) {
  p <- file.path(folder,"result.rds")
  if (file.exists(p)) return(readRDS(p))
  NULL
}
pl_diff <- function(base,r,g) {
  cur <- r$retained
  prev <- if(is.null(base)) r$candidates else base$retained
  all <- union(prev,cur)
  values <- function(a) {
    v <- setNames(rep(NA_real_,length(all)),all)
    if (!is.null(a) && length(a$retained)) {
      t <- trace_gene(a$branch,g,a$target)
      v[t$barcode] <- t$logged
    }
    unname(v)
  }
  a <- values(base); b <- values(r)
  ia <- all %in% prev; ib <- all %in% cur
  why <- function(obj) {
    y <- obj$review$reasons[match(all,obj$review$barcode)]
    ifelse(is.na(y),"Outside candidates",ifelse(nzchar(y),y,"Passed QC"))
  }
  data.frame(barcode=all,membership=ifelse(!ia,"Gained",ifelse(!ib,"Lost","Shared")),
             before=a,after=b,delta=b-a,previous=if(is.null(base))rep("Candidate",length(all)) else why(base),
             current=why(r),stringsAsFactors=FALSE)
}
pl_compare_features <- function(a,b) {
  x <- b$features
  y <- a$features[match(x$gene,a$features$gene),,drop=FALSE]
  stopifnot(identical(y$gene,x$gene))
  data.frame(gene=x$gene, before=y$rank, after=x$rank, shift=x$rank-y$rank,
    mask=ifelse(y$selected,ifelse(x$selected,"Both","Lost"),ifelse(x$selected,"Gained","Neither")),
    used_in_fit=x$gene %in% b$fit$genes)
}
# Verification concerns the fitted input and settings. PCA axis signs can vary between solvers.
pl_normalization_hash <- function(a) {
  z <- a$normalization                                   # Read only committed choices.
  if (is.null(z) || is.null(a$expr$values)) stop("A committed normalization fit is required.")
  # Include ordered IDs, source and exact values. Do not hash editable labels or warning text.
  key <- pl_hash("normalization-input-v1", a$source, a$expr$counts, z$method, a$expr$values,
                 a$fit$genes, a$settings, z$graph_settings, z$info$theta, z$info$clip, z$info$solver)
  # Fixed and median targets may coincide now but differ after withholding. Keep legacy keys intact.
  if (z$method == "freeman_tukey") pl_hash(key, a$run$settings$target_rule, a$expr$target) else key
}

# Export an allowlist. Worker diagnostics and named intermediate arrays may contain real barcodes.
pl_normalization_export <- function(dir, a, r, ids, alias, g, b) {
  z <- a$normalization                                   # Preserve method, graph and feature lineage.
  info <- z$info                                         # Package outputs may contain identifiers.
  values <- a$expr$values                                # Never substitute the teaching log for a residual.
  cells <- r$retained                                    # Map every table to this exact ordered cohort.
  genes <- a$fit$genes                                   # The PCA loadings define the selected feature order.
  if (!identical(colnames(values), cells) || !identical(rownames(a$fit$scores), cells) ||
      !identical(a$expr$counts, r$branch) || !all(genes %in% rownames(values)))
    stop("The fitted layer, counts and exported cohort must match.")
  # A selected cell or gene outside the fitted data has no PCA input to report.
  used <- b %in% cells && g %in% genes
  trace <- list(gene = g, barcode = alias(b), used_in_fit = used,
                input = if (used) as.numeric(values[g, b]),
                center = if (used) unname(a$fit$center[g]),
                divisor = if (used) unname(a$fit$scale[g]),
                log = if (b %in% cells) as.numeric(a$expr$log[g, b]),
                log_target = a$expr$target)
  # Keep the selected denominator and actual model metadata separate from the marker log.
  m <- list(method = z$method, name = if (ids) z$name else a$id, fit = a$id,
            source = a$source, source_layer = pl_or(r$settings$artifact$layer, "observed"),
            count_hash = pl_hash(r$branch), parent_key = z$parent_key,
            verification_hash = pl_normalization_hash(a), trace = trace,
            layer = z$layer, solver = info$solver, genes = unname(genes), feature_rule = info$feature_rule,
            withheld = pl_or(z$withheld, character()),    # Distinguish an explicit holdout from feature selection.
            # A preset may change the distance rule. Report the graph at adoption, before later edits.
            graph_settings = pl_or(z$adopted_graph_settings, z$graph_settings), versions = as.list(z$versions),
            seed = a$fit$seed, center = TRUE, scale = a$settings$scale,
            warning_count = length(info$warnings), warnings = if (ids) info$warnings,
            message_count = length(info$messages), messages = if (ids) info$messages)
  # Public metadata may describe a sequence of methods, but must not include user-supplied names.
  m$path <- lapply(z$path, function(step) {
    item <- list(method = step$method, target = step$target, graph_settings = step$graph_settings,
                 name = if (ids) step$name)
    item$fixed_target <- step$fixed_target
    item$adopted_graph_settings <- step$adopted_graph_settings
    item
  })
  # Method-specific quantities have different units. Never apply a log target to residuals.
  if (z$method %in% c(pl_depth_methods, "wagner")) m$target <- a$expr$target
  if (z$method %in% c("freeman_tukey", "wagner")) m$target_rule <- a$run$settings$target_rule
  if (z$method == "pearson") {
    m$theta <- info$theta                                 # Variance is mu + mu^2/theta.
    m$clip <- info$clip                                   # Bound on the signed PCA values.
  }
  if (z$method == "scran") {
    pool <- info$scran                                    # Factors must belong to these cells in order.
    if (!identical(names(pool$factors), cells) || !identical(names(pool$clusters), cells) ||
        any(!is.finite(pool$factors)) || any(pool$factors <= 0) || anyNA(pool$clusters))
      stop("Pooled factors and preclusters must match the fitted cells.")
    # Write simple columns with aliased IDs. Numeric precluster codes never disclose labels.
    factors <- data.frame(barcode = alias(cells), factor = unname(pool$factors),
                          precluster = match(pool$clusters, unique(pool$clusters)), row.names = NULL)
    m$factors <- "normalization_factors.csv"
    utils::write.csv(factors, file.path(dir, m$factors), row.names = FALSE)
    # Record requested pools separately from the preclusters the package actually produced.
    m$pooling <- list(min_size = pool$min_size, seed = pool$seed, mean_factor = mean(pool$factors),
                      sizes = pool$sizes, positive = pool$positive, matched_target = pool$matched$target)
  }
  if (z$method == "sct") {
    # Store the actual solver and its fitted coefficients, not an assumed Seurat recipe.
    # Restrict package arguments to known numerical/model settings. Never write its full environment.
    fields <- c("vst.flavor", "min_cells", "n_genes", "n_cells", "latent_var", "fix_slope",
                "exclude_poisson", "do_regularize", "theta_regularization", "residual_type")
    m$model <- info$arguments[intersect(fields, names(info$arguments))]
    m$eligible <- length(info$eligible_genes)             # The fitted genes are a subset of the eligible genes.
    m$ranking <- "normalization_ranking.csv"
    ranking <- data.frame(gene = info$eligible_genes, selected = info$eligible_genes %in% genes,
                          residual_variance = unname(info$residual_variance[info$eligible_genes]))
    utils::write.csv(ranking, file.path(dir, m$ranking), row.names = FALSE)
    m$clip <- info$clip
    m$min_variance <- info$min_variance
    m$set_min_var <- info$set_min_var
    pars <- info$model_pars_fit
    if (is.null(pars) || !all(genes %in% rownames(pars))) stop("Missing fitted SCT parameters.")
    m$parameters <- "normalization_model.csv"
    # Only fitted gene rows go into this table. No per-cell attributes are copied.
    utils::write.csv(data.frame(gene = genes, pars[genes, , drop = FALSE], check.names = FALSE),
                     file.path(dir, m$parameters), row.names = FALSE)
  }
  m
}

pl_export <- function(dir,r,a,base,s,decision,stage,ids,g,b,pins) {
  # Only committed results that match this exact snapshot can enter an export.
  alias <- function(v) if(ids || !length(v)) v else paste0("bag",match(v,union(r$candidates,colnames(r$raw))))
  adopted <- !is.null(a$normalization)                   # Distinguish an adopted trial from a log baseline.
  if (!ids) decision$name <- NULL                        # Also protect direct exporter calls.
  if (!ids && adopted) stage <- "Committed normalization fit"  # A display title may contain a private name.
  meta <- list(schema=1L,status=stage,choice=decision,reference=base$id,
    capture=s$capture,source=s$source,expected_key=s$key,qc=s$qc,selection=list(gene=g,barcode=alias(b)),
    model=s$settings,versions=as.list(s$versions),
    identity=if(ids)"real barcodes" else "candidate-order aliases",
    assumptions=c("Single capture. Candidate status and prior processing are user declarations.",
      "All retained RNA features contribute to depth. Deviance uses counts.",
      if (adopted) "PCA uses the reported normalization layer. The marker and teaching trace uses log expression."
      else "PCA uses logged values.",
      "No independent truth labels or donor model.",
      if (is.null(r$settings$artifact)) "No artifact correction applied in this run."
      else paste("Artifact review", r$settings$artifact$method, r$settings$artifact$layer)))
  # Record the method, settings and fingerprint even when no PCA has been fitted.
  meta$artifact <- r$settings$artifact
  if (!is.null(r$settings$population)) {
    # Publish the selected roster only. Connecting it to original columns requires private consent.
    meta$population <- r$settings$population
    rows <- data.frame(barcode=alias(r$candidates),retained=r$candidates %in% r$retained)
    if (ids) rows$matrix_column <- match(r$candidates,colnames(r$raw))
    utils::write.csv(rows,file.path(dir,"subset.csv"),row.names=FALSE)
  }
  if (!is.null(a)) {
    stopifnot(identical(s$key,a$key))
    meta$fit <- a$id
    meta$expression <- a$expression
    meta$feature <- a$feature
    meta$failure <- a$fit_error
    rows <- a$features
    if (length(a$settings$include_genes)) {
      rows$used_in_pca <- rows$gene %in% a$fit$genes
      meta$marker_note <- "Requested markers supplement the automatic selection. Check marker_requested, marker_added and used_in_pca in features.csv. A requested marker cannot independently validate the resulting groups."
    }
    utils::write.csv(rows,file.path(dir,"features.csv"),row.names=FALSE)
    if (!is.null(a$fit)) {
      fit <- a$fit
      # Export verification evidence beside the matching scores and loadings.
      if (adopted) {
        meta$normalization <- pl_normalization_export(dir, a, r, ids, alias, g, b)
        # The earlier methods summary documents the log trace. Identify the actual fitted input beside it.
        cat("\nThe target calculation describes the log trace. The fitted PCA uses ", a$normalization$layer,
            ". See analysis.json for method settings and ordered feature IDs.\n", sep = "",
            file = file.path(dir, "methods.txt"), append = TRUE)
      }
      meta$pca <- list(solver=fit$solver,variance=fit$variance,total_variance=fit$total_variance,
                       dropped=fit$dropped,PCs=ncol(fit$scores))
      utils::write.csv(data.frame(capture=a$capture,barcode=alias(rownames(fit$scores)),
        fit$scores, row.names=NULL),file.path(dir,"scores.csv"),row.names=FALSE)
      utils::write.csv(data.frame(gene=fit$genes,center=fit$center,sd=fit$sd,divisor=fit$scale,
        fit$loadings,row.names=NULL),file.path(dir,"loadings.csv"),row.names=FALSE)
    }
  }
  if(length(pins)) {
    meta$pins <- lapply(pins,function(x) {
      if (!ids) x$barcode <- alias(x$barcode)
      x
    })
  }
  # A full-capture recipe cannot safely replay an extra selection or artifact result.
  standalone <- is.null(r$settings$artifact) && is.null(r$settings$population)
  if(ids && standalone) jsonlite::write_json(
       pl_recipe(r,s,a,g,b, meta$normalization$verification_hash),file.path(dir,"recipe.json"),
       auto_unbox=TRUE,digits=NA,pretty=TRUE,na="null",null="null")
  jsonlite::write_json(meta,file.path(dir,"analysis.json"),auto_unbox=TRUE,digits=NA,pretty=TRUE,null="null")
  writeLines(c("SingleCell Interactive / Explore",paste("Stage",stage),
    "The report contains derived data. Treat even aliased expression and PC scores as sensitive.",
    "This ZIP excludes the source matrix. Reanalysis requires the original capture and matching calls.",
    if (!is.null(r$settings$artifact)) "Child run. Replay requires the parent and artifact result. No standalone recipe included.",
    if (!is.null(r$settings$population)) paste("Subset. QC thresholds were inherited from the original analysis.",
      "Use subset.csv with the original capture and the same count layer. No standalone recipe included.",
      if (ids) "Columns refer to the imported matrix." else "Aliases alone cannot identify the original cells."),
    "The trace includes all retained cells before table search or pagination.",
    if (adopted) "analysis.json identifies the PCA input and ordered fitted genes. The count trace is a separate log calculation."
    else "Feature rows follow matrix order. Ties at the requested rank are included.",
    if (adopted && ids && standalone)
      "The private recipe restores baseline settings. Repeat each listed preview and adoption to verify the fitted input.",
    "PCA scores follow retained-column order. Loadings contain the fitted feature IDs.",
    "Compare source fingerprints and software versions before rerunning. See analysis.json."),
    file.path(dir,"README.txt"))
}

pl_table_pick <- function(ns,r,kind="barcode") {
  config <- jsonlite::toJSON(list(input=ns("table_pick"),run=r$id,kind=kind),auto_unbox=TRUE)
  DT::JS(sprintf("window.plSelectID(table,%s);",config))
}
