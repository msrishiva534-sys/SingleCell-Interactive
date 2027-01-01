# Private recipe, deliberately data-only JSON. No expressions, package calls,
# R objects, paths, or executable instructions are accepted from the file.
pl_recipe <- function(r,s,a,g,b,verification_hash=NULL) {
  settings <- r$settings
  model <- s$settings                                    # Ordinary fits keep their current model settings.
  z <- a$normalization                                   # A non-NULL choice requires additional replay steps.
  normalization <- NULL
  if (!is.null(z)) {
    # Restore the original baseline first. An adopted median target may differ from that baseline.
    model <- z$parent_settings
    settings$target_rule <- z$parent_target$target_rule
    settings$target_fixed <- z$parent_target$target_fixed
    r$target <- z$parent_target$target                     # The stored trace verifies this baseline log only.
    # Retain each explicit switch because a previous SCT fit can change the feature list.
    path <- pl_or(z$path, list(z))
    steps <- lapply(path, function(step) {
      item <- list(method = step$method, name = step$name, graph_settings = step$graph_settings,
                   target = if (step$method %in% c(pl_depth_methods, "wagner")) pl_or(step$target, a$expr$target))
      # The replay instructions use the original graph, even when the resulting metric differs.
      item$fixed_target <- step$fixed_target
      item$adopted_graph_settings <- step$adopted_graph_settings
      item
    })
    # Named JSON objects preserve individual steps instead of simplifying to a mixed data frame.
    names(steps) <- paste0("step_", seq_along(steps))
    normalization <- list(path = steps, versions = as.list(z$versions),
                          verification_hash = if (is.null(verification_hash)) pl_normalization_hash(a) else verification_hash)
  }
  # Older readers must reject an adopted recipe instead of silently treating it as ordinary log PCA.
  recipe <- list(schema=if(is.null(z)) "pencil-recipe-1" else "pencil-recipe-2",
    source=s$source,versions=as.list(s$versions),
    calling=settings$input_mode,calls=settings$called_md5,units=settings$units,
    correction=settings$correction,mt_prefix=settings$mt_prefix,mt_pct_min=settings$mt_pct_min,
    nmads=as.list(settings$nmads),top_k=settings$top_k,overrides=settings$overrides,
    target_rule=settings$target_rule,target_fixed=settings$target_fixed,model=model,
    retained=unname(r$retained),gene=g,barcode=b,trace=pl_measure(r,g,b,a)$work,
    previous_fit=a$id,previous_variance=a$fit$variance)
  # A legacy reader would silently discard marker choices. Require marker-aware replay instead.
  if (length(model$include_genes)) recipe$schema <- "pencil-recipe-3"
  recipe$normalization <- normalization                   # NULL preserves the original schema-1 fields exactly.
  recipe
}
pl_read_recipe <- function(path,r,s) {
  if (!isTRUE(file.size(path)<32*1024^2)) stop("Choose a recipe.json under 32 MiB.")
  x <- jsonlite::read_json(path,simplifyVector=TRUE)
  if (!is.list(x) || !is.list(x$model)) stop("Unknown recipe format.")
  with_markers <- identical(x$schema, "pencil-recipe-3")
  adopted <- identical(x$schema, "pencil-recipe-2") || (with_markers && !is.null(x$normalization))
  if ((!with_markers && !adopted && !identical(x$schema,"pencil-recipe-1")) ||
      with_markers != (length(x$model$include_genes) > 0L) ||
      adopted != !is.null(x$normalization)) stop("Unknown recipe format.")
  if (!identical(x$source,s$source))stop("This recipe belongs to another source. Use exactly the original files.")
  v <- r$settings
  if (!identical(x$calling,v$input_mode) || !identical(x$calls,if(is.na(v$called_md5)) NULL else v$called_md5) ||
      !identical(x$units,v$units) || !identical(x$correction,v$correction))
    stop("Confirm the same cell-calling status, called list, units and correction history first.")
  one <- function(x) is.character(x) && length(x)==1L && !is.na(x)
  num <- function(x,lo=0,hi=Inf) is.numeric(x) && length(x)==1L && is.finite(x) && x>=lo && x<=hi
  if (!one(x$gene) || !x$gene %in% rownames(r$raw) || !one(x$barcode) || !x$barcode %in% r$candidates ||
      !one(x$mt_prefix) || !one(x$target_rule) || !x$target_rule %in% c("median","fixed") ||
      !num(x$mt_pct_min,0,100) || !num(x$target_fixed,1) || !one(x$trace) ||
      !is.list(x$model) || !is.logical(x$model$scale) || length(x$model$scale)!=1 || is.na(x$model$scale) ||
      !num(x$model$seed,42,42) || !is.list(x$nmads) || !identical(names(x$nmads),names(v$nmads)) ||
      !all(vapply(x$nmads,num,logical(1),lo=1,hi=8)))stop("Incompatible settings or selected IDs.")
  for (nm in c("mt_prefix","mt_pct_min","target_rule","target_fixed")) v[[nm]] <- x[[nm]]
  v$top_k <- pl_integer(x$top_k,"Top k")
  v$nmads <- unlist(x$nmads)
  d <- x$overrides
  v$overrides <- default_settings()$overrides
  if(length(d)) {
    if (!is.data.frame(d) || !identical(names(d),names(v$overrides)) ||
        anyNA(d) || anyDuplicated(d$barcode) || !is.logical(d$keep) ||
        !all(d$barcode %in% r$candidates) || !is.character(d$reason) ||
        any(d$keep & r$metrics$total[match(d$barcode,r$metrics$barcode)]<=0))
      stop("The manual decisions are invalid for this matrix.")
    v$overrides <- d
  }
  m <- list(n=pl_integer(x$model$n,"Feature count"),npc=pl_integer(x$model$npc,"PCs"),scale=x$model$scale,seed=42L)
  if (with_markers) {
    pl_check_ids(x$model$include_genes, "PCA marker IDs")
    m$include_genes <- pl_include_ids(x$model$include_genes, rownames(r$raw))
  }
  match_versions <- identical(x$versions, as.list(s$versions))
  normalization <- NULL                                   # Never automatically run a method from an uploaded file.
  if (adopted) {
    z <- x$normalization
    if (!is.list(z) || !one(z$verification_hash) || !grepl("^[a-f0-9]{64}$", z$verification_hash) ||
        !is.list(z$path) || !length(z$path) || !identical(names(z$path), paste0("step_", seq_along(z$path))))
      stop("Invalid normalization verification record.")
    # Only these data-only choices can be shown to the researcher as replay instructions.
    path <- lapply(z$path, function(step) {
      if (!is.list(step) || !one(step$method) || !one(step$name) || !nzchar(trimws(step$name)) ||
          !step$method %in% pl_preview_methods)
        stop("Invalid normalization method or name.")
      graph <- step$graph_settings
      if (!is.list(graph) || !one(graph$metric) || !graph$metric %in% c("cosine","euclidean"))
        stop("Invalid normalization graph settings.")
      # Keep IDs and file paths out of the replay descriptor. Resolve the run from the user's own source.
      graph <- list(npcs = pl_integer(graph$npcs, "Graph PCs"), k = pl_integer(graph$k, "Graph k"),
                    metric = graph$metric)
      uses_target <- step$method %in% c(pl_depth_methods, "wagner")
      if (uses_target && (!num(step$target) || step$target <= 0)) stop("Invalid normalization target.")
      item <- list(method = step$method, name = step$name, graph_settings = graph,
                   target = if (uses_target) step$target)
      # Reconstruct the preset rule for older recipes and reject contradictory new records.
      if (!is.null(step$fixed_target)) {
        if (!num(step$fixed_target) || !isTRUE(step$fixed_target == step$target) ||
            !(step$method == "target_fixed" && step$target %in% c(1000,10000) ||
              step$method == "freeman_tukey" && step$target == 10000))
          stop("Invalid fixed normalization preview target.")
        item$fixed_target <- step$fixed_target
      }
      if (step$method == "wagner") {
        adopted_graph <- graph
        adopted_graph$metric <- "euclidean"
        if (!is.null(step$adopted_graph_settings) && !identical(step$adopted_graph_settings, adopted_graph))
          stop("The saved preset graph does not match the Euclidean rule.")
        item$adopted_graph_settings <- adopted_graph
      }
      item
    })
    normalization <- path[[length(path)]]                  # Current result is the final step in the lineage.
    normalization$path <- unname(path)                     # Earlier adoptions must be repeated in order.
    normalization$verification_hash <- z$verification_hash
    # Compare only known package names. Never use a file-supplied package or path as a lookup.
    packages <- intersect(c("uwot","igraph","sctransform","glmGamPoi","scran","scuttle"), names(z$versions))
    match_versions <- match_versions && all(vapply(packages, function(p) identical(z$versions[[p]], pl_pkg_version(p)), logical(1)))
  }
  list(r=list(settings=v),model=m,gene=x$gene,barcode=x$barcode,trace=x$trace,
       retained=as.character(x$retained),version_match=match_versions,normalization=normalization)
}
