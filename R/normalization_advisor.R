# Pure, exploratory rules. Only the example reveal code may read benchmark outcomes.
# A source hash identifies one immutable upload. QC selects columns in retained order.
pl_advisor_input <- function(units, confirmed, correction, corrected = FALSE, inspection = FALSE) {
  if (isTRUE(corrected) || identical(correction, "yes"))
    return("Use the original counts before ambient RNA correction for this comparison.")
  if (identical(units, "reads"))
    return("These are read counts. The UMI comparisons here assume individual molecules.")
  if (identical(units, "other"))
    return("Already transformed data need the original count matrix first.")
  if (!identical(units, "umi") || !isTRUE(confirmed) || (!inspection && !identical(correction, "no")))
    return("Check the data source first. Confirm original UMI counts and no prior ambient RNA correction in the sidebar. Whole numbers alone cannot identify UMIs.")
  NULL
}

pl_advisor_profile <- function(raw, retained, source, limit = pl_memory_limit()) {
  if (!inherits(raw, "dgCMatrix")) stop("The Advisor needs the original sparse RNA count matrix.")
  if (!length(retained)) stop("No retained cells. Review the quality control exclusions.")
  genes <- rownames(raw)
  pl_check_ids(genes, "feature IDs")
  pl_check_ids(retained, "retained barcodes")
  cols <- match(retained, colnames(raw))
  if (anyNA(cols) || anyDuplicated(colnames(raw))) stop("Check the retained barcode identities.")
  # Inspect the sparse columns directly, including explicit zeros. Bound temporary
  # buffers by a single column, independent of the number of matrix entries.
  n <- length(cols)
  g <- nrow(raw)
  if ((128 * as.double(n + g) + 64 * max(diff(raw@p))) / 2^20 > limit)
    stop("The retained count profile exceeds the current memory budget.")
  totals <- top <- numeric(n)
  detected <- integer(n)
  for (j in seq_along(cols)) {
    col <- cols[j]
    from <- raw@p[col] + 1L
    to <- raw@p[col + 1L]
    if (to < from) next
    y <- raw@x[from:to]
    if (any(!is.finite(y)) || any(y < 0) || any(y != floor(y)))
      stop("Use finite, nonnegative whole RNA counts before choosing a UMI method.")
    totals[j] <- sum(y)
    detected[j] <- sum(y > 0)
    if (totals[j] > 0) {
      k <- length(y) - 9L
      top[j] <- if (k <= 1L) 1 else sum(sort(y, partial = k)[k:length(y)]) / totals[j]
    }
  }
  if (any(!is.finite(totals)) || any(totals <= 0))
    stop("Exclude zero-total cells in Quality control before comparing methods.")
  quant <- function(x) unname(stats::quantile(x, c(.1, .5, .9)))
  d <- quant(totals)
  list(key = pl_hash(source, genes, retained), genes = genes, cells = retained,
       n = n, g = g, depth = d, ratio = if (d[1] > 0) d[3] / d[1] else NA_real_,
       detected = quant(detected), zeros = 1 - sum(detected) / (as.double(g) * n),
       top10 = stats::median(top))
}

# Symbols can collide. Only an exact row ID identifies a gene for either operation.
pl_advisor_marker <- function(raw, retained, id, a = NULL) {
  z <- list(id = id, state = "absent", detected = NA_integer_, fraction = NA_real_,
            mean = NA_real_, included = FALSE, varying = NA, eligible = FALSE)
  if (!isTRUE(id %in% rownames(raw))) return(z)
  y <- as.numeric(raw[id, retained, drop = FALSE])
  z$detected <- sum(y > 0)
  z$fraction <- mean(y > 0)
  z$mean <- mean(y)
  z$included <- id %in% a$fit$genes
  z$state <- if (!z$detected) "zero" else if (is.null(a$fit)) "unfitted" else {
    values <- pl_input_values(a$expr)
    if (!id %in% rownames(values)) "unavailable" else {
      v <- as.numeric(values[id, , drop = FALSE])
      z$varying <- all(is.finite(v)) && diff(range(v)) > 0
      z$eligible <- z$varying
      row <- match(id, a$features$gene)
      if (!z$varying) "constant" else if (z$included) {
        if (isTRUE(a$features$marker_added[row])) "forced" else "included"
      } else if (id %in% a$fit$dropped || id %in% a$settings$include_genes) {
        z$eligible <- FALSE
        "unavailable"
      } else "below"
    }
  }
  z
}

pl_advisor_methods <- function() c(log10k = "Log 10,000", log1k = "Log 1,000",
                                   pearson = "Pearson θ = 100", FT10k = "Freeman–Tukey 10,000")

# Availability is separate from biological suitability. Never infer a method from a
# depth threshold. The preview worker still makes the definitive fit/rank checks.
pl_advisor_unavailable <- function(a = NULL, graph = NULL, limit = pl_memory_limit(),
                                  methods = pl_preview_methods, matrix_ok = nzchar(system.file(package = "Matrix")),
                                  cells = length(a$run$retained), worker = pl_job_can_isolate()) {
  keys <- names(pl_advisor_methods())
  reasons <- setNames(rep("", length(keys)), keys)
  if (!matrix_ok) reasons[] <- "The Matrix package is unavailable."
  if (isTRUE(cells > 300L) && !worker)
    reasons[] <- "These previews need the callr background worker. Check Setup before continuing."
  if (!is.null(a$fit) && !is.null(graph)) {
    x <- a$expr$counts
    peak <- function(dense) pl_preview_mib(x,length(a$fit$genes),ncol(a$fit$scores),graph$k,dense)
    if (peak(FALSE) > limit) reasons[] <- "Retaining a preview would exceed the memory budget."
    if (peak(TRUE) > limit)
      reasons["pearson"] <- "The residual matrix would exceed the preview memory budget."
  }
  for (key in keys) if (!pl_preview_spec(key)$method %in% methods)
    reasons[key] <- "This method is unavailable in this app."
  reasons
}

pl_advisor_route <- function(goal, composition = "unsure", context = "unsure", global = "unsure",
                             design = "unsure", block = NULL, unavailable = character()) {
  if (!is.null(block)) return(list(kind = "blocked", reason = block, choices = character()))
  if (!isTRUE(goal %in% c("major","rare","state","marker","de","absolute","unsure")))
    return(list(kind = "waiting", choices = character()))
  note <- c(switch(composition,
    mixed = "Different cell types can naturally contain different amounts of RNA.",
    enriched = "Closely related cells can differ in RNA content as their state changes.",
    sorted = "Even cells sorted for one type can vary in size or activity."),
    switch(context, replicates = "Check whether the pattern repeats in each independent sample.",
      conditions = "Condition, tissue and platform effects can overlap. Check each capture separately.",
      reference = "Changing the reference can change which cells match. This preview stays within your sample."),
    if (identical(global, "yes")) "Equalizing totals can hide a real change in RNA per cell.")
  simple <- function(kind, reason) list(kind = kind, reason = reason, context = note, choices = character())
  if (goal == "marker") return(simple("marker",
    "Start with the recorded RNA. You can inspect any measured gene without changing the grouping."))
  if (goal == "absolute") return(simple("absolute",
    "Counts alone cannot separate RNA content from capture efficiency. Absolute RNA per cell needs independent calibration, such as suitable spike-ins. Compare relative abundance only."))
  if (goal == "de") return(simple("de", if (identical(design, "yes"))
    "Use raw counts summed by donor and cell type in Differential expression. Check the donor and group assignments there first."
    else "Check for independent donors and group metadata first. Cells from the same donor cannot replace independent replicates. Keep any group differences descriptive."))
  candidates <- switch(goal, major = c("log10k","log1k","pearson"),
    rare = c("log10k","log1k","FT10k"), state = c("log10k","pearson"), "log10k")
  reason <- switch(goal,
    major = "A common total lets you compare RNA proportions. Check whether the main populations stay together when small counts get different weights.",
    rare = "A few counts can change which cells look alike. Check whether the small group stays together at a lower log target and with a square-root transform.",
    state = "Similar states can differ by small shifts in expression. Compare a log scale with deviations from expected counts. Evidence for choosing between them is limited.",
    "Start with a familiar scale for relative RNA. Decide which difference matters before changing methods.")
  excluded <- intersect(candidates, names(unavailable)[nzchar(unavailable)])
  choices <- setdiff(candidates, excluded)
  if (!"log10k" %in% choices) return(c(simple("blocked", "No supported starting comparison is available."),
                                             list(excluded = unavailable[excluded])))
  list(kind = "normalize", reason = reason, choices = choices, context = note, excluded = unavailable[excluded])
}
