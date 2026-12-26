# A stable card below the marker table. Expanding a calculation never reruns the model.
pl_withhold_ui <- function(ns) {
  gate <- function(id, ...) conditionalPanel(sprintf("output['%s']", ns(id)), ...)
  div(class = "pl-layer pl-card pl-step-card",
    h3(class = "pl-question", "Would these cells still group together?"),
    p("Here are the cells we found. Hide one gene from the calculation. Which cells still end up together?"),
    gate("wh_demo",
      p("Start with the platelet-like group. First remove PPBP and PF4 from the small PBMC panel. Then test GP9."),
      actionButton(ns("wh_example"), "Try the nine-cell example", class = "btn-primary")),
    uiOutput(ns("wh_status"), role = "status"),
    div(class = "pl-line",
      actionButton(ns("wh_run"), "Withhold selected gene from active fit"),
      gate("wh_busy", actionButton(ns("wh_cancel"), "Cancel comparison"))),
    p(class = "small-muted", "Same retained cells and QC. The single-gene action starts afresh from the active count layer. Neither action replaces your analysis."),
    pl_panel_inputs(ns),
    gate("wh_ready",
      uiOutput(ns("wh_result"), role = "status"),
      selectInput(ns("wh_compare"), "Inspect a refitted group", choices = character(), width = "220px"),
      uiOutput(ns("wh_match")),
      plotOutput(ns("wh_plot"), height = "320px"),
      p(class = "small-muted", "Each dot represents a retained cell. Positions on the right stay fixed at the reference PCA scores. Leiden uses graph weights, independent of UMAP."),
      p("Did the same cells stay together? Highlight lost cells to see who left the matched group. Gained cells joined from elsewhere. The original fit stays in place."),
      div(class="pl-line",selectInput(ns("wh_side"),"Which cells should we follow?",
            c("Left the matched group"="Lost","Joined it"="Gained","Stayed together"="Kept")),
          actionButton(ns("wh_mark"),"Highlight these cells")),
      uiOutput(ns("wh_trace")),
      pl_curve_view(ns),
      pl_panel_view(ns),
      pl_layer_detail(ns("wh_rows"), "Every retained cell and its counts",
        "Select a barcode with a click or Enter to trace its arithmetic.",
        p("Member means in the original group. Status compares it with the inspected group. Search for Lost or Gained to find changed IDs."),
        div(style = "overflow-x:auto", pl_layer_rows(ns, "wh_counts", "barcode"))),
      pl_layer_detail(ns("wh_calculation"), "How was the score calculated and which links changed?",
        "Inspect the selected observation, the assumptions and the exact neighbor IDs.", uiOutput(ns("wh_math")), math = TRUE),
      pl_layer_detail(ns("wh_all"), "All competing overlaps",
        "Compare each trial group with the same original members, including ties and zero overlap.",
        p("A split sends these cells to multiple groups. A merger brings cells from multiple groups together. ",
          "Jaccard = shared members / distinct members in either group. Best marks every maximum."),
        div(style = "overflow-x:auto", DT::DTOutput(ns("wh_matches")))),
    p(class = "small-muted", "A stable group may share other signals. QC, earlier corrections and the panel or group choice may already reflect this gene. ",
      "This tests sensitivity on these cells. Confirm identity in independent samples with labels or other measurements.")))
}

# All labels and denominators come from the saved study, including when the sidebar has changed.
pl_withhold_summary <- function(x) {
  if (!is.null(x$panel)) return(pl_panel_summary(x))
  t <- x$counts
  r <- x$recipe
  best <- x$matches[x$matches$best, ]
  selected <- t$member
  links <- x$links$rows
  # Separate observed detection from any estimated correction used as the model input.
  detection <- function(keep) if (!any(keep)) "no comparison cells" else
    paste(fmt(sum(t$observed[keep] > 0)), "/", fmt(sum(keep)))
  tagList(
    h4(if (x$example) "Nine-cell example · PPBP and PF4 already hidden" else "Single gene · active reference",
       " · withholding ", x$gene),
    if (x$example) p("230 genes → 228 → 227. Across the frozen group, ", fmt(sum(t$full[selected])),
                     " − ", fmt(sum(t$PPBP[selected])), " PPBP − ", fmt(sum(t$PF4[selected])), " PF4 = ",
                     fmt(sum(t$before[selected])), "."),
    p("Reference ", x$group, " · ", x$capture, " · ", fmt(length(x$ids)), " cells. ",
      "Input counts across the same ", fmt(length(x$members)), " cells changed from ",
      strong(fmt(sum(t$before[selected]))), " to ", strong(fmt(sum(t$after[selected]))),
      ". Across all cells, ", fmt(sum(t$before)), " → ", fmt(sum(t$after)), "."),
    p(strong("Best Leiden overlap "), paste(sprintf("%s (%d / %d)", best$after, best$shared, best$union), collapse = ", "),
      if (nrow(best) > 1L) " · tied. Inspect each match below.",
      ". Directed links kept ", fmt(x$links$kept), " / ", fmt(x$links$links), " overall and ",
      fmt(sum(links$kept[selected])), " / ", fmt(sum(links$before[selected])), " from this group."),
    if (x$example) p("Ward, five groups · best overlap with the 228-gene group at 230, 228 and 227 genes respectively ",
                     paste(fmt(x$ward), collapse = ", "), "."),
    p(strong("Observed detection "), detection(selected), " in the group and ", detection(!selected), " outside. ",
      if (r$corrected) "Input counts are corrected estimates. " else "Input counts are imported observations. ",
      if (r$pairs > 0) paste0("Marker AUC on reference log expression = ", fmt(r$wins), " / ", fmt(r$pairs),
          " = ", fmt(r$wins / r$pairs), ". Ties count half.") else "Marker AUC is unavailable without outside cells."),
    p("PCA used ", fmt(length(r$genes_before)), " → ", fmt(length(r$genes_after)), " genes. ",
      x$gene, if (x$gene %in% r$genes_before) " entered the reference PCA. " else " was outside PCA but included in the input matrix. ",
      pl_input_label(list(method = r$method)), if (length(r$target_before)) paste0(" · target ", fmt(r$target_before), " → ", fmt(r$target_after)),
      " · ", r$graph$npcs, " graph PCs · ", r$graph$metric, " · k = ", r$effective_k, "."),
    if (length(x$warnings)) p(class = "pl-block", paste(x$warnings, collapse = " ")))
}

# A QC exclusion is neither a zero nor a withheld measurement.
pl_withhold_trace <- function(x, id) {
  if (!isTRUE(id %in% x$ids)) return(p("This barcode is unavailable or outside the retained cohort. Choose a retained cell."))
  row <- x$counts[match(id, x$ids), ]
  name <- if (is.null(x$panel)) x$gene else paste(length(x$gene), "genes · pooled count")
  div(class = "pl-state", `data-pl-gene` = name, `data-pl-barcode` = id,
    if (x$example) p("Full depth − PPBP − PF4 = ", paste(fmt(row$full), "−", fmt(row$PPBP), "−", fmt(row$PF4), "=", fmt(row$before)), "."),
    p(strong(id), " · ", name, " observed ", fmt(row$observed),
      ". Depth after withholding = ", fmt(row$before), " − ", fmt(row$input), " = ", strong(fmt(row$after)),
      ". Withheld rows are absent from the refit. An observed zero remains a measured zero."))
}

# Expand the chosen term only. The aggregated score always uses the whole reference cohort.
pl_withhold_math <- function(x, id) {
  if (!isTRUE(id %in% x$ids)) return(p("Select a retained barcode for arithmetic."))
  tab <- x$counts
  row <- tab[match(id, x$ids), ]
  r <- x$recipe
  # Return all destinations by stable ID, including empty sets.
  show_ids <- function(kind) paste(pl_or(x$links[[kind]][[id]], "none"), collapse = ", ")
  tagList(
    h4(id, " · ", if (is.null(x$panel)) x$gene else "pooled panel"),
    if (!is.null(x$panel)) p("Sum the selected counts across panel genes first. Treat the sum as one category ",
      "against all remaining genes. This pooled deviance is descriptive. PCA selection still ranks individual genes."),
    if (x$example && is.null(x$panel)) {
      y <- x$retained_gene[[id]]                               # A remaining numerator can stay fixed while depth changes.
      p("GNG11 has ", fmt(y), " counts in both fits. ln(1 + ", fmt(y), " × 10,000 / ", fmt(row$before), ") = ",
        fmt(log1p(y * 10000 / row$before), 7), ". With denominator ", fmt(row$after),
        " it becomes ", fmt(log1p(y * 10000 / row$after), 7), ".")
    },
    p(strong("Deviance. "), "Under a constant share, p = ", fmt(sum(tab$input)), " / ", fmt(sum(tab$before)),
      ". Expected μ = depth × p = ", fmt(row$before), " × p = ", fmt(row$expected, 8), "."),
    p("For count y = ", fmt(row$input), " and depth n = ", fmt(row$before),
      ", binomial deviance is 2[y ln(y/μ) + (n−y) ln((n−y)/(n−μ))] = ", fmt(row$deviance, 8),
      ". A zero numerator contributes zero to that term. Sum across all cells = ", fmt(sum(tab$deviance), 8),
      ". Ranking rule used here · ", r$model$feature_rule, ". ",
      if (r$model$feature_rule != "deviance") "Deviance is descriptive here. SCT residual variance selected the genes."),
    p(strong("Marker enrichment. "), "After grouping, AUC compares each inside cell with every outside cell. ",
      "Here the marker scale uses log1p at target ", fmt(r$marker_log_target), ". Higher earns one win, equal earns half. The group was selected on these data."),
    p(strong("Removal. "), "Only the new fit answers the sensitivity question. ",
      "All withheld rows leave before recomputing totals, normalization, features, PCA, the neighbor graph and Leiden."),
    p("Retained neighbors · ", show_ids("retained")),
    p("Lost · ", show_ids("lost"), ". Gained · ", show_ids("gained"), "."),
    p("Leiden resolution ", r$leiden$resolution, ". Seed ", r$leiden$seed, " repeated with ", r$repeat_seed,
      " on each fixed graph. Whole-partition adjusted Rand agreement before and after removal respectively · ",
      paste(fmt(x$repeat_ari), collapse = ", "), ". One repeat measures limited sensitivity. NA means agreement is undefined."),
    p("R/withhold_refit.R · pl_withhold_refit · ", r$model$solver, " · ", r$model$pca$solver, " · ", r$leiden$backend,
      ". R/phase_math.R · pl_deviance_terms. The download includes settings, feature IDs, counts and links."),
    if (length(x$messages)) p(paste(x$messages, collapse = " ")))
}

# A common vertical count scale and one frozen embedding avoid apparent movement from refitting axes.
pl_withhold_plot <- function(x, status, id) {
  old <- par(mfrow = c(1, 2), mar = c(4, 4, 3, 1), cex = 0.86)
  on.exit(par(old))
  t <- x$counts
  i <- match(id, x$ids)
  palette <- c(Outside = "#bbc9d2", Kept = "#11756b", Lost = "#b3481b", Gained = "#624db2")
  # Spread tied counts horizontally and deterministically. Do not consume a model seed or sample cells.
  xx <- ifelse(t$member, 1, 2) + ((seq_len(nrow(t)) * 0.618034) %% 1 - 0.5) * 0.54
  plot(xx, t$observed, xlim = c(0.5, 2.5), ylim = c(0, max(1, t$observed)), xaxt = "n",
       xlab = "Reference membership", ylab = "Imported counts", main = if (is.null(x$panel)) "Observed gene counts" else "Observed panel counts",
       pch = 16, col = ifelse(t$member, "#11756b", "#6a8498"))
  axis(1, 1:2, c("Inside", "Outside"))
  if (length(i) && !is.na(i)) points(xx[i], t$observed[i], pch = 1, cex = 1.8, lwd = 2)
  # Draw outsiders first, then changed members and a ring around the selected cell.
  z <- x$coordinates
  two <- ncol(z) > 1L
  y <- if (two) z[, 2] else rep(0, nrow(z))
  o <- order(match(status, names(palette)))
  plot(z[o, 1], y[o], pch = 16, col = palette[status[o]], xlab = "PC1", ylab = if (two) "PC2" else "",
       yaxt = if (two) "s" else "n", main = "Fixed reference scores")
  if (length(i) && !is.na(i)) points(z[i, 1], y[i], pch = 1, cex = 1.8, lwd = 2)
  legend("topright", names(palette), pch = 16, col = palette, bty = "n", cex = 0.76)
}
