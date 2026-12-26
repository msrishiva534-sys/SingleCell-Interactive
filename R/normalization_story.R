# Keep the inputs outside renderUI so changing a barcode never resets the sample table or decision.
pl_normalization_evidence_ui <- function(ns) {
  div(class = "pl-card pl-layer",
    uiOutput(ns("ne_body"), class = "pl-state"),
    conditionalPanel(sprintf("output['%s']", ns("ne_available")),
      pl_layer_detail(ns("ne_sources"), "Add sample or group labels", "Use existing annotations without fitting another model.",
        p("For an upload, identify the preparation. The bundled PBMC examples are cells."),
        selectInput(ns("ne_specimen"), "Preparation for uploaded RNA", c("Unknown", "Cells", "Nuclei")),
        p("Optional local TSV with headers ", code("capture"), ", ", code("barcode"), ", ",
          code("group"), " and ", code("sample"), ". Include at least one of group or sample. Use the capture ID above.",
          " Supply one row per known barcode. Leave missing labels blank. Avoid personal identifiers."),
        fileInput(ns("ne_labels"), "Local group or sample table", accept = c(".tsv", ".txt")),
        actionButton(ns("ne_clear"), "Stop using uploaded labels")),
      pl_layer_detail(ns("ne_cells_detail"), "Which cells changed neighbors or groups?",
        "Sort or search the paired cells. Click or press Enter to follow a barcode.",
        pl_layer_rows(ns, "ne_cells", "barcode")),
      pl_layer_detail(ns("ne_gene_detail"), "Which genes entered either PCA?",
        "Choose a stable feature ID to compare its measured counts and transformed inputs.",
        pl_layer_rows(ns, "ne_genes", "gene")),
      h4("Did the same cells stay together?"),
      uiOutput(ns("ne_seed")),
      conditionalPanel(sprintf("output['%s']", ns("ne_ready")),
        actionButton(ns("ne_repeat"), "Compare with a second Leiden seed")),
      pl_layer_detail(ns("ne_clusters"), "Inspect every cluster overlap",
        "Compare memberships rather than the cluster numbers.",
        p("Every nonempty intersection appears below. Omitted pairs share zero cells. ",
          "Jaccard = shared cells / cells in either cluster. Best includes ties within each parent. ",
          "A split sends members to several groups. A merger receives members from several groups. Even one cell can count."),
        div(class = "pl-rows", DT::DTOutput(ns("ne_pairs")))),
      h4("What changed within this population?"),
      uiOutput(ns("ne_population")),
      pl_layer_detail(ns("ne_subsets"), "Inspect all groups and samples",
        "Check small groups and their denominators across samples.",
        p("Sort by cells to find small groups. A sample with no observed members has no row. ",
          "Each link starts in the displayed group and sample. Its target may come from any sample."),
        div(class = "pl-rows", DT::DTOutput(ns("ne_pop")))),
      h4("Which run should I keep?"),
      p("Keep the trial if it addresses a depth concern and preserves evidence you trust. ",
        "Return if comparable populations lose support. Defer when evidence conflicts or a rare group lacks replication. ",
        "Check sampling depth, ambient RNA and doublets before interpreting an island."),
      div(class = "pl-line",
        actionButton(ns("ne_previous"), "Return to previous run"),
        actionButton(ns("ne_accept"), "Keep named trial", class = "btn-primary"),
        actionButton(ns("ne_defer"), "Decide later")),
      uiOutput(ns("ne_decision")),
      p(class = "small-muted", "The ZIP includes paired links, cluster matches and population summaries. ",
        "Default exports alias barcodes and supplied labels. Private exports can include real group and sample names.")))
}

# Preserve zero as a measurement and distinguish undefined fractions from a measured absence.
pl_evidence_rate <- function(count, total) {
  ifelse(is.na(count) | is.na(total) | total == 0, "Undefined",
         sprintf("%d / %d (%.1f%%)", count, total, 100 * count / total))
}

# A trace describes each coordinate in its own fitted basis. Never subtract arbitrary PC axes.
pl_cell_story <- function(x, ns) {
  b <- x$barcode
  g <- x$gene
  if (!isTRUE(b %in% x$old$ids)) return(p("Choose a retained barcode. Excluded cells have no fitted neighbors."))
  values <- function(a, part, label) {
    fit <- a$fit
    used <- g %in% fit$genes
    value <- if (used) as.numeric(a$expr$values[g, b])
    # Trace one additive term of the full score. The selected gene can be absent in a recipe.
    term <- if (used) (value - fit$center[g]) / fit$scale[g] * fit$loadings[g, 1]
    data.frame(Run = label, Input = if (used) pl_layer_short(value) else "Outside PCA",
      PC1_term = if (used) pl_layer_short(term) else "Excluded", PC1 = pl_layer_short(fit$scores[b, 1]),
      PC2 = if (ncol(fit$scores) > 1L) pl_layer_short(fit$scores[b, 2]) else "Unavailable",
      Leiden = if (!is.null(part)) unname(part$membership[b]) else "Unavailable", row.names = NULL)
  }
  rows <- rbind(values(x$before, x$p0, "Previous"), values(x$after, x$p1, "Trial"))
  links <- x$links
  kept <- length(links$retained[[b]])
  # Follow both matrices with the shared barcode. Use measured RNA for the observed count.
  tagList(h4("Follow ", b, " · ", g),
    p("Imported count ", as.numeric(x$before$run$raw[g, b]), " · input count ", as.numeric(x$before$expr$counts[g,b]),
      " · input depth ", x$before$expr$totals[[b]], ". ",
      kept, " retained, ", length(links$lost[[b]]), " lost and ", length(links$gained[[b]]), " gained neighbors."),
    div(class = "pl-overflow", calc_table(rows, text = TRUE)),
    pl_layer_detail(ns("ne_point"), "Inspect this cell’s links and PC calculation",
      "Follow a neighbor to its measurement in both runs.",
      p("PC1 term = (input − gene mean) / fitted divisor × loading. Sum all selected terms for PC1. ",
        "A refit can rotate axes or flip their signs. Compare the identities of neighbors across runs. ",
        "Leiden labels belong to their own graphs."),
      p("In Normalize, trace the input from the same barcode. In PCA, open the calculation to inspect each term."),
      pl_layer_rows(ns, "ne_neighbors", "barcode"), math = TRUE))
}

pl_evidence_story <- function(x, ns, active) {
  heading <- h3("Did this work for my analysis?")
  if (is.null(x)) return(tagList(heading,
    if (identical(active$normalization$method,"wagner") &&
        !identical(active$normalization$graph_settings$metric,"euclidean"))
      p("The preset switched to Euclidean distance. This panel needs the same distance rule on both sides. ",
        "Use Return to previous run in Normalize. Then freeze that run here and choose Complete workflows to compare the preset with the original distance rule.")
    else if (!is.null(active$normalization))
      p("The paired result needs the original applied graph settings and a selected gene. ",
        "Restore those settings in Neighbors or return to the previous run in Normalize.")
    else p("Build a graph in Neighbors. For a saved cluster comparison, run Leiden in Clusters. ",
           "In Normalize, preview a method, name it and choose Use for analysis. Come back here to compare both runs.")))
  a <- x$before
  z <- x$after
  ab <- x$links
  # Separate a method-specific feature recipe from a controlled change in transformation.
  shared <- length(intersect(a$fit$genes, z$fit$genes))
  preset <- identical(z$normalization$method,"wagner")
  controlled <- identical(a$fit$genes, z$fit$genes) && identical(a$settings$scale,z$settings$scale) &&
    !preset && z$expr$method != "sct"
  method <- function(v) paste(pl_or(v$normalization$name, v$id), pl_input_label(v$expr),
    if (v$expr$method %in% pl_depth_methods) paste("target", v$expr$target))
  div(`data-pl-barcode` = x$barcode, `data-pl-gene` = x$gene,
    heading, p(strong(method(a)), " → ", strong(method(z))),
    p(x$source, " · ", a$capture, " · ", x$specimen, " · ", pl_or(a$run$settings$units, "unknown"), " units · ",
      nrow(a$expr$counts), " measured genes · ", ncol(a$expr$counts), " retained · median input depth ",
      pl_layer_short(median(a$expr$totals)), ". ",
      if (identical(a$run$settings$artifact$layer, "corrected")) "Depth uses corrected estimates." else "Depth uses imported counts."),
    p("Same capture, QC and count layer. ", x$new$settings$npcs, " PCs · ", x$new$settings$metric,
      " distance · ", x$new$k, " neighbors per cell. ",
      if (controlled) paste("Same", shared, "PCA genes and scaling.")
      else if (preset) paste("Wagner-inspired workflow.", shared, "genes in both fits. The trial uses all varying genes, centers without dividing by SD and measures Euclidean distances.")
      else paste("Combined recipe.", shared, "genes shared across", length(a$fit$genes), "previous and",
                 length(z$fit$genes), "trial genes. Feature selection can also affect the result.")),
    if (length(c(a$normalization$info$warnings, z$normalization$info$warnings)))
      p(class = "pl-block", "A model reported warnings. Inspect the fitting messages in Normalize before deciding."),
    div(class = "pl-flow",
      pl_layer_jump(ns("ne_cells_detail"), "Directed links kept", "Count each source and destination once.",
                    pl_evidence_rate(ab$kept, ab$links)),
      pl_layer_jump(ns("ne_cells_detail"), "Cells losing neighbors", "At least one outgoing link was lost.",
                    pl_evidence_rate(sum(ab$rows$kept < ab$rows$before), nrow(ab$rows)))),
    p("Each direction counts separately. A change of rank alone keeps the link. ",
      "Neither overlap nor a clear UMAP establishes accuracy."),
    pl_cell_story(x, ns))
}

# Adjusted Rand compares pairs of cells while accounting for expected agreement at fixed cluster sizes.
pl_seed_story <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.null(x$p1)) return(p("Finish Leiden in Clusters to compare group membership."))
  if (is.null(x$p0)) return(p("No completed parent partition was saved. The button below will fit a temporary ",
    "parent partition at the trial settings, then repeat both with a second seed. Neither saved run changes."))
  show <- function(v) if (is.finite(v)) sprintf("%.3f", v) else "undefined"
  pairs <- x$groups$pairs
  setting <- function(p) paste("resolution", p$resolution, "and seed", p$seed)
  check <- x$repeat_check
  tagList(p(if (x$reconstructed) "Diagnostic parent " else "Saved parent ", setting(x$p0), " → trial ", setting(x$p1), ". ",
      length(unique(pairs$before)), " → ", length(unique(pairs$after)), " groups. ",
      length(unique(pairs$before[pairs$split])), " split, ", length(unique(pairs$after[pairs$merge])), " merged."),
    if (!x$same_settings) p(class = "pl-block", "Leiden settings differ. This change cannot isolate normalization."),
    p("Adjusted Rand agreement across runs ", strong(show(x$groups$ari)), ". ",
      "One means identical membership up to renaming, zero is chance-level agreement and negative values are possible. ",
      "A degenerate partition can leave this undefined."),
    if (is.null(check)) p("Check seed variation on each graph before interpreting a difference.")
    else p("Same-graph agreement with a second seed · previous ", show(check$before$ari),
      " (seed ", check$before$repeat_seed, "), trial ", show(check$after$ari), " (seed ", check$after$repeat_seed, "). ",
      "One repeat illustrates variation. It cannot establish statistical significance."))
}

# The selected barcode identifies its group and sample. Percentages appear beside their actual counts.
pl_population_story <- function(x) {
  if (is.null(x)) return(NULL)
  if (!is.null(x$pop$problem)) return(p(class = "pl-block", x$pop$problem))
  rows <- x$pop$rows
  group <- if (is.null(x$labels)) "All cells" else unname(x$labels[x$barcode])
  sample <- if (is.null(x$samples)) "All samples" else unname(x$samples[x$barcode])
  at <- which(rows$group == group & rows$sample == sample)
  explanation <- if (x$external) "Supplied group labels. Check that these were collected independently."
    else if (is.null(x$labels)) "No group labels. Different cell types may have different RNA content."
    else if (x$reconstructed) "Groups from a temporary parent partition. Agreement favors the parent by construction."
    else "Groups frozen from parent Leiden. Agreement favors the parent by construction."
  # A bar always spans 0 to 100 percent. Undefined rates get text only, never an invented zero.
  compare <- function(title, a, b, n = NULL, m = n) {
    side <- function(v, denom, name, color) {
      value <- if (is.null(denom)) v else v / denom
      display <- if (!is.finite(value)) "Undefined" else if (is.null(denom))
        sprintf("%.2f%%", 100 * value) else pl_evidence_rate(v, denom)
      div(style = "flex:1 1 160px", name, " · ", strong(display),
        if (is.finite(value)) div(class = "pl-track", div(style = sprintf("height:100%%;width:%.6f%%;background:%s",
          value * 100, color))))
    }
    tagList(strong(title), div(class = "pl-flow", side(a, n, "Previous", "#416788"), side(b, m, "Trial", "#106961")))
  }
  tagList(
    if (!is.null(x$problem)) p(class = "pl-block", "Table rejected. ", x$problem, " Using built-in grouping."),
    p(explanation, if (is.null(x$samples)) " No sample labels." else " Grouped by supplied sample.",
      " Missing group labels · ", x$pop$missing_groups, ". Missing sample labels · ", x$pop$missing_samples, "."),
    if (!nrow(rows)) p("No retained cell has all required labels. Check group and sample coverage or clear the uploaded table.")
    else if (length(at) != 1L) p("No complete stratum for this barcode. Choose a labeled retained barcode.")
    else {
      r <- rows[at, ]
      tagList(p(strong(group, " · ", sample), " · ", r$cells, " cells. ", x$gene, " detected in ",
          pl_evidence_rate(r$detected, r$cells), " using imported counts."),
        compare("Fraction of PC variation explained by log depth", r$depth_before, r$depth_after),
        if (!is.null(x$labels)) compare("Links to the same group among labeled neighbors",
          r$same_before, r$same_after, r$labelled_before, r$labelled_after),
        compare("Links from marker-positive cells to marker-positive neighbors",
          r$marker_before, r$marker_after, r$marker_links),
        if (!is.null(x$labels) && !anyNA(x$labels) && sum(x$labels == group) <= x$old$k)
          p("Small group. At most ", sum(x$labels == group) - 1L, " of ", x$old$k,
            " neighbors can match the label because a cell cannot be its own neighbor."),
        p("A lower depth association can reflect loss of real RNA differences. A common marker can have high agreement ",
          "even when an entire rare group loses its neighbors. A detected marker is any positive imported count."))
    },
    tags$details(class = "pl-detail", tags$summary("How to interpret these measures and their limits"),
      p("For each group and sample, center log input depth d and the graph PC columns X. For cosine, first scale ",
        "each cell’s PC vector to length one. The fitted fraction is ‖Xᵀd‖² / (‖d‖² × sum of squared X entries). ",
        "Fewer than three cells, constant depth or constant coordinates leave it undefined. Small samples can inflate it."),
      p("Count outgoing links from detected sources to detected targets. Divide by detected sources × k. ",
        "For group agreement divide matches by links to targets with known labels. A zero denominator is undefined."),
      p("The marker contributed to depth and may have entered feature selection or PCA. This is a descriptive check. ",
        "No gene was held out. Choosing it after seeing clusters can bias interpretation."),
      p("Published benchmark · ", tags$a(href = "https://www.nature.com/articles/s41592-023-01814-1",
          "Ahlmann-Eltze and Huber", target = "_blank", rel = "noopener noreferrer"),
        " compared transformations using several tasks including downsampling. These two runs reuse one capture. ",
        "Independent samples, labels and sequencing depth may differ from the study."),
      p("Code · R/normalization_populations.R · pl_population_evidence and pl_population_depth. ",
        "R/normalization_overlap.R · pl_link_changes and pl_group_changes. Leiden · ", x$p1$backend)))
}

# The table callbacks carry IDs, never visible row positions. Reject events generated by a different comparison.
pl_evidence_tables <- function(input, output, session, ctx, evidence) {
  ns <- session$ns
  scope <- function(x) pl_hash(x$key, x$gene, x$barcode, x$labels, x$samples)
  table_for <- function(x, rows, id, kind = "barcode")
    pl_layer_table(rows, ns, id, kind, "ne_point", x$after$id, scope(x))
  output$ne_cells <- DT::renderDT({
    x <- req(evidence())
    rows <- x$links$rows
    ids <- rows$barcode
    rows$lost <- rows$before - rows$kept
    rows$gained <- rows$after - rows$kept
    rows$before <- rows$after <- NULL
    rows$previous <- unname(x$p0$membership[ids])
    rows$trial <- unname(x$p1$membership[ids])
    rows$group <- unname(x$labels[ids])
    rows$sample <- unname(x$samples[ids])
    table_for(x, rows, "ne_cells")
  })
  output$ne_genes <- DT::renderDT({
    x <- req(evidence())
    f <- x$before$run$features
    rows <- data.frame(gene = f$feature_id, symbol = f$name, previous = f$feature_id %in% x$before$fit$genes,
                       trial = f$feature_id %in% x$after$fit$genes)
    table_for(x, rows, "ne_genes", "gene")
  })
  neighbors <- function(x) {
    b <- x$barcode
    req(isTRUE(b %in% x$old$ids))
    # Include both ranks so retained edges can move without counting as a lost link.
    ids <- function(g) g$ids[g$idx[match(b, g$ids), ]]
    previous <- ids(x$old)
    current <- ids(x$new)
    all <- union(previous, current)
    data.frame(barcode = all, status = ifelse(!all %in% previous, "Gained", ifelse(all %in% current, "Retained", "Lost")),
               previous_rank = match(all, previous), trial_rank = match(all, current))
  }
  output$ne_neighbors <- DT::renderDT({
    x <- req(evidence())
    table_for(x, neighbors(x), "ne_neighbors")
  })
  select <- function(event, kind) {
    x <- req(evidence())
    req(identical(event$run, x$after$id), identical(event$scope, scope(x)),
        is.character(event$id), length(event$id) == 1L)
    if (kind == "gene" && event$id %in% rownames(x$before$expr$counts)) ctx$pick(gene = event$id)
    if (kind == "barcode" && event$id %in% x$old$ids) ctx$pick(barcode = event$id)
    if (kind == "neighbor" && event$id %in% neighbors(x)$barcode) ctx$pick(barcode = event$id)
  }
  observeEvent(input$ne_neighbors_pick, select(input$ne_neighbors_pick, "neighbor"))
  observeEvent(input$ne_cells_pick, select(input$ne_cells_pick, "barcode"))
  observeEvent(input$ne_genes_pick, select(input$ne_genes_pick, "gene"))
  output$ne_pairs <- DT::renderDT({
    rows <- req(evidence()$groups$pairs)
    DT::formatRound(DT::datatable(rows, rownames = FALSE, selection = "none", escape = TRUE), "jaccard", 4)
  })
  output$ne_pop <- DT::renderDT({
    rows <- req(evidence()$pop$rows)
    percent <- function(v) ifelse(is.na(v), "Undefined", sprintf("%.2f%%", v * 100))
    tab <- data.frame(Group = rows$group, Sample = rows$sample, Cells = rows$cells, Detected = rows$detected,
      Depth_previous = percent(rows$depth_before), Depth_trial = percent(rows$depth_after),
      Group_previous = pl_evidence_rate(rows$same_before, rows$labelled_before),
      Group_trial = pl_evidence_rate(rows$same_after, rows$labelled_after),
      Marker_previous = pl_evidence_rate(rows$marker_before, rows$marker_links),
      Marker_trial = pl_evidence_rate(rows$marker_after, rows$marker_links))
    DT::datatable(tab, rownames = FALSE, selection = "none", escape = TRUE, options = list(order = list(list(2, "asc"))))
  })
}
