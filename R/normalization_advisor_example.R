# Aggregate teaching fixtures. The profile path reads only a count summary.
# The reveal path never receives live counts, annotations or user metadata.
pl_advisor_data_dir <- function() file.path(getOption("pencil.project","."),"data","advisor")

pl_example_read <- function(root, name) {
  path <- file.path(root, paste0(name, ".csv"))
  if (!file.exists(path)) stop("This archived table is missing. Live previews are still available.")
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

pl_example_case <- function(goal, donor, reference, dataset, scenario, root = pl_advisor_data_dir()) {
  if (identical(goal, "major")) {
    z <- pl_example_read(root, "pbmc_profiles")
    r <- z[z$donor == donor, , drop = FALSE]
    if (nrow(r) != 1L || !isTRUE(reference %in% c("balanced","opposite")))
      stop("Choose one archived donor and reference.")
    profile <- list(n=r$n_cells, g=r$n_genes, depth=c(r$p10_depth,r$median_depth,r$p90_depth),
                    ratio=r$p90_p10, zeros=r$sparsity, top10=r$top10_share_median)
    label <- paste(donor, if (reference == "balanced") "· balanced reference" else "· opposite health status")
    key <- list(goal=goal, donor=donor, reference=reference)
  } else {
    if (!identical(goal,"rare")) stop("Choose a research example.")
    z <- pl_example_read(root,"sorted_profiles")
    r <- z[z$dataset == dataset & z$scenario == scenario, , drop=FALSE]
    if (nrow(r) != 1L) stop("Choose a mixture and scenario.")
    profile <- list(n=r$n_cells, g=r$n_genes, depth=c(r$depth_p10,r$depth_median,r$depth_p90),
                    ratio=r$depth_ratio, zeros=r$zero_fraction, top10=r$median_top10,
                    detected=c(r$detected_p10,r$detected_median,r$detected_p90))
    label <- paste(dataset, if (scenario == "synthetic_rare") "· simulated rarity" else "· original mixture")
    key <- list(goal=goal, dataset=dataset, scenario=scenario)
  }
  list(key=key, label=label, profile=profile, route=pl_advisor_route(goal, "mixed","reference"))
}

# These are historical analogues, not a list of selectable normalization engines.
# The native residual rank changes the feature mask even at the same theta.
pl_example_methods <- function() c(log10k="Log 10,000", log1k="Log 1,000", log100k="Log 100,000",
  FT10k="Freeman–Tukey 10,000", Pearson100="Pearson θ = 100",
  Pearson100_var="Pearson θ = 100 + new gene ranking")

pl_example_reveal <- function(case, root = pl_advisor_data_dir()) {
  key <- case$key
  major <- key$goal == "major"
  methods <- names(pl_example_methods())
  if (major) {
    d <- pl_example_read(root,"pbmc_scores")
    d <- d[d$test_donor == key$donor & d$goal == "major" &
      startsWith(d$fold,"balanced_") == (key$reference == "balanced"), , drop=FALSE]
    # Respect the supplied v0.3.0 correction and also fail closed if a flag drifts.
    eligible <- as.logical(d$eligible_variant_v030)
    if (!identical(eligible, d$method %in% methods) ||
        !identical(as.logical(d$fixed_feature_transform[eligible]), d$method[eligible] != "Pearson100_var"))
      stop("The archived eligibility flags need review.")
    d <- d[eligible, , drop=FALSE]
    phases <- c("clean", "half_depth")
    metric <- "macro_F1"
  } else {
    d <- pl_example_read(root,"sorted_scores")
    d <- d[d$dataset == key$dataset & d$scenario == key$scenario & d$method %in% methods, , drop=FALSE]
    phases <- c("full","half")
    metric <- "rare_recall"
  }
  selected <- case$route$choices
  selected[selected == "pearson"] <- "Pearson100"
  if (nrow(d) != 2L * length(methods) || !all(d$condition %in% phases) ||
      anyDuplicated(d[c("condition","method")]) || any(!is.finite(d[[metric]])))
    stop("The archived rows do not form one complete comparison.")
  order <- c(selected, setdiff(methods,selected))
  results <- lapply(phases,function(phase) {
    z <- d[d$condition == phase, , drop=FALSE]
    z <- z[match(order,z$method), , drop=FALSE]
    score <- z[[metric]]
    i <- which.max(score)
    j <- which.max(score[seq_along(selected)])
    gap <- score[i] - score[j]
    list(phase=phase, data=z, anchor=score[1], top=z$method[i], ceiling=score[i],
         picked=z$method[j], coverage=score[j], gap=gap, near=gap <= .01)
  })
  list(key=key, label=case$label, conditions=results, metric=metric, selected=selected)
}

pl_example_ui <- function(ns) {
  div(class="adv-archive",
    p(strong("Archived research · precomputed"), "  Choose an example from saved tables. Your data and live analysis stay separate."),
    div(class="adv-fields",
      selectInput(ns("ex_goal"), "What do you want to find?",
        c("Main cell populations"="major","A small population"="rare"),width="100%",selectize=FALSE),
      conditionalPanel("input.ex_goal === 'major'", ns=ns,
        selectInput(ns("ex_donor"),"Held-out blood donor",
          c(paste0("Healthy_",1:4),paste0("MS_",1:4)),width="100%",selectize=FALSE)),
      conditionalPanel("input.ex_goal === 'major'",ns=ns,
        selectInput(ns("ex_reference"),"Reference donors",
          c("Balanced"="balanced","Opposite health status"="opposite"),width="100%",selectize=FALSE)),
      conditionalPanel("input.ex_goal === 'rare'",ns=ns,
        selectInput(ns("ex_dataset"),"Sorted-cell mixture",
          c("Zhengmix4uneq","Zhengmix4eq","Zhengmix8eq"),width="100%",selectize=FALSE)),
      conditionalPanel("input.ex_goal === 'rare'",ns=ns,
        selectInput(ns("ex_scenario"),"Population size",
          c("Simulated rarity"="synthetic_rare","Original mixture"="all"),width="100%",selectize=FALSE))),
    uiOutput(ns("ex_profile")),
    actionButton(ns("ex_reveal"),"Reveal benchmark results",class="btn-primary"),
    uiOutput(ns("ex_results"),role="status"))
}

pl_advisor_table <- function(headers, rows) {
  div(class="pl-overflow",tags$table(class="table table-condensed adv-table",
    tags$thead(tags$tr(lapply(headers,function(x) tags$th(scope="col",x)))),
    tags$tbody(rows)))
}

pl_example_result_ui <- function(z, extra) {
  major <- z$metric == "macro_F1"
  first <- z$conditions[[1]]$data
  methods <- pl_example_methods()
  fmt <- function(x) sprintf("%.4f",x)
  method <- function(key) unname(methods[key])
  ranks <- c(fixed_verification="Count deviance",native_verification="Residual variance",
    mixed_fixed750_native250="750 deviance + 250 residual",residual_min1pct="Residual · ≥1% detection",
    residual_min5pct="Residual · ≥5% detection")
  metric <- if (major) "macro-F1" else "rare-cell recall"
  tagList(
    h4("Archived outcomes · ",z$label),
    if (major) p("GSE345981 · ",first$fold[1]," · ",first$n_test[1],
      " cells with confident protein-based labels were scored. Reference donors were ",
      gsub("|",", ",first$train_donors[1],fixed=TRUE),". Macro-F1 gives each cell type equal weight and combines precision and recall.")
    else p("One donor · mean of ",first$n_splits[1]," overlapping splits with ",
      first$min_test_rare[1],"–",first$max_test_rare[1]," cells labeled naïve cytotoxic per test split. Recall measures how many of these target cells were found. This table lacks false-positive counts. Macro-F1 summarizes all types. Adjusted Rand index (ARI) measures cluster agreement."),
    div(class="adv-comparison",lapply(seq_along(z$conditions),function(i) {
      s <- z$conditions[[i]]
      div(class=paste("adv-outcome",if (!s$near) "adv-miss"),
        strong(if (i == 1L) "Full counts" else "Simulated 50% molecule loss"),
        p("Starting log 10,000 · ",fmt(s$anchor)),
        p("Highest on the list · ",method(s$picked)," · ",fmt(s$coverage)),
        p("Highest represented · ",method(s$top)," · ",fmt(s$ceiling)),
        strong("Gap in ",metric," · ",fmt(s$gap), if (s$near) " (within 0.01)" else " (missed by more than 0.01)"))
    })),
    p("The gap uses the highest score on the list after seeing the answers. The questionnaire did not predict a winner."),
    pl_advisor_table(c("Historical setting",if (major) c("Full F1","Half F1") else
      c("Full recall","Half recall","Full F1","Half F1","Full ARI","Half ARI")),
      lapply(seq_len(nrow(first)),function(i) {
        metrics <- if (major) "macro_F1" else c("rare_recall","macro_F1","cluster_ARI")
        tags$tr(tags$th(scope="row",method(first$method[i]),
          if (first$method[i] %in% z$selected) span(class="adv-badge",if (i==1L) "Start" else "Compare")),
          lapply(metrics,function(m) lapply(z$conditions,function(s) tags$td(fmt(s$data[[m]][i])))))
      })),
    p(strong("What changed? "), "The last Pearson row also changes which genes enter PCA. The v0.3.0 comparison excludes Pearson θ = 10 because that setting was only available for teaching. ",
      if (major) "Other available app settings were absent from the benchmark."
      else "The separate log-variance ranking experiment is outside this six-setting comparison."),
    p(if (major) "Only 6,211 of 41,998 paired cells passed the protein-label gate across eight donors. Different references reuse donors."
      else "These mixtures reuse cells from one donor with imperfect enrichment labels. Simulated rarity does not establish prevalence in real samples."),
    p("The benchmark selected 1,000 genes on the training set and centered them for 30 PCs. Live defaults request 2,000 genes plus ties and scale by standard deviation. This shortlist was revised after seeing results and has no prospective validation."),
    if (is.data.frame(extra)) tags$details(tags$summary(if (major) "Separate example · CD19 detection" else "Separate experiment · gene ranking"),
      if (major) tagList(
        p("GSE166489 · RNA detection among protein-gated B cells. Zero observed RNA cannot establish that the protein was absent."),
        pl_advisor_table(c("Donor","Gene","B cells","Detected","Mean UMI"),lapply(seq_len(nrow(extra)),function(i)
          tags$tr(tags$td(extra$donor[i]), tags$td(extra$gene[i]), tags$td(extra$n[i]),
            tags$td(sprintf("%.1f%%",100*extra$detection[i])),tags$td(fmt(extra$mean_umi[i]))))))
      else tagList(p("A separate experiment pooled nine splits across mixtures. It held Pearson θ = 100, PCA settings and the classifier fixed. Changing the gene list alone changed recall. The detection cutoffs are examples only."),
        pl_advisor_table(c("Counts","Gene ranking","Macro-F1","Rare recall"),lapply(seq_len(nrow(extra)),function(i)
          tags$tr(tags$td(extra$condition[i]),tags$td(ranks[[extra$method[i]]]),
            tags$td(fmt(extra$macro_F1[i])),tags$td(fmt(extra$rare_recall[i]))))))))
}

pl_example_server <- function(input,output,session) {
  case <- reactive({
    req(identical(input$adv_mode,"example"))
    tryCatch(pl_example_case(input$ex_goal,input$ex_donor,input$ex_reference,input$ex_dataset,input$ex_scenario),
             error=function(e) validate(need(FALSE,conditionMessage(e))))
  })
  output$ex_profile <- renderUI({
    x <- case()
    tagList(strong(x$label),pl_advisor_profile_ui(x$profile),
      p(strong("Start with ",pl_advisor_methods()[[x$route$choices[1]]]),". Compare with ",
        paste(unname(pl_advisor_methods()[x$route$choices[-1]]),collapse=" and "),"."),
      p(x$route$reason))
  })
  revealed <- reactiveVal(NULL)
  observeEvent(list(input$adv_mode,input$ex_goal,input$ex_donor,input$ex_reference,input$ex_dataset,input$ex_scenario),
               revealed(NULL), priority=20)
  observeEvent(input$ex_reveal,{
    x <- case()
    revealed(tryCatch({
      z <- pl_example_reveal(x)
      extra <- tryCatch(pl_example_read(pl_advisor_data_dir(),
        if (x$key$goal == "major") "B_cell_marker_detection_offline" else "feature_ranking_ablation"),
        error=function(e) NULL)
      list(key=x$key,body=pl_example_result_ui(z,extra))
    },error=function(e) list(key=x$key,body=p(class="pl-block",conditionMessage(e)))))
  })
  output$ex_results <- renderUI({
    r <- revealed()
    if (!is.null(r) && identical(r$key,case()$key)) r$body
  })
  outputOptions(output,"ex_results",suspendWhenHidden=FALSE)
  list(case=case,revealed=revealed)
}
