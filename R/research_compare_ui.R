# Keep study controls in one place. Form edits never dispatch a fit.
pl_study_ui <- function(ns) {
  show <- function(condition, ...) conditionalPanel(condition, ..., ns = ns)
  div(class = "pl-card pl-layer pl-study",
    h3(class = "pl-question", "Do the same cells stay together when I change the analysis?"),
    p("Freeze the current result as a starting point. We save the cells, the selected gene, the genes used in PCA, each cell’s neighbors and the Leiden groups. Your active analysis stays in place."),
    div(class = "pl-line", actionButton(ns("study_freeze"), "Freeze baseline", class = "btn-primary"),
        uiOutput(ns("study_reference"), role = "status")),
    show("output.study_ready",
      radioButtons(ns("study_mode"), "What do you want to change?",
        c("Normalization alone" = "controlled", "Complete workflows" = "workflow",
          "Another step" = "step"), inline = TRUE),
      show("input.study_mode !== 'step'",
        show("input.study_mode === 'controlled'", p("Keep gene IDs, PCA weighting, PC count, distance, number of neighbors, Leiden settings and seeds fixed. Refit PCA. If a method cannot use those same genes, its row will say why.")),
        show("input.study_mode === 'workflow'", p("The counts and cells stay fixed. Several other choices can change together. Differences could come from gene selection, scaling or the transformation itself.")),
        checkboxGroupInput(ns("study_methods"), "Choose comparisons to run",
          c("Repeat baseline fit" = "repeat", "Median log" = "target_median", "Fixed log" = "target_fixed",
            "Freeman–Tukey" = "freeman_tukey", "scran" = "scran", "Pearson" = "pearson",
            "SCTransform v2" = "sct"), selected = c("repeat","target_median"), inline = TRUE),
        show("input.study_mode === 'workflow'", checkboxInput(ns("study_wagner"),
          "Also try Wagner-inspired preprocessing · median, all varying genes, centering only, Euclidean distance", FALSE)),
        tags$details(tags$summary("What does each run keep?"),
          p("Repeat recomputes PCA, the neighbor graph and Leiden from the same fitted input values. A mismatch calls reproducibility into question."),
          p("In complete workflows, log and ordinary Freeman–Tukey use count deviance. scran selects variable genes after pooled scaling. These three recipes divide genes by their standard deviation. Pearson and SCTransform v2 rank genes by residual variance and center without that division. All use the original requested gene budget except the all-gene preset."),
          p("For a single-method preview that you can adopt or undo, use Normalize. These comparisons never replace that analysis."))),
      show("input.study_mode === 'step'",
        selectInput(ns("study_step"), "Change one step or compare saved results", c(
          "QC, ambient RNA or doublets · compare current run" = "snapshot",
          "Feature selection · count deviance" = "features", "Leave the gene out of PCA only" = "withhold_pca",
          "Remove the gene before recalculating totals" = "withhold_counts",
          "Number of PCs for neighbors" = "dimensions", "Neighbors per cell" = "neighbors",
          "Distance rule" = "metric", "Leiden resolution" = "resolution",
          "Compare cell type labels" = "annotation"), width = "400px"),
        show("input.study_step === 'snapshot'", p("After freezing, change a QC limit or accept an ambient RNA correction or doublet exclusion in Artifacts. Refit PCA and rebuild the graph and clusters on the same capture. Then compare that run here. Any other edits are part of the comparison too.")),
        show("input.study_step === 'annotation'", p("Save one label source in Cell typing before freezing. Choose another for the same cells. Shared labels can come from related references."),
          div(class = "pl-line",selectInput(ns("study_before"), "Frozen labels", NULL), selectInput(ns("study_after"), "Current labels", NULL))),
        show("input.study_step === 'features'", numericInput(ns("study_features"), "Top genes, including ties", 1000, min = 1)),
        show("input.study_step === 'dimensions'", numericInput(ns("study_dimensions"), "Fitted PCs to use for neighbors", 5, min = 1)),
        show("input.study_step === 'metric'", selectInput(ns("study_metric"), "Distance between the same cells", c("Euclidean"="euclidean","Cosine"="cosine"))),
        show("input.study_step === 'neighbors'", numericInput(ns("study_neighbors"), "Neighbors for each cell", 10, min = 1)),
        show("input.study_step === 'resolution'", numericInput(ns("study_resolution"), "Resolution on the same graph", 0.5, min = .01,step=.1)),
        show("input.study_step === 'withhold_counts' || input.study_step === 'withhold_pca'",
          p("Use the gene saved at freeze. PCA only keeps its contribution to totals. Removing it before normalization also refits scaling and selects genes again. The starting count matrix stays intact."))),
      div(class="pl-line", actionButton(ns("study_start"), "Run selected comparisons",class="btn-primary"),
          uiOutput(ns("study_progress"),role="status"))),
    show("output.study_busy", actionButton(ns("study_stop"), "Cancel remaining")),
    show("output.study_history",
      h4("Every attempt on this capture"),
      p("Read across a row. Links count individual neighbor IDs that stayed the same. The group agreement score compares pairs of cells after accounting for chance. One means identical grouping, even if names changed. A blank means unavailable."),
      checkboxInput(ns("study_full"), "Include all settings, group results, time and messages in this table", FALSE),
      DT::DTOutput(ns("study_table")),
      uiOutput(ns("study_failures")),
      div(class="pl-line", selectInput(ns("study_inspect"),"Inspect an attempt",NULL,width="370px"),
          downloadButton(ns("study_export"),"Download study (.zip)")),
      p(class="small-muted","Export before changing datasets. By default the ZIP holds a summary without identifying labels. Check Include real barcodes below to include private settings and all rows."),
      uiOutput(ns("study_readout")), uiOutput(ns("study_across")),
      show("output.study_detail",
        tags$details(id=ns("study_depth"), class="pl-math",
          tags$summary("Is the amount of RNA we captured related to the result?"),
          p("Each point is a cell. Move right for a larger total count and up for a higher score on the chosen expression pattern (PC). Equal horizontal steps multiply the total by the same amount. A slope may reflect capture, cell size or activation. Check within cell types and donors before judging it."),
          div(class="pl-line",
              selectInput(ns("study_axis"),"Which PC or gene?",NULL, width="195px"),
              selectInput(ns("study_stratum"),"Compare within",NULL,width="200px"),
              selectInput(ns("study_focus"),"Which group?",NULL,width="190px")),
          p("Changing a view here leaves the fit fixed. Click a dot to inspect one cell in orange. Drag around outliers to highlight those that are still in the current analysis."),
          plotOutput(ns("study_scatter"),height=270,click=ns("study_click"),brush=pl_brush(ns,"study_scatter")),
          uiOutput(ns("study_rho")),
          tags$details(tags$summary("Do averages differ across donors or batches?"),
            p("Two donors can have similar trends but different average RNA totals. Compare their means here. Each row uses all labeled cells in one fit, regardless of the group selected on the plot."),
            p("Start with Log total, then compare the selected gene and the PCs used for neighbors. A larger share means the group averages sit farther apart relative to the spread of individual cells. A change in cell types or capture can do this. Donors and batches may also overlap."),
            uiOutput(ns("study_between_guide")),
            DT::DTOutput(ns("study_between")),
            tags$details(tags$summary("Where the percentage comes from"),
              p("Between = add each group’s cell count times (group mean − overall mean)². Total = add (cell value − overall mean)² over the same cells. Share = 100 × Between / Total. Larger groups carry more weight."),
              p("Log total uses the natural log of each cell’s RNA count. The gene uses its transformed value. Each PC uses the plotted scores. Graph PCs adds the numerators and denominators separately across all PCs used for neighbors. For cosine distance only the combined score uses cell vectors divided by their lengths."),
              p("Missing counts cells without a label or a usable value. The two fits can include different cells and their PC directions may change. Small groups or many labels can inflate the share. This descriptive comparison cannot separate a donor effect from a batch effect. Inspect values in Trial PC scores and gene values or export the private tables."))),
          tags$details(tags$summary("How we calculate the association"),
            p("Spearman correlation compares ranks. Values near +1 mean the two rankings tend to rise together, near −1 means opposite order. Flipping a PC axis flips its sign. A PC can miss a curved trend."),
            p("For the whole space we fit a straight line against log total for each graph PC, add the squared fitted deviations, then divide by all squared deviations. Cosine distance uses unit-length rows here. We subtract group averages within each stratum. Constant inputs and groups with fewer than three cells cannot give a useful rank comparison."),
            DT::DTOutput(ns("study_correlations")))),
        tags$details(id=ns("study_trace"), class="pl-math",
          tags$summary("Which populations, cells and genes changed?"),
          selectInput(ns("study_view"), "Inspect the source rows", c(
            "Coverage and neighbor retention by group"="populations",
            "Overlapping groups, splits and mergers"="groups","Cell membership"="membership",
            "Individual neighbor IDs"="links", "Gene identities and PCA weights"="features",
            "Trial PC scores and gene values"="cells","Changed label calls"="annotations",
            "Pooled divisors versus total counts"="factors")),
          uiOutput(ns("study_rows_note")), DT::DTOutput(ns("study_rows"))),
        tags$details(class="pl-math",tags$summary("Exact run settings, versions and method messages"),
          verbatimTextOutput(ns("study_spec"))))))
}

pl_study_title <- function(choice) {
  switch(choice, "repeat"="Repeat baseline", snapshot="Current run", annotation="Cell labels",
    include_pca="Add to PCA only", withhold_pca="Omit from PCA", withhold_counts="Remove before totals", dimensions="Graph PCs",
    features="Gene budget", resolution="Leiden resolution", neighbors="Neighbor count", metric="Distance",
    pl_input_label(list(method=choice)))
}

# Display each attempt, including rejected, cancelled and unfinished jobs.
pl_study_summary <- function(history) {
  do.call(rbind,lapply(seq_along(history), function(i) {
    item <- history[[i]]
    s <- item$result$summary
    val <- function(x) if (!length(x)) NA else x
    show_rate <- function(x, n) if (isTRUE(n > 0)) sprintf("%d / %d (%.2f%%)",x,n,100*x/n) else ""
    pop <- item$result$populations
    if (NROW(pop)) pop <- pop[pop$field=="before" & !is.na(pop$retained_fraction),]
    # A label comparison leaves the graph fixed by design. Only comparable pairs enter its denominator.
    labels <- identical(item$choice,"annotation")
    paired <- sum(!is.na(item$result$annotations$changed))
    data.frame(Attempt=i, Baseline=item$reference, Method=pl_study_title(item$choice), Mode=item$mode,
      Status=item$status, Cells=val(s$cells), Features=val(s$features),
      "Changed / paired labels"=if (labels) show_rate(s$label_changes,paired) else "",
      "Unpaired labels"=if (labels) val(s$undecided) else NA_integer_,
      "Shared genes / union"=if (labels) "" else show_rate(s$shared_genes,s$union_genes),
      "Links kept"=if (labels) "" else show_rate(s$kept,s$eligible),
      "Group agreement"=if (labels) NA_real_ else round(as.numeric(val(s$ari)),4),
      "Links gained"=if (labels) NA_integer_ else val(s$gained), "Cells lost"=val(s$lost_cells),"New cells"=val(s$new_cells),
      "Groups entirely lost"=if (labels) NA_integer_ else val(s$lost_groups),
      "Lowest eligible group link retention"=if (!labels && NROW(pop)) sprintf("%.1f%%",100*min(pop$retained_fraction)) else "",
      "PC variation tied to depth"=if (!labels && length(s$depth) && is.finite(s$depth)) sprintf("%.2f%%",100*s$depth) else "",
      "Parameter"=paste(item$parameter,collapse=" / "), Target=val(s$target), Rule=val(s$rule),
      "SD scaling"=val(s$scaled), PCs=val(s$pcs), k=val(s$k), Metric=val(s$metric),
      Resolution=val(s$resolution), Seed=val(s$PCA_seed), "Leiden seed"=val(s$Leiden_seed),
      "Time (s)"=round(item$seconds,2),
      Notes=paste(c(item$reason,item$result$warnings),collapse=" · "),check.names=FALSE)
  }))
}

# A frozen fit is needed for calculations. For history keep its audit rows just once.
pl_study_record <- function(base) {
  view <- pl_study_view(base)
  rows <- pl_study_rows(view,base)
  a <- base$a
  genes <- a$fit$genes
  list(settings = pl_study_settings(base), cells = rows$cells, depth = rows$depth, between = rows$between,
       features = data.frame(gene=genes, a$fit$loadings, check.names=FALSE, row.names=NULL),
       idx = base$graph$idx, labels = base$labels, overrides = a$run$settings$overrides,
       qc = a$run$review, branch = list(run=a$run$id,parent=a$run$parent))
}

# Show link identities in the app for the shared endpoints. Both complete rankings go in the private ZIP.
pl_study_table <- function(result, view) {
  if (view=="links") {
    tab <- result$links$rows
    for (name in c("retained","lost","gained"))
      tab[[paste(name,"IDs")]] <- vapply(result$links[[name]],paste,collapse=" · ",FUN.VALUE="")
    return(tab)
  }
  if (view=="factors" && length(result$factors)) {
    v <- result$cells
    return(data.frame(barcode=v$barcode, total=v$total,
      depth_divisor=v$total/mean(v$total), pooled_divisor=unname(result$factors[v$barcode])))
  }
  result[[view]]
}

# Never write real names, free text, parameters containing labels, or errors that may quote paths by default.
pl_study_zip <- function(file, history, refs, private=FALSE) {
  work <- tempfile("study-")
  stopifnot(dir.create(work))
  on.exit(unlink(work,recursive=TRUE),add=TRUE)
  write_rows <- function(tab, name) {
    if (is.data.frame(tab) && ncol(tab))
      utils::write.csv(tab,file.path(work,paste0(name,".csv")),row.names=FALSE,na="")
  }
  write_settings <- function(x,name) jsonlite::write_json(x,file.path(work,paste0(name,".json")),
    digits=NA, na="null", null="null", pretty=TRUE, auto_unbox=TRUE, matrix="rowmajor")
  # A column number in the neighbor list is a rank. Values are cell IDs, never row numbers.
  write_neighbors <- function(ids, idx, name) {
    tab <- data.frame(barcode=ids)
    for (k in seq_len(ncol(idx))) tab[[paste0("rank_",k)]] <- ids[idx[,k]]
    write_rows(tab,name)
  }
  summary <- pl_study_summary(history)
  if (!private) summary[c("Rule","Parameter","Notes")] <- NULL
  write_rows(summary,"attempts")
  writeLines(c("One row per requested run, including unsuccessful runs. Empty fields are unavailable.",
    "Link retention compares shared directed neighbor IDs among barcodes that were present in both analyses.",
    "The denominator is the number of eligible baseline links. Group agreement is the adjusted Rand index.",
    "For label comparisons, only cells with a definite call from both sources are paired. Missing or undecided calls are unpaired.",
    "Depth association uses the fraction of PC variation explained by a straight line against log total.",
    "In private between tables, share is the fraction between donor or batch means (between / total). Missing labels or values are excluded per measure.",
    "Each estimate describes sensitivity to choices for these data. No metric establishes biological truth.",
    if (private) "PRIVATE. Includes original IDs and metadata. Keep this archive secure."
    else "Summary only. Identifiers, detailed rows, settings, warnings and free text are excluded."),
    file.path(work,"README.txt"))
  if (private) {
    for (i in seq_along(refs)) {
      for (mode in c("controlled","workflow")) {
        across <- pl_study_across(history,i,mode)
        if (is.null(across)) next
        for (key in c("cells","populations","features","attempts")) {
          tab <- if (key=="attempts") data.frame(attempt=across$attempts) else across[[key]]
          write_rows(tab,paste0("baseline-",i,"-",mode,"-across-",key))
        }
      }
      ref <- refs[[i]]
      prefix <- paste0("baseline-",i,"-")
      write_settings(ref[c("settings","overrides","branch")],paste0(prefix,"settings"))
      for (key in c("cells","depth","between","features","qc")) write_rows(ref[[key]],paste0(prefix,key))
      write_neighbors(ref$cells$barcode,ref$idx,paste0(prefix,"neighbors"))
      if (length(ref$labels)) write_rows(data.frame(barcode=ref$cells$barcode,
        lapply(ref$labels,function(v) unname(v[ref$cells$barcode])),check.names=FALSE),paste0(prefix,"labels"))
    }
    for (i in seq_along(history)) {
      item <- history[[i]]
      prefix <- paste0("attempt-",i,"-")
      result <- item$result
      write_settings(c(item[setdiff(names(item),"result")],result[c("parameters","messages","warnings")]),
                     paste0(prefix,"settings"))
      if (is.null(result)) next
      for (key in c("summary","membership","populations","depth","between","features","groups","annotations","cells","factors"))
        write_rows(pl_study_table(result,key),paste0(prefix,key))
      write_neighbors(result$cells$barcode,result$idx,paste0(prefix,"neighbors"))
      write_rows(result$links$rows,paste0(prefix,"links"))
    }
  }
  zip::zip(file,files=list.files(work),root=work)
}

pl_study_server <- function(input,output,session,ctx) {
  # Independent of the analysis registry. A QC change must keep the frozen side available for comparison.
  pool <- pl_job_registry(session)
  base <- reactiveVal(NULL)
  refs <- reactiveVal(list())
  history <- reactiveVal(list())
  queue <- reactiveVal(integer())
  current <- reactiveVal(NULL)
  note <- reactiveVal(NULL)
  show_flag <- function(id,expr) {
    output[[id]] <- reactive(expr())
    outputOptions(output,id,suspendWhenHidden=FALSE)
  }
  show_flag("study_ready",function() !is.null(base()))
  show_flag("study_busy",function() length(queue())>0L)
  show_flag("study_history",function() length(history())>0L)
  capture <- function(gene = ctx$gene()) pl_study_base(ctx$active(),ctx$graph$graph(),ctx$graph$part(),
                                      gene,ctx$study_meta(),ctx$labels())
  observeEvent(ctx$source_token(), {
    pool$forget()
    queue(integer())
    history(list())
    refs(list())
    base(NULL)
    current(NULL)
    note(NULL)
  },ignoreInit=TRUE,priority=70)
  # A marker check may need its own reference. Only Freeze baseline may
  # replace the researcher's working baseline for future manual comparisons.
  record_reference <- function(b) {
    if (length(queue())) stop("Wait for the current study or cancel the remaining attempts.")
    saved <- refs()
    found <- which(vapply(saved,function(r) identical(r$settings$study,b$key),logical(1)))
    if (length(found)) return(found[1])
    saved[[length(saved)+1L]] <- pl_study_record(b)
    if ((as.numeric(object.size(saved))+as.numeric(object.size(history())))/2^20 > pl_memory_limit())
      stop("The study reached its memory budget. Export before starting a new session.")
    refs(saved)
    length(saved)
  }
  observeEvent(input$study_freeze,{
    tryCatch({
      b <- capture()
      if (identical(b$key,base()$key)) return(note("This exact baseline is already frozen."))
      b$reference <- record_reference(b)
      base(b)
      note(NULL)
      updateSelectInput(session,"study_before",choices=names(b$labels))
    },error=function(e) note(conditionMessage(e)))
  })
  observe({
    if (is.null(base())) return()
    updateSelectInput(session,"study_after",choices=names(ctx$labels()))
  })
  output$study_reference <- renderUI({
    b <- base()
    if (is.null(b)) return(span(pl_or(note(),"First run PCA, build neighbors and run Leiden clustering.")))
    tagList(strong("Baseline ",b$reference," · ",pl_input_label(b$a$expr)),
      span(" · ",length(b$graph$ids)," cells · ",length(b$a$fit$genes)," genes · ",
           b$graph$settings$npcs," PCs · ",b$graph$k," neighbors · ",b$gene),
      if (!is.null(note())) p(class="text-warning",note()))
  })
  observeEvent(input$study_start,{
    b <- req(base())
    if (length(queue())) return(note("This study is running. Changes to these controls only affect the next study."))
    mode <- req(input$study_mode)
    choices <- if (mode=="step") input$study_step else unique(c(input$study_methods,
      if (mode=="workflow" && isTRUE(input$study_wagner)) "wagner"))
    if (!length(choices)) return(note("Select at least one comparison."))
    note(NULL)
    # Freeze the other endpoint when the user clicks Run. Never read a later fit for an earlier request.
    other <- if (any(choices %in% c("snapshot","annotation"))) tryCatch(capture(),error=identity)
    current(other)
    h <- history()
    first <- length(h)+1L
    for (choice in choices) {
      parameter <- if (mode=="step") switch(choice,
        annotation=c(input$study_before,input$study_after),
        features=,dimensions=,neighbors=,metric=,resolution=input[[paste0("study_",choice)]],NULL)
      h[[length(h)+1L]] <- list(choice=choice,mode=mode,parameter=parameter,reference=b$reference,
        requested=format(Sys.time(),tz="UTC",usetz=TRUE),status="Queued",reason="",seconds=0)
    }
    history(h)
    queue(seq.int(first,length(h)))
  })
  # The Advisor's marker button freezes the actual baseline and reuses this
  # session's single queue. Every earlier reference and attempt stays in history.
  marker <- function(id) {
    b <- capture(id)
    index <- record_reference(b)
    choice <- if (id %in% b$a$fit$genes) "withhold_pca" else "include_pca"
    h <- history()
    i <- length(h)+1L
    h[[i]] <- list(choice=choice,mode="step",parameter=NULL,reference=index,advisor=TRUE,
      requested=format(Sys.time(),tz="UTC",usetz=TRUE),status="Queued",reason="",seconds=0)
    # Hold this snapshot until the existing queue completes, fails or is cancelled.
    current(b)
    history(h)
    queue(i)
    i
  }
  # Dispatch exactly one worker at a time. A failure becomes a row and releases the next request.
  observe({
    q <- queue()
    if (!length(q)) return()
    i <- q[1]
    key <- paste0("study-",i)
    h <- history()
    item <- h[[i]]
    if (item$status=="Queued") {
      isolate({
        item$status <- "Running"
        item$started <- as.numeric(Sys.time())
        tryCatch({
          if (inherits(current(),"error")) stop(conditionMessage(current()))
          if ((as.numeric(object.size(h))+as.numeric(object.size(refs())))/2^20 >= pl_memory_limit())
            stop("Study history reached the memory budget. Export before starting a new session.")
          job_base <- if (isTRUE(item$advisor)) current() else base()
          pool$run("pl_study_run",list(base=job_base,mode=item$mode,choice=item$choice,
                     parameter=item$parameter,current=if (!isTRUE(item$advisor)) current()),key,pl_study_title(item$choice),
                   if (isTRUE(getOption("pencil.jobs.inline",FALSE))) "inline" else "background")
        },error=function(e) item$reason <<- conditionMessage(e))
        h[[i]] <- item
        history(h)
      })
      return()
    }
    if (pool$running(key)) return()
    result <- pool$get(key)
    if (is.null(result) && !nzchar(item$reason))
      item$reason <- pl_or(pool$failure(key)$reason,"No result returned. Check the method and try again.")
    # Keep the settings and failure in the ledger if this output would overfill the session.
    if (!is.null(result) && sum(as.double(object.size(h)),as.double(object.size(refs())),
                              as.double(object.size(result))) / 2^20 > pl_memory_limit()) {
      result <- NULL
      item$reason <- "The result exceeded the study memory budget. Export your work and try a smaller study."
    }
    item$status <- if (is.null(result)) "Failed" else "Complete"
    item$seconds <- as.numeric(Sys.time())-item$started
    item$result <- result
    h[[i]] <- item
    history(h)
    pool$discard(key)
    queue(q[-1])
    if (length(q)==1L) current(NULL)
  })
  stop_study <- function() {
    pool$forget()
    h <- history()
    for (i in queue()) {
      if (!is.null(h[[i]]$started)) h[[i]]$seconds <- as.numeric(Sys.time())-h[[i]]$started
      h[[i]]$status <- "Cancelled"
      h[[i]]$reason <- "Cancelled by the researcher. No partial result retained."
    }
    history(h)
    queue(integer())
    current(NULL)
  }
  observeEvent(input$study_stop,stop_study(),priority=20)
  output$study_progress <- renderUI({
    q <- queue()
    if (length(q)) span("Attempt ",q[1]," · ",length(q)," left including this one.")
    else if (length(history())) {
      states <- vapply(history(),function(x) x$status,"")
      span("Finished · ",sum(states=="Complete")," complete · ",sum(states=="Failed")," failed · ",
        sum(states=="Cancelled")," cancelled. Choose any attempt below. The current analysis is unchanged.")
    }
  })
  compact <- function(d) DT::datatable(d,rownames=FALSE,selection="none",escape=TRUE,
                                         options=list(scrollX=TRUE,pageLength=6,order=list()))
  output$study_table <- DT::renderDT({
    z <- pl_study_summary(req(history()))
    if (!isTRUE(input$study_full)) {
      # Retain a compact view until the researcher tries a cell-label comparison.
      has_labels <- any(vapply(history(), function(h) identical(h$choice,"annotation"),logical(1)))
      z <- z[c("Attempt","Baseline","Method","Status",
        if (has_labels) c("Changed / paired labels","Unpaired labels"),
        "Features","Links kept","Group agreement")]
      # Keep the mode next to the method even in the short table.
      names(z)[3] <- "Comparison"
      z$Comparison <- paste(z$Comparison, vapply(history(),function(x)
        switch(x$mode,controlled="same genes",workflow="whole workflow",step="single step"),""),sep=" · ")
    }
    compact(z)
  })
  output$study_failures <- renderUI({
    h <- history()
    problems <- which(vapply(h,function(x) x$status %in% c("Cancelled","Failed"),logical(1)))
    if (!length(problems)) return(NULL)
    # Explain an unavailable method immediately, next to the blank score in the table.
    heading <- if (length(problems) == 1L) "Why this attempt has no result" else
      paste("Why", length(problems), "attempts have no result")
    tags$details(open=NA, tags$summary(heading),
      lapply(problems,function(i) p(strong(i," · ",pl_study_title(h[[i]]$choice)," · "),h[[i]]$reason)))
  })
  observe({
    h <- history()
    ids <- rev(seq_along(h))
    names(ids) <- vapply(ids,function(i) paste(i,pl_study_title(h[[i]]$choice),h[[i]]$status,sep=" · "),"")
    # Browser checkbox order can dispatch an unavailable method last. Keep every failure visible.
    successes <- ids[vapply(h[ids],function(x) x$status=="Complete",logical(1))]
    pick <- if (length(successes)) successes[1] else ids[1]
    updateSelectInput(session,"study_inspect",choices=ids,selected=unname(pick))
  })
  selected <- reactive({
    h <- history()
    index <- as.integer(input$study_inspect)
    req(length(index)==1L, index %in% seq_along(h))
    h[[index]]
  })
  show_flag("study_detail",function() length(history())>0L && !is.null(selected()$result))
  across <- reactive({
    item <- selected()
    pl_study_across(history(),item$reference,item$mode)
  })
  output$study_across <- renderUI({
    q <- across()
    if (is.null(q)) return(NULL)
    n <- sum(q$cells$neighbors_differ)
    ng <- sum(q$cells$groups_differ)
    different <- length(q$choices)>1L
    varying <- sum(q$features$fits_using_gene>0 & q$features$fits_using_gene<length(q$attempts))
    example <- head(q$cells$barcode[q$cells$neighbors_differ | q$cells$groups_differ],1L)
    top <- q$features$gene[which(q$features$weight_range > 0)[1L]]
    worst <- q$populations[which.max(q$populations$fraction),]
    tags$details(class="pl-math",tags$summary("Do the methods agree? · ",n," cells changed neighbors, ",ng," changed group mates"),
      p("These attempts used the same baseline and comparison mode · ",paste(q$attempts,collapse=", "),
        ". We left out ",q$omitted," attempts without results, including ",q$failed," that failed. They remain in the history."),
      p(strong("Observation. "),n," of ",nrow(q$cells)," cells had different neighbor IDs. ",ng,
        " had different cells in their group. We ignore changes in rank order and names."),
      p(strong("Possible explanation. "),
        if (!different) "These are repeats of one choice. They check reproducibility only."
        else if (!n && !ng) "These groups appear insensitive to the choices that completed here."
        else if (all(c("scran","target_median") %in% q$choices))
          "A few abundant genes can change the total used to divide every count. Compare the library and scran divisors for these cells."
        else if (all(c("sct","pearson") %in% q$choices))
          "SCTransform models the scatter of each gene separately. Pearson uses one setting across genes. Inspect genes with large changes in weight."
        else "The methods can give a different weight to an extra count in a cell with little RNA."),
      p(strong("Another explanation. "), if (selected()$mode=="workflow")
        "The gene list and scaling may also have changed." else "A tie near the last neighbor can replace a link without a large biological difference."),
      p(strong("Supporting evidence. "),varying," genes entered some fits but not others. ",
        if (n) paste0("In baseline group ",worst$baseline_group,", ",worst$different," of ",worst$cells," cells changed neighbors. ")),
      p(strong("What challenges this? "),sum(xor(q$cells$neighbors_differ,q$cells$groups_differ)),
        " cells changed by one measure but stayed the same by the other. A different link need not mean a different group."),
      p(strong("Try next. "), if (length(example)) paste0("Trace ",example," in the neighbor lists. "),
        if (!is.na(top)) paste0("Look at ",top," in the gene table. "),
        "Check whether the same pattern holds in a second sample."),
      p(strong("Still uncertain. "), "Shared results can share a bias. These tables describe sensitivity and cannot tell which method is biologically right."),
      p("For each cell the last two columns count runs differing from attempt ",q$attempts[1],
        ". Population rows use the original groups. Gene weight is the sum of squared loadings across the PCs used for neighbors. A gene outside PCA has weight zero. Weight changes are clues, not proof of cause."),
      selectInput(session$ns("study_across_view"),"What should we trace across attempts?",
        c("Cells"="cells","Baseline populations"="populations","Gene weights"="features")),
      DT::DTOutput(session$ns("study_across_rows")))
  })
  output$study_across_rows <- DT::renderDT(compact(req(across())[[req(input$study_across_view)]]))

  output$study_readout <- renderUI({
    item <- selected()
    if (is.null(item$result)) return(p(strong(item$status,". "),item$reason))
    conclusion <- pl_study_interpret(item$result,refs()[[item$reference]])
    tagList(h4("What does this comparison suggest about my data?"),
      p(strong(pl_study_title(item$choice)), " · compared with baseline ", item$reference, " · ",item$mode),
      p(strong(conclusion[[1]])," ",conclusion[[2]]),
      p(strong("Try next. "),conclusion[[6]]),
      tags$details(tags$summary("What supports this, and what could change our minds?"),
        lapply(c(3:5,7),function(i) p(strong(names(conclusion)[i],". "),conclusion[[i]]))))
  })
  output$study_export <- downloadHandler(filename=function() "comparison-study.zip",
    content=function(file) pl_study_zip(file,req(history()),refs(),isTRUE(ctx$private())))

  result <- reactive(req(selected()$result))
  observe({
    z <- result()
    axes <- unique(z$depth$pc)
    names(axes) <- axes
    if (any(is.finite(z$cells$expression))) axes <- c(axes,setNames("expression",paste(z$parameters$gene,"input")))
    updateSelectInput(session,"study_axis",choices=axes)
    names <- c(all="All cells",population="Starting group",cell_type="Cell type",
               batch="Batch",donor="Donor",sample="Sample",condition="Condition")
    fields <- unique(z$depth$field)
    updateSelectInput(session,"study_stratum",choices=setNames(fields,names[fields]))
  })
  observe({
    d <- result()$depth
    groups <- unique(d$group[d$field==req(input$study_stratum)])
    updateSelectInput(session,"study_focus",choices=groups)
  })
  depth <- reactive({
    d <- result()$depth
    validate(need(NROW(d)>0,"Use at least three cells to compare depth."))
    d <- d[d$field==req(input$study_stratum) & d$group==req(input$study_focus),]
    req(nrow(d)>0)
    d
  })
  scatter <- reactive({
    z <- result()$cells
    field <- req(input$study_stratum)
    axis <- req(input$study_axis)
    req(axis %in% c(depth()$pc,"expression"))
    if (field!="all") z <- z[which(z[[field]]==req(input$study_focus)),]
    z$value <- z[[axis]]
    z <- z[is.finite(z$value) & is.finite(z$total) & z$total>0,]
    validate(need(nrow(z)>0,"This fit has no finite values for this gene. Choose a fitted PC."))
    z
  })
  study_plot <- renderPlot({
    d <- scatter()
    par(mar=c(4.2,4.6,.6,1),las=1)
    y <- if (input$study_axis=="expression") "Gene value after normalization" else paste(input$study_axis,"score")
    plot(d$total,d$value,log="x",xlab="Total RNA counts in the input genes (log scale)",ylab=y,
         pch=16,col="#12698080",cex=.8)
    sel <- which(d$barcode==ctx$barcode())
    if (length(sel)) points(d$total[sel],d$value[sel],pch=21,col="white",bg="#cc5411",cex=1.7)
  })
  output$study_scatter <- pl_region_output(input,"study_scatter",ctx,study_plot,function() {
    d <- scatter()
    g <- if (input$study_axis=="expression") result()$parameters$gene
    pl_region_points(d$barcode,d$total,d$value,paste("Trial depth versus",pl_or(g,input$study_axis)),g)
  })
  observeEvent(input$study_click,{
    hit <- nearPoints(scatter(),input$study_click,xvar="total",yvar="value",maxpoints=1,threshold=12)
    if (nrow(hit)) ctx$pick(barcode=hit$barcode[1])
  })
  output$study_rho <- renderUI({
    d <- depth()
    z <- scatter()
    sel <- which(z$barcode==ctx$barcode())
    axis <- input$study_axis
    rho <- if (axis=="expression") d$gene_rho[1] else d$rho[match(axis,d$pc)]
    display <- function(x,format) if (is.finite(x)) sprintf(format,x) else "undefined (no spread)"
    tagList(p(strong(nrow(z)," cells · rank correlation ",display(rho,"%.3f")),
      " · share of variation in the graph PCs associated with log total ",display(d$space[1]*100,"%.2f%%"),"."),
      if (length(sel)) p(strong(z$barcode[sel])," · total ",z$total[sel]," · ",
                        if (axis=="expression") paste(result()$parameters$gene,axis) else axis," ",signif(z$value[sel],5))
      else p("The selected cell is outside this view."),
      p("The table under Trial PC scores and gene values contains each point. A low association can also mean real differences in RNA content have been hidden."))
  })
  output$study_between_guide <- renderUI({
    d <- result()$between
    if (is.null(d) || !any(d$groups >= 2L & d$groups < d$measured))
      return(p("In Differential expression, open Sample sheet and load a table with at least two donors or batches and repeated cells. Freeze a new baseline before comparing."))
    p("Frozen baseline and trial · selected gene ", strong(result()$parameters$gene),
      ". Read Measured and Missing before comparing percentages. Smallest counts cells in the smallest labeled group.")
  })
  output$study_between <- DT::renderDT({
    trial <- result()$between
    if (is.null(trial)) return(NULL)
    baseline <- refs()[[selected()$reference]]$between
    d <- rbind(data.frame(Fit="Baseline", baseline), data.frame(Fit="Trial", trial))
    # Put each trial beside its own baseline even if the two fits use different PC counts.
    d <- d[order(match(d$measure, unique(d$measure)), d$field, d$Fit), ]
    compact(data.frame(Fit=d$Fit, By=d$field, Measure=d$measure,
      Share=ifelse(is.na(d$share), d$reason, sprintf("%.2f%%", 100*d$share)),
      Measured=d$measured, Missing=d$missing, Groups=d$groups, Smallest=d$smallest,
      Between=d$between, Total=d$total))
  })
  output$study_correlations <- DT::renderDT({compact(result()$depth)})
  output$study_rows_note <- renderUI({
    p(switch(req(input$study_view),
      populations="Read one row per frozen group or sample. A link needs both endpoints in both fits. Retention divides links kept by eligible old links. A group can lose cells even if the remaining links look stable.",
      groups="Every row is a group pair with shared cells. A split means one old group now occurs in several new groups. A single crossing cell is enough.",
      membership="Follow each barcode from its old group to its new one. An empty membership means the cell was outside that fit.",
      links="Read each row from a cell to its neighbors. Reverse links count separately. Neighbors outside either fit are excluded.",
      features="Look for genes used by just one fit. Weight adds the squared contribution of a gene to each graph PC. It measures representation. Withhold that gene to test how much the grouping depends on it.",
      cells="These scores locate each trial cell on the axes used for its graph. Expression is the selected gene’s transformed value when available. A blank means the input layer lacks the gene.",
      annotations="Compare calls by barcode. Missing or undecided calls are separate from disagreements about a cell type.",
      factors="Each divisor rescales one cell. Depth uses its total divided by the mean total. scran estimates a divisor from pooled cells. A large gap can flag unequal RNA composition."))
  })
  output$study_rows <- DT::renderDT({
    tab <- pl_study_table(result(),req(input$study_view))
    validate(need(NROW(tab)>0,if (input$study_view=="factors") "Choose a completed scran run."
                        else "Choose a completed label comparison under Another step."))
    compact(tab)
  })
  output$study_spec <- renderPrint({
    z <- result()
    print(list(frozen=refs()[[selected()$reference]]$settings,comparison=z$parameters,
               counts=z$summary,messages=z$messages,warnings=z$warnings))
  })
  matches <- function(ref) tryCatch(identical(ref$study,capture(ref$gene)$key),error=function(e) FALSE)
  list(base=base,history=history,refs=refs,marker=marker,queue=queue,stop=stop_study,matches=matches)
}
