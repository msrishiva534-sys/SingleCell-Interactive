# A reversible cell screen is available even before fitting PCA. Never auto-delete a lineage.
pl_screen_ui <- function(ns) {
  when <- function(condition,...) conditionalPanel(condition,...,ns=ns)
  tags$details(class="pl-card",id=ns("cell_screen"),
    tags$summary("Choose cells to keep or leave out · by cell type or RNA pattern"),
    p("An unusual share of RNA can signal damage or a real cell type. Check which donors and populations would disappear before changing the analysis."),
    div(class="pl-line",
      selectInput(ns("cs_source"),"Which cell labels should we use?",
        c("All retained cells"="all"),width="295px"),
      when("input.cs_source !== 'all'",selectizeInput(ns("cs_types"),"Cell types or groups to screen",NULL,multiple=TRUE)),
      selectInput(ns("cs_signal"),"Look for",pl_screen_choices,selected="mt",width="285px")),
    uiOutput(ns("cs_why")),
    when("input.cs_signal !== 'type'",
      div(class="pl-line",selectInput(ns("cs_direction"),"Match shares",
          c("At least"="atleast","At most"="atmost"),width="160px"),
          numericInput(ns("cs_cutoff"),"Percentage of recorded RNA",NA_real_,min=0,max=100,step=.01,width="225px")),
      p("Each dot is a cell. Right means more RNA recorded across all genes, on a log scale. Up means a larger percentage from the indicated genes. Orange dots match your rule. Grey cells already failed QC. Drag around dots to highlight them separately."),
      plotOutput(ns("cs_plot"),height=270,brush=pl_brush(ns,"cs_plot")),
      tags$details(tags$summary("Which measurements went into this percentage?"),uiOutput(ns("cs_formula")))),
    uiOutput(ns("cs_preview"),role="status"),
    tags$details(tags$summary("Check each cell type and donor before deciding"),
      p("Input counts all candidate cells. Retained counts those that passed QC. Matched counts retained cells that meet your rule. After exclusion shows who would remain."),
      h5("By cell type or group"),tableOutput(ns("cs_by_type")),
      uiOutput(ns("cs_donor_note")),tableOutput(ns("cs_by_donor"))),
    div(class="pl-line",actionButton(ns("cs_highlight"),"Highlight matches"),
      when("!output.pop_subset",actionButton(ns("cs_keep"),"Keep only matches…"),
           actionButton(ns("cs_drop"),"Exclude matches…"))),
    p("Highlight leaves the analysis unchanged. Keep and Exclude open a separate analysis. They preserve every gene and the original data. Use Return to previous analysis to undo the choice. To combine two screens, save matches as A and add another highlight to A."),
    tags$details(tags$summary("Inspect matched cells"),DT::DTOutput(ns("cs_cells"))))
}

pl_screen_note <- function(key) switch(key,
  type="Select supplied, predicted or reviewed cell types. A Leiden group is a set of similar cells. Its number does not establish a cell type.",
  mt="A cell that loses cytoplasmic RNA can have a large mitochondrial share. Healthy energy-demanding cells can too. Check low-count cells and compare within the same tissue.",
  ribo="Cells making proteins can contain more RNA for ribosomal proteins. A high share also occurs when little other RNA is detected. Check total counts and the population before excluding cells.",
  hb="Red cell precursors make hemoglobin. RNA released from other cells can also enter droplets. A few counts in unrelated cells may be background. Check the Ambient RNA tab in Artifacts.",
  nucleus="MALAT1 and NEAT1 are enriched in the nucleus. Low counts can reflect debris or simply low recovery. Whole-cell and isolated-nucleus measurements differ. A zero cannot prove loss of a nucleus.",
  stress="Tissue handling can increase immediate-early and heat-shock RNA. Stimulation in the living tissue can do the same. Compare preparations within one cell type.",
  s="Cells can make some of these RNAs before they start copying DNA. Even a high share cannot tell you whether a cell is copying DNA now. Highlight the cells first and check what else they have in common.",
  g2m="These genes help cells prepare for division or divide. A group with more of this RNA may be responding to treatment. The percentage alone cannot tell you which stage a cell has reached.")

pl_screen_server <- function(input,output,session,ctx) {
  ns <- session$ns
  observeEvent(input$q_open_screen, {
    updateTabsetPanel(session,"pill",selected="Select features")
    session$sendCustomMessage("pl-open-screen",ns("cell_screen"))
  })
  # Only labels joined to the current cell IDs can enter the filter. Leave them optional.
  sources <- reactive({
    m <- ctx$study_meta()
    choices <- list()
    if (!is.null(m$cell_type)) choices[["Sample sheet · cell type"]] <- setNames(m$cell_type,m$barcode)
    predicted <- tryCatch(ctx$labels(),error=function(e) NULL)
    for (n in names(predicted)) choices[[paste("Cell typing ·",n)]] <- predicted[[n]]
    groups <- tryCatch(ctx$graph$part()$membership,error=function(e) NULL)
    if (length(groups)) choices[["Leiden groups"]] <- groups
    if (is.function(ctx$harmony) && !is.null(ctx$harmony())) choices[["Groups after Harmony"]] <- ctx$harmony()$part$membership
    choices
  })
  observeEvent(sources(),{
    old <- input$cs_source
    fields <- names(sources())
    updateSelectInput(session,"cs_source",choices=c("All retained cells"="all",setNames(fields,fields)),
      selected=if (isTRUE(old %in% fields)) old else "all")
  })
  labels <- reactive({
    f <- pl_or(input$cs_source,"all")
    if (f=="all") return(NULL)
    validate(need(f %in% names(sources()),"Choose a current label source."))
    sources()[[f]]
  })
  observeEvent(list(input$cs_source,sources(),ctx$run()$retained),{
    labs <- labels()
    options <- sort(unique(as.character(labs[ctx$run()$retained])))
    updateSelectizeInput(session,"cs_types",choices=options,selected=character(),server=TRUE)
  })
  output$cs_why <- renderUI({
    signal <- req(input$cs_signal)
    coverage <- pl_cycle_coverage(ctx$run(),signal)
    tagList(p(pl_screen_note(signal)),
      if (!is.null(coverage)) p(strong(coverage)),
      if (!length(sources())) p("No cell labels yet. Add a sample sheet in Differential expression, run Cell typing or build clusters. RNA patterns work without labels."))
  })
  # Changing the numerical boundary or cell labels must not re-sum the sparse matrix.
  values <- reactive({
    signal <- req(input$cs_signal)
    if (signal=="type") return(NULL)
    z <- tryCatch(pl_screen_values(ctx$run(),signal),error=function(e)e)
    validate(need(!inherits(z,"error"),if(inherits(z,"error")) conditionMessage(z) else ""))
    z
  })
  plan <- reactive({
    m <- ctx$study_meta()
    donors <- if (!is.null(m$donor)) setNames(m$donor,m$barcode)
    z <- tryCatch(pl_screen_plan(ctx$run(),values(),labels(),input$cs_types,donors,
       pl_or(input$cs_direction,"atleast"),input$cs_cutoff),error=function(e)e)
    validate(need(!inherits(z,"error"),if(inherits(z,"error")) conditionMessage(z) else ""))
    z
  })
  rule <- reactive({
    key <- req(input$cs_signal)
    how <- if (key=="type") "Cell type" else paste(names(pl_screen_choices)[match(key,pl_screen_choices)],
      if (identical(input$cs_direction,"atmost")) "≤" else "≥",paste0(input$cs_cutoff,"%"))
    if (!is.null(labels())) how <- paste(how,"within",paste(input$cs_types,collapse=", "))
    how
  })
  output$cs_formula <- renderUI({
    x <- req(values())
    f <- ctx$run()$features
    genes <- attr(x,"features")
    j <- match(genes,f$feature_id)
    show <- if (is.null(f$name)) genes else ifelse(is.na(f$name[j]),genes,f$name[j])
    i <- match(ctx$barcode(),x$barcode)
    tagList(p("We add the original counts of matching genes in this cell, divide by all its original RNA counts, then multiply by 100. Corrected counts and PCA choices do not enter this calculation."),
      if (length(i) && !is.na(i)) p(if (x$total[i]>0) sprintf("Selected cell · %g of %g counts = %.4g%%.",x$count[i],x$total[i],x$percent[i])
        else "The selected cell has no recorded RNA. Its share is undefined."),
      p(length(genes)," matching rows · ",paste(show,collapse=", "),". Check coverage before comparing different panels. A partial gene panel can change the denominator."))
  })
  output$cs_preview <- renderUI({
    x <- plan()
    lost <- function(tab) sum(tab$retained>0 & tab$after_exclusion==0)
    tagList(strong(rule()," · ",fmt(length(x$ids))," of ",fmt(length(ctx$run()$retained))," retained cells match."),
      p("Excluding matches would leave ",fmt(length(x$rest))," cells. The current analysis is unchanged."),
      if (lost(x$by_type) && !is.null(labels())) p(class="pl-block",lost(x$by_type)," entire cell type(s) or group(s) would disappear."),
      if (lost(x$by_donor) && !is.null(ctx$study_meta()$donor)) p(class="pl-block",lost(x$by_donor)," donor(s) would have no remaining cells. Check coverage before comparing conditions."))
  })
  output$cs_by_type <- renderTable(plan()$by_type)
  output$cs_donor_note <- renderUI(if (is.null(ctx$study_meta()$donor))
    p("Add donor IDs in the sample sheet to see who would remain.") else h5("By donor"))
  output$cs_by_donor <- renderTable({req(!is.null(ctx$study_meta()$donor));plan()$by_donor})
  output$cs_cells <- DT::renderDT({
    x <- plan()
    z <- data.frame(barcode=ctx$run()$candidates,type=x$type,donor=x$donor)
    if (!is.null(values())) z <- cbind(z,values()[,c("total","count","percent")])
    pl_dt(z[x$matched,,drop=FALSE],ns("cs_pick"),x$key)
  })
  observeEvent(input$cs_pick,{
    e <- input$cs_pick
    req(identical(e$run,plan()$key),e$id %in% plan()$ids)
    ctx$pick(barcode=e$id)
  })
  points <- reactive({
    v <- req(values())
    pl_region_points(v$barcode,v$total,v$percent,names(pl_screen_choices)[match(input$cs_signal,pl_screen_choices)],
                     attr(v,"features"))
  })
  draw <- renderPlot({
    v <- req(values())
    req(any(v$total>0))
    p <- tryCatch(plan(),error=function(e) NULL)
    col <- ifelse(v$retained,"#14697699","#89939e70")
    if (!is.null(p)) col[p$matched] <- "#cc5426db"
    graphics::plot(v$total,v$percent,log="x",pch=16,cex=.75,col=col,
      xlab="Original RNA counts per cell (log axis)",ylab="Share of original RNA (%)",
      main=attr(points(),"label"),ylim=c(0,max(.01,v$percent,na.rm=TRUE)))
    if (!is.null(p)) graphics::abline(h=input$cs_cutoff,lty=2,col="#934221")
  },res=110)
  output$cs_plot <- pl_region_output(input,"cs_plot",ctx,draw,points)
  observeEvent(input$cs_highlight,{
    x <- plan()
    ctx$set_focus(x$ids,rule(),"screen",attr(values(),"features"))
    if (!length(x$ids)) showNotification("No retained matches. The previous highlight has cleared.")
  })
  # Require a second click for either direction, and recheck that the preview is still current.
  pending <- reactiveVal(NULL)
  ask <- function(keep) {
    p <- plan()
    n <- length(if (keep) p$ids else p$rest)
    if (n<2L || n>=length(ctx$run()$retained) || !is.null(ctx$run()$settings$population))
      return(showNotification("Choose a smaller group with at least two remaining cells. If already in a subset, return to the parent first.",type="warning"))
    pending(list(key=p$key,keep=keep))
    showModal(modalDialog(title=if (keep) "Keep only these cells?" else "Leave these cells out?",
      p(rule()),p(sprintf("%s matches. The new analysis would contain %s cells.",length(p$ids),n)),
      p("Fit PCA and neighbors again for these cells. Your earlier run stays available."),
      footer=tagList(modalButton("Cancel"),actionButton(ns("cs_accept"),"Open subset",class="btn-primary"))))
  }
  observeEvent(input$cs_keep,ask(TRUE))
  observeEvent(input$cs_drop,ask(FALSE))
  observeEvent(input$cs_accept,{
    k <- pending()
    removeModal()
    pending(NULL)
    p <- tryCatch(plan(),error=function(e) NULL)
    if (is.null(k) || is.null(p) || !identical(p$key,k$key))
      return(showNotification("The screen changed. Review the counts again.",type="warning"))
    g <- pl_cell_group(ctx$run(),if (k$keep) p$ids else p$rest,
      paste(if(k$keep) "Kept" else "Excluded",rule()),"screen",attr(values(),"features"))
    tryCatch(ctx$adopt(list(kind="Selected cells",group=g,name=g$label,created=as.character(Sys.time()))),
      error=function(e) showNotification(conditionMessage(e),type="warning"))
  })
}
