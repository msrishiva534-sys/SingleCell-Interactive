# A shared depth key distinguishes measured RNA from the fixed normalization target.
pl_depth_key <- function(a,barcode) {
  v <- a$expr$totals
  if (!length(v)) return(NULL)
  span(class="small-muted",strong("Total counts · "),
       if (diff(range(v))==0) paste("every cell",fmt(v[1])) else tagList(
         fmt(min(v)), " ", tags$span(style=paste0("display:inline-block;width:104px;height:11px;background:linear-gradient(to right,",
            paste(PL_RAMP,collapse=","),")")), " ", fmt(max(v))),
       if (isTRUE(barcode %in% names(v))) strong(" · selected cell ",fmt(v[[barcode]])),
       ". Darker blue means more counts across all RNA genes in the active matrix, before normalization. ",
       "After background correction, this uses the corrected totals. Orange marks the selected cell. ",
       "Look for whole regions with unusually high or low totals. Capture efficiency and real differences in RNA content can both produce that pattern.")
}

pl_harmony_ui <- function(ns) {
  tagList(div(class="pl-card",
    h3(class="pl-question","Do cells group by biology or by the batch they came from?"),
    p("Two samples processed on different days can separate even when they contain similar cells. A batch is a set of measurements made under shared technical conditions."),
    tags$details(tags$summary("What do I need to compare batches?"),
      p("Use one matrix with unique cell IDs across samples. Build the graph, maps and clusters in Neighbors. Load a matching sample sheet under Differential expression. The same file is used here."),
      p("Fill batch with technical labels. Add condition and cell_type when known. If you measured all controls on one day and all treated samples on another, you cannot tell treatment from day. Leave the map unadjusted."),
      p("This screen needs at least 30 cells, five per batch and two PCs. These limits protect this implementation. They do not guarantee a reliable comparison.")),
    actionButton(ns("hb_sheet"),"Open sample sheet"),
    div(class="pl-line",selectInput(ns("hb_field"),"Compare across",c("Technical batch"="batch","Sample"="sample","Donor"="donor"),width="215px"),
      numericInput(ns("hb_theta"),"Mixing penalty (θ)",2,min=0,max=5,step=.5,width="165px"),
      numericInput(ns("hb_seed"),"Harmony seed",42,min=0,step=1,width="175px")),
    p("Start with the technical batch. Higher penalties encourage a mix of batches among similar cells. Zero turns off that penalty but Harmony still adjusts the scores. Change the seed to check sensitivity to its starting point."),
    p("Choosing donor or sample can remove biological differences. Keep the original analysis for comparison. Neither the counts nor the original groups change."),
    uiOutput(ns("hb_status")),
    actionButton(ns("hb_run"),"Compare with Harmony",class="btn-primary"),
    actionButton(ns("hb_clear"),"Discard comparison")),
    conditionalPanel("output.hb_ready",ns=ns,
      div(class="pl-card",h3(class="pl-question","Which cells gained new neighbors?"),
        selectInput(ns("hb_colour"),"Colour both maps by",c("Chosen batch field"="batch","Total counts"="total"),width="290px"),
        uiOutput(ns("hb_depth")),
        p("Each dot is one cell. The two axes locate dots on each UMAP. The maps can rotate or stretch independently. ",
          "Click a dot to follow the same cell in orange. Use box or lasso to highlight cells for further analysis."),
        div(class="pl-grid",div(h5("Original graph"),pl_map_output(ns,"hb_before")),
            div(h5("Graph after Harmony"),pl_map_output(ns,"hb_after"))),
        uiOutput(ns("hb_changes")),
        div(class="pl-line",selectizeInput(ns("hb_groups"),"Groups after Harmony",NULL,multiple=TRUE),
          actionButton(ns("hb_highlight"),"Highlight groups")),
        p("Save highlighted cells as A or B to compare the original gene counts. If the same genes helped create these groups, treat their differences as exploratory."),
        tags$details(tags$summary("How do the original groups split or merge?"),uiOutput(ns("hb_pairs"))),
        tags$details(tags$summary("How does Harmony change the result?"),
          p("Harmony starts from the same PC scores as Neighbors. It lets a cell belong partly to several groups, estimates a batch shift within each and combines those shifts to adjust the cell’s coordinates."),
          p("We find the nearest cells again using the original distance rule. We fit UMAP and Leiden again using their original settings. Each directed neighbor link counts once, even if the reverse link also exists."),
          p("Check a known marker and a rare cell type before interpreting better mixing. Real changes in the number of cells of a given type may limit mixing even with perfect measurements."),
          a(href="https://doi.org/10.1038/s41592-019-0619-0","Harmony method",target="_blank",rel="noopener"),
          " · ",a(href="https://doi.org/10.1038/s41592-021-01336-8","Integration benchmark",target="_blank",rel="noopener")),
        p("For the replay files with scores, labels and cell IDs, enable Include real barcodes in Compare & export. Keep this ZIP private."),
        conditionalPanel("input.export_ids",ns=ns,downloadButton(ns("hb_zip"),"Save Harmony comparison")))))
}

pl_harmony_server <- function(input,output,session,ctx) {
  ns <- session$ns
  reg <- ctx$registry
  active <- reactiveVal(NULL)
  observeEvent(input$hb_sheet,{
    updateCheckboxInput(session,"de_example",value=FALSE)
    updateTabsetPanel(session,"pill",selected="Differential expression")
    session$sendCustomMessage("pl-open-screen",ns("de_sheet_box"))
  })
  # Reading inputs prepares a small comparison. Only an explicit click can launch Harmony.
  design <- reactive({
    tryCatch({
      g <- ctx$graph$graph()
      map <- ctx$graph$map2()
      p <- ctx$graph$part()
      if (is.null(g) || is.null(map) || is.null(p))
        stop("First run PCA and build the graph, maps and clusters in Neighbors.")
      m <- ctx$study_meta()
      if (is.null(m)) stop("Load a matching sample sheet for this matrix. Synthetic example labels cannot identify a real batch.")
      o <- pl_harmony_plan(ctx$active()$fit$scores,g,m,pl_or(input$hb_field,"batch"),input$hb_theta,input$hb_seed)
      ms <- map$settings[c("seed","min_dist","spread","n_epochs","init")]
      ps <- p[c("resolution","seed","n_iterations","beta")]
      key <- paste0("harmony-",pl_hash(ctx$analysis_token(),ctx$graph$graph_key(),ctx$graph$part_key(),o,ms,ps))
      list(plan=o,map=ms,part=ps,key=key)
    },error=function(e) list(problem=conditionMessage(e)))
  })
  clear <- function() { reg$discard(active()); active(NULL) }
  observeEvent(input$hb_clear,clear())
  observeEvent(design()$key,{
    if (!identical(active(),design()$key)) clear()
  },ignoreNULL=FALSE,priority=60)
  observeEvent(input$hb_run,{
    s <- design()
    if (is.null(s$key)) return(showNotification(s$problem,type="warning"))
    if (!identical(active(),s$key)) clear()
    active(s$key)
    reg$run("pl_harmony_fit",s[c("plan","map","part")],s$key,"Harmony",pl_backend_mode())
  })
  result <- reactive({
    key <- active()
    if (is.null(key) || !identical(key,design()$key)) return(NULL)
    z <- reg$get(key)
    if (is.null(z)) return(NULL)
    z$key <- key
    z
  })
  output$hb_ready <- reactive(!is.null(result()))
  outputOptions(output,"hb_ready",suspendWhenHidden=FALSE)
  output$hb_status <- renderUI({
    s <- design()
    if (!is.null(s$problem)) return(p(class="pl-note",s$problem))
    if (s$plan$versions[["harmony"]]=="unavailable") return(p(class="pl-block","Install Full in Setup to use Harmony."))
    if (reg$running(active())) return(p("Fitting Harmony and rebuilding the comparison graph…"))
    failed <- reg$failure(active())
    if (!is.null(failed)) return(p(class="pl-block",failed$reason))
    z <- result()
    tagList(p(strong(if (is.null(z)) "Ready · " else "Compared · "),nrow(s$plan$scores)," cells, ",
        length(unique(s$plan$info$batch))," groups by ",s$plan$field,", ",ncol(s$plan$scores),
        " PCs, ",ctx$graph$graph()$k," neighbors. Harmony ",s$plan$versions[["harmony"]],"."),
      if (is.null(s$plan$info$condition)) p(class="pl-note","No condition column. Check whether treatment and batch coincide before running."),
      if (length(z$warnings)) p(class="pl-block",paste(z$warnings,collapse=" ")))
  })

  observeEvent(result(),{
    z <- result()
    info <- design()$plan$info
    choices <- c("Chosen batch field"="batch","Total counts"="total","Selected gene · log"="gene",
      "Original Leiden groups"="original","Groups after Harmony"="integrated")
    if (!is.null(info$cell_type)) choices <- c(choices,"Recorded cell type"="cell_type")
    if (!is.null(info$condition)) choices <- c(choices,"Condition"="condition")
    updateSelectInput(session,"hb_colour",choices=choices,
      selected=if (isTRUE(input$hb_colour %in% choices)) input$hb_colour else "batch")
    nm <- names(z$part$sizes)
    updateSelectizeInput(session,"hb_groups",choices=setNames(paste0(z$key,"/",nm),nm),selected=character())
  })
  output$hb_depth <- renderUI({
    if (identical(input$hb_colour,"total")) pl_depth_key(ctx$active(),ctx$barcode())
  })
  colour <- reactive({
    z <- req(result())
    ids <- z$graph$ids
    m <- design()$plan$info
    field <- pl_or(input$hb_colour,"batch")
    if (field=="total") return(list(type="numeric",label="Total counts",values=ctx$active()$expr$totals[ids]))
    if (field=="gene") {
      gene <- ctx$gene()
      log <- ctx$active()$expr$log
      validate(need(isTRUE(gene %in% rownames(log)),"Select an available gene."))
      return(list(type="numeric",label=paste(gene,"log"),values=setNames(as.numeric(log[gene,ids]),ids)))
    }
    v <- switch(field,original=ctx$graph$part()$membership,integrated=z$part$membership,
                cell_type=m$cell_type,condition=m$condition,m$batch)
    validate(need(length(v)==length(ids),"Choose an available label."))
    list(type="category",label=field,values=setNames(as.character(v),ids))
  })
  render_map <- function(id,after) {
    force(id); force(after)
    coords <- reactive({ z <- req(result()); if (after) z$map$coords else ctx$graph$map2()$coords })
    if (requireNamespace("plotly",quietly=TRUE)) {
      output[[id]] <- plotly::renderPlotly({
        pl_map_figure(coords(),colour(),ns("hb_map"),req(result())$key,highlight=ctx$barcode(),
                      set=ctx$focus()$ids,view_key=paste(result()$key,id))
      })
    } else {
      output[[id]] <- renderPlot(pl_map_base(coords(),colour(),ctx$barcode()))
      observeEvent(input[[paste0(id,"_click")]],{
        xy <- coords()
        hit <- nearPoints(data.frame(id=rownames(xy),x=xy[,1],y=xy[,2]),
                          input[[paste0(id,"_click")]],xvar="x",yvar="y",maxpoints=1L)
        if (nrow(hit)) ctx$pick(barcode=hit$id[1])
      })
    }
  }
  render_map("hb_before",FALSE)
  render_map("hb_after",TRUE)
  observeEvent(input$hb_map_pick,{
    e <- input$hb_map_pick
    z <- req(result())
    req(identical(e$run,z$key))
    if (length(e$ids)) {
      ids <- intersect(z$graph$ids,unlist(e$ids))
      if (length(ids)) ctx$set_focus(ids,"Selected on the Harmony comparison","harmony")
    } else if (isTRUE(e$id %in% z$graph$ids)) ctx$pick(barcode=e$id)
  })
  observeEvent(input$hb_highlight,{
    z <- req(result())
    labels <- names(z$part$sizes)
    groups <- labels[paste0(z$key,"/",labels) %in% input$hb_groups]
    if (!length(groups)) return(showNotification("Choose groups from the current comparison."))
    ids <- z$graph$ids[z$part$membership %in% groups]
    ctx$set_focus(ids,paste("Harmony",paste(groups,collapse=", ")),"harmony")
  })
  compare <- reactive(pl_harmony_diagnostics(ctx$graph$graph(),req(result())$graph,design()$plan$info))
  output$hb_changes <- renderUI({
    z <- req(result())
    r <- compare()
    g <- ctx$graph$graph()
    k <- g$k
    i <- match(ctx$barcode(),g$ids)
    shift <- function(a,b) sprintf("%.1f%% → %.1f%%",100*mean(a),100*mean(b))
    tagList(
      p(strong("Across all cells · "),sprintf("%.1f of %s neighbors stayed the same on average.",mean(r$shared),k),
        " Links across ",design()$plan$field," labels ",strong(shift(r$cross_before,r$cross_after)),"."),
      if (all(is.na(r$type_before))) p("No recorded cell types. You can see mixing, but you still need to check which cell types moved together.")
      else p("Links within the same recorded cell type ",strong(shift(r$type_before,r$type_after)),
             ". An overall rate can hide losses in rare populations. Filter by type in Select features and inspect individual cells."),
      if (length(i)==1L && !is.na(i)) {
        old <- g$ids[g$idx[i,]]
        new <- g$ids[z$graph$idx[i,]]
        listing <- function(x) if (length(x)) paste(x,collapse=", ") else "none"
        tagList(p(strong(g$ids[i]," · "),r$shared[i]," of ",k," neighbors unchanged. Original group ",
              ctx$graph$part()$membership[i],", new group ",z$part$membership[i],"."),
            tags$details(tags$summary("Which cells changed?"),
              p("Kept · ",listing(intersect(old,new))),p("Lost · ",listing(setdiff(old,new))),
              p("Gained · ",listing(setdiff(new,old)))))
      })
  })
  output$hb_pairs <- renderUI({
    z <- req(result())
    # Tabulate only observed pairs to avoid allocating an all-pairs matrix.
    a <- ctx$graph$part()$membership
    b <- z$part$membership
    pairs <- sort(table(paste(a[names(b)],"→",b)),decreasing=TRUE)
    tagList(p("C numbers refer to original groups. H numbers refer to the new groups. Each count follows the same cell IDs. ",
              "A C group connected to two H groups has split. Showing the most common 30 overlaps."),
      tags$ul(lapply(head(names(pairs),30L),function(n) tags$li(n," · ",pairs[[n]]," cells"))))
  })
  output$hb_zip <- downloadHandler("harmony-comparison.zip",function(file) {
    z <- req(result())
    s <- design()
    pl_harmony_export(file,s$plan,ctx$graph$graph(),z,s$map,s$part,ctx$private(),ctx$graph$part()$membership)
  })
  result
}
