# Reuse the app job registry for a single, cancellable profile of an immutable
# source and ordered retained barcodes. Answers, PCA and log targets are not keys.
pl_advisor_profile_server <- function(input, output, session, ctx, block) {
  pool <- pl_job_registry(session)
  cache <- reactiveVal(NULL)
  pending <- reactiveVal(NULL)
  key <- reactive({
    r <- ctx$run()
    pl_hash(ctx$loaded()$identity$hash, rownames(r$raw), r$retained)
  })
  clear <- function() {
    pool$forget()
    pending(NULL)
    cache(NULL)
  }
  observeEvent(ctx$source_token(), clear(), priority=72, ignoreInit=TRUE)
  observe({
    req(identical(input$pill,"Normalize"), identical(input$adv_mode,"live"))
    if (!is.null(block())) return()
    id <- key()
    if (identical(cache()$key,id) || identical(isolate(pending()),id)) return()
    clear()
    r <- ctx$run()
    tryCatch({
      if (pl_sparse_mib(r$branch) > pl_memory_limit()) stop("The count check exceeds the current memory budget.")
      mode <- pl_job_mode(length(r$retained))
      if (mode == "inline" && !isTRUE(getOption("pencil.jobs.inline",FALSE)) && length(r$retained) > 10000L)
        stop("This matrix needs a background worker. Check callr in Setup.")
      # Avoid serializing discarded droplets to a background process.
      raw <- if (identical(r$retained,colnames(r$raw))) r$raw else r$raw[,r$retained,drop=FALSE]
      pending(id)
      pool$run("pl_advisor_profile",list(raw=raw,retained=r$retained,source=ctx$loaded()$identity$hash),
               id,"Retained RNA counts",mode)
    },error=function(e) { pending(NULL); cache(list(key=id,error=conditionMessage(e))) })
  })
  observe({
    id <- req(pending())
    if (pool$running(id)) return()
    result <- pool$get(id)
    if (is.null(result) || !identical(result$key,id))
      result <- list(key=id,error=pl_or(pool$failure(id)$reason,"The retained RNA count check could not finish."))
    cache(result)
    pending(NULL)
    pool$discard(id)
  })
  observeEvent(input$adv_cancel_profile,{
    id <- req(pending())
    clear()
    cache(list(key=id,error="Count check cancelled.",retry=TRUE))
  })
  observeEvent(input$adv_retry_profile,{
    req(isTRUE(cache()$retry),identical(cache()$key,key()))
    cache(NULL)
  })
  output$adv_profiling <- function(...) !is.null(pending())
  outputOptions(output,"adv_profiling",suspendWhenHidden=FALSE)
  output$adv_retryable <- function(...) isTRUE(cache()$retry)
  outputOptions(output,"adv_retryable",suspendWhenHidden=FALSE)
  reactive({
    if (!is.null(block())) return(NULL)
    x <- cache()
    if (identical(x$key,key())) x
  })
}

pl_advisor_server <- function(input,output,session,ctx,studies,models,phase,landscape=NULL) {
  ns <- session$ns
  live <- reactive(identical(input$adv_mode,"live") && identical(input$pill,"Normalize"))
  message <- reactiveVal(NULL)
  report <- function(e) message(conditionMessage(e))
  flag <- function(name,expr) {
    output[[name]] <- function(...) isTRUE(tryCatch(expr(),error=function(e) FALSE))
    outputOptions(output,name,suspendWhenHidden=FALSE)
  }
  example <- pl_example_server(input,output,session)
  observeEvent(ctx$source_token(),{
    # The biological goal may persist. Specimen, design and metadata assertions
    # must be made for the new source, even when the same barcodes are reused.
    for (id in c("adv_composition","adv_context","adv_specimen","adv_global","adv_design"))
      updateSelectInput(session,id,selected="unsure")
    updateRadioButtons(session,"adv_intent",selected="see")
  },ignoreInit=TRUE,priority=70)
  # The 80-cell teaching panel is identified as raw UMI, but its correction
  # history is unknown. Allow inspection and feature-only work, not UMI advice.
  blocked <- reactive({
    r <- ctx$run()
    if (!isTRUE(r$settings$input_mode %in% c("filtered","raw")))
      return("These barcodes may still include empty droplets. Confirm a filtered matrix or supply matching called barcodes before comparing cells.")
    if (identical(r$settings$artifact$layer,"corrected") || isTRUE(r$settings$amy_applied))
      return("Return to the original count layer to use this Advisor.")
    pl_advisor_input(input$units,input$raw_ok,input$correction,inspection=TRUE)
  })
  profile <- pl_advisor_profile_server(input,output,session,ctx,blocked)
  route <- reactive({
    req(live())
    x <- profile()
    problem <- pl_or(blocked(),x$error)
    if (is.null(problem) && !identical(input$adv_goal,"marker"))
      problem <- pl_advisor_input(input$units,input$raw_ok,input$correction)
    if (is.null(problem) && is.null(x)) return(list(kind="checking"))
    global <- if (isTRUE(input$adv_goal %in% c("state","de","absolute")) ||
                  identical(input$adv_context,"conditions")) input$adv_global else "unsure"
    pl_advisor_route(pl_or(input$adv_goal,""),pl_or(input$adv_composition,"unsure"),
      pl_or(input$adv_context,"unsure"),pl_or(global,"unsure"),pl_or(input$adv_design,"unsure"),
      problem,pl_advisor_unavailable(ctx$active(),ctx$graph$graph(),cells=x$n))
  })
  output$adv_source <- renderUI({
    units <- switch(pl_or(input$units,"unknown"),umi="Raw UMI counts", reads="Raw non-UMI reads",
                    other="Transformed values","Type unknown")
    p(units," · prior ambient correction ",pl_or(input$correction,"unknown"),
      ". Check the source declarations in the sidebar. Integer entries alone cannot verify UMI chemistry.")
  })
  output$adv_profile <- renderUI({
    req(live())
    x <- profile()
    if (is.null(blocked()) && is.null(x)) return(p("Checking retained counts…"))
    if (!is.null(x$n)) tagList(pl_advisor_profile_ui(x),
      if (!identical(input$correction,"no")) p(class="pl-block","Correction history is unknown. These numbers describe the supplied entries."))
  })
  output$adv_answer <- renderUI({
    r <- route()
    if (r$kind != "checking") pl_advisor_answer_ui(r,profile(),ctx$active(),ctx$graph$graph(),input$adv_specimen,ns)
  })
  output$adv_settings <- renderUI({
    req(identical(route()$kind,"normalize"))
    pl_advisor_settings_ui(ctx$active(),ctx$graph$graph(),profile(),route()$choices,ns)
  })
  flag("adv_options",function() live() && identical(route()$kind,"normalize"))
  flag("adv_ready",function() live() && !is.null(models$reference()))
  flag("adv_de",function() live() && identical(route()$kind,"de"))
  observeEvent(input$adv_de_open,{
    req(live(),identical(route()$kind,"de"))
    updateRadioButtons(session,"de_mode",selected="conditions")
    updateTabsetPanel(session,"pill",selected="Differential expression")
  })
  observeEvent(list(input$adv_mode,input$adv_goal,ctx$source_token(),input$adv_choice),
               message(NULL),priority=30)
  output$adv_message <- renderUI(if (!is.null(message())) p(class="pl-note",message()))

  # The default radio choice is an alternative when the suggested anchor is
  # already active. Changing a radio button is a draft, never a solver request.
  menu <- reactiveVal(NULL)
  observeEvent(list(route()$choices,ctx$active()$key),{
    keys <- route()$choices
    if (!length(keys)) return()
    a <- ctx$active()
    state <- list(choices=keys,fit=a$key,source=ctx$source_token())
    # Completing a preview invalidates graph readers too. It must not reset
    # the selected radio to a different target on the next browser flush.
    if (identical(state,menu())) return()
    menu(state)
    # A median target can happen to equal 1,000 or 10,000. Only label
    # fixed targets as a match when the rule as well as the value agrees.
    active <- if (!is.null(a$fit)) {
      if (identical(a$expr$method,"pearson") && isTRUE(a$normalization$info$theta == 100)) "pearson"
      else if (identical(a$run$settings$target_rule,"fixed")) {
        switch(a$expr$method,
          target_fixed=if (a$expr$target == 10000) "log10k" else if (a$expr$target == 1000) "log1k",
          freeman_tukey=if (a$expr$target == 10000) "FT10k")
      }
    }
    selected <- if (length(keys)>1L && identical(active,keys[1])) keys[2] else keys[1]
    labels <- pl_advisor_methods()[keys]
    if (isTRUE(active %in% keys)) labels[active] <- paste(labels[active],"· current")
    updateRadioButtons(session,"adv_choice",choices=setNames(keys,labels),selected=selected,inline=TRUE)
  })
  choice <- reactive({
    key <- req(input$adv_choice)
    req(live(),identical(route()$kind,"normalize"),key %in% route()$choices)
    key
  })
  output$adv_why <- renderUI({
    key <- choice()
    tagList(p(class="adv-hint",switch(key,
      log10k="Scaling each cell to the same total makes RNA proportions easier to compare. The log compresses very large counts.",
      log1k="A lower target shrinks the gap between zero and one count. Check whether the same cells still look alike.",
      pearson="Compare each count with what you would expect at that cell’s total. The sign shows whether the count is higher or lower.",
      FT10k="A square root compresses large counts differently from a log.")),
      pl_biology_examples(key))
  })
  observeEvent(input$adv_preview,{
    key <- choice()
    req(models$reference())
    if (ctx$registry$running(models$pending()$key)) return(message("Wait for the current preview or cancel it first."))
    message(NULL)
    updateSelectInput(session,"rp_change",selected=key)
    tryCatch(models$preview(key),error=report)
  })
  observeEvent(input$adv_stop,{ req(live()); models$cancel() })
  observeEvent(input$adv_keep,{
    req(live())
    models$clear()
    message("Current analysis kept. Previous attempts remain in preview history.")
  })
  observeEvent(input$adv_see,{
    key <- choice()
    if (!is.function(landscape)) return(message("This version does not include the terrain viewer."))
    surfaces <- c(log10k="Log10k",log1k="Log1k",pearson="Pearson100",FT10k="FT")
    tryCatch(landscape(unname(surfaces[unique(c(key,route()$choices))])),error=report)
  })
  output$adv_trials <- renderUI({
    req(live(),identical(route()$kind,"normalize"))
    ref <- req(models$reference())
    history <- models$history$log()
    configs <- models$history$configurations()
    keys <- names(Filter(function(z) identical(z$reference,ref) && z$draft %in% route()$choices,configs))
    if (!length(keys)) return(NULL)
    # Show one latest attempt per setting, including failed attempts.
    keys <- keys[!duplicated(vapply(configs[keys],function(z) z$draft,""),fromLast=TRUE)]
    tagList(
      strong("Live previews · neighbors kept"),
      lapply(keys,function(k) {
        d <- history[[k]]
        completed <- d$Status %in% c("Complete","Adopted")
        div(class="adv-trial",
          span(pl_advisor_methods()[[d$Draft]]),
          if (completed) tagList(tags$meter(min=0,max=1,value=d$Shared_links/d$Total_links,
            `aria-label`=paste(d$Shared_links,"of",d$Total_links,"links kept"),
            title=paste(d$Shared_links,"of",d$Total_links,"links kept")),
            strong(pl_advisor_percent(d$Shared_links/d$Total_links))) else
              span(paste(d$Status,d$Note)))
      }),
      p("A change in neighbors shows sensitivity to the method. It cannot tell you which groups are biologically correct."),
      if (models$eligible() && models$shown()$key %in% keys)
        pl_advisor_link(ns,"rp_panel",paste("Review",pl_advisor_methods()[[models$shown()$draft]],"and name this preview"))
      else pl_advisor_link(ns,"rp_panel","Open preview history and controls"))
  })
  marker <- pl_advisor_marker_server(input,output,session,ctx,studies,phase,route,live,flag,message,report)
  list(profile=profile,route=route,example=example,marker=marker)
}

pl_advisor_marker_server <- function(input,output,session,ctx,studies,phase,route,live,flag,message,report) {
  mode <- reactive(live() && isTRUE(input$adv_goal %in% c("marker","rare")) &&
                     isTRUE(route()$kind %in% c("normalize","marker")))
  group <- reactive(mode() && (identical(input$adv_goal,"rare") || identical(input$adv_intent,"group")))
  last <- reactiveVal(NULL)
  observeEvent(ctx$source_token(),{
    last(NULL)
    pl_select(session,"adv_marker",pl_marker_choices(ctx$loaded()$features),character())
  },ignoreInit=TRUE)
  ids <- reactive(head(unique(as.character(input$adv_marker)),6L))
  observeEvent(ids(),{
    choices <- ids()
    labs <- pl_marker_choices(ctx$loaded()$features)
    names(choices) <- names(labs)[match(choices,labs)]
    missing <- is.na(names(choices))
    names(choices)[missing] <- choices[missing]
    updateSelectInput(session,"adv_focus",choices=choices,selected=unname(tail(choices,1)))
  })
  markers <- reactive({
    req(mode())
    r <- ctx$run()
    lapply(ids(),function(id) pl_advisor_marker(r$raw,r$retained,id,ctx$active()))
  })
  selected <- reactive({
    id <- if (isTRUE(input$adv_focus %in% ids())) input$adv_focus else tail(ids(),1)
    if (length(id)) markers()[[match(id,ids())]]
  })
  can_compare <- reactive(group() && isTRUE(selected()$eligible) && !is.null(ctx$graph$part()$membership))
  can_add <- reactive(group() && identical(selected()$state,"below") && is.null(ctx$active()$normalization) &&
                      !selected()$id %in% input$include_genes)
  flag("adv_marker_mode",mode)
  flag("adv_many",function() mode() && length(ids()) > 1L)
  flag("adv_group",group)
  flag("adv_measured",function() mode() && length(ids()) && selected()$state != "absent")
  flag("adv_feature_ready",can_compare)
  flag("adv_can_add",can_add)
  flag("adv_feature_busy",function() length(last()) && last() %in% studies$queue())
  output$adv_markers <- renderUI(pl_advisor_markers_ui(markers(),ctx$run()$features))
  observeEvent(input$adv_show,{
    req(mode(),selected()$state != "absent")
    ctx$pick(gene=selected()$id)
    updateTabsetPanel(session,"pill",selected="Trace a gene")
  })
  observeEvent(input$adv_add,{
    req(can_add())
    phase$set_markers(union(input$include_genes,selected()$id))
    message("Added to the sidebar draft. Run through PCA and rebuild neighbors to apply it. Remove it in Always include to let rank decide again.")
  })
  observeEvent(input$adv_feature,{
    req(can_compare())
    message(NULL)
    tryCatch(last(studies$marker(selected()$id)),error=report)
  })
  observeEvent(input$adv_feature_cancel,{
    req(last() %in% studies$queue())
    studies$stop()
  })
  output$adv_feature_status <- renderUI({
    req(group())
    m <- selected()
    if (is.null(m)) return(NULL)
    i <- last()
    item <- if (length(i) && i <= length(studies$history())) studies$history()[[i]]
    ref <- if (!is.null(item)) studies$refs()[[item$reference]]$settings
    tagList(
      p("Only the genes used for grouping change. RNA totals and normalization stay fixed. A gene you add can steer the groups, so this is a sensitivity check."),
      if (is.null(ctx$active()$fit)) p("Run through PCA to check whether this gene enters the grouping.")
      else if (isTRUE(m$eligible) && is.null(ctx$graph$part()$membership))
        p("In Neighbors, build the graph, maps and clusters first. The comparison will freeze that baseline."),
      if (!is.null(item) && identical(ref$gene,m$id)) {
        z <- item$result$summary
        div(class="adv-answer",
          strong("Feature-only comparison · ",m$id," · ",item$status),
          if (!is.null(z)) p(length(studies$refs()[[item$reference]]$features$gene)," → ",z$features,
            " genes · ",pl_advisor_percent(z$kept/z$eligible)," of neighbor links kept · cluster agreement (ARI) ",pl_sig(z$ari,4),".")
          else p(item$reason),
          p("See attempt ",i," in Compare & export. The baseline and this comparison are saved there for this session."),
          if (!studies$matches(ref)) p(class="pl-block","These results belong to an earlier frozen analysis. Preview again for the current graph and clusters."))
      })
  })
  list(selected=selected,markers=markers,last=last)
}
