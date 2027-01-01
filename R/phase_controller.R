# One source and one capture per session. Navigation never changes a fit.
# The menu can search familiar names. Its stored values always identify a single measured row.
pl_marker_choices <- function(f) {
  # Invalid and incomplete uploads can have a source token before a matrix.
  # Clear the previous options and leave the import error visible for recovery.
  if (!length(f$feature_id)) return(stats::setNames(character(),character()))
  ids <- f$feature_id
  label <- ifelse(is.na(f$name) | !nzchar(f$name) | f$name == ids, ids, paste0(f$name, " (", ids, ")"))
  stats::setNames(ids, label)
}

pl_options_ui <- function(ns) tagList(
  tags$details(id=ns("feature_settings"),tags$summary("Feature and PCA settings"),
    numericInput(ns("nfeat"), "Top positive scores, plus ties", 2000, min=1,step=1),
    conditionalPanel(sprintf("!output['%s']", ns("marker_lock")),
      selectizeInput(ns("include_genes"), "Always include these genes in PCA (optional)",
        choices=NULL, multiple=TRUE, options=list(placeholder="Search by gene name or ID", plugins=list("remove_button"))),
      p(class="small-muted","Add a marker you care about even if it misses the cutoff. The usual list stays intact. Each varying gene gets one place. Remove a name to let its rank decide again."),
      p(class="small-muted","Click Run through PCA after editing. Totals stay fixed. A marker you chose can steer the groups, so check what happens without it.")),
    conditionalPanel(sprintf("output['%s']", ns("marker_lock")),
      p(class="small-muted","To edit markers, use Normalize → Return to previous run until you reach the original fit.")),
    uiOutput(ns("marker_status"), role="status"),
    numericInput(ns("npc"), "Maximum components",30,min=1,step=1),
    checkboxInput(ns("standard"),"Divide centered genes by their sample SD",TRUE),
    p(class="small-muted","The starting request is 2,000 genes plus ties, and up to 30 PCs. Scaling gives varying genes equal starting variance and can amplify rare detections."),
    p(class="small-muted","Larger fits use a seeded iterative solver where appropriate. Seed 42 makes this setting repeatable. The workspace estimate is capped at ",pl_memory_limit()," MiB per job.")))
pl_run_ui <- function(ns) tagList(
  div(class="pl-line pl-run",
    actionButton(ns("fit"),"Run through PCA",class="btn-primary"),
    uiOutput(ns("fit_status"),container=tags$div,role="status"),
    conditionalPanel(sprintf("output['%s']",ns("busy")),actionButton(ns("cancel"),"Cancel")),
    conditionalPanel(sprintf("output['%s']",ns("recoverable")),actionButton(ns("recover"),"Restore last fit"))),
  div(class="pl-grid",selectizeInput(ns("gene"),"Gene",choices=NULL),
      selectizeInput(ns("bc"),"Barcode",choices=NULL)),
  uiOutput(ns("scope")))
pl_review_ui <- function(ns) tags$details(class="pl-math",
  tags$summary("Review this barcode manually"),
  p("Keep or exclude the selected barcode without moving the QC limits. A zero-depth column cannot be retained."),
  textInput(ns("why"),"Reason for this decision"),
  div(class="pl-line",actionButton(ns("include"),"Keep"),actionButton(ns("exclude"),"Exclude"),
      actionButton(ns("automatic"),"Use QC decision")))
pl_compare_ui <- function(ns) tagList(
  uiOutput(ns("fit_compare")),DT::DTOutput(ns("feature_diff")),
  h4("What will be in the ZIP?"),uiOutput(ns("contents")),
  tags$details(class="pl-math",tags$summary("Reopen a private recipe"),
    p("An export with real barcodes includes recipe.json. Reopen the same matrix and confirm the same input history. Load the extracted recipe to restore choices and check the trace. Run through PCA to fit again."),
    fileInput(ns("recipe"),"Private recipe.json",accept=".json"),
    actionButton(ns("replay"),"Verify and restore settings"),uiOutput(ns("replay_check"))))
pl_evidence_ui <- function(ns) div(class="pl-evidence",
  conditionalPanel(sprintf("input['%s'] !== 'Compare & export'", ns("pill")), h3("Did this work for my analysis?")),
  conditionalPanel(sprintf("input['%s'] === 'Compare & export'", ns("pill")), h3("QC and the locked reference")),
  uiOutput(ns("evidence")),
  tags$details(class="pl-math",tags$summary("Inspect the affected barcodes"),
    selectInput(ns("members"),"Show in table only",c("All","Gained","Lost","Shared","Changed value")),
    p("Choose a row to highlight its barcode across views. The table uses the union of both retained sets. Before a reference is locked, the baseline is every candidate. Missing values mean no result for that barcode."),
    DT::DTOutput(ns("cell_diff"))),
  tags$details(class="pl-math",tags$summary("Show the math for this selection"),
    uiOutput(ns("calculation")),actionButton(ns("pin"),"Pin calculation",class="pl-pin")),
  uiOutput(ns("pins")),
  div(class="pl-line",actionButton(ns("restore"),"Keep locked baseline"),
    textInput(ns("result_name"),NULL,placeholder="Name this result"),
    actionButton(ns("adopt"),"Adopt named result"),actionButton(ns("defer"),"Decide later")),
  uiOutput(ns("choice")))

pl_controller <- function(input,output,session,loaded,run,ref,overrides,source_token,ok,calls_ok,
                          analysis_token,called_current,returning,selections=NULL) {
  ns <- session$ns
  root <- normalizePath(".")
  versions <- pl_versions()
  gene <- reactive(input$gene)
  barcode <- reactive(input$bc)
  pick <- function(gene=NULL,barcode=NULL) {
    r <- run()
    if (isTRUE(gene %in% rownames(r$raw))) {
      f <- r$features
      ch <- setNames(f$feature_id,ifelse(f$name==f$feature_id,f$name,paste0(f$name," (",f$feature_id,")")))
      pl_select(session,"gene",ch,gene)
    }
    if (isTRUE(barcode %in% r$candidates))
      pl_select(session,"bc",r$candidates,barcode)
  }
  observeEvent(input$table_pick,{
    ev <- input$table_pick
    r <- run()
    req(identical(ev$run,r$id),is.character(ev$id),length(ev$id)==1)
    if (identical(ev$kind,"gene")) pick(gene=ev$id)
    else if (ev$id %in% r$candidates) pick(barcode=ev$id)
    else showNotification("This source column is outside the current candidates. Check the called list.",type="warning")
  })
  # Bridge the checkbox echo when a preset changes the weighting of genes.
  pending_scale <- reactiveVal(NULL)
  observeEvent(input$standard, pending_scale(NULL), priority = 95, ignoreInit = TRUE)
  observeEvent(source_token(), pending_scale(NULL), priority = 95, ignoreInit = TRUE)
  model <- reactive({
    m <- list(n=pl_integer(pl_or(input$nfeat,2000),"Requested genes"),
              npc=pl_integer(pl_or(input$npc,30),"PC count"),
              scale=isTRUE(pl_or(pending_scale(), pl_or(input$standard,TRUE))),seed=42L)
    # Preserve the original model shape when the optional list is empty.
    if (length(input$include_genes))
      m$include_genes <- pl_include_ids(input$include_genes, loaded()$features$feature_id)
    m
  })
  snapshot <- reactive({
    # Withhold the fit key while the browser still holds any child input.
    if (!is.null(returning())) return(list(problem="Restoring parent controls…"))
    tryCatch(pl_snapshot(run(),loaded()$identity,model(),versions),
      error=function(e)list(problem=pl_or(conditionMessage(e),"Check the input settings.")))
  })
  committed <- reactiveVal(NULL)
  last <- reactiveVal(NULL)
  locked <- reactiveVal(NULL)
  locked_model <- reactiveVal(NULL)
  decision <- reactiveVal(NULL)
  pins <- reactiveVal(list())
  busy <- reactiveVal(NULL)
  cache <- new.env(parent=emptyenv())
  cache$items <- list()
  recipe <- reactiveVal(NULL)
  failed <- reactiveVal(NULL)
  progress <- reactiveVal(NULL)
  active <- reactive({
    a <- committed()
    # A named preview has its own result key but still depends on these exact count and PCA controls.
    if (!is.null(a) && identical(pl_or(a$control_key, a$key), snapshot()$key)) a else NULL
  })
  output$marker_lock <- reactive(!is.null(committed()$normalization))
  outputOptions(output,"marker_lock",suspendWhenHidden=FALSE)
  # The single-gene shortcut updates the same menu as bulk selection, without launching a fit.
  set_markers <- function(ids) {
    pl_select(session,"include_genes",pl_marker_choices(loaded()$features),pl_or(ids,character()))
  }
  observeEvent(input$fs_marker_toggle, {
    a <- req(active())
    req(is.null(a$normalization), gene() %in% a$features$gene)
    ids <- a$settings$include_genes
    set_markers(if (gene() %in% ids) setdiff(ids,gene()) else c(ids,gene()))
    showNotification("Marker list changed. Click Run through PCA to use it.",type="message")
  })
  output$marker_status <- renderUI({
    ids <- input$include_genes
    if (!length(ids)) return(NULL)
    a <- active()
    if (is.null(a)) return(p(length(ids)," marker requests. Click Run through PCA to apply them."))
    missed <- setdiff(ids,a$fit$genes)
    tagList(p(sum(ids %in% a$fit$genes)," of ",length(ids)," requested markers used. ",
      sum(a$features$marker_added)," added beyond the automatic list."),
      if (length(missed)) p(class="pl-block","Outside this fit · ",paste(missed,collapse=", "),
        ". Check Select features for variation or model limits."))
  })
  forget_job <- function() {
    job <- isolate(busy())
    if (!is.null(job)) unlink(c(job$folder,paste0(job$folder,c(".log",".errors"))),recursive=TRUE)
    busy(NULL)
  }
  session$onSessionEnded(forget_job)
  # Save human decisions separately from computed results. On either transition
  # require a new fit. Only the explicitly locked parent is kept as a reference.
  checkpoint <- function() list(locked=locked(), model=locked_model(), pins=pins(),
    decision=decision(), recipe=recipe(), baseline=ref(), controls=model())
  # Start an empty analysis on adoption, or restore human choices from a checkpoint.
  reset_analysis <- function(saved=NULL) {
    # Cancel pending PCA work before clearing its result and progress indicator.
    forget_job()
    committed(NULL); last(NULL); cache$items <- list(); failed(NULL); progress(NULL)
    # Restore the locked reference and its exact model settings together.
    ref(saved$baseline); locked(saved$locked); locked_model(saved$model)
    # Keep the parent’s pins and decisions separate from edits made on the child.
    recipe(saved$recipe); pins(pl_or(saved$pins,list())); decision(saved$decision)
  }
  observeEvent(source_token(),{
    # A fresh upload has no relationship to the previous reference or its export permission.
    reset_analysis()
    updateCheckboxInput(session,"export_ids",value=FALSE)
    updateTextInput(session,"why",value="")
    updateTextInput(session,"result_name",value="")
    updateSelectInput(session,"members",selected="All")
  },ignoreInit=TRUE,priority=80)
  observeEvent(input$lock,{
    req(snapshot()$key)
    ref(run())
    locked(active())
    locked_model(model())
  })
  observe({
    k <- snapshot()$key
    if (!is.null(busy()) && !identical(k,busy()$snap$key)) forget_job()
  })
  fail <- function(msg,key=snapshot()$key) failed(list(key=key,reason=msg))
  publish <- function(s,res) {
    if (!identical(snapshot()$key,s$key)) return(invisible(NULL))
    if (!is.null(res$error)) {fail(res$error,s$key);return(invisible(NULL))}
    a <- c(s,res)
    committed(a)
    if (!is.null(a$fit)) {
      last(a)
      cache$items[[s$key]] <- a
      keys <- unique(c(s$key,names(cache$items)))
      cache$items <- cache$items[head(keys,2)]
    }
    failed(NULL)
  }
  observeEvent(input$fit,{
    if (!is.null(busy())) return()
    # Re-clicking the baseline fit button cannot silently replace a named analysis with log PCA.
    if (!is.null(active()$normalization)) {
      return(showNotification("This named fit is current. Use Normalize to preview another method."))
    }
    if (!is.null(committed()$normalization)) {
      return(showNotification("Restore the previous run in Normalize before fitting edited QC or PCA settings.", type = "warning"))
    }
    s <- snapshot()
    if (is.null(s$key) || !length(s$run$retained)) return()
    failed(NULL)
    hit <- cache$items[[s$key]]
    if (!is.null(hit)) {committed(hit);last(hit);return()}
    tryCatch({
      payload <- pl_payload(s,committed())
      if (pl_sparse_mib(s$run$branch)>pl_memory_limit())
        stop(sprintf("Estimated sparse workspace %.1f MiB exceeds %.1f MiB. Use a smaller capture or review the memory option.",pl_sparse_mib(s$run$branch),pl_memory_limit()))
      size <- prod(as.double(dim(s$run$branch)))
      if (size > getOption("pencil.phase.async_threshold",250000)) {
        progress("Starting local worker")
        busy(list(snap=s,folder=pl_start(payload,root),start=Sys.time()))
      } else {
        withProgress(message="Building the expression layer and PCA",value=0.04,
          publish(s,pl_compute(payload,function(x) incProgress(.30,detail=x))))
      }
    },error=function(e) fail(conditionMessage(e),s$key))
  })
  observeEvent(input$cancel,{
    if (!is.null(busy())) {
      forget_job()
      fail("Cancelled. Any pending result will be discarded.")
    }
  })
  observe({
    job <- busy()
    if (is.null(job)) return()
    invalidateLater(350,session)
    isolate(tryCatch({
      y <- pl_result(job$folder)
      if (!is.null(y)) {
        forget_job()
        publish(job$snap,y)
      } else {
        path <- file.path(job$folder,"progress")
        if (file.exists(path)) {
          txt <- readLines(path,warn=FALSE)
          if (length(txt)) progress(txt[1])
        }
        elapsed <- as.numeric(difftime(Sys.time(),job$start,units="secs"))
        if (elapsed>1800 || (!file.exists(path) && elapsed>45))
          stop("The local worker timed out. Try fewer genes or restart with options(pencil.phase.async_threshold=Inf).")
      }
    },error=function(e) {forget_job();fail(conditionMessage(e),job$snap$key)}))
  })
  output$busy <- function(...) !is.null(busy())
  output$recoverable <- function(...) !is.null(last()) && !identical(last()$key,active()$key)
  for (id in c("busy","recoverable")) outputOptions(output,id,suspendWhenHidden=FALSE)
  stage <- reactive({
    s <- snapshot()
    if (!is.null(busy())) return(paste("Running ·",progress()))
    if (is.null(s$key)) return(paste("Blocked ·",s$problem))
    if (!length(s$run$retained)) return("Blocked · No retained barcodes. Review QC.")
    if (identical(s$key,failed()$key)) return(paste("Stopped ·",failed()$reason))
    a <- active()
    if (is.null(a)) {
      if (!is.null(committed())) return(paste("Outdated ·",committed()$id,"is hidden. Run again or restore."))
      return("Ready to run · Review QC first. Fit only the retained barcodes.")
    }
    if (is.null(a$fit)) return(paste("Expression and ranking ready · PCA blocked ·",a$fit_error))
    sprintf("Ready · %s · %s features used · %s PCs",a$id,fmt(length(a$fit$genes)),fmt(ncol(a$fit$scores)))
  })
  output$fit_status <- renderUI(span(class=if(is.null(active()$fit))"pl-block" else "pl-tag",stage()))
  output$scope <- renderUI({
    s <- req(snapshot()$run)
    provisional <- any(unlist(s$settings[c("units","correction","input_mode")])=="unknown")
    p(class="pl-tag",if(provisional)span(class="pl-block","Provisional · upstream history incomplete. "),
      if (isTRUE(barcode() %in% s$retained)) "Selected barcode retained." else "Outside the retained set.",
      " Orange marks its bin. Selecting or searching never refits a model.")
  })
  # Require the same capture and, for raw uploads, the same list of called cells.
  compatible <- function(r) {
    # Read identifiers from the run that the user wants to reopen.
    v <- r$settings
    identical(v$capture,loaded()$identity$capture) &&
      (is.na(v$called_md5) || identical(v$called_md5,called_current()$md5))
  }
  restore <- function(r,m,a) {
    if (is.null(r)) return(showNotification("Lock a reference first.",type="warning"))
    v <- r$settings
    if (!compatible(r)) {
      return(showNotification("The original source or called list is required.",type="warning"))
    }
    overrides(v$overrides)
    updateTextInput(session,"mt_prefix",value=v$mt_prefix)
    updateRadioButtons(session,"filtered",selected=v$input_mode)
    updateSelectInput(session,"units",selected=v$units)
    updateSelectInput(session,"correction",selected=v$correction)
    updateNumericInput(session,"top_k",value=v$top_k)
    for (nm in names(v$nmads)) updateSliderInput(session,paste0("nm_",nm),value=v$nmads[[nm]])
    updateNumericInput(session,"mt_pct",value=v$mt_pct_min)
    updateRadioButtons(session,"target_rule",selected=v$target_rule)
    updateNumericInput(session,"target_fixed",value=v$target_fixed)
    if (length(m$include_genes) || length(input$include_genes)) set_markers(m$include_genes)
    updateNumericInput(session,"nfeat",value=m$n)
    updateNumericInput(session,"npc",value=m$npc)
    pending_scale(NULL)
    updateCheckboxInput(session,"standard",value=m$scale)
    committed(a)
    if (!is.null(a$fit)) last(a)
    failed(NULL)
  }
  # Replacing just the PCA would orphan the current method's maps, partition and return history.
  require_return <- function() {
    if (is.null(committed()$normalization)) return(FALSE) # Ordinary baseline workflows still work as before.
    showNotification("Use Normalize → Return to previous run until you reach the baseline, then restore or replay.",
                     type = "warning", duration = 10)
    TRUE
  }
  observeEvent(input$replay,{
    if (require_return()) return()                       # Block direct events as well as visible button clicks.
    # Ordinary recipes cannot recreate a corrected matrix or an adopted exclusion.
    if (!is.null(run()$settings$population))
      return(showNotification("Return to the full analysis before restoring a whole-matrix recipe.",type="warning"))
    req(input$recipe,snapshot()$key,is.null(run()$settings$artifact))
    tryCatch({
      x <- pl_read_recipe(input$recipe$datapath,run(),snapshot())
      restore(x$r,x$model,NULL)
      pick(x$gene,x$barcode)
      recipe(x)
    },error=function(e)showNotification(conditionMessage(e),type="error",duration=10))
  })
  output$replay_check <- renderUI({
    x <- req(recipe())
    r <- run()
    value <- pl_measure(r,x$gene,x$barcode)
    # A private normalization recipe verifies the original log baseline separately from the named trial.
    n <- x$normalization
    a <- active()
    again <- if (!is.null(n)) {
      matched <- !is.null(a$normalization) && identical(pl_normalization_hash(a), n$verification_hash)
      if (matched) strong("Normalized inputs and settings verified.") else tagList(
        strong("Rebuild the original PCA, then repeat the saved Normalize choices in order."),
        tags$ol(lapply(n$path, function(step) {
          g <- step$graph_settings                        # Each step can start from a different committed graph.
          tags$li(sprintf("%s · %d PCs, k = %d, %s · %s", step$name, g$npcs, g$k, g$metric,
                          pl_input_label(list(method = step$method))),
                  if (!is.null(step$target)) paste("· target", pl_sig(step$target)))
        })),
        if (!is.null(a$normalization)) "This fit differs from the saved result.")
    }
    tagList(p("Source verified. ", if (!is.null(n)) "Checking the original log baseline. ",
      if(x$version_match)"Same recorded versions. " else "Software versions differ. ",
      if(identical(r$retained,x$retained))"Membership matches. " else "Retained IDs differ. ",
      if(identical(value$work,x$trace))"Trace matches. " else "Trace differs. ",
      x$gene," · ",x$barcode," · ",value$work), again)
  })
  observeEvent(input$recover,{a <- req(last()); restore(a$run,a$settings,a)})
  observeEvent(input$restore,{
    if (require_return()) return()                       # The baseline button cannot pop a normalization checkpoint.
    restore(ref(),locked_model(),locked())
    if (!is.null(ref())) decision(list(status="Baseline requested",id=ref()$id))
  })
  observeEvent(input$adopt,{
    a <- req(active())
    title <- trimws(pl_or(input$result_name,""))
    if (!nzchar(title)) return(showNotification("Give this result a name.",type="warning"))
    decision(list(status="Adopted",name=title,id=a$id))
  })
  # A signed trial and the original log fit can share a QC run ID. Bind the decision to the fit.
  observeEvent(input$defer,decision(list(status="Decision deferred",id=pl_or(active()$id, run()$id))))
  output$choice <- renderUI({
    d <- decision()
    if(length(d))p(d$status,d$name,d$id,
      if(!d$id %in% c(run()$id,active()$id))" · saved for an earlier run")
  })
  review <- function(keep=NULL) {
    # Keep parent QC decisions fixed while an artifact result is being inspected.
    r <- run(); b <- req(barcode()); req(b %in% r$candidates, is.null(r$settings$artifact), is.null(r$settings$population))
    x <- overrides()
    x <- x[x$barcode!=b,,drop=FALSE]
    if (!is.null(keep)) {
      if (keep && r$metrics$total[match(b,r$metrics$barcode)]==0)
        return(showNotification("Zero totals cannot be normalized.",type="warning"))
      why <- trimws(pl_or(input$why,""))
      if (!nzchar(why)) return(showNotification("Record the reason first.",type="warning"))
      x <- rbind(x,data.frame(barcode=b,keep=keep,reason=why))
    }
    rownames(x) <- NULL
    overrides(x)
    updateTextInput(session,"why",value="")
  }
  observeEvent(input$include,review(TRUE))
  observeEvent(input$exclude,review(FALSE))
  observeEvent(input$automatic,review())
  pl_layers_server(input,output,session,active,gene,barcode,pick)
  # A child can share its parent’s file and still need fresh two-gene calculations.
  pl_two_server(input,output,session,active,gene,barcode,pick,analysis_token,selections)
  pl_pca_server(input,output,session,active,gene,barcode,pick,selections)
  pl_evidence_server(input,output,session,loaded,run,ref,locked,snapshot,active,gene,barcode,pick,pins,ok,calls_ok,stage)
  # A preview already contains a validated fit. Publishing it never reruns the log solver.
  use_fit <- function(a) {
    if (!is.null(busy())) stop("Wait for the PCA job or cancel it before switching.")
    if (identical(a$normalization$method, "wagner") && isTRUE(model()$scale)) {
      pending_scale(FALSE)
      updateCheckboxInput(session, "standard", value = FALSE)
    }
    if (!identical(a$control_key, snapshot()$key)) stop("The active controls changed. Preview again.")
    committed(a)                                         # Publish values, scores and run identity together.
    last(a)                                              # The recovery button must restore this method too.
    failed(NULL)
    decision(list(status = "Normalization adopted", name = a$normalization$name, id = a$id))
  }
  # Restore human decisions and the previous numerical result without populating the log cache.
  resume_fit <- function(a, saved) {
    reset_analysis(saved)                                # Cancel running PCA and restore references, pins and decisions.
    restore(a$run, a$settings, a)                        # Sync the saved controls before showing a fit.
  }
  # Share the decision field already saved and restored with every fit checkpoint.
  list(decision=decision, use_fit=use_fit, resume_fit=resume_fit, active=active,last=last,snapshot=snapshot,stage=stage,locked=locked,busy=busy,pick=pick,
       set_markers=set_markers,
       checkpoint=checkpoint, reset_analysis=reset_analysis, compatible=compatible, model=model,
       # Restore the checkpoint and send its choices back to the browser.
       return_to=function(parent,saved) {
         # Retire the child fit, including any cached results.
         reset_analysis(saved)
         # NULL leaves the parent unfitted until the user explicitly runs PCA again.
         restore(parent,saved$controls,NULL)
       },
       export=function(dir,ids) {
         d <- decision()
         if (!ids) d$name <- NULL
         a <- active()
         # An adopted fit has a new expression and feature key. Export that signature, not its sidebar key.
         s <- if (is.null(a$normalization)) snapshot() else a
         pl_export(dir,run(),a,ref(),s,d,stage(),ids,gene(),barcode(),pins())
       })
}
