# Setup is a separate module. It never reads the active matrix, selections or an uploaded filename.
pl_setup_ui <- function(id) {
  ns <- NS(id)
  catalog <- pl_demo_catalog()
  # Show the source and interpretation limits before a download is requested.
  demo_labels <- lapply(catalog, function(d) tagList(
    strong(d$label), sprintf(" · %.1f MB", d$bytes / 1e6),
    tags$span(class = "setup-hint", d$description, " ",
              tags$a(href = d$source, target = "_blank", rel = "noopener noreferrer", "Source"))))
  div(class = "pl-setup",
    h2("Set up SingleCell Interactive"),
    p("Start with the built-in examples, or choose additional methods and public datasets. You can return here at any time."),
    div(class = "setup-grid",
      div(
        div(class = "pl-card",
          h3("1 · Choose your tools"),
          radioButtons(ns("mode"), NULL, choiceNames = list(
            tagList(strong("Basic"), " · QC, normalization, PCA, neighbors, UMAP and clustering"),
            tagList(strong("Full"), " · Basic plus analysis methods, SingleR and CellTypist"),
            tagList(strong("Custom"), " · Basic plus the methods you select")),
            choiceValues = c("basic", "full", "custom"), selected = "basic"),
          conditionalPanel("input.mode === 'custom'", ns = ns,
            checkboxGroupInput(ns("groups"), NULL,
              choices = c("Analysis methods · edgeR, DESeq2, MAST, Harmony, scran, SCTransform, SoupX, DecontX and scDblFinder" = "analysis",
                "SingleR · Monaco immune cells and Human Primary Cell Atlas" = "singler",
                "CellTypist · broad and fine immune models" = "celltypist"))),
          # Explain why Basic may already be ready when the first Setup screen opens.
          p(class = "setup-hint", if (pl_mac_active()) {
            counts <- getOption("singlecell.startup")
            if (is.null(counts)) "The launcher checked the Basic R packages before opening Setup." else
              sprintf("Before Setup opened, the launcher reused %d local R packages and retrieved %d more for Basic.",
                      counts[["reused"]], counts[["retrieved"]])
          } else "Setup checks dependencies against tested versions and repairs conflicts in private storage on R 4.6.")),
        div(class = "pl-card",
          h3("2 · Add public datasets"),
          p("Optional for every plan. The classroom and two PBMC examples already work offline."),
          checkboxGroupInput(ns("demos"), NULL, choiceNames = unname(demo_labels), choiceValues = names(catalog)),
          p(class = "setup-hint", "Downloads come directly from the publisher over HTTPS. Each archive must match its expected size and SHA-256 checksum."))),
      div(
        div(class = "pl-card setup-review",
          h3("3 · Review and install"),
          uiOutput(ns("plan")),
          div(class = "setup-actions",
            actionButton(ns("start"), "Install selected", class = "btn-primary"),
            actionButton(ns("verify"), "Verify only")),
          p(class = "setup-hint", "Install selected finishes setup or adds tools. Verify only checks your selection without downloading or installing anything."),
          div(role = "status", `aria-live` = "polite", textOutput(ns("status"))),
          uiOutput(ns("details")),
          actionButton(ns("continue"), "Continue to Explore", class = "btn-default")),
        div(class = "pl-card",
          h3("On this computer"),
          uiOutput(ns("inventory")),
          h4("Storage management"),
          p("Review installed items before removing anything. Older, changed and untracked files stay protected."),
          actionButton(ns("storage_scan"), "Review storage"),
          div(role = "status", uiOutput(ns("storage_report"))),
          if (isTRUE(getOption("singlecell.source.storage"))) tagList(
            p(class = "setup-hint", "To uninstall packages in use, export your results, stop the app and choose Session → Restart R in RStudio. Source run.R and choose Manage Storage before opening the app."),
            uiOutput(ns("storage_controls"))
          ) else p(class = "setup-hint", "For RStudio, stop the app, restart R and source run.R → Manage Storage. In the Mac launcher use the Manage Storage menu."),
          tags$details(tags$summary("Storage locations"), uiOutput(ns("paths")))))))
}

# Inspect files locally. A file being present is weaker evidence than a successful computation.
pl_setup_inventory <- function(root) {
  present <- function(pkgs) all(vapply(pkgs, function(p) nzchar(system.file(package = p)), logical(1)))
  available <- c("Core R packages" = present(pl_setup_core()),
    "Analysis methods" = present(c("scran", "scuttle", "glmGamPoi", "sctransform", "SoupX", "decontX", "scDblFinder")),
    "SingleR" = present(c("SingleR", "celldex", "scuttle", "SingleCellExperiment")) &&
      all(file.exists(file.path(pl_cache_dir(), c("MonacoImmuneData.rds", "HumanPrimaryCellAtlasData.rds")))),
    "CellTypist" = nzchar(pl_celltypist_python()) &&
      all(file.exists(file.path(pl_celltypist_model_dir(), c("Immune_All_High.pkl", "Immune_All_Low.pkl")))))
  tags$div(
    lapply(names(available), function(key)
      div(class = "setup-item", key, if (available[[key]]) " · Installed" else " · Missing")),
    p(class = "setup-hint", "Package and file presence only. Use Verify only to test the selected tools."),
    lapply(pl_demo_catalog(), function(d) {
      state <- pl_demo_status(d$id, root)
      div(class = "setup-item", d$label, " · ", if (state$ok) "Verified" else state$reason)
    }))
}

pl_setup_server <- function(id, refreshed, explore) {
  moduleServer(id, function(input, output, session) {
    root <- pl_setup_root()
    # A plan is a preview. The worker receives an immutable copy only on explicit confirmation.
    plan <- reactive({
      refreshed()
      pl_setup_plan(req(input$mode), input$groups, input$demos)
    })
    job <- reactiveVal(NULL)
    status <- reactiveVal("Choose your tools and review the plan.")
    result <- reactiveVal(NULL)
    # A status belongs to the actual tools and datasets tested, even if controls changed during work.
    changed <- reactive(!is.null(result()) && !identical(result()$steps, plan()$steps))
    output$status <- renderText({
      if (changed()) "Selection changed. Review and run the new plan." else status()
    })
    output$inventory <- renderUI({ refreshed(); pl_setup_inventory(root) })
    # Only a direct local session can review or request maintenance.
    storage_local <- function() {
      request <- session$request
      isTRUE(request$REMOTE_ADDR %in% c("127.0.0.1", "::1", "::ffff:127.0.0.1")) &&
        is.null(request$HTTP_X_FORWARDED_FOR) && is.null(request$HTTP_FORWARDED)
    }
    storage_available <- function() storage_local() && pl_storage_root_allowed(root)
    storage_items <- eventReactive(input$storage_scan, {
      req(storage_available(), is.null(job()))
      withProgress(message = "Checking local installation records", pl_storage_inventory(root))
    })
    storage <- reactive({
      req(input$storage_scan)
      if (!storage_available())
        return(p("Storage is protected. Review is available only for a default local Apple silicon R 4.6 installation."))
      if (!is.null(job())) return(p("Wait for Setup to finish, then review storage again."))
      rows <- pl_storage_summary(storage_items())
      tagList(
        if (!length(rows)) p("No recognized items in the private Mac installation."),
        lapply(rows, function(row) div(class = "setup-item",
          strong(row$label), sprintf(" · %.1f MB · %d removable · %d protected",
                                     row$bytes / 1e6, row$removable, row$protected))),
        p(class = "setup-hint", "Sizes include protected items. Shared APFS blocks can reduce the space freed. External R libraries and personal files are excluded. Review again after installing tools."))
    })
    output$storage_report <- renderUI(storage())
    output$storage_controls <- renderUI({
      req(isTRUE(getOption("singlecell.source.storage")), storage_available(), is.null(job()))
      items <- storage_items()
      packages <- items[items$removable & startsWith(items$id,"pkg:"), , drop=FALSE]
      if (!nrow(packages)) return(p("No verified private R packages to uninstall."))
      eligible <- unique(packages$group)
      labels <- c(basic="Basic R packages", extra="Optional R packages")
      tagList(
        if (length(eligible)) tagList(
          checkboxGroupInput(session$ns("storage_groups"), "Manage Storage · select categories",
            choices = setNames(eligible, labels[eligible]), selected = character()),
          actionButton(session$ns("storage_manage"), "Preview Removal")),
        if (any(items$removable & startsWith(items$id, "pkg:"))) tagList(
          actionButton(session$ns("storage_uninstall"), "Uninstall App-Installed R Packages…"),
          p(class = "setup-hint", "The preview includes only removable packages. It excludes the setup record, protected items and original libraries. Opening the app again may reinstall Basic.")))
    })
    preview_storage <- function(uninstall) {
      req(isTRUE(getOption("singlecell.source.storage")), storage_available(), is.null(job()))
      pending_storage(NULL)
      groups <- if (uninstall) c("basic","extra") else input$storage_groups
      if (!is.character(groups) || !length(groups) || !all(groups %in% c("basic","extra")))
        return(showNotification("Select Basic or Optional R packages.", type="warning"))
      items <- storage_items()
      plan <- tryCatch(pl_storage_source_preview(root,groups,items=items),
                       error=identity)
      if (inherits(plan, "error")) {
        showNotification(conditionMessage(plan), type = "error")
        return(invisible(NULL))
      }
      paths <- vapply(plan$ids, function(id) pl_storage_path(root,id), character(1))
      if (pl_source_in_use(paths)) {
        showModal(modalDialog(title="Packages are in use", tags$pre(plan$summary),
          p("Export results and stop the app. In RStudio, choose Session → Restart R, source run.R and choose Manage Storage. No packages have been removed."),
          footer=modalButton("Close")))
        return(invisible(NULL))
      }
      showModal(modalDialog(
        title = if (uninstall) "Preview R package uninstall" else "Preview storage removal",
        tags$pre(plan$summary),
        p("Export results from all tabs first. This stops every tab using this app session. Files stay in place until you confirm in the Mac dialog."),
        footer = tagList(actionButton(session$ns("storage_cancel"),"Cancel"),
          actionButton(session$ns("storage_stop"), "Stop and Confirm on Mac"))))
      pending_storage(plan)
    }
    pending_storage <- reactiveVal(NULL)
    observeEvent(input$storage_groups, pending_storage(NULL), ignoreInit = TRUE, ignoreNULL = FALSE)
    observeEvent(input$storage_scan, pending_storage(NULL))
    observeEvent(input$storage_cancel, {
      pending_storage(NULL)
      removeModal()
    })
    observeEvent(input$storage_manage, preview_storage(FALSE))
    observeEvent(input$storage_uninstall, preview_storage(TRUE))
    observeEvent(input$storage_stop, {
      req(isTRUE(getOption("singlecell.source.storage")), storage_available(), is.null(job()))
      plan <- req(pending_storage())
      pending_storage(NULL)
      stopApp(list(singlecell_storage = TRUE, preview = plan))
    })
    output$paths <- renderUI(tags$dl(
      tags$dt("R packages"), tags$dd(if (pl_mac_active()) pl_mac_library() else file.path(root, "rlib")),
      tags$dt("SingleR references"), tags$dd(pl_cache_dir()),
      tags$dt("CellTypist models"), tags$dd(pl_celltypist_model_dir()),
      tags$dt("Public datasets"), tags$dd(pl_demo_dir(root))))
    output$plan <- renderUI({
      p1 <- if (is.null(job())) plan() else job()$plan
      steps <- c("Core R packages", pl_setup_groups()[p1$groups])
      # ps is installed by callr. An unavailable disk estimate must not look like zero free space.
      free <- tryCatch(ps::ps_disk_usage(if (dir.exists(root)) root else path.expand("~"))$available[1],
                       error = function(e) NA_real_)
      tagList(
        p(strong(paste(steps, collapse = " + "))),
        if ("analysis" %in% p1$groups) p("scran, SCTransform, SoupX, DecontX and scDblFinder"),
        if ("singler" %in% p1$groups) p("Monaco and Human Primary Cell Atlas · about 69 MB of saved references.", if (!pl_mac_active()) " A source build on Apple silicon may need an extra 3.9 MB for OpenSSL."),
        if ("celltypist" %in% p1$groups) p("Two immune models · 3.9 MB plus the Python environment.", if (pl_setup_python_arm64() && !nzchar(pl_celltypist_python())) " Setup downloads about 159 MB for private Python and its packages."),
        p(strong(sprintf("%.1f MB", p1$bytes / 1e6)), " of new dataset downloads. Verified archives are reused."),
        if (length(p1$demos)) p("Selected · ", paste(vapply(pl_demo_catalog()[p1$demos], function(x) x$label, character(1)), collapse = ", ")),
        if ("celltypist" %in% p1$groups && !pl_setup_python_arm64() && !nzchar(pl_celltypist_python()) && !any(nzchar(Sys.which(c("python3","python")))))
          p(class = "caution lesson", "Python was not found. Install Python 3 with venv before adding CellTypist."),
        if (length(p1$groups)) p("Allow several GB for new packages and working space. Allow about 2 GB for installed tools. Package downloads vary by machine."),
        if (length(free) && is.finite(free)) p(sprintf("Available on the setup volume · %.1f GB", free / 1e9)))
    })
    output$details <- renderUI({
      r <- result()
      if (is.null(r) || changed()) return(NULL)
      tagList(
        if (length(r$errors)) div(class = "caution lesson", strong("Review these steps"),
          lapply(names(r$errors), function(key) p(key, " · ", r$errors[[key]]))),
        if (length(r$results)) tags$details(tags$summary("Completed checks"),
          lapply(names(r$results), function(key) p(key, " · ", r$results[[key]]))))
    })
    launch <- function(verify) {
      if (!is.null(job())) return(invisible())
      # This local installer must never act on a remote Shiny visitor's request.
      peer <- session$request$REMOTE_ADDR
      if (!isTRUE(peer %in% c("127.0.0.1", "::1", "::ffff:127.0.0.1")) ||
          nzchar(pl_or(session$request$HTTP_X_FORWARDED_FOR, ""))) {
        status("Run SingleCell Interactive locally through run.R to manage this installation.")
        return(invisible())
      }
      pending_storage(NULL)
      p1 <- plan()
      result(NULL)
      progress <- tempfile("setup-progress-")
      log <- tempfile("setup-log-")
      # Run outside Shiny to keep the interface responsive during downloads and package compilation.
      process <- tryCatch(callr::r_bg(pl_setup_worker,
          args = list(getOption("pencil.project"), p1, verify, progress), libpath = .libPaths(),
          stdout = log, stderr = "2>&1", supervise = TRUE),
        error = identity)
      if (inherits(process, "error")) return(status(conditionMessage(process)))
      status("Working · starting local checks")
      job(list(process = process, file = progress, log = log, plan = p1, verify = verify))
    }
    observeEvent(input$start, launch(FALSE))
    observeEvent(input$verify, launch(TRUE))
    observeEvent(input$continue, explore())
    observe({
      current <- job()
      if (is.null(current)) return()
      if (current$process$is_alive()) {
        invalidateLater(450, session)
        if (file.exists(current$file)) {
          line <- readLines(current$file, n = 1L, warn = FALSE)
          if (length(line)) status(line)
        }
        return()
      }
      # Report failures separately so a later successful step cannot conceal an earlier error.
      r <- tryCatch(current$process$get_result(), error = function(e)
        list(ok = FALSE, errors = c(worker = conditionMessage(e)), results = character()))
      job(NULL)
      r$steps <- current$plan$steps
      result(r)
      pl_setup_environment()
      refreshed(isolate(refreshed()) + 1L)
      status(if (!isTRUE(r$ok)) "Setup needs attention. Review the errors and retry."
             else if (current$verify) "Verification complete."
             else if (length(current$plan$groups)) "Setup complete. Restart SingleCell Interactive before using newly installed methods."
             else "Setup complete. Continue to Explore.")
      unlink(c(current$file, current$log))
    })
  })
}
