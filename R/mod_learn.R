# LEARN tab: the pencil classroom (PDF pages 1-27).
# Every number is calculated live from the classroom matrix and the decisions
# in the sidebar. Nothing is loaded from tests/expected/.

pick_link <- function(input_id, value, label = value) {
  # Store barcode text in escaped HTML attributes, never in executable JS.
  shiny::tags$a(href = "#", class = "member-link",
                `data-input` = input_id, `data-value` = value,
                onclick = "Shiny.setInputValue(this.dataset.input, this.dataset.value, {priority: 'event'}); return false;",
                label)
}

member_links <- function(input_id, ids) {
  if (!length(ids) || identical(ids, "")) return(shiny::span(class = "small-muted", "no bags"))
  shiny::tagList(lapply(ids, function(b) shiny::tagList(pick_link(input_id, b), " ")))
}

learnUI <- function(id, data) {
  ns <- shiny::NS(id)
  sl <- function(inputId, label, value) shiny::sliderInput(ns(inputId), label, min = 1, max = 6, value = value, step = 0.5)
  bcs <- colnames(data$counts)
  genes <- stats::setNames(data$features$feature_id, paste(data$features$feature_id, data$features$name))
  shiny::sidebarLayout(
    shiny::sidebarPanel(width = 3, class = "well",
      shiny::h4("Selection"),
      # Pre-filled so no panel ever renders before a bag and color exist.
      shiny::selectInput(ns("bag"), "Bag (barcode)", choices = bcs, selected = "Bob"),
      shiny::selectInput(ns("gene"), "Color (gene)", choices = genes, selected = "G01"),
      shiny::selectInput(ns("bag2"), "Pin a second bag", choices = bcs, selected = "Joe"),
      shiny::hr(),
      shiny::h4("Decisions"),
      shiny::p(class = "small-muted", "Change one decision and watch which answers change."),
      shiny::checkboxInput(ns("guess"), "p.6 'guess' rule: call a bag a cell only if it has at least", FALSE),
      shiny::numericInput(ns("guess_min"), NULL, value = 4, min = 1, step = 1),
      sl("nm_total", "MADs for ln(1 + total)", 5),
      sl("nm_genes", "MADs for ln(1 + genes)", 5),
      sl("nm_topk", "MADs for top-5 share", 5),
      sl("nm_mt", "MADs for MT log odds (upper)", 3),
      shiny::numericInput(ns("mt_pct"), "MT share cutoff (%)", value = 8, min = 0, max = 100, step = 1),
      shiny::checkboxInput(ns("amy"), "Apply Amy's background illustration (p.17)", FALSE),
      shiny::div(role = "status", class = "small-muted", shiny::textOutput(ns("amy_status"))),
      shiny::radioButtons(ns("target_rule"), "Normalization target",
                          c("Fixed" = "fixed", "Median retained total" = "median"), inline = TRUE),
      shiny::numericInput(ns("target_fixed"), "Fixed target", value = 60, min = 1),
      shiny::actionButton(ns("reset"), "Reset decisions", class = "btn-sm"),
      shiny::hr(),
      shiny::actionButton(ns("lock"), "Lock current run as reference", class = "btn-primary btn-sm"),
      shiny::uiOutput(ns("ref_info"))
    ),
    shiny::mainPanel(width = 9,
      shiny::uiOutput(ns("context")),
      shiny::tabsetPanel(id = ns("pill"), type = "pills",
        shiny::tabPanel("1 Matrix", pl_step_motivation(ns, "class_matrix"), lesson_matrix_ui(ns)),
        shiny::tabPanel("2 Quality control", pl_step_motivation(ns, "class_qc"), lesson_qc_ui(ns)),
        shiny::tabPanel("3 Background & doublets", pl_step_motivation(ns, "class_artifacts"), lesson_bg_ui(ns)),
        shiny::tabPanel("4 Review", pl_step_motivation(ns, "class_review"), lesson_review_ui(ns)),
        shiny::tabPanel("5 Expression", pl_step_motivation(ns, "class_expression"), lesson_expr_ui(ns)),
        shiny::tabPanel("6 Compare & export", pl_step_motivation(ns, "class_export"), lesson_compare_ui(ns))
      )
    )
  )
}

# ---- Lesson layouts ----------------------------------------------------------

lesson_matrix_ui <- function(ns) shiny::tagList(
  shiny::h2("Bob and Joe: where did this number come from?"),
  shiny::uiOutput(ns("intro_pencils")),
  shiny::p("Joe has twice as many red pencils. Why do the two boys end up with ", shiny::strong("exactly the same red value"),
           " on a plot? What would you need to know before concluding that their cells produced the same amount of RNA?"),
  shiny::uiOutput(ns("intro_answer")),

  shiny::h3("What does a pencil represent? (step 1-2)"),
  calc_table(data.frame(
    `In the classroom` = c("Child and pencil case", "Labeled bag", "Color", "One pencil", "Flat, unsharpened end", "No pencil of a color"),
    `In a droplet experiment` = c("A cell and its RNA before capture. Capture is incomplete.",
                                  "A droplet, identified by a barcode. Some bags hold no cell, or material from two cells.",
                                  "The gene a transcript was assigned to. G01 is red, G02 is white.",
                                  "An estimate of one captured RNA molecule, from one molecular tag (UMI) within this gene and barcode.",
                                  "One of three mitochondrial genes. It is a category label, not a quality judgment.",
                                  "Zero molecules counted. The gene may still exist; some RNA may have gone uncaptured."),
    check.names = FALSE), text = TRUE),
  shiny::h4("How five reads become two counts"),
  shiny::p("Type the molecular tags (UMIs) of the reads for one gene in one bag. Each distinct tag counts as one molecule."),
  shiny::textInput(ns("umi_reads"), NULL, value = "R1 R1 R1 R2 R2", width = "100%"),
  shiny::uiOutput(ns("umi_result")),
  lesson_box("Where the program begins",
             shiny::p("A UMI matrix already summarizes the reads. The app never deduplicates matrix values a second time; the reads above are a teaching example a matrix alone cannot reconstruct.")),

  shiny::h3("The entire classroom, one matrix (step 3)"),
  shiny::p("Read down a column for one bag or across a row for one color. Click any square to select that bag and color."),
  DT::DTOutput(ns("matrix")),
  shiny::uiOutput(ns("matrix_summary")),
  shiny::uiOutput(ns("matrix_selected")),

  shiny::h3("Which bags belong in the comparison? (step 4)"),
  shiny::uiOutput(ns("candidates"))
)

lesson_qc_ui <- function(ns) shiny::tagList(
  shiny::h3("What can we tell from one bag? (step 5)"),
  shiny::p("Quality control starts with totals (T), detected colors (G) and mitochondrial counts (M), all on the ", shiny::strong("original"), " counts."),
  shiny::uiOutput(ns("qc_pencils")),
  shiny::uiOutput(ns("qc_table")),
  lesson_box("Why do this before normalization?",
             shiny::p("Scaling every bag to the same total would erase the depth differences we want to inspect.")),

  shiny::h3("Why use a logarithm during QC? (step 6)"),
  shiny::uiOutput(ns("log_formula")),
  shiny::fluidRow(
    shiny::column(6, shiny::plotOutput(ns("h_total"), height = 260, click = ns("h_total_click")), shiny::uiOutput(ns("h_total_info"))),
    shiny::column(6, shiny::plotOutput(ns("h_logtotal"), height = 260, click = ns("h_logtotal_click")), shiny::uiOutput(ns("h_logtotal_info")))
  ),
  shiny::p(class = "small-muted", "Click a bar to list the bags inside it. Bars are left-closed: [8, 12) holds 8 but not 12."),

  shiny::h3("Where did the MAD come from? (step 7)"),
  shiny::uiOutput(ns("mad_steps")),
  shiny::plotOutput(ns("mad_strip"), height = 150),

  shiny::h3("What happened to Nora? (step 8-9)"),
  shiny::uiOutput(ns("nora_story")),
  shiny::fluidRow(
    shiny::column(6, shiny::plotOutput(ns("h_mtpct"), height = 260, click = ns("h_mtpct_click")), shiny::uiOutput(ns("h_mtpct_info"))),
    shiny::column(6, shiny::plotOutput(ns("h_mtlogit"), height = 260, click = ns("h_mtlogit_click")), shiny::uiOutput(ns("h_mtlogit_info")))
  ),
  shiny::uiOutput(ns("mt_table")),

  shiny::h3("How much do five colors explain? (step 10)"),
  shiny::fluidRow(
    shiny::column(6, shiny::plotOutput(ns("h_genes"), height = 260, click = ns("h_genes_click")), shiny::uiOutput(ns("h_genes_info"))),
    shiny::column(6, shiny::plotOutput(ns("h_topk"), height = 260, click = ns("h_topk_click")), shiny::uiOutput(ns("h_topk_info")))
  ),
  shiny::uiOutput(ns("limits_table")),
  shiny::uiOutput(ns("topk_table")),

  shiny::h3("Every check for the selected bag (QC review)"),
  shiny::uiOutput(ns("qc_selected")),
  shiny::uiOutput(ns("qc_summary"))
)

lesson_bg_ui <- function(ns) shiny::tagList(
  shiny::uiOutput(ns("amy_current")),
  shiny::h3("How do we sample loose RNA? (step 11A)"),
  shiny::p("Droplets collect some of the surrounding fluid whether or not they caught a cell. In a separate practice run, low-count droplets are assumed to hold mostly background."),
  shiny::sliderInput(ns("soup_range"), "Droplets used for the background: total strictly between", min = 0, max = 200, value = c(0, 100), step = 1),
  shiny::uiOutput(ns("soup_practice")),

  shiny::h3("How much came from the floor? (step 11B-C)"),
  shiny::uiOutput(ns("soup_classroom")),
  shiny::sliderInput(ns("owned_orange"), "Assume Class A genuinely owned this many orange pencils", min = 0, max = 10, value = 0, step = 1),
  shiny::uiOutput(ns("contamination")),

  shiny::h3("How many of Amy's pencils are hers? (step 11D)"),
  shiny::uiOutput(ns("amy_story")),

  shiny::h3("Build a doublet one color at a time (step 12-13)"),
  shiny::fluidRow(
    shiny::column(4, shiny::selectInput(ns("dbl_a"), "First bag", choices = NULL)),
    shiny::column(4, shiny::selectInput(ns("dbl_b"), "Second bag", choices = NULL)),
    shiny::column(4, shiny::br(), shiny::actionButton(ns("dbl_add"), "Add as a new simulated bag", class = "btn-sm"),
                  shiny::actionButton(ns("dbl_clear"), "Remove simulated bags", class = "btn-sm"))
  ),
  shiny::uiOutput(ns("doublet"))
)

lesson_review_ui <- function(ns) shiny::tagList(
  shiny::h3("Which records actually left? (step 14)"),
  shiny::p("A flag asks for review. A decision changes membership. A correction changes a number inside a retained bag."),
  shiny::uiOutput(ns("review_steps")),
  shiny::fluidRow(
    shiny::column(6, shiny::plotOutput(ns("h_before"), height = 240)),
    shiny::column(6, shiny::plotOutput(ns("h_after"), height = 240))
  ),
  shiny::h4("Review table"),
  DT::DTOutput(ns("review_table")),
  shiny::h4("Record a reasoned override"),
  shiny::fluidRow(
    shiny::column(3, shiny::selectInput(ns("ov_bag"), "Bag", choices = NULL)),
    shiny::column(3, shiny::radioButtons(ns("ov_keep"), "Decision", c("Keep" = "TRUE", "Exclude" = "FALSE"), inline = TRUE)),
    shiny::column(4, shiny::textInput(ns("ov_reason"), "Reason (required)")),
    shiny::column(2, shiny::br(), shiny::actionButton(ns("ov_apply"), "Apply", class = "btn-sm"))
  ),
  shiny::uiOutput(ns("ov_list")),
  shiny::actionButton(ns("ov_clear"), "Clear overrides", class = "btn-sm")
)

lesson_expr_ui <- function(ns) shiny::tagList(
  shiny::h3("Why Bob and Joe tie (step 15A)"),
  shiny::uiOutput(ns("norm_formula")),
  shiny::uiOutput(ns("norm_table")),
  shiny::fluidRow(
    shiny::column(6, shiny::plotOutput(ns("h_input_totals"), height = 240)),
    shiny::column(6, shiny::plotOutput(ns("h_scaled_totals"), height = 240))
  ),
  lesson_box("What scaling can and cannot tell you",
             shiny::p("A larger total can reflect more efficient capture or a cell that genuinely held more RNA. Rescaling makes relative comparisons possible; it cannot tell which explanation was true. Scaled values are no longer observed molecule counts.")),

  shiny::h3("Why this target? (step 15B)"),
  shiny::uiOutput(ns("target_story")),

  shiny::h3("Why take a second logarithm? (step 16A)"),
  shiny::uiOutput(ns("log1p_story")),

  shiny::h3("Follow one color through all four views (step 16B)"),
  shiny::p("Each panel counts the same retained bags. Read the horizontal units carefully. Click a bar to list its bags; click a bag name to select it."),
  shiny::fluidRow(
    shiny::column(6, shiny::plotOutput(ns("p_a"), height = 230, click = ns("p_a_click"))),
    shiny::column(6, shiny::plotOutput(ns("p_b"), height = 230, click = ns("p_b_click")))
  ),
  shiny::fluidRow(
    shiny::column(6, shiny::plotOutput(ns("p_c"), height = 230, click = ns("p_c_click"))),
    shiny::column(6, shiny::plotOutput(ns("p_d"), height = 230, click = ns("p_d_click")))
  ),
  shiny::uiOutput(ns("panel_info")),
  shiny::uiOutput(ns("four_tables")),

  shiny::h3("Can you trace a plotted point backward? (step 18)"),
  shiny::uiOutput(ns("trace_table")),
  shiny::uiOutput(ns("backtrace")),

  shiny::h3("A screen that explains itself"),
  shiny::uiOutput(ns("explains_itself")),

  shiny::h3("Could scaling imitate a biological change? (step 17)"),
  shiny::uiOutput(ns("nora_scaling"))
)

lesson_compare_ui <- function(ns) shiny::tagList(
  shiny::h3("Compare two named runs"),
  shiny::p("Lock a reference run in the sidebar, then change a decision. Membership is compared first; values are compared only on the shared bags."),
  shiny::uiOutput(ns("compare")),
  shiny::h3("Export"),
  shiny::p("Download the decisions, QC limits, the selected color's trace, the parameters and a readable methods summary, so a labmate can reconstruct the result."),
  shiny::downloadButton(ns("export"), "Download this run (.zip)")
)

# ---- Server --------------------------------------------------------------------

learnServer <- function(id, base_data) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    data <- shiny::reactiveVal(base_data)
    overrides <- shiny::reactiveVal(default_settings()$overrides)
    ref <- shiny::reactiveVal(NULL)

    shiny::observe({
      bcs <- colnames(data()$counts)
      keep_sel <- function(x, d) if (!is.null(x) && x %in% bcs) x else d
      shiny::updateSelectInput(session, "bag", choices = bcs, selected = keep_sel(shiny::isolate(input$bag), "Bob"))
      shiny::updateSelectInput(session, "bag2", choices = bcs, selected = keep_sel(shiny::isolate(input$bag2), "Joe"))
      real <- setdiff(bcs, c("Empty", grep("^SIM", bcs, value = TRUE)))
      shiny::updateSelectInput(session, "dbl_a", choices = real, selected = keep_sel(shiny::isolate(input$dbl_a), "Bob"))
      shiny::updateSelectInput(session, "dbl_b", choices = real, selected = keep_sel(shiny::isolate(input$dbl_b), "Mia"))
    })

    shiny::observeEvent(input$pick_bag, shiny::updateSelectInput(session, "bag", selected = input$pick_bag))
    shiny::observeEvent(input$reset, {
      for (k in c("nm_total", "nm_genes", "nm_topk")) shiny::updateSliderInput(session, k, value = 5)
      shiny::updateSliderInput(session, "nm_mt", value = 3)
      shiny::updateNumericInput(session, "mt_pct", value = 8)
      shiny::updateCheckboxInput(session, "amy", value = FALSE)
      shiny::updateCheckboxInput(session, "guess", value = FALSE)
      shiny::updateNumericInput(session, "guess_min", value = 4)
      shiny::updateRadioButtons(session, "target_rule", selected = "fixed")
      shiny::updateNumericInput(session, "target_fixed", value = 60)
      overrides(default_settings()$overrides)
    })

    settings <- shiny::reactive({
      shiny::req(input$nm_total, input$target_rule)
      minimum <- if (isTRUE(input$guess)) input$guess_min else 0
      if (isTRUE(input$guess)) shiny::validate(shiny::need(
        length(minimum) == 1L && is.finite(minimum) && minimum >= 1 && minimum == floor(minimum),
        "Choose a whole number of at least one for the count cutoff."))
      fixed <- input$target_fixed
      if (length(fixed) != 1L || !is.finite(fixed) || fixed < 1) {
        shiny::validate(shiny::need(input$target_rule != "fixed", "Choose a fixed normalization target of at least one."))
        fixed <- 60
      }
      if (minimum > 0) {
        d <- data()
        ids <- candidate_ids(d$counts, d$labels)
        shiny::validate(shiny::need(any(Matrix::colSums(d$counts)[ids] >= minimum),
          "No bags reach this minimum. Lower the count cutoff or turn off the guess rule."))
      }
      list(top_k = 5,
           nmads = c(total = input$nm_total, genes = input$nm_genes, topk = input$nm_topk, mt = input$nm_mt),
           mt_pct_min = if (is.na(input$mt_pct)) 8 else input$mt_pct,
           overrides = overrides(),
           amy_example = isTRUE(input$amy),
           target_rule = input$target_rule,
           target_fixed = fixed,
           min_candidate_total = minimum)
    })
    run <- shiny::reactive(run_pipeline(data(), settings()))
    # Keep QC and review accessible when no bag remains for normalization.
    expression_run <- shiny::reactive({
      r <- run()
      shiny::validate(shiny::need(length(r$retained) > 0L,
        "No bags remain for expression analysis. Review exclusions or reset the decisions."))
      r
    })
    run_obs <- shiny::reactive({
      expression_run()
      run_pipeline(data(), utils::modifyList(settings(), list(amy_example = FALSE)))
    })
    run_amy <- shiny::reactive({
      expression_run()
      run_pipeline(data(), utils::modifyList(settings(), list(amy_example = TRUE)))
    })
    # Fall back to a valid default rather than req(): a silent req() raised while
    # S4 `[` evaluates its arguments is re-thrown as a real error.
    bag <- shiny::reactive({ b <- input$bag; if (is.null(b) || !b %in% colnames(data()$counts)) "Bob" else b })
    gene <- shiny::reactive({ g <- input$gene; if (is.null(g) || !g %in% rownames(data()$counts)) "G01" else g })
    fname <- function(fid) data()$features$name[match(fid, data()$features$feature_id)]
    col_of <- function(bc) { v <- data()$counts[, bc]; stats::setNames(as.numeric(v), rownames(data()$counts)) }

    shiny::observeEvent(input$lock, ref(expression_run()))
    output$ref_info <- shiny::renderUI({
      r <- ref()
      if (is.null(r)) return(shiny::p(class = "small-muted", "No reference locked."))
      shiny::p(class = "small-muted", sprintf("Reference: %s (%d retained, target %s)", r$id, length(r$retained), fmt(r$target)))
    })

    output$context <- shiny::renderUI({
      r <- run()
      shiny::div(class = "context-bar",
                 shiny::div(class = "crumb", "SINGLECELL INTERACTIVE", shiny::span("/"), bag(), shiny::span("/"),
                            sprintf("%s %s", gene(), fname(gene()))),
                 shiny::div(class = "runinfo",
                            if (!length(r$retained)) "0 retained | Review exclusions or reset decisions"
                            else sprintf("%d retained | scale to %s | %s%s", length(r$retained),
                                         fmt(r$target), r$id, if (r$settings$amy_applied) " | Amy example on" else "")))
    })

    # ---- 1 Matrix ----
    output$intro_pencils <- shiny::renderUI({
      f <- data()$features
      shiny::tagList(
        pencil_row("Bob", col_of("Bob"), f, gene(), sprintf("%s %s out of %s", fmt(col_of("Bob")[gene()]), tolower(fname(gene())), fmt(sum(col_of("Bob"))))),
        pencil_row("Joe", col_of("Joe"), f, gene(), sprintf("%s %s out of %s", fmt(col_of("Joe")[gene()]), tolower(fname(gene())), fmt(sum(col_of("Joe"))))))
    })
    output$intro_answer <- shiny::renderUI({
      r <- expression_run()
      tr <- trace_gene(r$branch, gene(), r$target)
      row <- function(b) tr[tr$barcode == b, ]
      if (!all(c("Bob", "Joe") %in% tr$barcode)) return(shiny::p(class = "small-muted", "Bob or Joe is not retained under the current decisions."))
      b <- row("Bob"); j <- row("Joe")
      shiny::tags$details(shiny::tags$summary(shiny::strong("Show the answer for the selected color")),
        formula_box(sprintf("Bob: %s / %s x %s = %s   ->   ln(1 + %s) = %s", fmt(b$input), fmt(b$total), fmt(r$target), fmt(b$scaled), fmt(b$scaled), fmt(b$logged, 6))),
        formula_box(sprintf("Joe: %s / %s x %s = %s   ->   ln(1 + %s) = %s", fmt(j$input), fmt(j$total), fmt(r$target), fmt(j$scaled), fmt(j$scaled), fmt(j$logged, 6))),
        shiny::p("Normalization divides by each bag's own total. Joe's bag holds twice as many pencils of every color, so each color is the same ", shiny::em("share"),
                 " of his bag as of Bob's. Equal shares are compatible with different capture efficiency or different amounts of RNA in the original cells: the tie answers a question about proportions, not absolute production."))
    })

    output$umi_result <- shiny::renderUI({
      tags <- strsplit(trimws(input$umi_reads), "\\s+")[[1]]
      tags <- tags[nzchar(tags)]
      u <- unique(tags)
      formula_box(sprintf("%d reads, %d distinct tags (%s) -> %d counts", length(tags), length(u), paste(u, collapse = ", "), length(u)))
    })

    output$matrix <- DT::renderDT({
      d <- data(); f <- d$features
      m <- as.matrix(d$counts)
      sw <- sprintf("<span style='display:inline-block;width:12px;height:12px;border:1px solid #888;background:%s;margin-right:6px'></span><b>%s</b> %s",
                    f$hex, f$feature_id, f$name)
      df <- data.frame(Gene = sw, m, check.names = FALSE, stringsAsFactors = FALSE)
      df <- rbind(df, data.frame(Gene = "<b>Total</b>", t(colSums(m)), check.names = FALSE))
      DT::formatStyle(
        DT::datatable(df, escape = FALSE, rownames = FALSE, selection = list(mode = "single", target = "cell"),
                      options = list(dom = "t", pageLength = 100, ordering = FALSE, scrollX = TRUE),
                      class = "compact cell-border"),
        columns = colnames(m), color = DT::styleEqual(0, "#b8c2cc"), textAlign = "center")
    })
    shiny::observeEvent(input$matrix_cells_selected, {
      s <- input$matrix_cells_selected
      if (!length(s) || s[1, 2] < 1) return()
      bcs <- colnames(data()$counts)
      if (s[1, 1] <= nrow(data()$counts)) shiny::updateSelectInput(session, "gene", selected = rownames(data()$counts)[s[1, 1]])
      shiny::updateSelectInput(session, "bag", selected = bcs[s[1, 2]])
    })
    output$matrix_summary <- shiny::renderUI({
      m <- data()$counts
      lesson_box(sprintf("%s counts, %s nonzero entries, %d bags", fmt(sum(m)), fmt(Matrix::nnzero(m)), ncol(m)),
        shiny::p(sprintf("With %d rows and %d columns there are %d squares, so %d - %d = %d contain zero. A sparse file stores only the %d occupied squares, as (row, column, count) coordinates.",
                         nrow(m), ncol(m), length(m), length(m), Matrix::nnzero(m), length(m) - Matrix::nnzero(m), Matrix::nnzero(m))))
    })
    output$matrix_selected <- shiny::renderUI({
      d <- data(); v <- col_of(bag()); g <- gene()
      nz <- v[v > 0]
      coord <- sprintf("(%d, %d, %s)", match(g, rownames(d$counts)), match(bag(), colnames(d$counts)), fmt(v[g]))
      shiny::tagList(
        pencil_row(bag(), v, d$features, g, sprintf("%s total / %d colors", fmt(sum(v)), length(nz))),
        shiny::p(sprintf("Selected entry: %s %s in %s = %s ", g, fname(g), bag(), fmt(v[g])), prov("observed"),
                 sprintf(". Sparse coordinate %s%s.", coord, if (v[g] == 0) " - not stored, because it is zero" else ""),
                 sprintf(" Nonzero counts grouped: %s.", paste(sprintf("%s x %s", fmt(nz), names(nz)), collapse = ", "))))
    })

    output$candidates <- shiny::renderUI({
      d <- data(); r <- run(); f <- d$features
      tot <- Matrix::colSums(d$counts)
      lab_empty <- d$labels$barcode[d$labels$known_empty]
      guessed <- isTRUE(input$guess)
      shiny::tagList(
        pencil_row("Empty", col_of("Empty"), f, NULL, sprintf("%s loose", fmt(tot["Empty"]))),
        pencil_row("Nora", col_of("Nora"), f, NULL, sprintf("%s captured counts", fmt(tot["Nora"]))),
        pencil_row("Bob", col_of("Bob"), f, NULL, sprintf("%s captured counts", fmt(tot["Bob"]))),
        shiny::p("The barcode tells us which bag caught the pencil. It cannot identify the child who owned it. We know the Empty bag held no child only because we wrote the story."),
        formula_box(sprintf("Before the optional cutoff, %d bags - %d known empty = %d possible candidates with %s - %s = %s counts.",
                            ncol(d$counts), length(lab_empty), length(setdiff(colnames(d$counts), lab_empty)),
                            fmt(sum(tot)), fmt(sum(tot[lab_empty])), fmt(sum(tot) - sum(tot[lab_empty])))),
        if (guessed) lesson_box("The 'guess' rule is ON", caution = TRUE,
          shiny::p(sprintf("Requiring at least %s counts sends %d bags and %s counts to QC. The rule drops %s. These bags stay out of every QC plot until you change the rule. This cutoff illustrates a decision you can test here.",
                           fmt(input$guess_min), length(r$candidates), fmt(sum(tot[r$candidates])),
                           paste(setdiff(setdiff(colnames(d$counts), lab_empty), r$candidates), collapse = ", ") %|% "no bags")))
        else lesson_box("What would happen if we guessed?", caution = TRUE,
          shiny::p("Tick the 'guess' rule in the sidebar to call only bags with at least four counts cells, and watch Nora disappear from every QC plot.")),
        shiny::p(class = "small-muted", "In real data, candidates come from the barcodes called as cells upstream (the 'filtered' matrix). Treating every excluded barcode as pure background would add another assumption.")
      )
    })

    # ---- 2 QC ----
    qc_hist <- function(col, width, from, to, title, xlab, lim_metric = NULL, cutoff = NULL, fill = "#2f6f9f") {
      r <- run(); m <- r$metrics
      vals <- stats::setNames(m[[col]], m$barcode)
      vals <- vals[!is.na(vals)]
      lim <- if (!is.null(lim_metric)) r$limits[r$limits$metric == lim_metric, ] else NULL
      extra <- if (!is.null(lim)) c(lim$lower, lim$upper) else numeric(0)
      br <- make_breaks(c(vals, extra[is.finite(extra)]), width, from, to)
      bins <- hist_bins(vals, br)
      vl <- if (!is.null(lim)) limit_lines(lim) else NULL
      if (!is.null(cutoff)) vl <- rbind(vl, data.frame(x = cutoff, type = "cutoff"))
      list(bins = bins, plot = plot_bins(bins, title, xlab, highlight = bag(), vlines = vl, fill = fill) +
             ggplot2::labs(subtitle = sprintf("n = %d candidate bags", sum(bins$count))))
    }
    hists <- list(
      h_total = function() qc_hist("total", 4, 0, 40, "A  Original totals", "counts per candidate"),
      h_logtotal = function() qc_hist("log1p_total", 0.4, 0, 4, "B  Same bags, log scale", "ln(1 + total)", "total", fill = "#0f6e64"),
      h_mtpct = function() qc_hist("mt_pct", 8, 0, 80, "A  Original MT fraction", "MT counts / total (%)", cutoff = settings()$mt_pct_min),
      h_mtlogit = function() qc_hist("mt_logodds", 0.25, -3, 1, "B  Smoothed log odds", "ln[(M + 1) / (N + 1)]", "mt", fill = "#0f6e64"),
      h_genes = function() qc_hist("log1p_genes", 0.4, 0, 4, "A  Detected genes", "ln(1 + detected genes)", "genes"),
      h_topk = function() qc_hist("topk_pct", 20, -60, 180, "B  Concentration of counts", "share in top five (%)", "topk", fill = "#0f6e64")
    )
    for (nm in names(hists)) local({
      key <- nm; fn <- hists[[nm]]
      h <- shiny::reactive(fn())
      output[[key]] <- shiny::renderPlot(h()$plot)
      clicked <- shiny::reactiveVal(NULL)
      shiny::observeEvent(input[[paste0(key, "_click")]], clicked(input[[paste0(key, "_click")]]$x))
      output[[paste0(key, "_info")]] <- shiny::renderUI({
        b <- bin_at(h()$bins, clicked())
        shiny::tagList(
          if (!is.null(b)) shiny::p(sprintf("Bar [%s, %s%s holds %d: ", fmt(b$lower), fmt(b$upper), if (b$upper == max(h()$bins$upper)) "]" else ")", b$count),
                                    member_links(ns("pick_bag"), strsplit(b$members, ",")[[1]])),
          bins_table(h()$bins))
      })
    })

    output$qc_pencils <- shiny::renderUI({
      f <- data()$features
      second <- if (isTRUE(input$bag2 %in% colnames(data()$counts))) input$bag2 else "Joe"
      shiny::tagList(
        pencil_row(bag(), col_of(bag()), f, NULL, sprintf("%s total / %d genes", fmt(sum(col_of(bag()))), sum(col_of(bag()) > 0))),
        pencil_row(second, col_of(second), f, NULL, sprintf("%s total / %d genes", fmt(sum(col_of(second))), sum(col_of(second) > 0))))
    })
    output$qc_table <- shiny::renderUI({
      m <- run()$metrics
      df <- data.frame(Bag = m$barcode, `Total T` = fmt(m$total), `Genes G` = fmt(m$genes), `MT count M` = fmt(m$mt),
                       `MT share` = paste0(fmt(m$mt_pct, 1), "%"), `Top 5 sum` = fmt(m$topk_sum),
                       `Top 5 share` = paste0(fmt(m$topk_pct, 1), "%"), check.names = FALSE)
      calc_table(df, highlight = which(m$barcode %in% c(bag(), input$bag2)))
    })
    output$log_formula <- shiny::renderUI({
      t <- sum(col_of(bag()))
      shiny::tagList(
        shiny::p("Adding three to three doubles a total; adding three to twelve increases it by a quarter. A log scale emphasizes proportional changes. It is a modeling choice that can change which bags cross a boundary. ",
                 shiny::code("log1p(x)"), " computes ln(1 + x), so a total of zero maps to 0."),
        formula_box(sprintf("%s's total %s    QC value ln(1 + %s) = %s", bag(), fmt(t), fmt(t), fmt(log1p(t), 6))))
    })

    output$mad_steps <- shiny::renderUI({
      r <- run(); m <- r$metrics[r$metrics$scorable, ]
      lim <- r$limits[r$limits$metric == "total", ]
      m <- m[order(m$total), ]
      d <- abs(m$log1p_total - lim$median)
      rk <- rank(d, ties.method = "first")
      mid <- unique(c(floor((nrow(m) + 1) / 2), ceiling((nrow(m) + 1) / 2)))
      explanation <- if (length(mid) == 1L) {
        sprintf("The middle bag is %s. Its log total is ln(1 + %s) = %s.",
                m$barcode[mid], fmt(m$total[mid]), fmt(lim$median, 6))
      } else {
        sprintf("Average the two middle log totals. [ln(1 + %s) + ln(1 + %s)] / 2 = %s.",
                fmt(m$total[mid[1]]), fmt(m$total[mid[2]]), fmt(lim$median, 6))
      }
      df <- data.frame(Bag = m$barcode, Total = fmt(m$total), `ln(1 + total)` = fmt(m$log1p_total, 6),
                       `Distance to median` = fmt(d, 6), `Distance rank` = rk, check.names = FALSE)
      shiny::tagList(
        shiny::p(sprintf("Sort the %d candidates by total. %s Take each log total's absolute distance from the median. Sort those distances. %s",
                         nrow(m), explanation, if (length(mid) == 1L) "The middle distance is the MAD."
                         else "The MAD is the average of the two middle distances.")),
        calc_table(df, highlight = which(m$barcode == bag()), mark = which(rk %in% mid)),
        formula_box(sprintf("MAD = %s     limits = %s +/- %s x %s = %s to %s", fmt(lim$mad, 6), fmt(lim$median, 6), fmt(lim$nmads), fmt(lim$mad, 6),
                            fmt(lim$lower, 6), fmt(lim$upper, 6))),
        shiny::p(sprintf("Back in counts: exp(bound) - 1 gives %s to %s. A value equal to either bound passes. This is the unscaled MAD, R's ", fmt(expm1(lim$lower), 3), fmt(expm1(lim$upper), 3)),
                 shiny::code("mad(x, constant = 1)"), sprintf(". R's default constant 1.4826 would widen the limits to %s +/- %s.", fmt(lim$median, 4), fmt(1.4826 * lim$nmads * lim$mad, 4)),
                 " Bioconductor's scuttle::isOutlier uses that default constant and log2, so its limits differ from the handbook's."),
        if (isTRUE(lim$zero_mad)) lesson_box("Zero MAD", caution = TRUE, shiny::p("Half or more of the bags share the median value, so the MAD is zero. Any departure would be infinitely many MADs away; the app asks for review instead of excluding.")))
    })
    output$mad_strip <- shiny::renderPlot({
      r <- run(); m <- r$metrics[r$metrics$scorable, ]
      lim <- r$limits[r$limits$metric == "total", ]
      vl <- limit_lines(lim)
      ggplot2::ggplot(m, ggplot2::aes(x = log1p_total, y = 0)) +
        ggplot2::geom_vline(data = vl, ggplot2::aes(xintercept = x, linetype = type, colour = type), linewidth = 0.9) +
        ggplot2::geom_point(ggplot2::aes(fill = barcode == bag()), shape = 21, size = 4, colour = "#172b40") +
        ggplot2::geom_text(ggplot2::aes(label = barcode), vjust = -1.2, size = 3.5) +
        ggplot2::scale_fill_manual(values = c(`FALSE` = "#0f6e64", `TRUE` = "#f0a500"), guide = "none") +
        ggplot2::scale_linetype_manual(values = c(median = "solid", limit = "dashed"), name = NULL) +
        ggplot2::scale_colour_manual(values = c(median = "#172b40", limit = "#b23a2a"), name = NULL) +
        ggplot2::scale_y_continuous(limits = c(-0.5, 1)) +
        ggplot2::labs(x = "ln(1 + total)  (each dot is one bag)", y = NULL) +
        ggplot2::theme_minimal(base_size = 13) +
        ggplot2::theme(axis.text.y = ggplot2::element_blank(), panel.grid = ggplot2::element_blank(), legend.position = "right")
    })

    output$nora_story <- shiny::renderUI({
      f <- data()$features
      joe <- col_of("Joe")
      shiny::tagList(
        shiny::p("Give Nora a hypothetical starting bag identical to Joe's. Remove all four red pencils and five of six white ones. The two unsharpened pencils stay."),
        pencil_row("Before", joe, f, NULL, sprintf("%s / %s = %s%%", fmt(joe["MT01"]), fmt(sum(joe)), fmt(100 * joe["MT01"] / sum(joe), 1)),
                   removed = c(G01 = 4, G02 = 5)),
        pencil_row("Nora", col_of("Nora"), f, NULL, sprintf("%s / %s = %s%%", fmt(col_of("Nora")["MT01"]), fmt(sum(col_of("Nora"))), fmt(100 * col_of("Nora")["MT01"] / sum(col_of("Nora")), 1))),
        shiny::p("Losing other RNA raises the mitochondrial share. Some healthy cells naturally have a high share too, so a flag asks for a closer look. Only the second bag appears in the matrix; the 'before' bag is part of the story, not an observation."),
        formula_box("smoothed share p = (M + 1) / (T + 2);   logit(p) = ln[p / (1 - p)] = ln[(M + 1) / (N + 1)]"),
        shiny::p("One temporary count on each side keeps the ratio and the log defined when M or N is zero. Equal amounts give ln(1) = 0; odds of 2:1 and 1:2 give +0.693 and -0.693."))
    })
    output$mt_table <- shiny::renderUI({
      r <- run(); m <- r$metrics[r$metrics$scorable, ]
      lim <- r$limits[r$limits$metric == "mt", ]
      fl <- r$flags[match(m$barcode, r$flags$barcode), ]
      df <- data.frame(Bag = m$barcode, M = fmt(m$mt), `N = T - M` = fmt(m$other), `Raw MT` = paste0(fmt(m$mt_pct, 2), "%"),
                       `Smoothed odds` = sprintf("%s / %s", fmt(m$mt + 1), fmt(m$other + 1)), `ln(odds)` = fmt(m$mt_logodds, 4),
                       Distance = fmt(abs(m$mt_logodds - lim$median), 4),
                       `Above limit?` = ifelse(fl$flag_mt_relative, "yes", "no"), `Above cutoff?` = ifelse(fl$flag_mt_pct, "yes", "no"),
                       `MT flag` = ifelse(fl$flag_mt, "FLAG", ""), check.names = FALSE)
      shiny::tagList(
        calc_table(df, highlight = which(m$barcode == bag()), mark = which(fl$flag_mt)),
        formula_box(sprintf("Upper limit = %s + %s x %s = %s", fmt(lim$median, 6), fmt(lim$nmads), fmt(lim$mad, 6), fmt(lim$upper, 4))),
        shiny::p(sprintf("A bag is flagged only if it is above this relative limit AND its raw MT share is above %s%%. Flagged now: %s.",
                         fmt(settings()$mt_pct_min), paste(fl$barcode[fl$flag_mt], collapse = ", ") %|% "none"),
                 if (isTRUE(lim$zero_mad)) " This reference has zero MAD. Departures from the median need review and produce no automatic MT flags."
                 else " With the original nine candidates, try 2 MADs. Bob exceeds the relative limit while Joe, with the same raw percentage, still passes. The temporary counts have a larger effect in Bob's smaller bag.",
                 " The classroom's 8% cutoff is an example. Its suitability depends on the sample."))
    })
    output$limits_table <- shiny::renderUI({
      l <- run()$limits
      df <- data.frame(`Reference metric` = QC_METRICS$label[match(l$metric, QC_METRICS$metric)], Median = fmt(l$median),
                       MAD = fmt(l$mad), MADs = fmt(l$nmads), Lower = ifelse(is.na(l$lower), "unused", fmt(l$lower)),
                       Upper = fmt(l$upper), check.names = FALSE)
      top <- l[l$metric == "topk", ]
      shiny::tagList(calc_table(df),
        shiny::p(class = "small-muted",
          if (isTRUE(top$zero_mad)) "The top-five share has zero MAD. The app requests review for shares different from the median."
          else if (top$lower <= 0 && top$upper >= 100) "The top-five limits span every possible share from 0% through 100%, so this rule cannot flag a bag here."
          else "Compare each bag's top-five share with the lower and upper limits above. A value exactly on a limit passes."))
    })
    output$topk_table <- shiny::renderUI({
      r <- run(); m <- r$metrics[r$metrics$scorable, ]
      lg <- r$limits[r$limits$metric == "genes", ]; lt <- r$limits[r$limits$metric == "topk", ]
      five <- vapply(m$barcode, function(b) { v <- sort(col_of(b), decreasing = TRUE)[1:5]; paste(fmt(v), collapse = " + ") }, character(1))
      df <- data.frame(Bag = m$barcode, `ln(1 + G)` = fmt(m$log1p_genes), Distance = fmt(abs(m$log1p_genes - lg$median)),
                       `Five largest counts` = five, Share = paste0(fmt(m$topk_pct, 2), "%"),
                       `Distance (pp)` = fmt(abs(m$topk_pct - lt$median)), check.names = FALSE)
      shiny::tagList(calc_table(df, highlight = which(m$barcode == bag())),
        lesson_box("Why the classroom uses five, not the handbook's 20",
          shiny::p("With 25 features, 20 would capture every count for most bags, giving identical shares and a MAD of zero. Even five gives both Bob and Nora 100%. Concentration alone cannot distinguish a sparse cell from a damaged one.")))
    })
    output$qc_selected <- shiny::renderUI(qc_explain(run(), bag()))
    output$qc_summary <- shiny::renderUI({
      fl <- run()$flags
      lesson_box(sprintf("Flagged under the current decisions: %s", paste(fl$barcode[fl$flagged], collapse = ", ") %|% "none"),
                 shiny::p("With the original nine candidates, try 3 MADs on totals. Nora falls below the lower limit and Tess rises above the upper limit. A rare cell type may naturally have more RNA. Tess's high total alone cannot establish poor quality."))
    })

    # ---- 3 Background & doublets ----
    soup <- shiny::reactive({
      d <- data()
      g <- d$bg_practice_genes
      gm <- g[, -1, drop = FALSE]
      rownames(gm) <- g$feature_id
      list(p = soup_profile(d$bg_practice_totals, gm, input$soup_range), g = g)
    })
    output$soup_practice <- shiny::renderUI({
      d <- data(); s <- soup()$p; g <- soup()$g
      tot <- d$bg_practice_totals
      t1 <- data.frame(Droplet = names(tot), Total = fmt(tot), Selected = ifelse(names(tot) %in% s$selected, "yes", "no"), check.names = FALSE)
      sel <- intersect(s$selected, names(g))
      t2 <- if (length(sel)) {
        x <- g[, c("feature_id", sel), drop = FALSE]
        data.frame(`Observed gene` = paste(x$feature_id, fname(x$feature_id)), x[, sel, drop = FALSE],
                   Sum = fmt(s$gene_sums[x$feature_id]), `Share of pool` = paste0(fmt(100 * s$share[x$feature_id], 2), "%"), check.names = FALSE)
      } else NULL
      shiny::tagList(
        calc_table(t1, highlight = which(names(tot) %in% s$selected)),
        shiny::p(sprintf("Selected (total strictly between %s and %s): %s. SoupX's estimateSoup() uses (0, 100) by default.",
                         input$soup_range[1], input$soup_range[2], paste(s$selected, collapse = ", ") %|% "none")),
        if (!is.null(t2)) calc_table(t2),
        if (length(sel)) formula_box(sprintf("Estimated red share of the background = %s red / %s pooled counts = %s%%",
                                             fmt(s$gene_sums["G01"]), fmt(s$pooled_total), fmt(100 * s$share["G01"], 2)))
        else lesson_box("No background droplets selected", caution = TRUE,
          shiny::p("The pooled count is zero. Widen the range before estimating a background profile.")),
        shiny::p("Pool counts before dividing, so a droplet with more captured molecules contributes proportionally more evidence. This describes the ", shiny::em("mixture"),
                 " of the background. It does not yet say how much of any cell's bag came from it."),
        shiny::p(class = "small-muted", "Try an upper bound of 25: G drops out and the red share becomes 20 / 43."))
    })
    output$soup_classroom <- shiny::renderUI({
      b <- data()$bg_classroom
      tot <- colSums(b[, -1])
      df <- rbind(data.frame(`Pencils counted` = fname(b$feature_id), b[, -1], Total = rowSums(b[, -1]), check.names = FALSE),
                  data.frame(`Pencils counted` = "All colors", t(tot), Total = sum(tot), check.names = FALSE))
      shiny::tagList(
        shiny::p("Back in Amy's classroom, four bags are presumed to contain only loose pencils: the Empty bag from the matrix plus three bags added for this lesson."),
        calc_table(df),
        formula_box(sprintf("Orange share of background = %s / %s = %s%%", fmt(sum(b[b$feature_id == "G03", -1])), fmt(sum(tot)),
                            fmt(100 * sum(b[b$feature_id == "G03", -1]) / sum(tot), 1))),
        shiny::p("Class A, which includes Amy, normally uses other colors. Suppose we identified Class A independently of orange. We count every pencil and how many are orange:"),
        calc_table(data.frame(Child = data()$class_a$cell, Total = data()$class_a$total, Orange = data()$class_a$orange)))
    })
    contam <- shiny::reactive({
      b <- data()$bg_classroom; ca <- data()$class_a
      share <- sum(b[b$feature_id == "G03", -1]) / sum(b[, -1])
      list(share = share, obs = sum(ca$orange), total = sum(ca$total),
           est = estimate_contamination(sum(ca$orange), input$owned_orange, share, sum(ca$total)))
    })
    output$contamination <- shiny::renderUI({
      cc <- contam(); e <- cc$est
      grid <- do.call(rbind, lapply(seq(0, cc$obs, by = 2), function(o) {
        x <- estimate_contamination(cc$obs, o, cc$share, cc$total)
        data.frame(`Assumed owned orange` = o, `Orange attributed to floor` = fmt(x$attributed),
                   `Estimated total from floor` = fmt(x$background_total), `Estimated fraction` = paste0(fmt(100 * x$fraction, 1), "%"), check.names = FALSE)
      }))
      shiny::tagList(
        shiny::div(class = "cards",
          card_num("Observed orange", fmt(cc$obs), sprintf("of %s Class A pencils", fmt(cc$total)), "observed"),
          card_num("Owned orange", fmt(input$owned_orange), "your assumption", "assumed"),
          card_num("From the floor", fmt(e$background_total), sprintf("%s / %s", fmt(e$attributed), fmt(cc$share, 2)), "estimated"),
          card_num("Contamination", paste0(fmt(100 * e$fraction, 1), "%"), sprintf("%s / %s", fmt(e$background_total), fmt(cc$total)), "estimated")),
        calc_table(grid, highlight = which(seq(0, cc$obs, by = 2) == input$owned_orange)),
        lesson_box("The general calculation",
          shiny::p("Subtract assumed genuine marker counts from observed marker counts. Divide by the marker's share of the background to infer total contamination. Divide again by total observed counts in the group. A marker absent from the background cannot support this calculation."),
          shiny::p(shiny::strong("How SoupX differs. "), "autoEstCont() combines evidence from many marker genes and cell clusters into one estimate per capture channel. Its default prior peaks at 5% contamination (the mode). It needs distinct populations with informative markers. The classroom uses one marker to make the inference visible.")))
    })
    amy_counts <- shiny::reactive({
      r <- run()
      if ("Amy" %in% r$retained) r$branch[, "Amy"]
    })
    output$amy_status <- shiny::renderText({
      counts <- amy_counts()
      if (is.null(counts)) return("Amy is excluded from this run. The checkbox has no effect.")
      sprintf("Amy uses %s pencils for normalization (%s red, %s orange).",
              fmt(sum(counts)), fmt(counts["G01"]), fmt(counts["G03"]))
    })
    output$amy_current <- shiny::renderUI({
      counts <- amy_counts()
      if (is.null(counts)) return(lesson_box("Amy is excluded from this run", caution = TRUE,
        shiny::p("See 4 Review for the reason. The checkbox only affects retained counts.")))
      adjusted <- run()$settings$amy_applied
      lesson_box(if (adjusted) "Amy’s background example is on" else "Amy’s background example is off",
        pencil_row("Amy", counts, data()$features, sum_text = sprintf("%s pencils", fmt(sum(counts)))),
        shiny::p(if (adjusted) "The app removed one red and one orange pencil before calculating expression."
                 else "The app uses all of Amy’s observed pencils. Tick the sidebar checkbox to remove one red and one orange."))
    })
    output$amy_story <- shiny::renderUI({
      f <- data()$features; cc <- contam(); amy <- col_of("Amy")
      b <- data()$bg_classroom
      shares <- rowSums(b[, -1]) / sum(b[, -1]); names(shares) <- b$feature_id
      exp_bg <- sum(amy) * cc$est$fraction
      shiny::tagList(
        shiny::p(sprintf("Amy has %s observed pencils. If %s%% came from the floor, we expect %s x %s = %s background pencils: %s red and %s orange (using her classroom's 50/50 background). ",
                         fmt(sum(amy)), fmt(100 * cc$est$fraction, 1), fmt(sum(amy)), fmt(cc$est$fraction, 2), fmt(exp_bg, 2),
                         fmt(exp_bg * shares["G01"], 2), fmt(exp_bg * shares["G03"], 2)), prov("estimated"),
                 " Expected amounts can be fractional."),
        pencil_row("Observed", amy, f, NULL, sprintf("%s total / %s red", fmt(sum(amy)), fmt(amy["G01"]))),
        if (run()$settings$amy_applied) {
          current <- amy_counts()
          pencil_row("Adjusted", amy, f, sum_text = sprintf("%s total / %s red", fmt(sum(current)), fmt(current["G01"])),
                     removed = amy - current)
        } else if (is.null(amy_counts())) {
          shiny::p("Amy is excluded from this run, so she has no adjusted counts.")
        } else shiny::p("Tick the Amy checkbox in the sidebar to see the adjusted row."),
        shiny::p("The slider changes the estimate above. The checkbox always uses the 20% example, which treats one red and one orange pencil as background. We cannot tell which pencils actually came from the floor."),
        if (soup()$p$pooled_total > 0) lesson_box("Keep background profiles separate", caution = TRUE,
          shiny::p(sprintf("If a bag in the practice run expected two background counts, its fluid would give 2 x %s = %s red but 2 x %s = %s orange. Never transfer a background profile across captures just because their red percentages agree.",
                           fmt(soup()$p$share["G01"], 3), fmt(2 * soup()$p$share["G01"], 3), fmt(soup()$p$share["G03"], 3), fmt(2 * soup()$p$share["G03"], 3)))),
        shiny::p("For Bob, 20% of six counts gives 1.2 expected background counts. With red making up half the background, 1.2 x 0.5 = 0.6 expected red counts. The final subtraction also depends on clustering and how the algorithm allocates the background across the observed counts."),
        shiny::p(class = "small-muted", "SoupX adjustCounts works across the capture. It never removes more counts than a gene has and returns fractional counts unless roundToInt = TRUE. The 'owned marker' slider is a teaching device. SoupX treats marker counts in cells it judges non-expressing as entirely background."))
    })

    output$doublet <- shiny::renderUI({
      shiny::req(input$dbl_a, input$dbl_b)
      shiny::validate(shiny::need(input$dbl_a != input$dbl_b, "Choose two different bags to simulate a doublet."))
      a <- col_of(input$dbl_a); b <- col_of(input$dbl_b); s <- a + b
      f <- data()$features; r <- run()
      shared <- sum(a > 0 & b > 0)
      is_mt <- f$is_mt
      M <- sum(s[is_mt]); T <- sum(s); N <- T - M
      lo <- log((M + 1) / (N + 1))
      lim <- function(k) r$limits[r$limits$metric == k, ]
      vals <- c(total = log1p(T), genes = log1p(sum(s > 0)), topk = 100 * sum(sort(s, decreasing = TRUE)[1:5]) / T, mt = lo)
      status <- vapply(names(vals), function(k) {
        l <- lim(k)
        if (isTRUE(l$zero_mad) && vals[[k]] != l$median) return("needs review (zero MAD)")
        if (k == "mt" && 100 * M / T <= settings()$mt_pct_min) return("passes")
        lower <- if (is.na(l$lower)) -Inf else l$lower
        if (vals[[k]] >= lower && vals[[k]] <= l$upper) "passes" else "flags"
      }, character(1))
      rows <- which(s > 0)
      df <- data.frame(Color = paste(names(s)[rows], fname(names(s)[rows])), A = fmt(a[rows]), B = fmt(b[rows]),
                       Combined = sprintf("%s + %s = %s", fmt(a[rows]), fmt(b[rows]), fmt(s[rows])), check.names = FALSE)
      names(df)[2:3] <- c(input$dbl_a, input$dbl_b)
      shiny::tagList(
        pencil_row(input$dbl_a, a, f), pencil_row(input$dbl_b, b, f),
        pencil_row("Simulated", s, f, NULL, sprintf("%s counts", fmt(T))),
        calc_table(df),
        shiny::p(sprintf("Detected colors: %d + %d - %d shared = %d. MT share %s / %s = %s%%. Top five sum to %s of %s = %s%%. Smoothed MT odds (%s + 1) / (%s + 1), log %s.",
                         sum(a > 0), sum(b > 0), shared, sum(s > 0), fmt(M), fmt(T), fmt(100 * M / T, 2),
                         fmt(sum(sort(s, decreasing = TRUE)[1:5])), fmt(T), fmt(vals[["topk"]], 2), fmt(M), fmt(N), fmt(lo, 4))),
        shiny::p(shiny::strong("Against the current QC limits: "),
                 paste(sprintf("%s %s", c("total", "genes", "top five", "MT"), status), collapse = ", "), ". ",
                 "Numeric QC usually cannot tell a doublet from a large cell: only the construction tells us with certainty that two profiles contributed."),
        if (all(a * sum(b) == b * sum(a)))
          lesson_box("These two profiles have the same proportions", shiny::p("Each color takes up the same fraction of both bags. Combining them preserves those fractions. A genuinely large cell could have exactly this column."))
        else if (sum(a > 0) == sum(b > 0))
          lesson_box("The proportions differ", shiny::p("Counting the same number of colors in two bags tells us nothing about how much of each color they contain. Compare each color's count divided by its bag's total.")),
        lesson_box("What can a doublet detector use?",
          shiny::p("scDblFinder simulates artificial doublets by adding the counts of random pairs of real cells (a minority are halved and resampled), places real and artificial profiles in a reduced (PCA) space, and measures for each real barcode what share of its nearest neighbors are artificial. A classifier combines that with other features into scDblFinder.score and a singlet/doublet call (scDblFinder.class). It runs per capture and needs many cells - never nine."),
          shiny::p("Doublets of different cell types look unusually mixed; doublets of similar cells can look ordinary. A real doublet can also capture fewer counts than the two cells measured separately.")),
        shiny::p(class = "small-muted", "'Add as a new simulated bag' creates a new run whose QC reference includes the simulated column, labeled SIM_. Nothing changes until you click it."))
    })
    shiny::observeEvent(input$dbl_add, {
      d <- data(); a <- input$dbl_a; b <- input$dbl_b
      nm <- sprintf("SIM_%s+%s", a, b)
      if (nm %in% colnames(d$counts) || a == b) return()
      newcol <- d$counts[, a, drop = FALSE] + d$counts[, b, drop = FALSE]
      colnames(newcol) <- nm
      d$counts <- cbind(d$counts, newcol)
      d$labels <- rbind(d$labels, data.frame(barcode = nm, known_empty = FALSE, known_doublet = TRUE, known_simulated_loss = FALSE))
      data(d)
      shiny::showNotification(sprintf("New run: %s added to the QC reference (labeled simulated doublet).", nm))
    })
    shiny::observeEvent(input$dbl_clear, data(base_data))

    # ---- 4 Review ----
    output$review_steps <- shiny::renderUI({
      d <- data(); r <- run()
      tot <- Matrix::colSums(d$counts)
      steps <- list(c("Start with the matrix", ncol(d$counts), sum(tot), "The sum of all columns."))
      bags <- ncol(d$counts); cnt <- sum(tot)
      aside <- setdiff(colnames(d$counts), r$candidates)
      for (b in aside) { bags <- bags - 1; cnt <- cnt - tot[b]
        steps[[length(steps) + 1]] <- c(sprintf("Set %s aside", b), sprintf("%d", bags), fmt(cnt),
                                        if (b %in% d$labels$barcode[d$labels$known_empty]) "Known background label." else "Not a candidate under the guess rule.") }
      rv <- r$review
      for (k in which(!rv$keep)) { b <- rv$barcode[k]; bags <- bags - 1; cnt <- cnt - tot[b]
        steps[[length(steps) + 1]] <- c(sprintf("Set %s aside", b), sprintf("%d", bags), fmt(cnt), rv$reasons[k]) }
      if (r$settings$amy_applied) steps[[length(steps) + 1]] <- c("Apply Amy's example", sprintf("%d", bags), fmt(sum(r$branch)), "Red and orange each fall by one.")
      df <- as.data.frame(do.call(rbind, steps), stringsAsFactors = FALSE)
      names(df) <- c("Decision", "Bags left", "Counts left", "Why")
      shiny::tagList(calc_table(df),
        shiny::p(sprintf("Nonzero entries in the retained %s matrix: %s.", if (r$settings$amy_applied) "adjusted" else "observed", fmt(Matrix::nnzero(r$branch))),
                 " Excluded bags are dropped from the comparison; their values are never erased, which would create a false zero-depth record."))
    })
    totals_hist <- function(ids, title, fill) {
      tot <- Matrix::colSums(data()$counts)[ids]
      bins <- hist_bins(tot, make_breaks(tot, 4, 0, 40))
      plot_bins(bins, title, "original counts per bag", highlight = bag(), fill = fill) + ggplot2::labs(subtitle = sprintf("n = %d", sum(bins$count)))
    }
    output$h_before <- shiny::renderPlot(totals_hist(run()$candidates, sprintf("A  Before review / %d bags", length(run()$candidates)), "#2f6f9f"))
    output$h_after <- shiny::renderPlot(totals_hist(run()$retained, sprintf("B  After review / %d bags", length(run()$retained)), "#0f6e64"))
    output$review_table <- DT::renderDT({
      r <- run()
      df <- merge(r$flags[, c("barcode", "flag_total", "flag_genes", "flag_topk", "flag_mt")], r$review, by = "barcode", sort = FALSE)
      df <- df[match(r$flags$barcode, df$barcode), ]
      DT::datatable(df, rownames = FALSE, selection = "single", options = list(dom = "t", pageLength = 50))
    })
    shiny::observeEvent(input$review_table_rows_selected, {
      b <- run()$flags$barcode[input$review_table_rows_selected]
      shiny::updateSelectInput(session, "bag", selected = b)
      shiny::updateSelectInput(session, "ov_bag", selected = b)
    })
    shiny::observe({
      ids <- run()$candidates
      selected <- shiny::isolate(input$ov_bag)
      if (is.null(selected) || !selected %in% ids) selected <- ids[1]
      shiny::updateSelectInput(session, "ov_bag", choices = ids, selected = selected)
    })
    shiny::observeEvent(input$ov_apply, {
      shiny::req(input$ov_bag, input$ov_bag %in% run()$candidates)
      if (!nzchar(trimws(input$ov_reason))) { shiny::showNotification("An override needs a reason.", type = "warning"); return() }
      o <- overrides(); o <- o[o$barcode != input$ov_bag, ]
      overrides(rbind(o, data.frame(barcode = input$ov_bag, keep = as.logical(input$ov_keep), reason = input$ov_reason)))
      shiny::updateTextInput(session, "ov_reason", value = "")
    })
    shiny::observeEvent(input$ov_clear, overrides(default_settings()$overrides))
    output$ov_list <- shiny::renderUI({
      o <- overrides()
      if (!nrow(o)) return(shiny::p(class = "small-muted", "No overrides recorded."))
      shiny::tags$ul(lapply(seq_len(nrow(o)), function(k) shiny::tags$li(sprintf("%s: %s (%s)", o$barcode[k], if (o$keep[k]) "keep" else "exclude", o$reason[k]))))
    })

    # ---- 5 Expression ----
    tr <- shiny::reactive({ r <- expression_run(); trace_gene(r$branch, gene(), r$target) })
    output$norm_formula <- shiny::renderUI({
      r <- expression_run()
      shiny::tagList(
        formula_box(sprintf("Scaled %s = (%s count / selected bag total) x target      target = %s (%s)", tolower(fname(gene())), tolower(fname(gene())), fmt(r$target),
                            if (r$settings$target_rule == "fixed") "fixed, chosen by you" else "median retained total")),
        shiny::p("This is Seurat's LogNormalize (scale.factor defaults to 10,000) and the handbook's shifted logarithm (target = median depth). The classroom uses a small target so the arithmetic stays visible."))
    })
    output$norm_table <- shiny::renderUI({
      t <- tr()
      df <- data.frame(Retained = t$barcode, Input = fmt(t$input), Total = fmt(t$total), Multiplier = fmt(t$multiplier),
                       Scaled = fmt(t$scaled), check.names = FALSE)
      names(df)[2] <- sprintf("%s input", fname(gene()))
      same <- t$barcode[t$input == t$input[t$barcode == bag()]]
      shiny::tagList(calc_table(df, highlight = which(t$barcode == bag())),
        if (bag() %in% t$barcode) {
          selected <- t$input[t$barcode == bag()]
          if (selected == 0) shiny::p("A zero count stays zero when divided by any positive bag total.")
          else shiny::p(sprintf("Each bag with %s %s count(s) (%s) uses its own total for scaling.",
                                fmt(selected), tolower(fname(gene())), paste(same, collapse = ", ")))
        })
    })
    output$h_input_totals <- shiny::renderPlot({
      r <- expression_run(); tot <- r$totals
      w <- max(r$target, tot) / 12
      plot_bins(hist_bins(tot, make_breaks(tot, w, 0, max(r$target, tot))), "A  Before rescaling", "input counts per retained bag", highlight = bag())
    })
    output$h_scaled_totals <- shiny::renderPlot({
      r <- expression_run(); tot <- r$totals
      sc <- stats::setNames(rep(r$target, length(tot)), names(tot))
      w <- max(r$target, tot) / 12
      plot_bins(hist_bins(sc, make_breaks(c(sc, tot), w, 0, max(r$target, tot))), "B  After rescaling", "scaled total per retained bag", highlight = bag(), fill = "#0f6e64")
    })
    output$target_story <- shiny::renderUI({
      r <- expression_run(); b <- bag()
      if (!b %in% r$retained) return(shiny::p(sprintf("%s is excluded. Select a retained bag to see the rescaling.", b)))
      v <- as.numeric(r$branch[, b])
      names(v) <- rownames(data()$counts)
      mult <- r$target / sum(v)
      nz <- which(v > 0)
      df <- data.frame(Gene = paste(names(v)[nz], fname(names(v)[nz])), Input = fmt(v[nz]), Scaled = fmt(v[nz] * mult), check.names = FALSE)
      df <- rbind(df, data.frame(Gene = "Total", Input = fmt(sum(v)), Scaled = fmt(sum(v) * mult)))
      names(df)[3] <- sprintf("x %s", fmt(mult))
      ob <- run_obs(); am <- run_amy()
      med <- function(x) { s <- sort(Matrix::colSums(x$branch)); paste(fmt(s), collapse = ", ") }
      bob_red <- function(x, tgt) { if (!"Bob" %in% x$retained) return("Bob not retained"); t <- Matrix::colSums(x$branch)["Bob"]; sprintf("%s / %s x %s = %s", fmt(x$branch[gene(), "Bob"]), fmt(t), fmt(tgt), fmt(x$branch[gene(), "Bob"] / t * tgt)) }
      mo <- stats::median(Matrix::colSums(ob$branch)); ma <- stats::median(Matrix::colSums(am$branch))
      shiny::tagList(
        shiny::p(sprintf("Rescale every color in %s's bag by %s / %s:", b, fmt(r$target), fmt(sum(v)))),
        calc_table(df),
        shiny::p("The same cancellation works for every positive total T, because T x (target / T) = target. A zero total has no defined multiplier, so such a bag must be set aside."),
        shiny::h4("The median-depth choice"),
        shiny::p(sprintf("Observed retained totals in order: %s. Median %s.", med(ob), fmt(mo))),
        shiny::p(sprintf("With Amy's adjustment: %s. Median %s.", med(am), fmt(ma))),
        calc_table(data.frame(`Target rule` = c(sprintf("Fixed %s", fmt(settings()$target_fixed)), "Recompute median"),
                              `Bob before Amy's change` = c(bob_red(ob, settings()$target_fixed), bob_red(ob, mo)),
                              `Bob after Amy's change` = c(bob_red(am, settings()$target_fixed), bob_red(am, ma)), check.names = FALSE)),
        lesson_box("When can a change to Amy move Bob's point?",
                   shiny::p("A target calculated from the data connects every bag. Hold it fixed to isolate a correction; recompute it only when examining the whole workflow.")))
    })
    output$log1p_story <- shiny::renderUI({
      r <- expression_run(); b <- bag()
      z <- c(0, 1, 20, 21)
      df <- data.frame(`Scaled entry` = fmt(z), `Add one` = fmt(z + 1), `Natural log` = fmt(log1p(z)),
                       `What changed?` = c("A zero stays zero.", sprintf("From 0 to 1 the gap is %s.", fmt(log1p(1), 4)), "", sprintf("From 20 to 21 the gap is %s.", fmt(log1p(21) - log1p(20), 4))), check.names = FALSE)
      body <- if (b %in% r$retained) {
        raw_total <- sum(r$raw[, b])
        v <- as.numeric(r$branch[, b]); t <- sum(v); sv <- v[v > 0] * r$target / t
        shiny::tagList(
          formula_box(sprintf("QC on %s's original bag: ln(1 + %s) = %s", b, fmt(raw_total), fmt(log1p(raw_total), 4))),
          if (raw_total != t) shiny::p(sprintf("Amy's illustration changes the normalization total to %s. QC still uses the original %s counts.", fmt(t), fmt(raw_total))),
          formula_box(sprintf("%s after scaling: ln(1 + %s x %s / %s) = %s", fname(gene()), fmt(r$target), fmt(r$branch[gene(), b]), fmt(t), fmt(log1p(r$branch[gene(), b] * r$target / t), 4))),
          shiny::p(sprintf("%s's scaled values are %s. Their logs sum to %s; the log of their total is ln(1 + %s) = %s. The log of a sum and the sum of logs answer different questions.",
                           b, paste(fmt(sv), collapse = ", "), fmt(sum(log1p(sv)), 4), fmt(sum(sv)), fmt(log1p(sum(sv)), 4))))
      } else shiny::p(class = "small-muted", sprintf("%s is not retained, so it has no scaled values.", b))
      shiny::tagList(
        shiny::p("Take each scaled entry z separately and compute ln(1 + z). It keeps zero at zero, preserves order and cannot create expression where nothing was detected. It shrinks large gaps: one extra unit matters more near zero."),
        calc_table(df), body,
        shiny::p(class = "small-muted", sprintf("With library-size factors centered at a mean of 1, Bioconductor's scuttle::logNormCounts uses log2(x + 1) and the mean retained depth. For this run that depth is %s / %d = %s.",
                                               fmt(sum(r$totals)), length(r$retained), fmt(mean(r$totals), 2))))
    })

    four <- shiny::reactive({
      ob <- run_obs(); am <- run_amy(); g <- gene()
      to <- trace_gene(ob$branch, g, ob$target); ta <- trace_gene(am$branch, g, am$target)
      cur <- run(); tc <- trace_gene(cur$branch, g, cur$target)
      sv <- function(t, col) stats::setNames(t[[col]], t$barcode)
      a_vals <- sv(to, "input"); b_vals <- sv(ta, "input")
      wid_c <- cur$target / 12
      mk <- function(v, w, from = 0, to = NULL) hist_bins(v, make_breaks(v, w, from, to))
      list(
        a = list(bins = mk(a_vals, 1, 0, max(5, a_vals, b_vals)), title = "A  Observed", xlab = sprintf("%s UMI counts", tolower(fname(g)))),
        b = list(bins = mk(b_vals, 1, 0, max(5, a_vals, b_vals)), title = if (am$settings$amy_applied) "B  Amy example on" else "B  Amy excluded, no edit", xlab = sprintf("%s counts after adjustment", tolower(fname(g)))),
        c = list(bins = mk(sv(tc, "scaled"), wid_c, 0, max(cur$target * 5 / 12, tc$scaled)), title = sprintf("C  Scaled to %s%s", fmt(cur$target), if (cur$settings$amy_applied) " (Amy on)" else ""),
                 xlab = sprintf("%s per %s units", tolower(fname(g)), fmt(cur$target))),
        d = list(bins = mk(sv(tc, "logged"), 0.5, 0, max(3.5, tc$logged)), title = "D  Log transformed", xlab = sprintf("ln(1 + scaled %s)", tolower(fname(g)))))
    })
    panel_click <- shiny::reactiveVal(NULL)
    for (p in c("a", "b", "c", "d")) local({
      key <- p
      output[[paste0("p_", key)]] <- shiny::renderPlot({
        x <- four()[[key]]
        plot_bins(x$bins, x$title, x$xlab, highlight = bag(), fill = if (key %in% c("a", "b")) "#2f6f9f" else "#0f6e64") +
          ggplot2::labs(subtitle = sprintf("n = %d retained bags", sum(x$bins$count)))
      })
      shiny::observeEvent(input[[paste0("p_", key, "_click")]], panel_click(list(panel = key, x = input[[paste0("p_", key, "_click")]]$x)))
    })
    output$panel_info <- shiny::renderUI({
      pc <- panel_click(); if (is.null(pc)) return(shiny::p(class = "small-muted", "Click a bar in any panel."))
      x <- four()[[pc$panel]]; b <- bin_at(x$bins, pc$x)
      if (is.null(b)) return(NULL)
      lesson_box(sprintf("Panel %s, bar [%s, %s%s: %d bag(s)", toupper(pc$panel), fmt(b$lower), fmt(b$upper), if (b$upper == max(x$bins$upper)) "]" else ")", b$count),
                 shiny::p(member_links(ns("pick_bag"), strsplit(b$members, ",")[[1]])),
                 shiny::p(class = "small-muted", "Equal positions can hide different observations: open each bag's entry in the trace below."))
    })
    output$four_tables <- shiny::renderUI({
      f <- four()
      shiny::tagList(lapply(names(f), function(k) shiny::div(shiny::strong(f[[k]]$title), bins_table(f[[k]]$bins))))
    })
    output$trace_table <- shiny::renderUI({
      ob <- run_obs(); am <- run_amy(); g <- gene()
      to <- trace_gene(ob$branch, g, ob$target); ta <- trace_gene(am$branch, g, am$target)
      ta <- ta[match(to$barcode, ta$barcode), ]
      df <- data.frame(Bag = to$barcode, Observed = fmt(to$input),
                       `Input after edit` = sprintf("%s of %s", fmt(ta$input), fmt(ta$total)),
                       `Scaled (observed run)` = sprintf("%s x %s / %s = %s", fmt(to$input), fmt(ob$target), fmt(to$total), fmt(to$scaled, 3)),
                       `Scaled (Amy run)` = sprintf("%s x %s / %s = %s", fmt(ta$input), fmt(am$target), fmt(ta$total), fmt(ta$scaled, 3)),
                       `Logged (observed)` = fmt(to$logged), `Logged (Amy)` = fmt(ta$logged), check.names = FALSE)
      changed <- to$barcode[abs(to$scaled - ta$scaled) > 1e-12]
      shiny::tagList(calc_table(df, highlight = which(to$barcode == bag())),
        if (!am$settings$amy_applied) shiny::p("Amy is excluded, so toggling her example leaves every retained bag unchanged.")
        else shiny::p(sprintf("Toggling Amy's example changes the scaled %s value for these bags — %s.", tolower(fname(g)), paste(changed, collapse = ", ") %|% "none"),
                 " Amy's total falls from ten to eight. Even colors she still has in the same quantity can change after scaling.",
                 if (ob$target != am$target) sprintf(" The median target also changes from %s to %s for every bag.", fmt(ob$target), fmt(am$target))))
    })
    output$backtrace <- shiny::renderUI({
      r <- run()
      lesson_box(sprintf("Backtrack %s / %s %s in the current run", bag(), gene(), fname(gene())), backtrace_html(r, gene(), bag(), fname(gene())))
    })
    output$explains_itself <- shiny::renderUI({
      ob <- run_obs(); am <- run_amy(); b <- bag(); g <- gene()
      if (!(b %in% ob$retained && b %in% am$retained)) return(shiny::p(class = "small-muted", sprintf("%s is not retained in both runs.", b)))
      to <- trace_gene(ob$branch, g, ob$target); ta <- trace_gene(am$branch, g, am$target)
      o <- to[to$barcode == b, ]; a <- ta[ta$barcode == b, ]
      mx <- max(o$scaled, a$scaled, 1e-9)
      bar <- function(lab, v, col) shiny::div(class = "row1", shiny::div(class = "lab", lab),
        shiny::div(class = "bar", style = sprintf("width:%s%%;background:%s", 70 * v / mx, col)), shiny::div(class = "val", fmt(v, 3)))
      edited <- o$input != a$input
      shiny::div(class = "well",
        shiny::div(class = "cards",
          card_num("Observed", fmt(o$input), sprintf("%s of %s", fmt(o$input), fmt(o$total)), "observed"),
          card_num("Adjusted", fmt(a$input), sprintf("%s of %s", fmt(a$input), fmt(a$total)), if (o$total != a$total) "estimated" else "observed"),
          card_num("Scaled", fmt(a$scaled, 2), sprintf("%s x %s / %s", fmt(a$input), fmt(am$target), fmt(a$total))),
          card_num("Logged", fmt(a$logged, 3), sprintf("ln(1 + %s)", fmt(a$scaled, 2)))),
        shiny::div(class = "bar-compare", bar("Original", o$scaled, "#2f6f9f"), bar("Amy example", a$scaled, "#0f6e64"),
                   shiny::p(class = "small-muted", sprintf("Scaled %s. Original target %s, Amy example target %s. Both bars use the same axis.", tolower(fname(g)), fmt(ob$target), fmt(am$target)))),
        shiny::p(shiny::strong(if (o$input == 0 && a$input == 0)
                                 "This count is zero in both runs. Its scaled value stays zero even if the total or target changes."
                               else if (o$total == a$total && am$target != ob$target)
                                 sprintf("%s's counts stayed the same. The median target changed from %s to %s, so the scaled value goes from %s to %s.",
                                         b, fmt(ob$target), fmt(am$target), fmt(o$scaled, 3), fmt(a$scaled, 3))
                               else if (o$total == a$total) sprintf("%s's bag was not edited, so nothing changes.", b)
                               else if (!edited) sprintf("Only red and orange were adjusted. The %s count stayed at %s, yet the scaled value moves from %s to %s because the denominator fell from %s to %s.",
                                                         tolower(fname(g)), fmt(o$input), fmt(o$scaled, 3), fmt(a$scaled, 3), fmt(o$total), fmt(a$total))
                               else sprintf("This color was adjusted directly: %s -> %s.", fmt(o$input), fmt(a$input)))),
        shiny::p(class = "small-muted", "To reproduce the PDF's example (6 to 7.5), retain Amy, select her bag and G04 Amber, and use a fixed target of 60."))
    })
    output$nora_scaling <- shiny::renderUI({
      t <- expression_run()$target
      joe <- col_of("Joe"); nora <- col_of("Nora")
      q <- function(v) c(total = sum(v), mt = v[["MT01"]], share = 100 * v[["MT01"]] / sum(v), mult = t / sum(v), scaled = v[["MT01"]] * t / sum(v))
      a <- q(joe); b <- q(nora)
      df <- data.frame(Quantity = c("Total", "MT count", "MT share", "Multiplier", "Scaled MT", "Logged MT"),
                       `Hypothetical intact bag` = c(fmt(a["total"]), fmt(a["mt"]), paste0(fmt(a["share"], 2), "%"), sprintf("%s / %s = %s", fmt(t), fmt(a["total"]), fmt(a["mult"])), fmt(a["scaled"]), sprintf("ln(%s) = %s", fmt(1 + a["scaled"]), fmt(log1p(a["scaled"])))),
                       `Observed bag` = c(fmt(b["total"]), fmt(b["mt"]), paste0(fmt(b["share"], 2), "%"), sprintf("%s / %s = %s", fmt(t), fmt(b["total"]), fmt(b["mult"])), fmt(b["scaled"]), sprintf("ln(%s) = %s", fmt(1 + b["scaled"]), fmt(log1p(b["scaled"])))),
                       check.names = FALSE)
      shiny::tagList(
        shiny::p(if ("Nora" %in% run()$retained) "This run retains Nora. Compare her scaled counts with a hypothetical intact bag."
                 else "This run excludes Nora. What if we normalized her observed counts anyway?",
                 " The intact bag is an invented starting state with Joe's numbers."),
        calc_table(df),
        shiny::p(sprintf("The ratio of scaled MT values is %s / %s = %s. The multiplier grew by exactly the same factor (%s / %s). The entire apparent increase follows from the denominator; dividing the two logged values would not recover this ratio.",
                         fmt(b["scaled"]), fmt(a["scaled"]), fmt(b["scaled"] / a["scaled"]), fmt(a["total"]), fmt(b["total"]))),
        lesson_box("A different mechanism can fit the same observation",
                   shiny::p("A small intact cell that started with one white and two MT counts would give an identical column. The app shows the high fraction and the evidence for exclusion without diagnosing a damaged cell from the fraction alone.")))
    })

    # ---- 6 Compare & export ----
    output$compare <- shiny::renderUI(compare_panel(ref(), expression_run(), gene(), fname(gene())))
    output$export <- shiny::downloadHandler(
      filename = function() sprintf("singlecell-interactive-%s.zip", run()$id),
      content = function(file) {
        dir <- tempfile("export"); export_run(run(), dir, gene = gene())
        zip::zip(file, files = list.files(dir), root = dir)
      })
  })
}

`%|%` <- function(a, b) if (length(a) == 0 || identical(a, "")) b else a

# Shared by both tabs: membership first, then values on the shared set.
compare_panel <- function(ref, cur, gene, gene_label = gene) {
  if (is.null(ref)) return(shiny::p(class = "small-muted", "No reference run locked yet. Use 'Lock current run as reference', then change a decision."))
  tv <- function(r) { t <- trace_gene(r$branch, gene, r$target); stats::setNames(t$scaled, t$barcode) }
  a <- tv(ref); b <- tv(cur)
  cmp <- compare_runs(a, b)
  flat <- function(s) { s$overrides <- if (nrow(s$overrides)) paste(sprintf("%s:%s", s$overrides$barcode, s$overrides$keep), collapse = ",") else "none"
                        s$nmads <- paste(sprintf("%s=%s", names(s$nmads), s$nmads), collapse = ", "); vapply(s, function(v) paste(v, collapse = ","), character(1)) }
  fa <- flat(ref$settings); fb <- flat(cur$settings)
  keys <- union(names(fa), names(fb)); diff <- keys[fa[keys] != fb[keys]]
  lst <- function(x) if (length(x)) paste(utils::head(x, 30), collapse = ", ") else "none"
  shiny::tagList(
    shiny::div(class = "cards",
      card_num("Reference", ref$id, sprintf("%d retained, target %s", length(ref$retained), fmt(ref$target)), "chosen"),
      card_num("Current", cur$id, sprintf("%d retained, target %s", length(cur$retained), fmt(cur$target)), "chosen")),
    shiny::p(shiny::strong("Settings that differ: "), if (length(diff)) paste(sprintf("%s (%s -> %s)", diff, fa[diff], fb[diff]), collapse = "; ") else "none"),
    calc_table(data.frame(Membership = c("Shared", "Added", "Removed"), Count = c(length(cmp$shared), length(cmp$added), length(cmp$removed)),
                          Barcodes = c(lst(cmp$shared), lst(cmp$added), lst(cmp$removed)), check.names = FALSE)),
    shiny::p(shiny::strong(sprintf("Scaled %s values that changed on the shared set: ", gene_label)), lst(cmp$changed)),
    if (length(cmp$changed)) calc_table(data.frame(Barcode = utils::head(cmp$changed, 30), Reference = fmt(a[utils::head(cmp$changed, 30)]),
                                                   Current = fmt(b[utils::head(cmp$changed, 30)]), check.names = FALSE)),
    shiny::p(class = "small-muted", "A removed barcode is absent from the current run; a retained zero is present with value 0. They are different events."))
}
