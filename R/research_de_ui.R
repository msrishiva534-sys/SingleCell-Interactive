# A cell-level question and an independent-sample question must never share a test.
# These are descriptive checks against the plotted observations, not additional tests.
pl_de_interpret <- function(tab, gene, d, plan, condition) {
  if (!condition && gene %in% plan$exclude)
    return(p("This gene helped define the groups. The dots let you check the rule. Pick another gene to look for a difference you did not build in."))
  row <- tab[tab$gene == gene, , drop=FALSE]
  if (!nrow(row)) return(p("This gene has no result here. Inspect the counts and filtering rule before choosing another gene."))
  if (condition) {
    if (!is.finite(row$PValue) || !is.finite(row$logFC))
      return(p("The model did not report usable evidence for this gene. Check unusually influential samples and coverage. A blank p-value is not zero."))
    # Compare the direction of the model effect to visible donor-level values in counts per million.
    ref <- d[d$group == plan$ref, , drop=FALSE]
    alt <- d[d$group == plan$alt, , drop=FALSE]
    if (plan$paired) {
      contrast <- alt$y - ref$y[match(alt$donor,ref$donor)]
      same <- sum(sign(contrast[is.finite(contrast)]) == sign(row$logFC))
      total <- sum(is.finite(contrast))
    } else {
      tally <- pl_de_directions(alt$y,ref$y,sign(row$logFC))
      same <- tally[["same"]]
      total <- tally[["total"]]
    }
    unit <- if (plan$paired) "paired donors" else "cross-condition donor pairs"
    observed <- sprintf("%s compared with %s in this cell type has an estimated log2 fold change of %.3g for %s. FDR %.3g.",
                        plan$alt,plan$ref,row$logFC,gene,row$FDR)
    possible <- if (isTRUE(plan$within)) "Gene expression may differ between the two selected groups within donors."
      else "A cell state may differ between conditions within this population."
    alternative <- "A single donor, a shift in the mixture of subtypes or a difference in capture could also move the average."
    support <- sprintf("The unadjusted counts per million point in the fitted direction for %.0f of %.0f %s.",same,total,unit)
    caution <- sprintf("%.0f comparisons do not match the direction. Check the dots and sample totals. These descriptive pairs can share donors and do not increase the number of replicates.",
                       total-same)
    next_step <- "Inspect the contributing cells in an unusual sample. Check whether the result depends on that donor or on how the cell type was defined."
    limit <- "The fitted model adjusts for library composition and the recorded design. This comparison does not measure changes in cell abundance or prove a cause."
  } else {
    observed <- sprintf("%s has a mean log expression difference of %.3g (A minus B).", gene,row$difference)
    possible <- "A higher mean could reflect more cells expressing this gene or more RNA in a few cells."
    alternative <- "Greater sampling depth can make the gene easier to detect. These groups may also have been defined using this very gene."
    support <- sprintf("We recorded this gene in %d of %d A cells and %d of %d B cells.",
      sum(d$raw[d$group=="A"]>0),sum(d$group=="A"),sum(d$raw[d$group=="B"]>0),sum(d$group=="B"))
    caution <- if (sign(row$difference) != sign(row$detected_A - row$detected_B))
      "The detection fractions and mean expression do not point in the same direction. Look for a few high values."
    else "The two summaries use the same cells. A missing count could still be a missed molecule. Inspect the spread and zeros in both groups."
    next_step <- if (!is.null(plan$origin))
      "Compare cells with similar RNA totals and look for the same pattern in each sample. Check a second gene that did not define the groups."
    else "In Clusters, withhold this gene and check whether the group survives. Check the pattern again in separate samples."
    limit <- "This ranking alone cannot confirm a cell type or establish a difference between conditions."
  }
  tags$details(tags$summary("What does this comparison suggest about my data?"),
    p(strong("Observation. "), observed), p(strong("Possible explanation. "),possible),
    p(strong("Another explanation. "),alternative), p(strong("Supporting evidence. "),support),
    p(strong("What challenges this? "),caution), p(strong("Try next. "),next_step),
    p(strong("Still uncertain. "),limit))
}

pl_research_de_ui <- function(ns) {
  show <- function(cond, ...) conditionalPanel(cond, ..., ns=ns)
  tagList(
    div(class="pl-card",
      h3(class="pl-question", "Which difference do you want to explain?"),
      radioButtons(ns("de_mode"), NULL, c("Compare clusters"="markers",
        "Group cells by detection of a gene"="detection",
        "Compare highlighted or saved cells"="selected",
        "Does A differ from B within the same donors?"="paired",
        "Within a cell type, which genes differ between conditions?"="conditions")),
      show("input.de_mode === 'markers' || input.de_mode === 'detection' || input.de_mode === 'selected'",
        radioButtons(ns("de_screen"),"How should we compare cells?",
          c("Wilcoxon ranks"="wilcox","MAST · detection and amount"="mast"),inline=TRUE),
        show("input.de_screen === 'mast'",
          p("Is a gene detected in more cells, or is there more of it when we detect it? MAST checks both. A gene can move in opposite directions on these two measures."),
          checkboxInput(ns("de_adjust"),"Account for how many genes each cell detects",FALSE),
          p("Adjustment compares cells with similar detection rates. Try both settings if overall detection differs. Adjustment can also remove a genuine difference between cell types."),
          p("Use at least eight cells per group. This screen needs five detections and two zeros in each group per gene. Wilcoxon can still rank genes with fewer observations.")),
        p("One donor still counts as one donor. Both methods describe the selected cells. For a difference across people, use a donor comparison."),
        p("Explore differences in these cells. Wilcoxon ranks expression from low to high. The AUC column shows how often a cell from A ranks above one from B, counting ties as half. A value near 0.5 means neither group usually wins.")),
      show("input.de_mode === 'paired'",
        p("Save two groups with no shared cells. We compare A with B separately within each person. Both groups must come from the same sample for that person. This checks whether a pattern repeats across people. A positive change means higher expression in A."),
        p("If you used expression to select cells, these differences are clues. Even with several donors the analysis reuses the observations that defined the groups.")),
      show("input.de_mode === 'markers'",
        p("Compare two clusters or one against the rest. Clustering and ranking use the same cells, so this is a way to find candidates. Check them again with gene withholding in Clusters."),
        div(class="pl-line", selectInput(ns("de_a"),"Group A",NULL),selectInput(ns("de_b"),"Compare with B",NULL))),
      show("input.de_mode === 'detection'",
        p("When we detect one gene, which other genes tend to show up in the same cells? You can use any measured gene, including one left out of PCA."),
        div(class="pl-line",
          selectizeInput(ns("de_gate"), "Gene that defines the groups", NULL,
            options=list(placeholder="Search by gene name or ID")),
          numericInput(ns("de_cutoff"), "Minimum original UMIs for A",1,min=1,step=1)),
        p("A includes cells at or above your minimum. B always means zero detected. Raise the minimum to see whether single counts drive the result. Counts between zero and the minimum are left out."),
        p("Change Gene at the top to inspect another gene. Both groups stay fixed.")),
      show("input.de_mode === 'selected'",
        selectInput(ns("de_selection"),"Which cells should we compare?",
          c("Highlighted cells vs all other retained cells"="focus",
            "Saved A vs all other retained cells"="a","Saved A vs saved B"="ab"),width="100%"),
        p("Draw around cells on a 2D map or select a range on a histogram. Save two separate groups to compare them directly. Only cells that passed quality control can enter.")),
      show("input.de_mode === 'conditions' || input.de_mode === 'paired'",
        p("A thousand cells from one donor still represent one donor. We add up original counts separately for each donor and group. Each column of totals is one sample for testing."),
        radioButtons(ns("de_engine"),"How should we compare donor totals?",
          c("edgeR · quasi-likelihood"="edgeR","DESeq2 · Wald test"="DESeq2"),selected="edgeR",inline=TRUE),
        p("Switching methods keeps the same counts, donors and comparison. It changes how we scale samples, select genes for testing and estimate uncertainty. Run again to see the new result."),
        p(tags$a(href="https://doi.org/10.1093/nar/gkaf018",target="_blank",rel="noopener","edgeR"),
          " is a useful starting point with many low counts. It filters weakly measured genes and learns how much donors vary by sharing information across genes."),
        p(tags$a(href="https://doi.org/10.1186/s13059-014-0550-8",target="_blank",rel="noopener","DESeq2"),
          " is useful when many genes are detected across samples and you want a standard error for each estimated change. It scales samples using those shared genes."),
        tags$details(tags$summary("Which approach can I trust?"),
          p("Both rely on enough genes staying comparable between samples. Neither can identify a global shift in total RNA on its own. If the same donors appear in both conditions, use pairing. Check whether the trend repeats across donors."),
          p("Choose a primary method before reviewing the results. Use the other to check sensitivity. Neither always wins, and selecting the smaller p-value would overstate the evidence.")),
        uiOutput(ns("de_dependencies")),
        show("input.de_mode === 'conditions'",checkboxInput(ns("de_example"), "Try a synthetic paired study · six donors, two conditions", FALSE))),
      show("input.de_mode !== 'conditions' || !input.de_example",
        tags$details(id=ns("de_sheet_box"),tags$summary("Sample sheet · match cells to samples and donors"),
          p("Download this capture’s template and keep both ID columns as text. Use one line per candidate cell, including those excluded later. Give each library its own sample ID. Donor identifies the independent biological replicate. Conditions must be recorded by the experimenter."),
          p("Use only the template fields. Extra columns are ignored. Omit personal details or clinical notes."),
          p("A blank or NA means missing in study columns. If a donor really has the ID NA, give that donor a distinct code throughout the sheet. Keep capture and barcode unchanged."),
          p("Use the same cell_type spelling across samples. Leave unused batch and numeric covariate columns entirely blank. Labels inferred from this matrix can bias a comparison. Use external labels when possible."),
          p("To download identifiers, first check Include real barcodes in Compare & export. Keep the files private."),
          show("input.export_ids",downloadButton(ns("de_template"), "Download template (.tsv)")),
          fileInput(ns("de_file"), "Load a tab-separated sample sheet", accept=c(".tsv",".txt"))),
        uiOutput(ns("de_meta_status")),
        show("output.de_can_slice",
          tags$details(tags$summary("Highlight cells by donor, sample or another label"),
            selectInput(ns("de_slice"),"Use this sample sheet column",NULL),
            selectizeInput(ns("de_values"),"Choose one or more labels",NULL,multiple=TRUE),
            actionButton(ns("de_choose"),"Highlight matching cells"),
            actionButton(ns("de_narrow"),"Keep matches in my highlight"),
            p("Replace the highlight or narrow it to matching cells. Saved groups and results stay fixed. Use Add highlight to A to combine selections. You can also colour the same UMAP by these labels.")))),
      show("input.de_mode === 'conditions'",
        show("input.de_example", p(class="pl-note","Synthetic counts and labels, separate from your data. The first eight genes have a higher simulated mean in treated T cells."),
          selectizeInput(ns("de_gene"),"Synthetic gene",NULL)),
        show("!input.de_example",
          selectInput(ns("de_scope"),"Which cells enter the condition comparison?",
            c("All retained in this analysis"="all","Highlighted cells"="focus","Saved A"="a","Saved B"="b","Saved A and B together"="both")),
          show("input.de_scope !== 'all' || output.pop_subset",
            checkboxInput(ns("de_mix"),"Treat this selection as one population, even if it mixes cell types",FALSE),
            p("Leave this off to compare one cell type within the selection. Mixing cell types can make a change in their proportions look like a change in expression."))),
        div(class="pl-line", show("input.de_example || !input.de_mix || (input.de_scope === 'all' && !output.pop_subset)",
            selectInput(ns("de_type"), "Cell type", NULL, width="185px")),
            selectInput(ns("de_ref"), "Reference",NULL,width="185px"),
            selectInput(ns("de_alt"), "Comparison",NULL,width="185px")),
        show("!input.de_example",selectInput(ns("de_origin"), "Where did the cell types come from?",
          c("Not established"="unknown", "Independently measured"="external","Inferred from this RNA matrix"="inferred"))),
        checkboxInput(ns("de_paired"), "Paired · each donor contributes both conditions", TRUE),
        checkboxInput(ns("de_merge"), "Combine different library IDs within a donor and condition · I confirm these are technical repeats", FALSE)),
      show("input.de_mode === 'conditions' || input.de_mode === 'paired'",
        numericInput(ns("de_min"), "Minimum cells per donor and group",1,min=1,step=1),
        p("Raising the minimum removes poorly represented samples from the fit. A missing cell type stays missing. Review which donors are left."),
        DT::DTOutput(ns("de_units")),
        tags$details(tags$summary("Study design and exclusions"),uiOutput(ns("de_design")))),
      uiOutput(ns("de_summary")),
      show("output.de_ready && input.de_mode === 'detection'",
        div(class="pl-line",actionButton(ns("de_show_a"),"Highlight group A"),
          actionButton(ns("de_show_b"),"Highlight group B")),
        p("This marks the same cells across views. Use Analyze highlighted cells to study just that group.")),
      div(class="pl-line", actionButton(ns("de_fit"),"Run this comparison",class="btn-primary"),
          actionButton(ns("de_cancel"),"Cancel"),show("output.de_exportable",downloadButton(ns("de_zip"),"Download results (.zip)"))),
      uiOutput(ns("de_status"),role="status")),
    show("output.de_ready",div(class="pl-card", uiOutput(ns("de_trace")), plotOutput(ns("de_plot"),height="240px",click=ns("de_point"),brush=pl_brush(ns,"de_plot")),
      uiOutput(ns("de_total")),
      show("(input.de_mode === 'conditions' && !input.de_example) || input.de_mode === 'paired'",
        actionButton(ns("de_show_sample"),"Highlight cells behind this sample")),
      DT::DTOutput(ns("de_cells")),
      tags$details(tags$summary("Which cells changed groups or sample assignments since the last comparison?"),DT::DTOutput(ns("de_delta"))))),
    div(class="pl-card",uiOutput(ns("de_help")),DT::DTOutput(ns("de_results")),
      tags$details(tags$summary("Comparison history for this capture"), DT::DTOutput(ns("de_history")))))
}

pl_research_de_server <- function(input,output,session,ctx) {
  ns <- session$ns
  reg <- ctx$registry
  conditions <- reactive(isTRUE(input$de_mode %in% c("conditions","paired")))
  engine <- reactive({
    method <- if (is.null(input$de_engine)) "edgeR" else input$de_engine
    validate(need(isTRUE(method %in% c("edgeR","DESeq2")),"Choose edgeR or DESeq2."))
    method
  })
  example <- reactive(identical(input$de_mode,"conditions") && isTRUE(input$de_example))
  toy <- reactive(pl_de_example())
  dependencies <- reactive({
    req(conditions())
    input$de_fit  # Verify again after the researcher returns from Setup.
    pl_de_packages(engine=engine())
  })
  output$de_dependencies <- renderUI({
    message <- dependencies()
    if (!is.null(message)) p(class="pl-block", message)
    else if (engine()=="DESeq2") p(class="small-muted","Sample testing is available with DESeq2 ",pl_pkg_version("DESeq2"),".")
    else p(class="small-muted","Sample testing is available with edgeR ",pl_pkg_version("edgeR"),
           ", limma ",pl_pkg_version("limma")," and statmod ",pl_pkg_version("statmod"),".")
  })
  # Import once per file. Revalidate against the current capture before any downstream use.
  sheet <- reactive({
    if (is.null(input$de_file)) return(NULL)
    tryCatch({
      if (input$de_file$size > 32*1024^2) stop("Sample sheets are limited to 32 MiB.")
      path <- input$de_file$datapath
      columns <- names(read.delim(path,nrows=0,check.names=FALSE,row.names=NULL))
      if (!all(c("capture","barcode") %in% columns) || anyDuplicated(columns))
        stop("Start from the sample sheet template. Keep capture, barcode and unique headings.")
      allowed <- columns %in% pl_de_fields
      # Parse IDs as text and skip all unrecognized values at import. Keep only the number skipped.
      value <- read.delim(path,colClasses=ifelse(allowed,"character","NULL"),
                          check.names=FALSE,row.names=NULL,na.strings="",fill=FALSE)
      list(data=value,skipped=sum(!allowed))
    },error=function(e) e)
  })
  reviewed <- reactive({
    x <- sheet()
    if (is.null(x) || inherits(x,"error")) return(x)
    tryCatch(pl_de_validate(x$data,ctx$run()),error=function(e)e)
  })
  meta <- reactive(if (is.data.frame(reviewed())) reviewed() else NULL)
  output$de_meta_status <- renderUI({
    x <- reviewed()
    if (inherits(x,"error")) return(p(class="pl-block",conditionMessage(x)))
    if (is.null(x)) return(p("No sample sheet loaded. Donor and sample differences are unknown."))
    p(nrow(x)," candidate cells matched to ",ctx$run()$settings$capture,". This verifies IDs. Check donor independence and cell type labels with the experiment records.",
      if (sheet()$skipped) strong(" Ignored ",sheet()$skipped," extra column(s). Only template fields enter comparisons and exports."))
  })
  output$de_template <- downloadHandler("sample-sheet.tsv",function(file) {
    req(isTRUE(ctx$private()))
    r <- ctx$run()
    write.table(data.frame(capture=r$settings$capture,barcode=pl_or(r$source_candidates,r$candidates),sample="",donor="",condition="",
      cell_type="",batch="",covariate=""),file,sep="\t",quote=TRUE,row.names=FALSE)
  })
  # Filters below use scientific controls, never simulated labels in other parts of Explore.
  external <- reactive({
    m <- meta()
    if (is.null(m)) return(NULL)
    m[,vapply(m,function(z) any(nzchar(z,keepNA=TRUE), na.rm=TRUE),logical(1)),drop=FALSE]
  })
  # Select by the labels actually supplied with this capture. A sheet never changes fitted values.
  pickable <- reactive(intersect(c("donor","sample","condition","batch","cell_type"),names(external())))
  output$de_can_slice <- reactive(length(pickable())>0L)
  outputOptions(output,"de_can_slice",suspendWhenHidden=FALSE)
  observeEvent(external(),{
    fields <- pickable()
    updateSelectInput(session,"de_slice",choices=fields,selected=head(fields,1))
  })
  observeEvent(list(input$de_slice,external()),{
    f <- input$de_slice
    if (!isTRUE(f %in% pickable())) return()
    updateSelectizeInput(session,"de_values",choices=sort(unique(external()[[f]])),selected=character(),server=TRUE)
  })
  # Replace the highlight or intersect with it. A missing match must never expand to the cohort.
  by_label <- function(narrow) {
    f <- input$de_slice
    m <- external()
    chosen <- input$de_values
    if (!isTRUE(f %in% pickable()) || !length(chosen) || !all(chosen %in% m[[f]]))
      return(showNotification("Choose a current label first.",type="message"))
    old <- ctx$focus()
    if (narrow && !length(old$ids)) return(showNotification("Highlight cells first.",type="message"))
    keep <- if (narrow) old$ids else ctx$run()$retained
    hits <- intersect(keep,m$barcode[m[[f]] %in% chosen])
    ctx$set_focus(hits,paste(if (narrow) "Filtered by" else "Selected by",f,paste(chosen,collapse=", ")),
                  "metadata",if (narrow) old$genes else character())
    if (!length(hits)) showNotification("No retained matches. The highlight is now empty.",type="message")
  }
  observeEvent(input$de_choose,by_label(FALSE))
  observeEvent(input$de_narrow,by_label(TRUE))
  # Groups defined before a replacement sheet could otherwise keep misleading labels.
  previous_sheet <- reactiveVal(NULL)
  observeEvent(input$de_file,{
    if (!is.null(previous_sheet()) && is.function(ctx$set_focus) && is.function(ctx$groups)) {
      ctx$set_focus(NULL)
      ctx$groups(list())
    }
    previous_sheet(input$de_file$datapath)
  },priority=30)
  # The example stays local to this tab, including its own gene selection.
  study <- reactive(if (example()) toy() else list(run=ctx$run(),meta=meta()))
  gene <- reactive(if (example()) req(input$de_gene) else req(ctx$gene()))
  observeEvent(example(), {
    if (example()) pl_select(session,"de_gene",rownames(toy()$run$raw),"Gene1")
  })
  # Keep the current biological question when QC, normalization or a re-fit refreshes the controls.
  preserve <- function(chosen,allowed,default) if (isTRUE(chosen %in% allowed)) chosen else default
  observeEvent(study()$meta, {
    m <- study()$meta
    levels <- function(z) sort(unique(z[nzchar(z)]))
    labels <- levels(m$cell_type)
    contrasts <- levels(m$condition)
    label <- preserve(input$de_type,labels,if (example()) "T" else head(labels,1))
    ref <- preserve(input$de_ref,contrasts,head(contrasts,1))
    alt <- preserve(input$de_alt,setdiff(contrasts,ref),tail(setdiff(contrasts,ref),1))
    updateSelectInput(session,"de_type",choices=labels,selected=label)
    updateSelectInput(session,"de_ref",choices=contrasts,selected=ref)
    updateSelectInput(session,"de_alt",choices=contrasts,selected=alt)
  })
  # The grouping gene must stay fixed when the researcher clicks a result to inspect another gene.
  gate_source <- reactiveVal(NULL)
  observeEvent({
    req(identical(input$de_mode,"detection"))
    list(ctx$source_token(),ctx$run()$settings$capture)
  }, {
    choices <- pl_marker_choices(ctx$run()$features)
    token <- ctx$source_token()
    current <- if (identical(token,gate_source())) input$de_gate
    selected <- preserve(current,choices,preserve(ctx$gene(),choices,unname(choices[1])))
    pl_select(session,"de_gate",choices,selected)
    gate_source(token)
  })
  # Reuse an existing sparse log layer. Selecting by counts also works before PCA.
  marker_expr <- reactive({
    expr <- ctx$active()$expr
    if (is.null(expr$log)) pl_expression(study()$run) else expr
  })
  observeEvent(ctx$graph$part(), {
    groups <- sort(unique(as.character(ctx$graph$part()$membership)))
    req(length(groups))
    a <- preserve(input$de_a,groups,head(groups,1))
    b <- preserve(input$de_b,setdiff(groups,a),"__rest__")
    updateSelectInput(session,"de_a",choices=groups,selected=a)
    updateSelectInput(session,"de_b",choices=c("All other groups"="__rest__",setNames(groups,groups)),selected=b)
  })
  # Prepare only the selected contrast. Its key changes if any underlying membership changes.
  plan <- reactive({
    r <- study()$run
    if (conditions()) {
      validate(need(!is.null(study()$meta),"Upload the sample sheet or tick Try a synthetic paired study."))
      p <- tryCatch({
        if (identical(input$de_mode,"paired")) {
          pl_de_pairs(r,study()$meta,ctx$groups()$a,ctx$groups()$b,input$de_min)
        } else {
          scope <- if (example()) "all" else pl_or(input$de_scope,"all")
          combine <- !example() && isTRUE(input$de_mix) &&
                     (scope!="all" || !is.null(r$settings$population))
          if ((!combine && !isTruthy(input$de_type)) || !isTruthy(input$de_ref) || !isTruthy(input$de_alt))
            stop("Choose two conditions and a cell type, or explicitly use a selected group as one population.")
          chosen <- pl_scope_group(r,scope,ctx$focus(),ctx$groups())
          pl_de_plan(r,study()$meta,input$de_type,input$de_ref,input$de_alt,
            isTRUE(input$de_paired),isTRUE(input$de_merge),input$de_min,
            known_single=!example() && identical(r$format,"pdc101"),selection=chosen,combine_types=combine)
        }
      },error=function(e) e)
      validate(need(!inherits(p,"error"), if (inherits(p,"error")) conditionMessage(p) else ""))
      p$origin <- if (example()) "synthetic" else if (isTRUE(p$within)) "selected" else pl_or(input$de_origin,"unknown")
      if (!example() && is.function(ctx$loaded)) {
        source <- ctx$loaded()
        if (isTRUE(source$demo) || isTRUE(source$pbmc) || isTRUE(source$pbmc1k) ||
            isTRUE(source$example_id %in% c("protein","baron")))
          p$problem <- "This example cannot establish independent replicated conditions. Upload a replicated study or try the synthetic paired example."
      }
      p$engine <- engine()
      p$key <- paste0("de-b-",pl_hash(p$run,p$ledger,p$ref,p$alt,p$type,p$paired,p$merge,p$minimum,p$origin,p$engine,
        p$selection,p$selection_genes,p$combined,p$within))
      p$question <- if (isTRUE(p$within)) paste("A versus B within donors ·",p$selection,"·",p$engine)
        else paste("Within",p$type,"cells ·",p$alt,"versus",p$ref,"·",p$engine,
                   if (!is.null(p$selection)) paste("·",p$selection) else "")
    } else if (isTRUE(input$de_mode %in% c("detection","selected"))) {
      p <- tryCatch({
        if (input$de_mode == "detection") {
          pl_detection_groups(r,input$de_gate,input$de_cutoff)
        } else {
          choice <- input$de_selection
          if (!isTRUE(choice %in% c("focus","a","ab"))) stop("Select the groups to compare.")
          groups <- ctx$groups()
          if (choice != "focus" && is.null(groups$a)) stop("Highlight a set of cells and save it as A first.")
          if (choice == "ab" && is.null(groups$b)) stop("Highlight a second set of cells and save it as B first.")
          pl_group_comparison(r,if (choice=="focus") ctx$focus() else groups$a,
                              if (choice=="ab") groups$b)
        }
      }, error=function(e) e)
      validate(need(!inherits(p,"error"), if (inherits(p,"error")) conditionMessage(p) else ""))
    } else {
      cl <- ctx$graph$part()$membership
      validate(need(length(unique(cl))>1,"Open Neighbors and click Build graph, maps and clusters. Choose a partition with two or more clusters."))
      a <- names(cl)[cl == req(input$de_a)]
      b <- if (identical(input$de_b,"__rest__")) setdiff(names(cl),a) else names(cl)[cl == req(input$de_b)]
      validate(need(length(a) && length(b) && !length(intersect(a,b)), "Choose two different groups."))
      p <- list(a=a,b=b,run=r$id,key=paste0("de-a-",pl_hash(ctx$graph$part_key(),a,b,r$id)),
                question=paste("Cluster",input$de_a,"versus",if (input$de_b=="__rest__") "the rest" else input$de_b))
    }
    if (!conditions()) {
      p$screen <- pl_or(input$de_screen,"wilcox")
      validate(need(isTRUE(p$screen %in% c("mast","wilcox")),"Choose Wilcoxon or MAST."))
      p$adjust <- identical(p$screen,"mast") && isTRUE(input$de_adjust)
      # A restored group must be re-evaluated when the scale, count layer or method changes.
      p$key <- paste0("screen-",pl_hash(p$key,r$id,p$screen,p$adjust,marker_expr()$target))
      if (p$screen=="mast") p$engine <- "MAST"
    }
    p
  })
  # Highlighting a group never changes its definition or starts a fit.
  highlight <- function(side) {
    req(identical(input$de_mode,"detection"))
    x <- plan()
    label <- if (side == "a") paste0(" ≥ ",x$cutoff) else " = 0"
    ctx$set_focus(x[[side]],paste0(x$label,label," UMIs"),"detection",x$gate)
  }
  observeEvent(input$de_show_a,highlight("a"))
  observeEvent(input$de_show_b,highlight("b"))
  output$de_ready <- function(...) !is.null(tryCatch(plan(),error=function(e) NULL))
  outputOptions(output,"de_ready",suspendWhenHidden=FALSE)
  output$de_summary <- renderUI({
    p <- plan()
    if (!conditions() && !is.null(p$origin)) {
      r <- study()$run
      depth <- function(ids) fmt(stats::median(r$metrics$total[match(ids,r$metrics$barcode)]))
      return(tagList(strong(p$question),
        tags$p("A · ",length(p$a)," cells. B · ",length(p$b)," cells. Left out · ",p$omitted," retained cells."),
        tags$p("Median original total per cell · A ",depth(p$a)," · B ",depth(p$b),
          ". Recovering more RNA makes detection easier. A zero can mean we missed the gene."),
        if (length(p$exclude)) tags$p("We leave the gene used to select cells out of the ranking. It still contributes to each cell’s total."),
        if (identical(r$settings$correction,"unknown")) tags$p("Prior correction is unknown. Verify the input counts before interpreting detections."),
        if (min(length(p$a),length(p$b)) < 5L) tags$p("At least one group has fewer than five cells. A single observation can move its average substantially."),
        tags$p("These observations describe the selected cells. A difference could reflect cell types, samples or capture. Testing a treatment requires independent samples.")))
    }
    if (!conditions()) return(p_tag(p$question,length(p$a),length(p$b)))
    n <- unname(p$donors)
    cells <- function(group) sum(p$units$cells[p$units$status=="Included" & p$units$condition==group])
    tagList(strong(p$question),
       if (isTRUE(p$combined)) tags$p("Different cell types can enter this comparison. A difference can come from their proportions."),
       if (length(p$selection_genes)) tags$p("Genes used to select cells are excluded from testing · ",paste(p$selection_genes,collapse=", "),". Other results can still reflect how you selected the cells."),
       if (!is.null(p$selection) || !is.null(study()$run$settings$population)) tags$p("Only selected cells contribute counts. A sample without those cells has no coverage. If you chose cells using these genes, treat condition differences as exploratory and check the full population."),
       tags$p(sprintf("Donors contributing · %s %s (%s cells) · %s %s (%s cells). ",
         p$ref,n[1],cells(p$ref),p$alt,n[2],cells(p$alt)),
       if (p$paired) "Only complete pairs are linked. Each donor counts once per condition." else "Each donor should appear in only one condition."),
       tags$p(switch(p$origin,
         selected="The groups are your saved selections. The pairing checks consistency across donors. Verify markers independently.",
         inferred="These RNA-derived labels reuse the tested signal. Interpret condition effects as exploratory.",
         external="Labels are declared independent. Verify their source and sample alignment.",
         synthetic="Simulated cell identities. This exercise does not provide biological evidence.",
         "The source of the labels is unknown. They may reuse the RNA signal being tested.")),
       if (!is.null(p$problem)) tags$p(class="pl-block","Descriptive only. ",p$problem))
  })
  p_tag <- function(question,n,m) tagList(strong(question),tags$p("A includes ",n," cells. B includes ",m," cells. Both include zero counts. After reclustering, check the cells in each group. A cluster number can refer to a different set of cells."))
  output$de_design <- renderUI({
    req(conditions()); x <- req(tryCatch(plan(),error=function(e) NULL))
    tagList(p("Each column describes a source of variation. The last column is 1 for ",x$alt," and 0 for ",x$ref,
      ". The condition effect compares those groups accounting for the other columns."),
      if (length(x$omitted)) p("Constant or absorbed by the paired donor terms · ",paste(x$omitted,collapse=", ")),
      if (!is.null(x$design)) tags$pre(paste(capture.output(print(head(x$design,20))),collapse="\n")),
      tags$pre(paste(capture.output(print(table(x$ledger$status))),collapse="\n")))
  })

  # One explicit Run action starts one cancellable job. A stale result is never displayed.
  key <- reactiveVal(NULL)
  previous <- reactiveVal(NULL)
  changes <- reactiveVal(NULL)
  history <- reactiveVal(data.frame())
  unit <- reactiveVal(NULL)
  observeEvent(ctx$source_token(), {
    key(NULL); previous(NULL); changes(NULL); history(data.frame()); unit(NULL)
  },ignoreInit=TRUE)
  current <- reactive({
    if (!identical(key(),plan()$key)) return(NULL)
    reg$get(key())
  })
  observe({
    k <- key()
    if (is.null(k)) return()
    state <- if (reg$running(k)) "Running" else if (!is.null(reg$get(k))) "Complete" else reg$failure(k)$reason
    if (length(state)) isolate({
      h <- history()
      if (nrow(h) && tail(h$key,1)==k && tail(h$status,1)!=state) {
        h$status[nrow(h)] <- state
        history(h)
      }
    })
  })
  output$de_exportable <- function(...) isTRUE((example() || ctx$private()) && !is.null(tryCatch(current(),error=function(e)NULL)))
  outputOptions(output,"de_exportable",suspendWhenHidden=FALSE)
  record <- function(x, state) {
    history(rbind(history(),data.frame(question=x$question,run=x$run,key=x$key,
      type=if (example()) "synthetic" else "imported",status=state, mode=input$de_mode,
      labels=pl_or(x$origin,"RNA-derived clusters"),capture=study()$run$settings$capture,
      paired=isTRUE(x$paired),merge=isTRUE(x$merge),minimum=pl_or(x$minimum,NA),
      design=paste(colnames(x$design),collapse=" + "),seed=if (example()) 42L else NA_integer_,
      R=as.character(getRversion()),engine=pl_or(x$engine,"Wilcoxon ranks"),
      version=if (!is.null(x$engine)) pl_pkg_version(x$engine) else NA_character_,time=as.character(Sys.time()))))
  }
  observeEvent(input$de_fit, {
    x <- plan()
    if (conditions() && is.null(x$problem)) x$problem <- dependencies()
    if (!is.null(x$problem)) {
      record(x,paste("Blocked",x$problem))
      return(showNotification(x$problem,type="warning"))
    }
    if (reg$running(key())) return(showNotification("Cancel the previous comparison first."))
    r <- study()$run
    if (conditions()) {
      fun <- "pl_de_fit"
      args <- list(counts=pl_de_test_counts(x),design=x$design,engine=x$engine)
      ids <- x$ledger[x$ledger$status=="Included",c("barcode","sample","donor","condition","cell_type")]
    } else {
      fun <- if (identical(x$screen,"mast")) "pl_de_mast" else "pl_de_marker"
      # Send only the comparison columns to the worker. The definitions stay on the original layer.
      include <- c(x$a,x$b)
      args <- list(raw=r$raw[,include,drop=FALSE], logged=marker_expr()$log[,include,drop=FALSE],
                   a=x$a,b=x$b,exclude=x$exclude)
      if (identical(x$screen,"mast")) args$adjust <- x$adjust
      ids <- data.frame(barcode=c(x$a,x$b),unit=rep(c("A","B"),c(length(x$a),length(x$b))))
    }
    old <- previous()
    delta <- NULL
    if (identical(old$capture,r$settings$capture) && identical(old$mode,input$de_mode) &&
        identical(old$example,example())) delta <- pl_de_membership_change(old$ids,ids)
    changes(delta)
    previous(list(ids=ids,capture=r$settings$capture,mode=input$de_mode,example=example()))
    reg$discard(key())
    key(x$key)
    record(x,"Running")
    reg$run(fun,args,x$key,x$question,pl_backend_mode())
  })
  observeEvent(input$de_cancel, if (reg$running(key())) reg$cancel(key()))
  output$de_status <- renderUI({
    k <- key()
    if (is.null(k)) return(p("Choose groups and inspect the cells below before running."))
    if (reg$running(k)) return(p("Calculating the previous request. Cancel to stop without changing the analysis."))
    if (!identical(k,plan()$key)) return(p("Inputs changed. Run again to see a matching comparison."))
    fail <- reg$failure(k)
    if (length(fail)) return(p(class="pl-block",fail$reason))
    a <- current()
    if (is.null(a)) return(p("Run again to see results for this analysis."))
    p("Complete · ", if (conditions()) paste(a$engine,a$version,"·",sum(is.finite(a$table$PValue)),"tested") else if (identical(plan()$screen,"mast"))
        paste("MAST",attr(a,"mast")$version,"·",sum(is.finite(a$cell_p)),"of",nrow(a),"eligible")
        else paste("Wilcoxon ·",nrow(a))," genes. ",
      if (!example() && !ctx$private()) "For the private ZIP check Include real barcodes in Compare & export.")
  })
  output$de_history <- DT::renderDT(DT::datatable(history(),rownames=FALSE,options=list(scrollX=TRUE,pageLength=5)))
  output$de_delta <- DT::renderDT({
    validate(need(identical(key(),plan()$key),"Run the current comparison before checking membership changes."))
    validate(need(!is.null(changes()),"Run two comparisons of the same kind on this capture to see membership changes."))
    DT::datatable(changes(),rownames=FALSE)
  })

  # Keep absent populations visible in the sample ledger but off the plot.
  samples <- reactive({
    req(conditions())
    x <- req(tryCatch(plan(), error=function(e)NULL))
    z <- x$units
    fit <- current()
    if (!is.null(fit)) {
      f <- fit$factors[match(z$unit,fit$factors$unit),]
      # Only show the fitted engine's own scaling columns for the matching donor rows.
      for (field in setdiff(names(f),"unit")) z[[field]] <- f[[field]]
    }
    z[,c("unit",setdiff(names(z),"unit"))]
  })
  output$de_units <- DT::renderDT(pl_dt(samples(),ns("de_sample_pick"),plan()$key,"sample",page=6))
  observeEvent(input$de_sample_pick,{
    ev <- input$de_sample_pick
    req(conditions(),identical(ev$run,plan()$key),ev$id %in% samples()$unit)
    unit(ev$id)
  })
  # A selected gene is inspectable even when it was filtered out of the statistical test.
  dots <- reactive({
    x <- plan()
    g <- gene()
    r <- study()$run
    req(g %in% rownames(r$raw))
    if (!conditions()) {
      ids <- c(x$a,x$b)
      groups <- rep(c("A","B"),c(length(x$a),length(x$b)))
      m <- meta()
      data.frame(id=ids,group=groups,raw=as.numeric(r$raw[g,ids]),y=as.numeric(marker_expr()$log[g,ids]),
                 sample=if (!is.null(m)) m$sample[match(ids,m$barcode)] else "")
    } else {
      z <- samples()
      u <- z[z$status=="Included",,drop=FALSE]
      raw <- as.numeric(x$counts[g,u$unit,drop=FALSE])
      data.frame(id=u$unit,group=u$condition,raw=raw,y=1e6*raw/u$total,donor=u$donor,link_pair=u$link_pair)
    }
  })
  plotted <- reactive({
    d <- dots()
    req(nrow(d))
    x <- plan()
    d$x <- match(d$group,if (conditions()) c(x$ref,x$alt) else c("A","B"))
    # Fixed horizontal offsets separate dots without changing the measured y values.
    d$x <- d$x + ave(d$x,d$x,FUN=function(z) if (length(z)==1) 0 else seq(-.15,.15,length.out=length(z)))
    d
  })
  output$de_trace <- renderUI({
    d <- dots()
    x <- plan()
    if (!conditions()) {
      observed <- vapply(c("A","B"),function(k) sprintf("%s · %d/%d detected",k,
        sum(d$raw[d$group==k]>0),sum(d$group==k)),character(1))
      f <- study()$run$features
      label <- if (!is.null(f)) names(pl_marker_choices(f[match(gene(),f$feature_id),,drop=FALSE])) else gene()
      return(tagList(h4(label," · ",paste(observed,collapse=" · ")),
        if (gene() %in% x$exclude) p("This is a gene you used to pick the cells. Choose a different Gene above to investigate what else changes."),
        p("Each dot is one cell in A or B. Height shows natural log expression after scaling to ",
          fmt(marker_expr()$target), if (identical(study()$run$settings$artifact$layer,"corrected"))
            " using corrected estimates." else " using the input counts.",
          " We use the same log scale even when PCA uses another transform. Compare the whole spread, including zeros. A detection is an original count above zero. Click a dot or row to trace the cell. Drag around cells to highlight them. Left and right offsets within a group only separate overlapping dots."),
        if (any(nzchar(d$sample))) tags$details(tags$summary("Detection in each sample"),
          DT::DTOutput(ns("de_by_sample")))))
    }
    tagList(h4(gene()," · does one donor drive the pattern?"),
      p(if (any(x$units$pair_status=="Unresolved repeats"))
          "Each dot represents a library. Repeated libraries from one person are not independent donors. "
        else if (isTRUE(x$within)) "Each dot represents one saved group for one donor. " else "Each dot represents one donor in one condition. ",
        "Height is the gene’s original count per million counts in that population. Horizontal offsets separate overlapping points. ",
        if (x$paired) "A line connects the two observations for one donor. Incomplete pairs and unresolved repeats stay separate. ",
        "Click a dot or sample row to inspect its cells. A missing dot means missing coverage or exclusion."),
      p("These measured shares stay the same when you switch methods. The fitted ",x$engine,
        " effect can differ after scaling and adjustment. A change within a cell type is separate from a change in its abundance."))
  })
  output$de_by_sample <- DT::renderDT({
    req(!conditions())
    d <- dots()
    z <- aggregate(cbind(detected=as.integer(d$raw>0),cells=rep(1,nrow(d))),d[c("sample","group")],sum)
    DT::datatable(z,rownames=FALSE)
  })
  comparison_plot <- renderPlot({
    z <- plotted(); x <- plan()
    keep <- is.finite(z$y)
    req(any(keep))
    groups <- if (conditions()) c(x$ref,x$alt) else c("A","B")
    graphics::par(mar=c(3,5,1,1))
    graphics::plot(z$x,z$y,type="n",xlim=c(.65,2.35),xaxt="n",xlab="",
       ylab=if (conditions()) "Raw counts per million" else "Scaled log expression")
    graphics::axis(1,1:2,groups)
    if (conditions() && x$paired) {
      paired <- z[z$link_pair,,drop=FALSE]
      for (pair in split(paired,paired$donor))
        if (nrow(pair)==2 && length(unique(pair$group))==2L)
          graphics::lines(pair$x,pair$y,col="#8aa4b8")
    }
    selected <- if (conditions()) unit() else ctx$barcode()
    graphics::points(z$x,z$y,pch=16,col=ifelse(z$id %in% selected,"#CC5216","#11696ba0"))
  })
  output$de_plot <- pl_region_output(input,"de_plot",ctx,comparison_plot,function() {
    if (conditions()) return(NULL)  # Donor-level dots are not cells.
    d <- plotted()
    pl_region_points(d$id,d$x,d$y,paste("Cell comparison for",gene()),union(plan()$exclude,gene()))
  })
  observeEvent(input$de_point,{
    d <- nearPoints(plotted(),input$de_point,xvar="x",yvar="y",maxpoints=1)
    if (nrow(d)) {
      if (conditions()) unit(d$id[1]) else ctx$pick(barcode=d$id[1])
    }
  })
  cells <- reactive({
    x <- plan()
    if (!conditions()) {
      d <- dots()
      rows <- data.frame(barcode=d$id,group=d$group,sample=d$sample,raw=d$raw,log_value=d$y)
      if (!is.null(x$gate)) rows$grouping_UMIs <- as.numeric(study()$run$raw[x$gate,d$id])
      return(rows)
    }
    u <- unit()
    if (!isTRUE(u %in% x$units$unit)) u <- head(colnames(x$counts),1)
    req(length(u))
    d <- x$ledger[x$ledger$status=="Included" & x$ledger$unit==u,,drop=FALSE]
    data.frame(barcode=d$barcode,sample=d$sample,unit=d$unit,raw=as.numeric(study()$run$raw[gene(),d$barcode]))
  })
  observeEvent(input$de_show_sample,{
    req(conditions(), !example())
    d <- cells()
    if (!nrow(d)) return(showNotification("Choose a sample with contributing cells.",type="message"))
    ctx$set_focus(d$barcode,paste("Contributing cells in",d$unit[1]),"sample")
  })
  output$de_total <- renderUI({
    if (!conditions()) return(NULL)
    d <- cells()
    if (!nrow(d)) return(p("No contributing cells here. Select a sample marked Included."))
    p(strong(gene()," · ",d$unit[1])," · ",fmt(sum(d$raw))," original counts from ",nrow(d)," cells. The rows below add to that total.")
  })
  output$de_cells <- DT::renderDT(pl_dt(cells(),ns("de_cell_pick"),plan()$key,page=4))
  observeEvent(input$de_cell_pick,{
    e <- input$de_cell_pick
    req(!example(),identical(e$run,plan()$key),e$id %in% cells()$barcode)
    ctx$pick(barcode=e$id)
  })

  results <- reactive({
    z <- req(tryCatch(current(),error=function(e)NULL))
    if (conditions()) z <- z$table
    f <- study()$run$features
    if (!is.null(f)) z <- data.frame(gene=z$gene,name=f$name[match(z$gene,f$feature_id)],z[,-1,drop=FALSE])
    z
  })
  output$de_help <- renderUI({
    z <- results()
    tagList(h4(if (conditions()) "Sample-level differences" else "Exploratory markers"),
      if (identical(plan()$screen,"mast")) {
        info <- attr(current(),"mast")
        row <- z[z$gene==gene(),,drop=FALSE]
        tagList(
          p("Each coefficient compares A with B. Positive means higher in A. The detection column uses log odds. The amount column uses the mean log2 value among cells above zero."),
          if (nrow(row) && is.finite(row$cell_p)) p(sprintf("%s · detection log odds %+.3f. Amount among detections %+.3f.",gene(),row$detection_log_odds,row$positive_log2),
            if (row$detection_log_odds*row$positive_log2<0) strong(" These two patterns point in opposite directions.")),
          p(length(info$unfit)," genes fell outside this screen, including selection genes. ",sum(is.na(z$cell_p))," eligible genes lacked a stable fit. ",
            if (info$adjust) "We accounted for how many genes were detected per cell." else "The model uses group alone."),
          tags$details(tags$summary("How does MAST combine these questions?"),
            p("MAST fits a yes/no model for detection and a second model for positive log expression. It tests whether including A or B improves their joint fit. We use the same log layer as the dots, divided by ln(2). Detections in this model refer to that layer. The raw detection fractions still count original UMIs."),
            p("cell_p is a likelihood ratio test treating cells as independent. cell_BH adjusts the finite cell-level values across eligible genes. Shared donors and selection on expression can make both look too convincing. Neither measures a replicated treatment effect."),
            tags$a(href="https://doi.org/10.1186/s13059-015-0844-5",target="_blank",rel="noopener","Finak and colleagues · MAST")))
      },
      pl_de_interpret(z,gene(),dots(),plan(),conditions()),
      p("Click a gene row to inspect its measurements above. ",
        if (!gene() %in% c(z$gene,plan()$exclude)) "The selected gene was not tested. No effect is implied by its absence."),
      if (conditions()) tagList(
        p(strong(current()$engine," ",current()$version," · ",current()$normalization),
          " · ",length(current()$excluded)," genes removed before fitting. ",
          sum(!is.finite(z$PValue))," remaining genes without a reported p-value."),
        p("A logFC of +1 means twice the modeled relative expression in ",plan()$alt," compared with ",plan()$ref,
          ". The p-value measures compatibility with no difference. FDR applies Benjamini–Hochberg adjustment to ",
          sum(is.finite(z$PValue))," available p-values for this cell type and contrast. It excludes other contrasts and methods."),
        tags$details(tags$summary("From raw totals to the condition test"),
          if (current()$engine=="DESeq2") tagList(
            p("DESeq2 omits all-zero genes. It estimates size factors using ",current()$positive_genes,
              " genes with counts in every sample. Divide each gene count by its sample size factor to compare values. Their average across samples is baseMean."),
            p("lfcSE is the standard error of the unshrunk log2 change. A larger value means more uncertainty. Wald divides logFC by that error to test for a change in either direction. The fitted trend for donor variability was ",current()$dispersion,"."),
            p("Independent filtering is off. The default Cook’s check may withhold a p-value for an influential sample where replication permits. Counts are never replaced. Inspect the dots even when no values are missing."))
          else tagList(
            p("edgeR removes poorly measured genes with filterByExpr. Its TMM factor limits the impact of dominant genes. The filtered total multiplied by this factor is the effective library size for scaling."),
            p("A quasi-likelihood model allows biological variation between donors. F is the test statistic and df gives the denominator degrees of freedom.")),
          p("The last design column specifies comparison minus reference. Check whether the trend survives across donors. Labels inferred from the same genes can bias results.")))
      else p("Detected fractions use original counts. The difference is the A minus B mean of log values including zeros. AUC is the chance that a random cell from A ranks above a random cell from B, with half credit for ties. This ranking describes the two groups and does not test for treatment effects."))
  })
  output$de_results <- DT::renderDT({
    z <- results()
    pl_dt(z,ns("de_row"),plan()$key,"gene",digits=which(vapply(z,is.numeric,logical(1))))
  })
  observeEvent(input$de_row,{
    e <- input$de_row
    req(identical(e$run,plan()$key),e$id %in% results()$gene)
    if (example()) updateSelectizeInput(session,"de_gene",selected=e$id) else ctx$pick(gene=e$id)
  })
  output$de_zip <- downloadHandler("singlecell-comparison.zip",function(file) {
    req(example() || isTRUE(ctx$private()))
    x <- plan()
    pl_de_export(file,x,results(),current(),study()$run,history(),changes(),example(),isTRUE(ctx$private()),
      if (identical(x$screen,"mast")) marker_expr()$log)
  })
  external
}

# Only explicitly authorized private exports or synthetic examples include identifying rows.
pl_de_export <- function(file,x,results,fit,r,history,changes,example,private=FALSE,logged=NULL) {
  if (!isTRUE(private) && !(isTRUE(example) && identical(r$settings$capture,"synthetic")))
    stop("Private export is off. Check Include real barcodes in Compare & export to authorize this download.")
  out <- tempfile("study-")
  dir.create(out)
  on.exit(unlink(out,recursive=TRUE))
  csv <- function(df, name) write.csv(df,file.path(out,paste0(name,".csv")),row.names=FALSE)
  csv(results,"genes")
  # Synthetic exports are public teaching material. Never include imported attempts or IDs.
  type <- if (example) "synthetic" else "imported"
  csv(history[history$type == type,,drop=FALSE],"attempts")
  if (!is.null(changes) && !example) csv(changes,"changed-cells")
  writeLines(c(if (example) "Synthetic exercise, seed 42. No biological evidence." else "Private study. Do not redistribute identifiers.",
    x$question, paste("Source",r$settings$capture),paste("Run",r$id),capture.output(sessionInfo())),file.path(out,"study.txt"))
  if (!is.null(x$design)) {
    csv(x$ledger[,c(pl_de_fields,if (isTRUE(x$within)) "group","unit","status"),drop=FALSE],"cell-inclusion")
    csv(x$units,"coverage")
    csv(fit$factors,"factors")
    csv(data.frame(gene=fit$excluded),"genes-filtered-out")
    csv(data.frame(unit=rownames(x$design),x$design,check.names=FALSE),"design")
    writeLines(c(paste("Engine",fit$engine,fit$version),paste("Scaling",fit$normalization),
                 paste("Filter",fit$filter),paste("Dispersion",fit$dispersion),
                 paste("Benjamini-Hochberg family",sum(is.finite(fit$table$PValue)),"finite p-values for this cell type and contrast")),
               file.path(out,"method.txt"))
    if (length(x$selection_genes)) csv(data.frame(gene=x$selection_genes),"selection-genes-excluded")
    saveRDS(list(counts=pl_de_test_counts(x),design=x$design,engine=fit$engine,version=fit$version),file.path(out,"samples.rds"))
    writeLines(c("# Run after extracting the ZIP and opening this folder in R.",
                 "library(Matrix)", "x <- readRDS('samples.rds')",
                 sprintf("stopifnot(identical(x$engine,'%s'))",fit$engine),
                 "stopifnot(requireNamespace(x$engine,quietly=TRUE),as.character(getNamespaceVersion(x$engine))==x$version)",
                 "pl_de_packages <- ", deparse(pl_de_packages),
                 if (fit$engine=="DESeq2") c("pl_de_wald <- ",deparse(pl_de_wald)),
                 "pl_de_fit <- ", deparse(pl_de_fit), "result <- pl_de_fit(x$counts,x$design,x$engine)",
                 "write.csv(result$table,'replayed.csv',row.names=FALSE)"),file.path(out,"replay.R"))
  } else {
    groups <- data.frame(barcode=c(x$a,x$b),group=rep(c("A","B"),c(length(x$a),length(x$b))))
    if (!is.null(x$origin)) {
      # Include omitted cells so a raised cutoff can be reproduced without mislabelling them as zero.
      ids <- r$retained
      groups <- data.frame(barcode=ids,group=ifelse(ids %in% x$a,"A",ifelse(ids %in% x$b,"B","omitted")),
        original_total=r$metrics$total[match(ids,r$metrics$barcode)])
      if (!is.null(x$gate)) groups$grouping_UMIs <- as.numeric(r$raw[x$gate,ids])
      csv(data.frame(source=x$origin,rule=x$question,gene=pl_or(x$gate,""),minimum_A=pl_or(x$cutoff,NA),
        excluded_from_ranking=paste(x$exclude,collapse="|"),target=r$target,layer=pl_or(r$settings$artifact$layer,"input"),
        expression="ln(1 + gene count / cell total * target)",run=r$id,key=x$key),"selection")
    }
    csv(groups,"groups")
    if (identical(x$screen,"mast")) {
      info <- attr(fit,"mast")
      ids <- info$detection$wellKey
      g <- setdiff(rownames(logged),info$unfit)
      csv(data.frame(gene=info$unfit),"genes-outside-screen")
      saveRDS(list(y=logged[g,ids,drop=FALSE]/log(2),design=info$detection,
                   formula=info$formula,version=info$version),file.path(out,"mast.rds"))
      writeLines(c("Cell-level comparison only. Cells sharing a donor are not independent biological replicates.",
        "Five detections and two zero observations per group are required. Selection genes are omitted.",
        "The joint test uses log2(1 + scaled expression). Inspect both coefficients and the donor labels.",
        paste("Formula",info$formula),paste("MAST",info$version)),file.path(out,"method.txt"))
      writeLines(c("x <- readRDS('mast.rds')",
        "stopifnot(as.character(packageVersion('MAST'))==x$version)",
        "y <- as.matrix(x$y)","sc <- MAST::FromMatrix(y,x$design,data.frame(primerid=rownames(y)))",
        "fit <- MAST::zlm(as.formula(x$formula),sc,parallel=FALSE)",
        "z <- MAST::lrTest(fit,'inA',parallel=FALSE)",
        "p <- z[,'hurdle','Pr(>Chisq)']",
        "ok <- rowSums(fit@converged)==2 & z[,'hurdle','df']==2 & is.finite(p) & is.finite(fit@coefC[,'inA']) & is.finite(fit@coefD[,'inA'])",
        "ok[is.na(ok)] <- FALSE","p[!ok] <- NA",
        "out <- data.frame(gene=rownames(y),detection_log_odds=fit@coefD[,'inA'],positive_log2=fit@coefC[,'inA'],cell_p=p,cell_BH=NA_real_)",
        "out[!ok,2:3] <- NA","out$cell_BH[ok] <- p.adjust(p[ok],'BH')",
        "write.csv(out,'replayed.csv',row.names=FALSE)"),file.path(out,"replay.R"))
    }
  }
  zip::zip(file,files=list.files(out),root=out)
}
