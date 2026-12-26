# A single shared highlight links the plots to an explicit comparison or a separate analysis.
# Buttons stay mounted so redrawing a plot cannot trigger an old button click.
pl_population_ui <- function(ns) {
  show <- function(test, ...) conditionalPanel(test, ..., ns=ns)
  show("output.pop_focused || output.pop_saved",
    div(class="pl-card",
      uiOutput(ns("pop_summary"),role="status"),
      show("output.pop_focused",
        div(class="pl-line",
          actionButton(ns("pop_save_a"),"Save as A"),actionButton(ns("pop_save_b"),"Save as B"),
          actionButton(ns("pop_rest"),"Compare with rest"),
          actionButton(ns("pop_conditions"),"Compare conditions here"),
          show("output.pop_a",actionButton(ns("pop_add_a"),"Add highlight to A")),
          show("!output.pop_subset",actionButton(ns("pop_use"),"Analyze highlighted cells",class="btn-primary")),
          actionLink(ns("pop_clear"),"Clear highlight"))),
      show("output.pop_saved",
        div(class="pl-line",
          show("output.pop_a",actionButton(ns("pop_show_a"),"Show A")),
          show("output.pop_b",actionButton(ns("pop_show_b"),"Show B")),
          show("output.pop_a && output.pop_b",actionButton(ns("pop_pair"),"Compare A and B"),
            actionButton(ns("pop_donors"),"Compare A and B within donors")),
          actionLink(ns("pop_forget"),"Clear saved groups"))),
      tags$details(tags$summary("What changes when I use these cells?"),
        p("A highlight marks cells on the plots. Save A, then highlight and save B. Saving again replaces that group for this session. Add highlight to A combines the two lists and counts each cell once. The groups keep their cell IDs when you redraw the map. Changing which cells pass quality control clears them."),
        p("Compare conditions here uses the highlighted cells in each donor. Compare A and B within donors asks whether the two saved groups differ consistently within the same samples. Both need a sample sheet."),
        p("Compare with rest keeps the current analysis. Analyze highlighted cells opens just those cells with the original quality decisions. Run through PCA and rebuild the graph to find patterns within the subset. Return to previous analysis brings the full group back."))))
}

# Use the same observations for the bars and for the selection, including zeros.
pl_population_plot <- function(ns, key, height) {
  plotOutput(ns(key), height=height,click=ns(paste0(key,"_click")),
    brush=brushOpts(id=ns(paste0(key,"_brush")),direction="x",delay=180,resetOnNew=TRUE))
}

# Draw a narrower inset so the original height and orange single-cell bar stay visible.
pl_hist_highlight <- function(plot,bins,ids) {
  v <- attr(bins,"measurements")
  if (!length(ids) || !length(v)) return(plot)
  breaks <- c(bins$lower,tail(bins$upper,1))
  chosen <- v[names(v) %in% ids]
  pieces <- findInterval(chosen,breaks,rightmost.closed=TRUE)
  marks <- data.frame(left=bins$lower+diff(breaks)*.14,right=bins$upper-diff(breaks)*.14,
                      selected=tabulate(pieces,nbins=nrow(bins)))
  plot + ggplot2::geom_rect(data=marks[marks$selected>0,,drop=FALSE],inherit.aes=FALSE,
    ggplot2::aes(xmin=left,xmax=right,ymin=0,ymax=selected),fill="#5e3696")
}

# A dragged band selects exact values along x. A click selects everyone counted in one bar.
pl_hist_events <- function(input, key, bins, click, ctx, label, trace=FALSE) {
  force(key)
  mark <- function(ids,lo,hi,closed) {
    kept <- intersect(ids,ctx$run()$retained)
    # Never let a previous selection stand in for an empty or excluded range.
    if (!length(kept)) {
      ctx$set_focus(NULL)
      return(showNotification("No retained cells in this range. The previous highlight is clear.",type="message"))
    }
    if (length(kept)<length(ids))
      showNotification(paste(length(ids)-length(kept),"excluded by quality control. Only retained cells are highlighted."),type="message")
    what <- paste0(label()," [",format(lo,digits=5),", ",format(hi,digits=5),if (closed) "]" else ")")
    ctx$set_focus(kept,what,"histogram",if (trace) ctx$gene() else character())
  }
  observeEvent(input[[paste0(key,"_click")]], {
    x <- input[[paste0(key,"_click")]]$x
    b <- bins()
    bar <- bin_at(b,x)
    click(list(key=key,x=x))
    if (!is.null(bar)) mark(pl_bin_ids(b,x),bar$lower,bar$upper,bar$upper==max(b$upper))
  })
  observeEvent(input[[paste0(key,"_brush")]], {
    region <- input[[paste0(key,"_brush")]]
    req(is.finite(region$xmin),is.finite(region$xmax))
    click(NULL)
    mark(pl_range_ids(bins(),region$xmin,region$xmax),region$xmin,region$xmax,TRUE)
  })
}

pl_population_server <- function(input,output,session,ctx) {
  focus <- ctx$focus
  slots <- ctx$groups
  # Reset saved IDs if the capture, layer or retained cells change. A new view alone is harmless.
  observeEvent(pl_group_source(ctx$run()), {
    source <- pl_group_source(ctx$run())
    if (length(focus()$ids) && !identical(focus()$source,source)) ctx$set_focus(NULL)
    saved <- slots()
    if (length(saved)) slots(Filter(function(x) identical(x$source,source),saved))
  },priority=35)
  output$pop_focused <- reactive(length(focus()$ids)>0L)
  output$pop_saved <- reactive(length(slots())>0L)
  output$pop_a <- reactive(!is.null(slots()$a))
  output$pop_b <- reactive(!is.null(slots()$b))
  output$pop_subset <- reactive(!is.null(ctx$run()$settings$population))
  for (field in c("pop_focused","pop_saved","pop_a","pop_b","pop_subset"))
    outputOptions(output,field,suspendWhenHidden=FALSE)
  output$pop_summary <- renderUI({
    describe <- function(name,x) {
      if (length(x$ids)) div(strong(name," · ",fmt(length(x$ids))," cells")," · ",x$label)
    }
    tagList(describe("Highlighted",focus()),describe("Saved A",slots()$a),describe("Saved B",slots()$b))
  })
  # Reject a stale or overlapping comparison before switching tabs.
  act <- function(code) tryCatch(force(code),error=function(e) {
    if (!inherits(e,"shiny.silent.error")) showNotification(conditionMessage(e),type="warning")
  })
  save_group <- function(which) {
    saved <- slots()
    saved[[which]] <- pl_check_group(ctx$run(),focus())
    slots(saved)
  }
  compare <- function(choice) {
    if (choice=="ab") {
      if (is.null(slots()$b)) stop("Save group B first.")
      pl_group_comparison(ctx$run(),slots()$a,slots()$b)
    } else pl_group_comparison(ctx$run(),focus())
    updateRadioButtons(session,"de_mode",selected="selected")
    updateSelectInput(session,"de_selection",selected=choice)
    updateTabsetPanel(session,"pill",selected="Differential expression")
  }
  observeEvent(input$pop_save_a,act(save_group("a")))
  observeEvent(input$pop_save_b,act(save_group("b")))
  observeEvent(input$pop_add_a,act({
    saved <- slots()
    saved$a <- pl_union_groups(ctx$run(),saved$a,focus(),"Combined highlights")
    slots(saved)
  }))
  observeEvent(input$pop_conditions,act({
    pl_check_group(ctx$run(),focus())
    updateCheckboxInput(session,"de_example",value=FALSE)
    updateCheckboxInput(session,"de_mix",value=FALSE)
    updateSelectInput(session,"de_scope",selected="focus")
    updateRadioButtons(session,"de_mode",selected="conditions")
    updateTabsetPanel(session,"pill",selected="Differential expression")
  }))
  observeEvent(input$pop_donors,act({
    pl_group_comparison(ctx$run(),slots()$a,slots()$b)
    updateRadioButtons(session,"de_mode",selected="paired")
    updateTabsetPanel(session,"pill",selected="Differential expression")
  }))
  observeEvent(input$pop_show_a,act(focus(pl_check_group(ctx$run(),slots()$a))))
  observeEvent(input$pop_show_b,act(focus(pl_check_group(ctx$run(),slots()$b))))
  observeEvent(input$pop_clear,ctx$set_focus(NULL))
  observeEvent(input$pop_forget,slots(list()))
  observeEvent(input$pop_rest,act(compare("focus")))
  observeEvent(input$pop_pair,act(compare("ab")))
  observeEvent(input$pop_use,act({
    g <- pl_check_group(ctx$run(),focus())
    ctx$adopt(list(kind="Selected cells",group=g,name=g$label,created=as.character(Sys.time())))
  }))
}
