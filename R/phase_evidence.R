# Evidence is descriptive. Nothing here changes the data or selects a winning method.
pl_num <- function(x) sprintf("%.17g",x)
pl_measure <- function(r,g,b,a=NULL) {
  j <- match(b,r$metrics$barcode)
  raw <- as.numeric(r$raw[g,b])
  n <- if(!is.na(j))r$metrics$total[j] else sum(r$raw[,b])
  kept <- b %in% r$retained
  # Keep the original observation for the trace. Use the active layer for the actual calculation.
  input <- if(kept) as.numeric(r$branch[g,b]) else raw
  # Sum over the same count layer as the numerator, including genes outside the PCA set.
  if(kept) n <- unname(r$totals[b])
  # Compute ln(1 + count × target / depth). Removed cells have no normalized value.
  value <- if(kept) log1p(input*(r$target/n)) else NA_real_
  list(id=pl_or(a$id,r$id),gene=g,barcode=b,raw=raw,input=input,denominator=n,target=r$target,
       retained=kept,log=value,units="natural log of 1 + scaled count",
       work=if(kept) sprintf("ln(1 + %s × (%s / %s)) = %s",pl_num(input),pl_num(r$target),pl_num(n),pl_num(value))
       else if(n==0) "Undefined division by zero. Excluded from the fitted layer." else
         sprintf("%s counts among %s. No retained value in this run.",pl_num(raw),pl_num(n)))
}
pl_evidence_copy <- function(tab) {
  switch(tab,
    "Import report"=c("A file fingerprint verifies the source bytes. A compatible format cannot establish cell calling or correction.",
      "Confirm counts and processing against the original export. If this is a targeted panel, totals only cover the supplied genes."),
    "Quality control"=c("The reference is this capture’s scorable candidates. MADs measure distance from its median. No independent damage labels are supplied.",
      "Inspect the removed barcodes together. If one marker-rich group disappears, check a second marker and the preparation before adopting a cutoff."),
    "Select features"=c("Townes and colleagues use a common gene share as the depth-only reference. Excess variation can include preparation effects.",
      "Check high ranks against depth, mitochondrial genes and known markers. Change only the requested gene count and review rank and mask changes."),
    "Two-gene PCA"=c("The ruler is a new fit on two genes. Its variance percentage uses that pair and the cells selected in the exercise.",
      "Rotate the ruler and inspect the residual. Refit on all retained cells before generalizing from three observations."),
    "PCA"=c("The reference is total variance across every fitted input gene. Explained variance measures compression of these data.",
      "Inspect high-loading genes. Compare with depth coloring and unscaled PCA. Large variance can reflect preparation or only a few cells."),
    "Compare & export"=c("The locked run preserves its original choices. Any simultaneous changes limit attribution.",
      "Change one setting at a time. Compare the same IDs and verify that meaningful markers persist across independent samples."),
    c("The public PBMC example checks arithmetic against Seurat. Its restricted panel and depth cannot establish the optimal target here.",
      "Check several markers and independent samples. A single detection can receive more weight at a larger target after logging."))
}
pl_var_text <- function(a) {
  f <- a$fit
  if (is.null(f)) return("No fitted components")
  sprintf("%d PCs · %s ÷ %s = %.2f%% of total variance",ncol(f$scores),fmt(sum(f$variance),5),
          fmt(f$total_variance,5),100*sum(f$variance)/f$total_variance)
}
pl_evidence_server <- function(input,output,session,loaded,run,ref,locked,snapshot,active,gene,barcode,pick,pins,ok,calls_ok,stage) {
  ns <- session$ns
  tab <- reactive(pl_or(input$pill,"Import report"))
  output$preview <- renderUI({
    x <- req(loaded())
    if (ok() && calls_ok()) return(NULL)
    t <- Matrix::colSums(x$counts)
    div(class="pl-card",h4("Inspect the uploaded columns"),
      p(sprintf("%s RNA features × %s barcodes · %s zero-total columns · %s",
        fmt(nrow(x$counts)),fmt(length(t)),fmt(sum(t==0)),x$identity$capture)),
      plotOutput(ns("depth_preview"),height=225),
      p("Each column contributes once, including zero totals. A low total alone cannot tell you whether a cell was present."),
      tags$details(tags$summary("Inspect the first entries"),
        div(style="overflow:auto",calc_table(data.frame(ID=head(rownames(x$counts),5),
          as.matrix(x$counts[seq_len(min(5,nrow(x$counts))),seq_len(min(5,ncol(x$counts))),drop=FALSE]),check.names=FALSE)))))
  })
  output$depth_preview <- renderPlot({
    x <- Matrix::colSums(req(loaded())$counts)
    plot_bins(hist_bins(x,auto_breaks(x,30,0)),"Total counts across all uploaded barcodes",
      "Sum of RNA counts per column",ylab="Number of barcodes")
  })
  deltas <- reactive({
    r <- run()
    req(gene() %in% rownames(r$raw))
    pl_diff(ref(),r,gene())
  })
  filtered <- reactive({
    d <- deltas()
    choice <- pl_or(input$members,"All")
    if(choice=="Changed value")return(d[which(abs(d$delta)>1e-12),,drop=FALSE])
    if(choice!="All") return(d[d$membership==choice,,drop=FALSE])
    d
  })
  ft <- reactive({
    req(locked()$features,active()$features)
    pl_compare_features(locked(),active())
  })
  view <- function(df,kind="barcode") DT::datatable(df,rownames=FALSE,selection="none",
    callback=pl_table_pick(ns,run(),kind),options=list(pageLength=7,scrollX=TRUE,order=list(),autoWidth=TRUE))
  output$import_rows <- DT::renderDT({
    r <- run()
    t <- Matrix::colSums(r$raw)
    rows <- data.frame(barcode=names(t),column=seq_along(t),total=unname(t),subtotal=cumsum(unname(t)),
                       candidate=names(t) %in% r$candidates)
    if (!is.null(r$pdc_columns)) rows$source_field <- unname(r$pdc_columns[names(t)])
    view(rows)
  })
  output$cell_diff <- DT::renderDT(DT::formatRound(view(filtered()),c("before","after","delta"),6))
  output$feature_diff <- DT::renderDT(view(ft(),"gene"))
  output$fit_compare <- renderUI({
    a <- active(); z <- locked()
    if(is.null(z) || is.null(a)) return(p("Run through PCA before locking a reference to compare feature ranks and variance. Run again after changing a setting."))
    d <- ft()
    # A named fit may change the PCA input without changing any sidebar control.
    calc <- function(y) paste(pl_or(y$normalization$name, y$id), pl_input_label(y$expr),
                              fmt(sum(y$features$selected)), "selected ·", pl_var_text(y), sep = " · ")
    info <- names(a$settings)[!vapply(names(a$settings),function(k)identical(z$settings[[k]],a$settings[[k]]),logical(1))]
    div(class="pl-card",h4("Which genes entered the model?"),
        p("Locked · ",calc(z)),p("Current · ",calc(a)),
        p("Changed fitting controls · ",if(length(info)) paste(vapply(info,function(k)
          paste(k,z$settings[[k]],"→",a$settings[[k]]),character(1)),collapse=", ") else "none"),
        p(sprintf("Both masks include %d genes. %d entered and %d left. Shift = current rank − locked rank.",
          sum(d$mask=="Both"),sum(d$mask=="Gained"),sum(d$mask=="Lost"))),
        p("Select a gene ID below to follow it. Signs may flip and tied axes can rotate. Different masks or scaling change the variance denominator."))
  })
  output$contents <- renderUI({
    a <- active()
    div(class="pl-note",
      if (!is.null(a$normalization)) p(strong(a$normalization$name), " · ", pl_input_label(a$expr),
        ". The shared export uses a run ID. The private export includes the name."),
      p(stage()),p("Includes parameters, QC, decisions, the selected gene trace and pinned values.",
      if(!is.null(a)) paste(nrow(a$features),"gene ranks."),
      if(!is.null(a$fit))sprintf("%d score rows and %d loading rows.",nrow(a$fit$scores),nrow(a$fit$loadings))),
      if(!is.null(a$fit))p("PCA workspace estimate · ",fmt(a$fit$plan$peak_mib,1)," MiB. Solver · ",a$fit$solver,"."),
      if(isTRUE(input$export_ids))p(strong("Private export enabled.")," Includes original barcodes and decision notes.",
        if(is.null(run()$settings$artifact)) " Also includes recipe.json." else " Child runs have no standalone replay recipe."),
      p("Features and scores include the complete fitted populations. Table search and pagination only affect the view."),
      p("The upload stays out of this ZIP. Real gene IDs, derived expression and source fingerprints remain sensitive even when barcodes are replaced. Reanalysis requires the same source files."))
  })
  output$evidence <- renderUI({
    r <- run(); a <- active(); base <- ref(); d <- deltas(); g <- gene(); b <- req(barcode())
    req(b %in% r$candidates)
    txt <- pl_evidence_copy(tab())
    k <- sum(d$membership=="Lost"); gain <- sum(d$membership=="Gained")
    shared <- sum(d$membership=="Shared")
    row <- match(b,d$barcode)
    stage_data <- switch(tab(),
      "Select features"=if(!is.null(a)){
        x <- a$features[match(g,a$features$gene),]
        p(sprintf("%s ranks %s of %s · %s. The mask includes %s genes.",g,fmt(x$rank),fmt(nrow(a$features)),
          if (x$selected)"selected" else "outside the mask",fmt(sum(a$features$selected))))
      },
      "PCA"=p(pl_var_text(a),if(!is.null(locked()$fit)) paste(" · Locked",pl_var_text(locked()))),
      "Two-gene PCA"=p("The membership comparison below covers the parent capture. The ruler reports its own fitted IDs."),
      "Quality control"=p(sprintf("%s has %s of %s candidates retained. Review flags and overrides separately.",
        r$id,fmt(length(r$retained)),fmt(length(r$candidates)))),
      # Measured detection is invariant to the target and stays separate from corrected estimates.
      p("In the imported counts, ",fmt(sum(r$raw[g,r$retained,drop=FALSE]>0))," of ",fmt(length(r$retained))," retained barcodes contain ",g,"."))
    tagList(h4("1. Benchmark context and match"),
      p(strong(if (isTRUE(loaded()$demo))"Synthetic classroom example. " else if (isTRUE(loaded()$pbmc)) "Public PBMC example · 230-gene subset. "
        else if (!is.null(loaded()$example_id)) paste0(loaded()$label, ". ")
        else if (isTRUE(loaded()$pbmc1k)) "Public PBMC 1k example · 10x Genomics. " else "Your upload · no matched benchmark. "),
        txt[1]," Assay, tissue, depth, chemistry and donor matching have not been independently established."),
      h4("2. Baseline versus tool result"),
      p(if (is.null(base))sprintf("Before QC, %s candidates.",fmt(length(r$candidates))) else
        sprintf("Locked %s · %s retained at target %s.",base$id,fmt(length(base$retained)),fmt(base$target)),
        sprintf("Current %s · %s retained at target %s. %s shared, %s gained, %s lost.",
                r$id,fmt(length(r$retained)),fmt(r$target),fmt(shared),fmt(gain),fmt(k))),
      if(!is.null(base))p(sprintf("Among %s shared cells, %s changed logged %s by more than 10⁻¹² in absolute value.",
        fmt(shared),fmt(sum(abs(d$delta)>1e-12,na.rm=TRUE)),g)),
      h4("3. Target-level sanity check"),stage_data,
      p(strong(b)," · ",if(is.na(row))"excluded in both sets" else d$membership[row]," · ",g,
        " observed ",fmt(as.numeric(r$raw[g,b])),
        if(!is.na(row) && !is.na(d$before[row]))paste(" · locked log",fmt(d$before[row],6)),
        if(!is.na(row) && !is.na(d$after[row]))paste(" · current log",fmt(d$after[row],6)) else " · no retained value"),
      h4("4. Uncertainty and next check"),p(txt[2]))
  })
  measurement <- reactive({
    r <- run(); b <- req(barcode());g <- req(gene())
    req(b %in% r$candidates,g %in% rownames(r$raw))
    pl_measure(r,g,b,active())
  })
  output$calculation <- renderUI({
    r <- run(); v <- measurement()
    i <- match(v$barcode,r$metrics$barcode)
    m <- r$metrics[i,]
    summary <- function(a) p(strong(a$id), " · ",a$gene," · ",a$barcode," · ",a$work)
    a <- active()
    # Keep the count-based teaching trace explicit when the full PCA uses a different quantity.
    tagList(if (!is.null(a$normalization)) p(strong("Log reference calculation"), " · Full PCA uses ",
        pl_input_label(a$expr), ". Inspect the PCA tab for that coordinate."),
      summary(v),if(!is.null(ref()))summary(pl_measure(ref(),v$gene,v$barcode,locked())),
      p("Read the entry at row ",match(v$gene,rownames(r$raw))," and column ",match(v$barcode,colnames(r$raw)),
        " of the imported RNA layer. The denominator sums all ",fmt(nrow(r$raw))," RNA genes before ranking."),
      # Show both fractions so a change in depth cannot be mistaken for a gene-specific edit.
      if (identical(r$settings$artifact$layer,"corrected") && v$retained)
        p("Observed ", v$raw, " of ", m$total, ". The calculation uses ", r$settings$artifact$method,
          " estimates of ", v$input, " of ", v$denominator, "."),
      p("Scaled = gene count × (target / column total). The display above uses up to 17 significant digits."),
      p("Selected by ",r$settings$target_rule," target rule. Use Normalize to inspect the terms of the column sum."),
      tags$details(tags$summary("Rebuild the QC cutoffs"),
        p("For each metric, sort the finite candidate values. Take the middle value or the mean of the middle pair. Repeat on absolute distances from that median to get the unscaled MAD."),
        p("Total log = ln(1 + ",m$total,") = ",pl_num(m$log1p_total),
          ". Detected log = ln(1 + ",m$genes,") = ",pl_num(m$log1p_genes),"."),
        if(m$total>0)p("Top share = 100 × ",m$topk_sum," / ",m$total," = ",pl_num(m$topk_pct),"%."),
        if(!is.na(m$mt_pct))p("MT share = 100 × ",m$mt," / ",m$total," = ",pl_num(m$mt_pct),
          "%. MT log odds = ln((",m$mt," + 1) / (",m$other," + 1)) = ",pl_num(m$mt_logodds),"."),
        lapply(seq_len(nrow(r$limits)),function(j){
          l <- r$limits[j,]
          if(is.na(l$median))return(p(l$column," unavailable"))
          p(strong(l$column)," · n = ",l$n_ref," · ",pl_num(l$median),if(l$side=="upper")" + " else " ± ",
            l$nmads," × ",pl_num(l$mad)," → ",if(!is.na(l$lower))paste(pl_num(l$lower),"to"),pl_num(l$upper),
            if(l$zero_mad)" · review only")
        })),
      tags$details(tags$summary("Inputs, versions and fingerprints"),
        p("Each barcode is paired with ",snapshot()$capture,". One upload represents one capture."),
        tags$pre(paste(c(paste("Source",snapshot()$source),paste("QC",snapshot()$qc),
          paste("Requested controls",snapshot()$key),         # A named fit can share the same controls as the baseline.
          if (!is.null(a)) paste("Active analysis", a$key),
          paste(names(snapshot()$versions),snapshot()$versions),
          if (!is.null(a$normalization)) paste("Normalization", names(a$normalization$versions),
                                                a$normalization$versions)),collapse="\n"))))
  })
  observeEvent(input$pin,{
    pins(tail(c(pins(),list(measurement())),2L))
    showNotification("Calculation pinned below the analysis check.",type="message",duration=2)
  })
  output$pins <- renderUI({
    x <- pins()
    if (length(x)) div(class="pl-grid",lapply(x,function(v)
      div(class="pl-card",strong(v$id)," · ",v$gene," · ",v$barcode,p(v$work))))
  })
}

# Display the active cohort and its calculated limit, including after a QC edit.
pl_pdc_context <- function(x, r) {
  lim <- r$limits[r$limits$metric == "genes", , drop = FALSE]
  # Detected gene limits are fit on log(1 + genes). Undo that transform for the reader.
  threshold <- if (nrow(lim) == 1L && is.finite(lim$upper) && !lim$zero_mad)
    sprintf("The upper limit for detected genes is %s, calculated from %s cells in this batch.",
            fmt(expm1(lim$upper), 2), fmt(lim$n_ref))
  else "There is no usable upper limit for detected genes in the current reference."
  lesson_box(paste("PDC101 batch", x$batch, "· quality control"),
    shiny::p(shiny::strong(sprintf("%s of %s supplied cells retained.", fmt(length(r$retained)), fmt(ncol(x$counts)))),
             " ", threshold),
    shiny::p("Both batches come from one donor. Six barcode sequences occur in both batches. The -0 and -1 endings distinguish the cells. The other batch contributes no counts to this run."),
    shiny::p("These blood cells were sorted before sequencing. The analysis uses RNA counts without the sort labels. A high gene count can flag monocytes even when they are genuine cells. Review the flags before drawing conclusions."))
}

pl_import_cards <- function(x,tot) {
  m <- x$counts
  footprint <- prod(as.numeric(dim(m)))
  mids <- floor((length(tot)+c(1,2))/2)
  t <- sort(unname(tot))
  n <- Matrix::nnzero(m)
  card <- function(key,value,how,kind,proof)
    tags$details(class="pl-import",tags$summary(title=paste("Show how to verify",key),
      card_num(key,value,how,kind)),p(proof))
  div(class="cards",
    card("Genes",fmt(nrow(m)),"Gene Expression rows","observed",
      sprintf("%s unique feature IDs after removing %s non-RNA rows. Use Select features to search the complete list.",
       fmt(length(unique(rownames(m)))),fmt(sum(x$dropped_types)))),
    card("Barcodes",fmt(ncol(m)),"columns","observed",
      sprintf("%s unique column names before cell calling or QC. Check each source column below.",fmt(length(unique(colnames(m)))))),
    card("Counts",fmt(sum(m)),sprintf("%s nonzero entries (%s%% of squares)",fmt(n),fmt(100*n/footprint,2)),"observed",
      sprintf("Add all %s column totals = %s. Occupied fraction = %s / (%s × %s) = %s.",
        fmt(ncol(m)),fmt(sum(tot)),fmt(n),fmt(nrow(m)),fmt(ncol(m)),pl_num(n/footprint))),
    card("Median depth",fmt(stats::median(tot)),sprintf("counts per barcode (range %s to %s)",fmt(min(tot)),fmt(max(tot))),"calculated",
      sprintf("Sort all column totals including zero. Middle positions %s and %s give (%s + %s) / 2 = %s counts. An odd number uses one position twice.",
        mids[1],mids[2],t[mids[1]],t[mids[2]],pl_num(stats::median(tot)))))
}
