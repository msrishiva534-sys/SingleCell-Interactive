# The comparison is local to this capture. A change of view never adopts a run.
pl_terrain_guide_controls <- function(ns) {
  div(class="nl-guide-input",
    div(class="nl-guide-head",
      div(class="nl-guide-intent",
        selectInput(ns("nl_goal"),"What should the comparison check?",choices=c(
          "Sensitivity to missing molecules"="loss",
          "A separate measurement in these cells"="assay",
          "Differences in total RNA per cell"="amount"),selectize=FALSE,width="100%")),
      actionButton(ns("nl_suggest"),"Run research check",class="btn-primary")),
    conditionalPanel("input.nl_goal === 'assay'",ns=ns,
      p("Use a measurement made independently of this RNA matrix, such as surface protein abundance. Do not enter cluster IDs, cell ranks or values inferred from these counts."),
      downloadButton(ns("nl_template"),"Get barcode template",class="btn-sm"),
      p(class="small-muted","Keep capture and barcode unchanged. Fill one numeric column per measurement, up to 12. Use one row per retained cell and save as tab-separated text. Values are used as supplied."),
      div(class="nl-guide-files",
        fileInput(ns("nl_panel"),"Completed measurement table",accept=c(".tsv",".txt"),width="100%"),
        textInput(ns("nl_omit"),"Matching RNA gene IDs to omit from scoring",value="",placeholder="Optional, separate exact row IDs with commas",width="100%")),
      checkboxInput(ns("nl_adjust"),"Account for log cell total before testing the measurement",value=FALSE),
      p(class="small-muted","Omitted genes still count toward each cell total. Adjusting for depth can also remove real size differences.")),
    conditionalPanel("input.nl_goal === 'amount'",ns=ns,
      p("Recorded totals mix RNA content and recovery. We can show the raw counts, but none of these relative methods can determine absolute RNA content by itself.")),
    tags$details(tags$summary("Include a fitted SCTransform v2 surface"),
      checkboxInput(ns("nl_sct"),"Also fit SCTransform v2 to the same sample",value=FALSE),
      p(class="small-muted","Optional. Uses more memory. This provides a fitted surface and, with a measurement, an association score. The loss comparison does not estimate how that fit would change after sampling.")))
}

pl_terrain_guide_view <- function(z) {
  g <- z$guide
  if (is.null(g)) return(NULL)
  if (g$goal=="amount") return(div(class="nl-guide-result",role="status",
    h4("No choice from these counts alone"),
    p("A cell can have twice as much RNA but yield the same count if recovery is halved. The gold point below is a block of recorded counts. Check an independent RNA amount measurement or a calibrated reference before choosing how to treat the cell total.")))
  a <- g$all
  pick <- a$pick
  measured <- !is.null(a$association)
  labels <- c(Log1k="Log 1,000",Log10k="Log 10,000",Log100k="Log 100,000",
    FT="Freeman–Tukey 10,000",Pearson10="Analytic Pearson θ 10 · illustration only",Pearson100="Analytic Pearson θ 100",
    Median=paste0("Median log (",format(g$median,big.mark=",",trim=TRUE),")"),Active="SCTransform v2")
  pct <- function(x) if (is.null(x)) "Not tested" else paste0(formatC(x,digits=4L,format="f"),"%")
  chosen <- labels[[pick]]
  if (measured) {
    associations <- unlist(a$association)
    leader <- names(associations)[which.max(associations)]
  }
  title <- if (pick=="Log10k") "Keep log 10,000 as the reference" else paste("Compare log 10,000 with",chosen)
  format_row <- function(m) {
    button <- tags$button(type="button","data-guide-method"=m,class="nl-method-link",labels[[m]])
    tags$tr(class=if (m==pick) "nl-guide-pick" else if (m=="Log10k") "nl-guide-ref",
      tags$td(button),tags$td(pct(a$loss[[m]])),
      if (measured) tags$td(pct(a$association[[m]])),
      tags$td(pct(g$lower$loss[[m]])),tags$td(pct(g$upper$loss[[m]])))
  }
  div(class="nl-guide-result",
    div(class="nl-guide-verdict",role="status",
      span(class="nl-guide-kicker",if (measured) "MEASURED ASSOCIATION AND LOSS" else "MOLECULE LOSS ONLY"),
      h4("data-nl"="guideTitle",title),
      p(if (measured)
         paste0("The adjusted association score is ",pct(a$association[[pick]])," for ",chosen,
                " versus ",pct(a$association$Log10k),
                " with log 10,000. We kept settings at least as high as this reference, then compared loss sensitivity. ")
        else "This tests one technical risk. RNA alone cannot establish which setting preserves your biology. ",
        "Predicted association with random loss is ",strong(pct(a$loss[[pick]])),
        " for ",chosen," and ",strong(pct(a$loss$Log10k))," for log 10,000. Lower is less sensitive."),
      if (measured) p(strong("Strongest measured association · "),labels[[leader]]," at ",pct(associations[[leader]]),". ",
        if (max(associations)<=0) "No positive signal was detected on average. Treat this as a technical check only."
        else if (leader=="Active") "This fit is outside the loss comparison. Confirm the difference in another sample."
        else if (leader!=pick) "The suggested comparison prioritizes lower sensitivity to loss once the reference score is met. Small score differences may be noise."
        else "Check that the same result holds in a separate sample."),
      if (a$ties>1L) p("The lowest loss estimates tie. Treat the tied candidates as equivalent for this test."),
      if (z$n<100L) p("Small sample. Treat these estimates as illustrations."),
      p(class="small-muted","This preview leaves your active run unchanged. Compare the settings below before deciding.")),
    tags$details(class="nl-guide-table",open=NA,
      tags$summary("What changed across genes?"),
      p("Select a method to follow it on the surface. The last two columns split the loss estimate at the highest gene group, ordered by increasing raw gene total. File order breaks ties."),
      div(class="nl-guide-scroll",tags$table(
        tags$thead(tags$tr(tags$th("Setting"),tags$th("Loss · all"),if (measured) tags$th("Association"),
          tags$th(paste0("Loss · groups 1–",z$b-1L)),tags$th(paste0("Loss · group ",z$b)))),
        tags$tbody(lapply(c(names(a$loss),if (g$sct) "Active"),format_row)))),
      p(class="small-muted",paste0("The last group has ",g$upper$genes," genes. The other groups have ",g$lower$genes,
        ". All genes receive equal weight. Color marks the suggested comparison. The plotted setting is underlined."))),
    tags$details(tags$summary("How was this suggestion made?"),
      p("The reference uses log at 10,000. For each gene, imagine assigning half the cells to lose half their recorded molecules, sampled without replacement. The loss score estimates how much variation would follow that assignment. Keep the median target and pooled Pearson shares fixed."),
      if (measured) p(paste0("For each gene compare average squared error before and after adding the supplied measurements to a linear fit",
        if (g$adjust) " that already includes log cell total" else " with a constant prediction", ". Correct for fitted terms and average the percentage improvement. A negative value means the fit did worse after that correction. Genes with no remaining variation count as zero. ",
        g$rank," independent measurement directions. ",g$omitted," eligible RNA rows omitted from scoring only. These are associations on the same cells, not accuracy on unseen cells.")),
      p("The six tested settings are three fixed logs, Freeman–Tukey and two analytic Pearson settings. This prototype adds median log, so its recommendations can differ from the six-setting study. SCTransform needs a separate refitting test and is outside the loss ranking. The custom scTerrain fit remains experimental."),
      p("A rising ridge may reflect cell depth alone. The gold block locates a contribution to the technical comparison. Slopes and islands did not improve the shortlist consistently across studies, so they do not select the method."),
      p("The guide uses the retained sample shown above. It cannot assess contamination, batch effects, or biology outside the supplied measurements.")),
    div(class="nl-guide-trace",p("data-nl"="guideTrace","aria-live"="polite"),
        tags$button(type="button",class="btn btn-sm btn-default","data-nl"="guideJump","Return to the comparison")))
}
