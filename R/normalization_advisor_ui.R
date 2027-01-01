# The Advisor offers one comparison at a time. Analysis controls stay in Normalize.
pl_advisor_ui <- function(ns) {
  show <- function(condition, ...) conditionalPanel(condition, ..., ns=ns)
  field <- function(id, label, choices) selectInput(ns(id),label,choices,width="100%",selectize=FALSE)
  unknown <- c("Not sure"="unsure")
  tags$details(id=ns("adv_panel"), class="pl-card pl-advisor",open=NA,
    tags$summary("Normalization Advisor"),
    radioButtons(ns("adv_mode"),NULL,c("My sample"="live","Try the research example"="example"),inline=TRUE),
    show("input.adv_mode === 'example'",pl_example_ui(ns)),
    show("input.adv_mode === 'live'",
      h3(class="pl-question","Tell me about your sample"),
      div(class="adv-fields",
        field("adv_goal","What are you trying to find?",c("Choose a goal…"="",
          "The main cell populations"="major","A small population I might miss"="rare",
          "Differences between similar states"="state","Cells expressing a gene or pathway"="marker",
          "Changes between experimental groups"="de","Absolute RNA per cell"="absolute",unknown)),
        field("adv_composition","What did you collect?",c(unknown,"Mixed cell types"="mixed",
          "One enriched population, several states"="enriched","Sorted, mostly one type"="sorted")),
        field("adv_context","What are you comparing?",c(unknown,"Cells within this sample"="within",
          "Comparable biological replicates"="replicates","Different conditions, tissues or platforms"="conditions",
          "My sample with a reference"="reference"))),
      show("input.adv_goal === 'de'",
        field("adv_design","Do you have independent biological replicates and group metadata?",
              c(unknown,"Yes, both"="yes","No"="no"))),
      tags$details(class="adv-details",
        tags$summary("Sample details and count source"),
        uiOutput(ns("adv_source")),
        div(class="adv-fields",
          field("adv_specimen","What was captured?",c(unknown,"Whole cells"="cells","Nuclei"="nuclei","Other"="other")),
          show("['state','de','absolute'].includes(input.adv_goal) || input.adv_context === 'conditions'",
            field("adv_global","Could RNA content change with cell size, activation or ploidy?",
                  c(unknown,"Yes"="yes","No"="no"))))),
      uiOutput(ns("adv_profile")),
      show("output.adv_profiling",actionButton(ns("adv_cancel_profile"),"Cancel count check",class="btn-sm")),
      show("output.adv_retryable",actionButton(ns("adv_retry_profile"),"Retry count check",class="btn-sm")),
      uiOutput(ns("adv_answer"),role="status"),
      show("output.adv_options",
        div(class="adv-pick",
          radioButtons(ns("adv_choice"),"Choose a setting to explore",choices=c("Log 10,000"="log10k"),inline=TRUE),
          uiOutput(ns("adv_why")),
          div(class="adv-actions",
            show("output.adv_ready && !output.rp_running",
              actionButton(ns("adv_preview"),"Preview comparison",class="btn-primary")),
            show("output.rp_running",actionButton(ns("adv_stop"),"Cancel preview")),
            actionButton(ns("adv_see"),"See how this changes the data",title="Compare the suggested stencils side by side with raw counts",
              onclick="this.closest('.tab-pane')?.querySelector('.pl-landscape')?.scrollIntoView({block:'start'})"),
            show("output.adv_ready",actionButton(ns("adv_keep"),"Keep current analysis",class="btn-link"))),
          p(class="adv-hint",
            tags$a(id=ns("adv_other"),href=paste0("#",ns("rp_panel")),class="adv-link","Try another method"),
            " to preview your own choice. Only ",strong("Use for analysis")," changes the active run.")),
        uiOutput(ns("adv_trials"),role="status"),
        tags$details(class="adv-details",tags$summary("What stays fixed?"),uiOutput(ns("adv_settings")))),
      show("output.adv_marker_mode",
        div(class="adv-marker",
          show("input.adv_goal === 'marker'",
            radioButtons(ns("adv_intent"),"How do you want to use the gene?",
              c("See where it was detected"="see","Test whether it changes grouping"="group"),inline=TRUE)),
          selectizeInput(ns("adv_marker"),"Which measured genes matter to you? (optional)",
            choices=NULL, multiple=TRUE, width="100%",
            options=list(placeholder="Search by gene name or exact feature ID",plugins=list("remove_button"),
                         maxItems=6,create=TRUE,persist=FALSE)),
          uiOutput(ns("adv_markers")),
          show("output.adv_many",selectInput(ns("adv_focus"),"Inspect one gene",choices=character(),selectize=FALSE)),
          show("output.adv_measured",
            div(class="adv-actions",actionButton(ns("adv_show"),"Show raw counts"),
              show("output.adv_group && output.adv_feature_ready",
                actionButton(ns("adv_feature"),"Preview grouping with vs without this gene",class="btn-primary")),
              show("output.adv_group && output.adv_can_add",
                actionButton(ns("adv_add"),"Add to Always include")))),
          uiOutput(ns("adv_feature_status"),role="status"),
          show("output.adv_feature_busy",actionButton(ns("adv_feature_cancel"),"Cancel gene comparison")))),
      show("output.adv_de", actionButton(ns("adv_de_open"),"Open donor comparison")),
      uiOutput(ns("adv_message"),role="status"),
      p(class="small-muted adv-foot","Exploratory guidance from prior comparisons. The questionnaire has not been prospectively validated.")))
}

pl_advisor_number <- function(x) format(round(x,1),big.mark=",",trim=TRUE,scientific=FALSE)
pl_advisor_percent <- function(x) sprintf("%.1f%%",100*x)

pl_advisor_profile_ui <- function(x) {
  num <- pl_advisor_number
  stat <- function(label,value) div(span(label),strong(value))
  tagList(
    div(class="adv-stats",
      stat("Cells × genes",paste(num(x$n),"×",num(x$g))),
      stat("Median UMI total",num(x$depth[2])),
      if (length(x$detected)) stat("Median genes detected",num(x$detected[2])),
      stat("Zero entries",pl_advisor_percent(x$zeros))),
    tags$details(class="adv-details",
      tags$summary("What can these counts tell me?"),
      p("The middle 80% of cells range from ",num(x$depth[1])," to ",num(x$depth[3])," counts",
        if (is.finite(x$ratio)) sprintf(" (%.2f-fold)",x$ratio),". ",
        if (length(x$detected)) paste0("The middle 80% have ",num(x$detected[1])," to ",num(x$detected[3])," detected genes. "),
        "The top ten genes in each cell account for a median ",pl_advisor_percent(x$top10)," of recorded RNA."),
      p("Small counts fluctuate when fewer molecules are captured. A zero can mean missed RNA or no expression. Cell size and biology can also affect totals.")))
}

pl_advisor_link <- function(ns, id, label) tags$a(href=paste0("#",ns(id)),class="adv-link",label)

pl_advisor_active <- function(a) {
  if (is.null(a$fit)) return("No PCA fit yet")
  method <- a$expr$method
  paste0(pl_input_label(a$expr), if (method %in% pl_depth_methods)
    paste0(" · ",pl_advisor_number(a$expr$target)," (",a$run$settings$target_rule,")"),
    if (method == "pearson") " · θ = 100", if (!is.null(a$normalization)) paste0(" · ",a$normalization$name))
}

pl_advisor_answer_ui <- function(route,profile,a,g,specimen,ns) {
  if (route$kind == "waiting") return(p(class="small-muted","Choose a goal for a starting suggestion. You can leave the other answers open."))
  if (route$kind == "blocked") return(p(class="pl-block",paste(c(route$reason,unique(route$excluded)),collapse=" ")))
  normalize <- route$kind == "normalize"
  context <- c(route$context, if (identical(specimen,"nuclei"))
    "Nuclei capture a different fraction of cellular RNA. Interpret totals within the same preparation.")
  tagList(
    div(class="adv-answer",
      if (normalize) tagList(span(class="adv-eyebrow","Suggested starting point"),
        h4("Log normalization · 10,000"),
        p("The middle 80% of cells have about ",pl_advisor_number(round(profile$depth[1]))," to ",
          pl_advisor_number(round(profile$depth[3]))," recorded counts. ",route$reason))
      else p(strong(switch(route$kind,marker="Inspect the gene first. ",de="Compare donors. ",
        absolute="No normalization can recover this on its own. ")),route$reason),
      if (length(context)) p(paste(context,collapse=" ")),
      if (length(route$excluded)) lapply(names(route$excluded),function(k)
        p(class="pl-block",pl_advisor_methods()[[k]]," · ",route$excluded[[k]])),
      if (normalize) p(class="adv-current",strong("Current analysis · "),pl_advisor_active(a),
        if (!is.null(a$normalization)) tagList(" · ",pl_advisor_link(ns,"rp_panel","Review or return")))),
    if (normalize && is.null(g)) p(class="adv-hint",
      if (is.null(a$fit)) tagList("To preview, click ",strong("Run through PCA")," above, then open ") else "To preview, open ",
      strong("Neighbors")," and build a graph. You can inspect the counts in scTerrain now."))
}

pl_advisor_settings_ui <- function(a,g,profile,choices,ns) {
  tagList(
    p("Each suggested preview uses the same retained cells, RNA counts and totals. PCA refits the same ordered genes with the same scaling and number of components. The neighbor search stays fixed."),
    if (!is.null(a$fit)) p("Current fit · ",length(a$fit$genes)," genes · ",
      pl_or(a$normalization$info$feature_rule,"deviance with ties")," · ",
      if (a$settings$scale) "centered and scaled" else "centered only"," · ",ncol(a$fit$scores),
      " PCs · seed ",a$fit$seed,if (!is.null(g)) paste0(" · graph uses ",g$settings$npcs,
        " PCs and ",g$k," neighbors (",g$settings$metric,").")),
    p("Log uses log(1 + count / cell total × target). A lower target reduces the influence of small counts relative to large ones."),
    if ("FT10k" %in% choices) p("Ordinary Freeman–Tukey uses √x + √(x + 1) − 1 after scaling to 10,000. If your current target differs, both the curve and target change."),
    if ("pearson" %in% choices) p("Pearson uses signed departures from expected counts, θ = 100, clipped at ±",
      pl_sig(sqrt(profile$n),5),". These values are in standard deviation units."),
    p("scTerrain shows the raw coordinates with transformed heights. The appearance of the surface cannot establish accuracy. The separate feature-selection controls change which genes enter grouping."),
    p("Preview settings are available in the ",pl_advisor_link(ns,"rp_panel","preview history"),"."))
}

pl_advisor_markers_ui <- function(markers,features) {
  states <- c(absent="Exact ID absent from this matrix",zero="Measured, zero in retained cells",
    unfitted="Detected, PCA not fitted",below="Detected, outside the grouping list",
    included="Already included in PCA",forced="Added by Always include",
    constant="No variation on the current scale",unavailable="Current fit cannot supply this gene")
  tagList(
    if (!length(markers)) p("Search for a measured marker, or leave this open. Type an exact missing ID and press Enter to check it.")
    else pl_advisor_table(c("Gene · stable ID","Cells with RNA","Mean UMI","Grouping status"),
      lapply(markers,function(m) {
        label <- features$name[match(m$id,features$feature_id)]
        tags$tr(tags$th(scope="row",if (!is.na(label) && nzchar(label) && label != m$id) paste(label,"·",m$id) else m$id),
          tags$td(if (!is.na(m$fraction)) paste0(m$detected," (",pl_advisor_percent(m$fraction),")") else "—"),
          tags$td(if (!is.na(m$mean)) pl_sig(m$mean,4) else "—"),tags$td(states[[m$state]]))
      })),
    p(class="small-muted","RNA can go undetected even when a protein is present. Check the feature ID when names repeat."))
}

# Use exactly the block means already prepared for the interactive surface.
# The raw panel and every stencil share the same pinned gene × cell region.
pl_advisor_stencils <- function(z, ns = base::identity) {
  div(class="nl-stencils", "data-nl"="stencils",
    div(class="nl-stencil-header",
        h4("Compare stencils with raw counts"),
        div(class="nl-stencil-controls",
          tags$label("data-nl"="stencilCamera","Rotate together",
            tags$input(type="range",min=-180,max=180,step=1,value=133,"data-nl"="stencilAngle")),
          div(class="nl-switch",role="group","aria-label"="Stencil view",
            tags$button(type="button","data-nl"="stencil3d","aria-pressed"="true","3D"),
            tags$button(type="button","data-nl"="stencilFlat","aria-pressed"="false","Top down")))),
    pl_landscape_height(),
    p("data-nl"="stencilHelp"),
    div(class="nl-stencil-grid","data-nl"="stencilGrid"),
    div(class="nl-stencil-key",
      div("data-nl"="relativeKey",span("Height"),span("0×"),span(class="nl-stencil-ramp"),strong("1×"),
          span(class="nl-stencil-ramp high"),span("data-nl"="stencilHigh")),
      div("data-nl"="residualKey",span("Pearson"),span("data-nl"="residualLow"),
          span(class="nl-stencil-ramp negative"),strong("0"),span(class="nl-stencil-ramp positive"),
          span("data-nl"="residualHigh"))),
    div(class="nl-stencil-focus",role="status", "aria-atomic"="true",
      strong("data-nl"="stencilFocus"),span("data-nl"="stencilSize"),
      span("data-nl"="stencilZeros"),span("data-nl"="stencilOnes")),
    div(class="nl-count-rule",
      strong("Counts per cell in this block"),
      span("data-nl"="perCell"),
      strong("Counts per gene per cell"),
      span("data-nl"="perPair")),
    p(class="small-muted","The first line keeps the selected genes together. Dividing by the number of genes lets you compare blocks of different sizes. Both averages include zeros."),
    pl_landscape_blocks(ns,z),
    pl_landscape_math(ns),
    p(class="small-muted",
      span("data-nl"="residualNote","Pearson shows the average residual. Positive and negative values can cancel. "),
      span("data-nl"="stencilOrder")," ",
      "Genes shown here were detected in at least ",z$threshold,if (z$threshold==1L) " cell." else " cells.",
      if (z$n < z$retained) " This display uses a subset of retained cells. Its averages and any Pearson calculations can differ from the full preview."),
    h4("Inspect one stencil in detail"))
}
