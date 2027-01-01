# SingleCell Interactive: where did this number come from?
# RStudio: open SingleCell-Interactive.Rproj and source run.R for first-time setup.
# Once installed, app.R also works with Run App.

user_lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_lib) && dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))

# Resolve the same persistent library when opened directly in RStudio or via run.R.
source(file.path("R", "setup_plan.R"), local = TRUE)
pl_setup_environment()
library(shiny)
for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f, local = TRUE)

options(shiny.maxRequestSize = 2 * 1024^3)  # allow uploads up to 2 GB (local only)
options(pencil.project = normalizePath("."))

classroom <- classroom_data(file.path("data", "classroom"))

ui <- navbarPage(
  title = "SingleCell Interactive",
  id = "top",
  selected = if (isTRUE(getOption("pencil.first.launch"))) "setup" else "learn",
  header = tags$head(
    tags$link(rel = "stylesheet", href = "styles.css"),
    tags$link(rel = "stylesheet", href = "setup.css"),
    tags$link(rel = "stylesheet", href = "pca.css"),
    tags$link(rel = "stylesheet", href = "phase.css"),
    tags$link(rel = "stylesheet", href = "explore-next.css"),
    tags$link(rel = "stylesheet", href = "normalization-landscape.css"),
    tags$link(rel = "stylesheet", href = "normalization-advisor.css"),
    tags$script(src = "normalization-landscape.js", defer = NA),
    tags$script(src = "phase.js", defer = NA),
    tags$script(src = "pca.js", defer = NA),
    tags$script(src = "explore-next.js", defer = NA),
    tags$script(src = "figure-export.js", defer = NA)
  ),
  tabPanel("Learn: the pencil classroom", value = "learn", learnUI("learn", classroom)),
  tabPanel("Explore my data", value = "explore", exploreUI("explore")),
  tabPanel("PCA", value = "pca", pcaUI(classroom)),
  tabPanel("Setup", value = "setup", pl_setup_ui("setup")),
  tabPanel("About",
    fluidRow(column(8, offset = 1,
      h2("What this app is for"),
      p("A biologist looking at a plot should be able to select one point and explain how it was calculated, which records were left out and what the result can support."),
      tags$ul(
        tags$li(strong("Learn"), " walks through a 25-gene, 10-bag classroom in which every count is a pencil. Every number is calculated live from the matrix and your decisions."),
        tags$li(strong("Explore my data"), " accepts a gene-by-barcode TSV or 10x MTX files. Trace a plotted value back to its original count."),
        tags$li(strong("PCA"), " uses a fixed classroom simulation to trace the principal component scores and nearest neighbors of BagX.")),
      h3("Methods, and where the classroom simplifies"),
      tags$ul(
        tags$li("QC follows the sc-best-practices handbook: unscaled MADs on ln(1+total), ln(1+genes) and the top-k share (5 MADs); MT log odds above 3 MADs AND raw MT share above 8%. The classroom uses top 5 instead of 20."),
        tags$li("Explore starts with count / cell total × 10,000, then log1p. In Normalize you can also try the Freeman–Tukey square root at the same target. The classroom keeps its log example at 60."),
        tags$li("Background (SoupX) and doublets (scDblFinder) are illustrated by hand in the classroom. In Explore, the optional Artifacts tab runs SoupX, DecontX and scDblFinder on real counts. Nothing changes until you adopt a preview as a named child run."),
        tags$li("Explore continues from a confirmed count layer through normalization, feature selection and PCA, then a neighbor graph, 2D and 3D UMAP, Leiden clusters and cell typing."),
        tags$li("Cell typing runs SingleR (celldex references or your own plain-text reference) and CellTypist (verified models) on the same frozen cells, next to your own marker review. Agreement between methods is not accuracy."),
        tags$li("Normalize and Counts & models compare log targets, Freeman–Tukey, scran pooling, analytic Pearson residuals, SCTransform and scran HVGs by what happens to each cell's actual neighbors."),
        tags$li("Compare & export keeps a frozen result and compares the actual gene lists, neighbors and cell groups across your choices."),
        tags$li("Differential expression separates exploratory marker rankings from comparisons of original counts across independent samples. Choose edgeR or DESeq2 to compare conditions. Both start from the original counts summed within each donor and condition for the selected cell type."),
        tags$li("Integrate batches compares the original neighbors with neighbors calculated from Harmony-adjusted coordinates. The original counts stay fixed. Trajectories and perturbation modeling remain outside this release.")),
      p(class = "small-muted", "Data stay local. Uploaded files are copied to a temporary folder and deleted when the session ends.")
    )))
)

server <- function(input, output, session) {
  learnServer("learn", classroom)
  # Refresh the downloaded-example menu without resetting a researcher’s current run.
  refreshed <- reactiveVal(0L)
  pl_setup_server("setup", refreshed, function() updateTabsetPanel(session, "top", "explore"))
  exploreServer("explore", normalizePath(file.path("data", "classroom", "mex")), refreshed)
}

shinyApp(ui, server)
