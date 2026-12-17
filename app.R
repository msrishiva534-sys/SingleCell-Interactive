# Pencil Lab: where did this number come from?
# RStudio: open Pencil-Lab.Rproj, then app.R and click Run App.
# Or click Source in run.R to check dependencies and launch.

user_lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_lib) && dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))

library(shiny)
for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f, local = TRUE)

options(shiny.maxRequestSize = 2 * 1024^3)  # allow uploads up to 2 GB (local only)
options(pencil.project = normalizePath("."))

classroom <- classroom_data(file.path("data", "classroom"))

ui <- navbarPage(
  title = "Pencil Lab",
  id = "top",
  header = tags$head(
    tags$link(rel = "stylesheet", href = "styles.css"),
    tags$link(rel = "stylesheet", href = "pca.css"),
    tags$link(rel = "stylesheet", href = "phase.css"),
    tags$link(rel = "stylesheet", href = "explore-next.css"),
    tags$script(src = "phase.js", defer = NA),
    tags$script(src = "pca.js", defer = NA),
    tags$script(src = "explore-next.js", defer = NA)
  ),
  tabPanel("Learn: the pencil classroom", value = "learn", learnUI("learn", classroom)),
  tabPanel("Explore my data", value = "explore", exploreUI("explore")),
  tabPanel("PCA", value = "pca", pcaUI(classroom)),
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
        tags$li("Normalization is count / cell total x target, then natural log1p (Seurat LogNormalize; scale.factor 10,000 by default). The classroom uses 60 so the arithmetic stays visible."),
        tags$li("Background (SoupX) and doublets (scDblFinder) are illustrated by hand in the classroom. In Explore, the optional Artifacts tab runs SoupX, DecontX and scDblFinder on real counts. Nothing changes until you adopt a preview as a named child run."),
        tags$li("Explore continues from a confirmed count layer through normalization, feature selection and PCA, then a neighbor graph, 2D and 3D UMAP, Leiden clusters and cell typing."),
        tags$li("Cell typing runs SingleR (celldex references or your own plain-text reference) and CellTypist (verified models) on the same frozen cells, next to your own marker review. Agreement between methods is not accuracy."),
        tags$li("Counts & models compares log targets, scran pooling, analytic Pearson residuals, SCTransform and scran HVGs by what happens to each cell's actual neighbors."),
        tags$li("Integration, trajectories, differential expression and perturbation modeling are outside this release.")),
      p(class = "small-muted", "Data stay local. Uploaded files are copied to a temporary folder and deleted when the session ends.")
    )))
)

server <- function(input, output, session) {
  learnServer("learn", classroom)
  exploreServer("explore", normalizePath(file.path("data", "classroom", "mex")))
}

shinyApp(ui, server)
