# The PCA lesson is a separate classroom experiment. Compute the inputs once at
# launch from the fixture. Its rows never depend on a session or an upload.
pca_classroom <- function(classroom) {
  ids <- c("Bob", "Joe", "Amy", "Mia", "Lee", "Sam", "Nora", "Tess", "BagX")
  original <- as.matrix(classroom$counts[, ids, drop = FALSE])
  stopifnot(all(original[, "BagX"] == original[, "Bob"] + original[, "Mia"]))
  pairs <- utils::combn(ids[1:8], 2)
  pairs <- pairs[, !(pairs[1, ] == "Bob" & pairs[2, ] == "Mia")]
  artificial <- original[, pairs[1, ]] + original[, pairs[2, ]]
  colnames(artificial) <- paste(pairs[1, ], pairs[2, ], sep = " + ")
  counts <- cbind(original, artificial)
  target <- 60
  logged <- log1p(target * t(counts) / colSums(counts))
  sets <- list(c("G01", "G07"), c("G01", "G07", "G03"), rownames(counts))
  fits <- lapply(sets, function(genes) {
    z <- scale(logged[, genes, drop = FALSE])
    fit <- svd(z, nu = 0)
    weights <- fit$v
    # Each PC can point in either direction. Orient the two-color fit so
    # positive PC1 points toward red and positive PC2 toward red plus green.
    if (length(genes) == 2L) {
      weights <- sweep(weights, 2, sign(weights[1, ]), "*")
    }
    list(cols = match(genes, rownames(counts)) - 1L,
         weights = unname(weights),
         rank = sum(fit$d > fit$d[1] * max(dim(z)) * .Machine$double.eps))
  })
  list(names = colnames(counts), colors = classroom$features$name,
       parents = unname(t(match(pairs, ids) |> matrix(nrow = 2)) - 1L),
       raw = unname(t(counts)), target = target, fits = fits)
}

pcaUI <- function(classroom) {
  data <- pca_classroom(classroom)
  ns <- shiny::NS("pca")
  # A data attribute keeps the JSON as inert, escaped text.
  shiny::div(
    id = "pencil-pca", "data-classroom" = as.character(jsonlite::toJSON(data, auto_unbox = TRUE, digits = NA)),
    shiny::h2("From pencil counts to principal components"),
    shiny::p("This classroom simulation uses a fixed copy of the original bags. Changes in Learn and files in Explore stay separate."),
    shiny::tags$details(
      shiny::tags$summary("Where do the 36 dots come from?"),
      shiny::p("Set aside Empty. Keep the eight named bags and BagX, the known mixture of Bob and Mia. Each bag is one column of 25 counts."),
      shiny::p("There are 8 × 7 ÷ 2 = 28 pairs of distinct named bags. Add their counts color by color. Skip Bob + Mia because this would duplicate BagX. That gives 9 original bags + (28 − 1) simulated pairs = 36 profiles."),
      shiny::p("The dots can overlap. This exercise shows the geometry of neighbors. The proportion of simulated bags is a teaching choice and gives no estimate of a biological doublet rate.")
    ),
    shiny::tabsetPanel(
      type = "pills",
      shiny::tabPanel("One ruler, then two", value = "pca-triangle",
        pl_step_motivation(ns, "triangle"),
        shiny::div(id = "pca-triangle", class = "pca-lesson",
          shiny::p("Follow the blue dot for BagX. Each gray dot represents another bag. Only red and green set the coordinates. All 25 colors count toward each bag’s total."),
          shiny::div(class = "pca-line",
            shiny::h3(id = "pca-title"), shiny::span(id = "pca-stage")),
          shiny::div(class = "pca-line",
            shiny::tags$button(id = "pca-back", class = "btn btn-default", type = "button", "Back"),
            shiny::tags$button(id = "pca-next", class = "btn btn-primary", type = "button", "Normalize")),
          shiny::div(class = "pca-graph", shiny::tags$svg(role = "img")),
          shiny::div(class = "pca-read", id = "pca-read", "aria-live" = "polite"),
          shiny::div(id = "pca-explain"),
          shiny::tags$details(id = "pca-more", shiny::tags$summary("See the arithmetic"), shiny::div(id = "pca-math")),
          shiny::tags$details(class = "pca-trace")
        )
      ),
      shiny::tabPanel("Compare 2, 3 and 25 colors", value = "pca-rulers",
        pl_step_motivation(ns, "rulers"),
        shiny::div(id = "pca-rulers", class = "pca-lesson",
          shiny::h3("How many rulers do we keep?"),
          shiny::p("Each set of colors gets its own PCA fit. Keep two rulers and add orange to see what two rulers miss. Then choose all 25 colors and compare BagX’s nearest neighbor with one and two rulers."),
          shiny::div(class = "pca-options", role = "group", "aria-label" = "Colors in the PCA",
            lapply(c(2L, 3L, 25L), function(n) shiny::tags$button(type = "button", class = "btn btn-default", "aria-pressed" = if (n == 2L) "true" else "false", paste(n, "colors")))),
          shiny::div(id = "pca-colors"),
          shiny::tags$label("for" = "pca-keep", "Rulers kept ", shiny::span(id = "pca-howmany")),
          shiny::tags$input(type = "range", min = 1, step = 1, max = 2, value = 2, id = "pca-keep"),
          shiny::div(id = "pca-live", class = "pca-read", "aria-live" = "polite"),
          shiny::h4("Share of total variation by ruler"),
          shiny::div(id = "pca-bars"),
          shiny::tags$details(shiny::tags$summary("Check the triangle for BagX alone"), shiny::div(id = "pca-single")),
          shiny::tags$details(shiny::tags$summary("Show the squared distances behind each percentage"), shiny::div(id = "pca-ss")),
          shiny::tags$details(shiny::tags$summary("How each color contributes to a score"),
            shiny::div(class = "pca-options",
              shiny::tags$label("Bag", shiny::tags$select(class = "form-control pca-bag")),
              shiny::tags$label("Ruler", shiny::tags$select(class = "form-control pca-axis"))),
            shiny::div(id = "pca-weight"),
            shiny::tags$details(shiny::tags$summary("Reproduce the ruler weights in R"),
              shiny::p("Run this code from the SingleCell Interactive project folder. Each ruler can point in either direction. A sign flip changes its scores and preserves distances."),
              shiny::tags$pre(id = "pca-r-code"))),
          shiny::tags$details(shiny::tags$summary("Check the distance from BagX to another bag"),
            shiny::tags$label("Compare with", shiny::tags$select(class = "form-control pca-other")),
            shiny::div(id = "pca-distance")),
          shiny::tags$details(class = "pca-trace")
        )
      )
    ),
    shiny::p(class = "pca-note", "Calculations use full precision. Displayed values are rounded.")
  )
}
