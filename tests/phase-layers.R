# Run at the application root with Rscript --vanilla tests/phase-layers.R.
suppressPackageStartupMessages(library(shiny))
for (file in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(file)
x <- classroom_data()
r <- run_pipeline(x, list(target_fixed = 10000))
e <- pl_expression(r)
f <- pl_features(e, n = 5L)
a <- list(id = "fixture", expr = e, run = r, features = f, settings = list(n = 5L),
          fit = pl_fit(e, f$gene[f$selected], npc = 2L))
old <- r$raw
ids <- colnames(e$counts)
genes <- rownames(e$counts)
tr <- pl_layer_trace(a, genes[1])
stopifnot(identical(tr$barcode, ids), max(abs(tr$fixed - tr$active)) < 1e-12,
          max(abs(tr$median - trace_gene(r$branch, genes[1], median(e$totals))$logged)) < 1e-12,
          identical(tr$active > 0, tr$median > 0))

# Verify that even duplicate names and shuffled metadata cannot change selection.
a$run$features$name <- "duplicate"
a$run$features <- a$run$features[rev(seq_len(nrow(a$run$features))), ]
layer_server <- function(input, output, session) {
  selected_gene <- reactiveVal(genes[1])
  selected_barcode <- reactiveVal(ids[1])
  snapshot <- reactiveVal(a)
  select <- function(gene = NULL, barcode = NULL) {
    if (!is.null(gene)) selected_gene(gene)
    if (!is.null(barcode)) selected_barcode(barcode)
  }
  pl_layers_server(input, output, session, snapshot, selected_gene, selected_barcode, select)
}
testServer(layer_server, {
  session$setInputs(fs_filter = "all", nm_filter = "all")
  for (key in c("nm_head", "nm_calc", "nm_den_rule", "nm_rows_rule", "nm_compare",
                "nm_gaps", "fs_head", "fs_calc", "fs_cells_rule", "fs_mask", "fs_rank_rule"))
    stopifnot(nzchar(output[[key]]$html))
  for (key in c("nm_rows", "fs_rank", "fs_cells", "nm_den"))
    stopifnot(grepl("plLayerTable", output[[key]], fixed = TRUE))
  stopifnot(grepl("Trace agrees", output$nm_calc$html))
  event <- function(id, scope = "", run = "fixture") list(id = id, run = run, scope = scope)
  session$setInputs(fs_rank_pick = event(genes[4]))
  stopifnot(identical(selected_gene(), genes[4]))
  session$setInputs(nm_rows_pick = event(ids[2], genes[4]))
  stopifnot(identical(selected_barcode(), ids[2]))
  session$setInputs(fs_cells_pick = event(ids[3], genes[4]))
  stopifnot(identical(selected_barcode(), ids[3]))
  session$setInputs(nm_den_pick = event(genes[2], ids[3]))
  stopifnot(identical(selected_gene(), genes[2]))
  session$setInputs(fs_rank_pick = event(genes[5], run = "stale"),
                    nm_rows_pick = event(ids[1], genes[4]))
  stopifnot(identical(selected_gene(), genes[2]), identical(selected_barcode(), ids[3]))
  for (view in c("cut", "higher", "tied", "flat", "out", "chosen")) {
    session$setInputs(fs_filter = view)
    stopifnot(nzchar(output$fs_rank_rule$html), nzchar(output$fs_rank))
  }
  for (view in c("zero", "changed", "one", "positive")) {
    session$setInputs(nm_filter = view)
    stopifnot(nzchar(output$nm_rows_rule$html), nzchar(output$nm_rows))
  }
  selected_barcode("excluded")
  session$flushReact()
  stopifnot(grepl("Pick a retained barcode", output$fs_calc$html))
  # Matrix S4 indexing must not turn ordinary validation into an application error.
  for (key in c("nm_den_rule", "nm_calc", "nm_head", "nm_den")) {
    problem <- tryCatch(output[[key]], error = identity)
    stopifnot(inherits(problem, "validation"), grepl("no retained value", conditionMessage(problem)))
  }
  selected_gene("missing")
  selected_barcode(ids[1])
  session$flushReact()
  for (key in c("nm_calc", "nm_head", "fs_calc", "fs_head")) {
    problem <- tryCatch(output[[key]], error = identity)
    stopifnot(inherits(problem, "validation"), grepl("Select a gene", conditionMessage(problem)))
  }
  stopifnot(identical(old, snapshot()$run$raw))
  # A single retained barcode, a zero gene and no positive score must still
  # allow the user to inspect a denominator and both score boundaries.
  edge <- a
  raw <- Matrix::Matrix(matrix(c(0, 3), ncol = 1L,
    dimnames = list(genes[1:2], ids[1])), sparse = TRUE)
  edge$run$raw <- edge$run$branch <- raw
  edge$run$retained <- ids[1]
  edge$expr <- pl_expression(edge$run)
  edge$features <- pl_features(edge$expr, n = 1L)
  edge$fit <- NULL
  edge$fit_error <- "Only one barcode retained"
  snapshot(edge)
  selected_gene(genes[1])
  selected_barcode(ids[1])
  session$flushReact()
  stopifnot(grepl("No eligible scores", output$fs_mask$html),
            !grepl("0/0", output$fs_calc$html),
            grepl("zero term", output$fs_calc$html),
            grepl("Trace agrees", output$nm_calc$html))
  selected_gene(genes[2])
  session$flushReact()
  stopifnot(!grepl("0/0", output$fs_calc$html))
  snapshot(NULL)
  session$flushReact()
  stopifnot(identical(output$nm_ready, FALSE))
})
cat("PASS · expression views, feature masks, linked selections and stale-event rejection\n")
