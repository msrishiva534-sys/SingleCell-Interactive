# Run from the project root with the pinned library. Check the rendered text against the current fit.
suppressPackageStartupMessages(library(shiny))
for (file in list.files("R", "[.]R$", full.names = TRUE)) source(file)
options(pencil.project = normalizePath("."), pencil.jobs.inline = TRUE)
failed <- character()
check <- function(label, ok) {
  cat(if (isTRUE(ok)) "PASS" else "FAIL", label, "\n")
  if (!isTRUE(ok)) failed <<- c(failed, label)
}
has <- function(html, text) grepl(text, html, fixed = TRUE)
testServer(exploreServer, args = list(classroom_mex_dir = normalizePath("data/classroom/mex")), {
  session$setInputs(filtered = "filtered", mt_prefix = "MT-", top_k = 20, nm_total = 5, nm_genes = 5,
    nm_topk = 5, nm_mt = 3, mt_pct = 8, target_rule = "fixed", target_fixed = 10000, raw_ok = TRUE,
    units = "umi", correction = "no", nfeat = 2000, npc = 30, standard = TRUE, pill = "PCA")
  id <- "ATGCCAGAACGACT"
  session$setInputs(pbmc = 1, bc = id, gene = "IL7R")
  session$setInputs(fit = 1, p1_k = 2, p1_axis1 = "PC2", p1_axis2 = "PC1")
  same <- "same distance as the blue"
  check("swapping PC1 and PC2 preserves the shared length", has(output$p1_coords$html, same))
  session$setInputs(p1_axis2 = "PC3")
  check("two different axes cannot promise equal lengths", !has(output$p1_coords$html, same) &&
    has(output$p1_coords$html, "PC2 and PC3"))
  session$setInputs(p1_axis1 = "PC1", p1_axis2 = "PC2", p1_k = 6)
  check("six kept PCs differ from two visible PCs", has(output$p1_triangle$html, "first 6 PCs") &&
    !has(output$p1_coords$html, same))
  # IL7R gives an arithmetic check, not a biological choice of a negative marker.
  session$setInputs(am_group = "all", am_markers = "IL7R", am_source = "proxy", am_rho = .05)
  check("pooled cells reproduce their own marker count", has(output$am_est$html, "58 / 19,633") &&
    has(output$am_est$html, "58 / 58 = 1") && has(output$am_est$html, "100%"))
  check("identify comparison genes separately from typed markers", has(output$am_plot_guide$html, "LYZ (myeloid") &&
    has(output$am_plot_guide$html, "PPBP (platelets)"))
  ctx$set_focus(id)
  session$setInputs(am_group = "focus")
  check("a subset is compared with the pool, not with itself", has(output$am_est$html, "substitute") &&
    !has(output$am_est$html, "100% contamination"))
  session$setInputs(am_markers = "LYZ")
  check("a typed marker is no longer labelled as a comparison", !has(output$am_plot_guide$html, "LYZ (myeloid"))
  # A non-default k ensures the story uses this graph. Rank map distances independently.
  session$setInputs(gr_npcs = 10, gr_k = 7, gr_metric = "euclidean", um_seed = 42, um_min_dist = 0.1,
    um_spread = 1, um_epochs = 200, cl_res = 1, cl_seed = 42, um_dims = "2", um_colour = "total")
  session$setInputs(gr_all = 1)
  g <- phase$graph$graph()
  for (d in 2:3) {
    session$setInputs(um_dims = as.character(d))
    u <- if (d == 2) phase$graph$map2() else phase$graph$map3()
    i <- match(id, g$ids)
    ord <- order(as.matrix(dist(u$coords))[i, ])
    nearest <- g$ids[head(setdiff(ord, i), 7)]
    n <- length(intersect(nearest, g$ids[g$idx[i, ]]))
    check(paste(d, "dimensions use the active neighbor IDs"), has(output$um_overlap$html,
      sprintf("7 closest matches before drawing the map, %d are also among its 7 closest dots on the %dD map", n, d)))
  }
})
stopifnot(!length(failed))

# Loading a matrix and populating the two barcode menus need not finish in order.
# Record the menu choice that Shiny sends before the first barcode reaches the browser.
local({
  chosen <- NULL
  pl_select <- function(session,id,choices,selected) {
    if (id=="np_other") chosen <<- selected
  }
  pair_server <- pl_norm_cells_server
  environment(pair_server) <- environment()
  testServer(function(input,output,session) {
    ids <- c("a","b","c")
    x <- matrix(1,1,3,dimnames=list("gene",ids))
    ctx <- list(barcode=reactive(input$bc),run=reactive(list(raw=x,retained=ids)),
                loaded=reactive(list()),gene=reactive("gene"))
    pair_server(input,output,session,ctx,function(data,id) id)
  },{
    session$setInputs(pill="Normalize")
    initial <- chosen
    stopifnot(identical(initial,"b"))
    session$setInputs(bc="a", np_other=initial)
    # Preserve a deliberate repeat comparison so the researcher can fix it.
    session$setInputs(np_other="a")
    stopifnot(grepl("different retained cell",output$np_chart$html,fixed=TRUE))
    session$setInputs(np_other="c",pill="Clusters")
    session$setInputs(pill="Normalize")
    stopifnot(identical(chosen,"c"))
  })
  cat("PASS A late first barcode gets a distinct default, repeated choices are explained and a valid choice persists\n")
})
