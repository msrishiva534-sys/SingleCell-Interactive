# Run at the project root: Rscript --vanilla tests/explore-next.R
# Server-level path: PBMC 1k → PCA → graph → 2D/3D UMAP → Leiden → SingleR and
# CellTypist on the same frozen cells → review, undo → export. Optional backends
# are skipped, with a reason, when they are not installed on this machine.
user_lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_lib) && dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
suppressPackageStartupMessages(library(shiny))
for (file in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(file)
options(pencil.project = normalizePath("."), pencil.jobs.inline = TRUE)
fixture <- normalizePath("data/classroom/mex")
skip <- function(what, why) cat("SKIP", what, "·", why, "\n")
testServer(exploreServer, args = list(classroom_mex_dir = fixture), {
  session$setInputs(filtered = "filtered", mt_prefix = "MT-", top_k = 20, nm_total = 5, nm_genes = 5, nm_topk = 5, nm_mt = 3,
    mt_pct = 8, target_rule = "fixed", target_fixed = 10000, raw_ok = TRUE, units = "umi", correction = "no",
    nfeat = 2000, npc = 30, standard = TRUE, pill = "Neighbors", nm_filter = "all", members = "All")
  session$setInputs(pbmc1k = 1)
  x <- loaded()
  stopifnot(x$pbmc1k, !x$pbmc, identical(dim(x$counts), c(33538L, 1222L)), sum(grepl("^MT-", x$features$name)) == 13L)
  r <- run()
  cell <- r$retained[1]
  session$setInputs(bc = cell, gene = x$features$feature_id[match("CD3E", x$features$name)])
  session$setInputs(fit = 1)
  for (i in 1:200) { if (!is.null(phase$active())) break; Sys.sleep(.2); session$elapse(400) }
  a <- phase$active()
  stopifnot(!is.null(a$fit), ncol(a$fit$scores) == 30L)
  cat(sprintf("PASS PBMC 1k: %d of %d called cells retained, %d genes in PCA\n", length(r$retained), ncol(x$counts), length(a$fit$genes)))

  session$setInputs(gr_npcs = 30, gr_k = 15, gr_metric = "euclidean", um_seed = 42, um_min_dist = 0.1, um_spread = 1, um_epochs = 200,
                    cl_res = 1, cl_seed = 42, um_dims = "2", um_colour = "cluster", um_rings = TRUE)
  session$setInputs(gr_all = 1)
  session$flushReact()
  g <- phase$graph$graph()
  stopifnot(!is.null(g), length(g$idx) == length(r$retained) * 15L)
  u2 <- phase$graph$map2(); u3 <- phase$graph$map3(); p <- phase$graph$part()
  stopifnot(!is.null(u2), !is.null(u3), ncol(u3$coords) == 3L, !is.null(p), identical(names(p$membership), g$ids))
  stopifnot(grepl("graph neighbors", output$um_overlap$html), grepl("Did this work", output$gr_check$html))
  cat(sprintf("PASS graph %s links, 2D overlap %.1f%%, 3D %.1f%%, Leiden %d groups\n", length(g$idx),
              100 * sum(u2$shared) / length(g$idx), 100 * sum(u3$shared) / length(g$idx), length(p$sizes)))
  # A camera or colour change never refits: keys stay the same.
  k0 <- phase$graph$graph_key(); session$setInputs(um_colour = "total", um_dims = "3"); session$flushReact()
  stopifnot(identical(k0, phase$graph$graph_key()), identical(phase$graph$map2()$coords, u2$coords))
  # C05: without WebGL the 3D fit is shown as its first two coordinates, with a note.
  session$setInputs(um_webgl = FALSE); session$flushReact()
  stopifnot(grepl("3D needs WebGL", output$um_webgl_note$html), ncol(phase$graph$map3()$coords) == 3L)
  session$setInputs(um_webgl = TRUE, um_dims = "2"); session$flushReact()
  # Changing k builds a new graph; the old one stays in the registry.
  session$setInputs(gr_lock = 1, gr_k = 10, gr_build = 1); session$flushReact()
  stopifnot(phase$graph$graph()$k == 10L, !is.null(phase$registry$get(k0)), grepl("links kept", output$gr_compare$html))
  session$setInputs(gr_k = 15, gr_build = 2); session$flushReact()
  stopifnot(identical(phase$graph$graph_key(), k0))
  session$setInputs(cl_grid = 1); session$flushReact()
  stopifnot(length(phase$graph$current_parts()) >= 3L)
  cat("PASS camera/colour never refit · k change builds a new graph · old graph kept · resolution grid saved\n")

  # Cell typing.
  session$setInputs(ct_method = "singler", ct_species = "Homo sapiens", ct_ref = "monaco_main")
  session$flushReact()
  st <- pl_backend_status("monaco_main")
  if (st$ok) {
    session$setInputs(ct_run = 1); session$flushReact()
    stopifnot(length(annot$runs()) == 1L, length(annot$results()) == 1L)
    res <- annot$results()[[1]]
    stopifnot(identical(res$raw$barcode, annot$frozen()$cells$barcode), all(c("first", "pruned", "delta_next") %in% names(res$raw)))
    cat(sprintf("PASS SingleR Monaco main: %d labels, %d pruned to Unknown, %d genes matched\n",
                length(unique(res$raw$label)), sum(is.na(res$raw$pruned)), res$matched))
  } else skip("SingleR", paste(st$reason, st$action))
  session$setInputs(ct_method = "celltypist", ct_ref = "immune_low", ct_majority = FALSE)
  session$flushReact()
  st2 <- pl_backend_status("immune_low")
  if (st2$ok) {
    session$setInputs(ct_run = 2); session$flushReact()
    res2 <- annot$results()[[length(annot$results())]]
    stopifnot(res2$method == "celltypist", identical(res2$raw$barcode, annot$frozen()$cells$barcode))
    cat(sprintf("PASS CellTypist Immune_All_Low: %d labels, %d of %d model genes matched\n", length(unique(res2$raw$label)), res2$matched, res2$model_genes))
  } else skip("CellTypist", paste(st2$reason, st2$action))
  if (length(annot$results()) >= 2) {
    ks <- names(annot$runs())
    session$setInputs(ct_a = ks[1], ct_b = ks[2], ct_filter = "Disagree", ct_coarse = TRUE)
    session$flushReact()
    stopifnot(grepl("agree", output$ct_agree$html), grepl("pl-cross", output$ct_cross$html))
    # D06: cluster edit with an exception, preview, apply, undo.
    session$setInputs(ct_cluster_pick = list(id = "C1", nonce = 1)); session$flushReact()
    ids <- names(p$membership)[p$membership == "C1"]
    session$setInputs(rv_status_set = "accepted", rv_label_set = "T cell", rv_state_set = "", rv_reason_set = "CD3E detected",
                      rv_except = ids[1], rv_preview = 1)
    session$flushReact()
    stopifnot(grepl("would change", output$rv_preview_out$html))
    before <- annot$review()
    session$setInputs(rv_apply_set = 1); session$flushReact()
    after <- annot$review()
    stopifnot(sum(after$status == "accepted") == length(ids) - 1L, after$status[after$barcode == ids[1]] == "unreviewed")
    session$setInputs(rv_undo = 1); session$flushReact()
    stopifnot(identical(annot$review(), before))
    cat(sprintf("PASS D06 preview, apply to %d cells with 1 exception, exact undo\n", length(ids) - 1L))
  }
  if (st2$ok) {
    # D04: majority voting is a separate run; the unvoted run stays and changed cells are listed.
    n0 <- length(annot$runs())
    session$setInputs(ct_method = "celltypist", ct_ref = "immune_low", ct_majority = TRUE, ct_run = 3); session$flushReact()
    stopifnot(length(annot$runs()) == n0 + 1L)
    ks <- names(annot$runs()); mv <- annot$results()[[ks[length(ks)]]]
    stopifnot(!is.null(mv$raw$majority), identical(mv$raw$label, res2$raw$label))
    plain <- ks[vapply(ks, function(k) identical(annot$runs()[[k]]$ref, "immune_low") && !isTRUE(annot$runs()[[k]]$settings$majority_voting), TRUE)]
    session$setInputs(ct_a = plain, ct_b = ks[length(ks)], ct_coarse = FALSE, ct_filter = "all"); session$flushReact()
    changed <- sum(mv$raw$majority != res2$raw$label)
    stopifnot(grepl(sprintf("Majority voting changed %s of", format(changed, big.mark = ",")), output$ct_agree$html))
    cat(sprintf("PASS D04 majority voting as a separate run: unvoted labels identical, %d cells changed and listed\n", changed))
  }
  # Export: default aliases every ID including edge endpoints.
  dir <- tempfile("export"); dir.create(dir)
  pl_export_next(dir, run(), phase, FALSE)
  e <- utils::read.csv(file.path(dir, "after_pca", "graph_edges.csv"))
  stopifnot(all(grepl("^bag[0-9]+$", c(e$barcode, e$neighbor))))
  if (file.exists(file.path(dir, "after_pca", "cell_types_side_by_side.csv"))) {
    s <- utils::read.csv(file.path(dir, "after_pca", "cell_types_side_by_side.csv"), check.names = FALSE)
    stopifnot(all(grepl("^bag", s$barcode)), !"review_reason" %in% names(s))
  }
  dir2 <- tempfile("export"); dir.create(dir2)
  pl_export_next(dir2, run(), phase, TRUE)
  e2 <- utils::read.csv(file.path(dir2, "after_pca", "graph_edges.csv"))
  stopifnot(all(e2$barcode %in% r$retained))
  cat("PASS E06 default export aliases edge endpoints and withholds reasons; private export keeps barcodes\n")
  # A new source clears every result after PCA.
  session$setInputs(pbmc = 1); session$flushReact()
  stopifnot(is.null(phase$graph$graph()), is.null(phase$graph$map2()), length(annot$runs()) == 0L, length(annot$history()) == 0L,
            loaded()$pbmc, !loaded()$pbmc1k)
  cat("PASS switching source clears graph, maps, clusters and annotation runs\n")
})
