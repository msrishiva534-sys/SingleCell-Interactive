# Run from the project root with Rscript --vanilla tests/normalization-evidence.R.
# This is a state regression using the bundled 80-cell panel, not an accuracy benchmark.
suppressPackageStartupMessages(library(shiny))
# Load the same module functions as the app, including the production PCA and graph builders.
for (file in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(file)
# Run graph and comparison jobs synchronously so assertions see their finished values.
options(pencil.project = normalizePath("."), pencil.jobs.inline = TRUE)

# Require actual rejections, so an unavailable comparison cannot masquerade as a zero change.
rejects <- function(expr) inherits(try(force(expr), silent = TRUE), "try-error")
panel <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")
panel$labels <- blank_labels(panel$barcodes)
# Match the importer's capture identity, which includes the exact bytes of the source file.
panel$source_md5 <- unname(tools::md5sum("data/examples/pbmc_small.tsv.gz"))
capture <- pl_identity(panel)$capture
file <- tempfile(fileext = ".tsv")
# Use the column IDs supplied by the user, preserving leading zeroes and the literal string NA.
reference <- data.frame(capture = capture, barcode = rev(panel$barcodes),
                        group = rep(c("Confidential-A", "Confidential-B"), 40L),
                        sample = rep(c("Donor-X", "Donor-Y"), each = 40L))
write_reference <- function(x) write.table(x, file, sep = "\t", quote = FALSE, row.names = FALSE)
write_reference(reference)
labels <- pl_read_evidence(file, capture, panel$barcodes)
stopifnot(identical(unname(labels$groups[panel$barcodes]), rev(reference$group)),
          identical(unname(labels$samples[panel$barcodes]), rev(reference$sample)))
# A matching barcode alone cannot identify a cell from another capture.
stopifnot(rejects(pl_read_evidence(file, "different", panel$barcodes)))
write_reference(rbind(reference, reference[1, ]))
stopifnot(rejects(pl_read_evidence(file, capture, panel$barcodes)))
write_reference(reference[1:8, ])
partial <- pl_read_evidence(file, capture, panel$barcodes)
stopifnot(sum(is.na(partial$groups)) == 72L)
write_reference(reference)
cat("PASS external evidence requires one row per capture and barcode and covers partial labels\n")

# Exercise the real Explore server and the same user actions as the browser.
testServer(exploreServer, args = list(classroom_mex_dir = normalizePath("data/classroom/mex")), {
  # Match the fixed-target, standardized PCA settings from the Phase 1 diagnostic.
  session$setInputs(filtered = "filtered", mt_prefix = "MT-", top_k = 20, nm_total = 5,
    nm_genes = 5, nm_topk = 5, nm_mt = 3, mt_pct = 8, target_rule = "fixed",
    target_fixed = 10000, raw_ok = TRUE, units = "umi", correction = "no", nfeat = 2000,
    npc = 30, standard = TRUE, pill = "Neighbors", nm_filter = "all", members = "All")
  # Load the small, bundled PBMC panel so this script needs no network or user matrix.
  session$setInputs(pbmc = 1)
  ids <- run()$retained
  # Keep the selected cell fixed while comparing the two metrics.
  session$setInputs(bc = ids[1], gene = "PPBP", fit = 1)
  # PCA has its own worker. Advance the mock clock until its result arrives or time out.
  for (attempt in seq_len(150)) {
    if (!is.null(phase$active())) break
    Sys.sleep(0.1)
    session$elapse(400)
  }
  # A fixture or worker failure must not be mistaken for a stale-preview failure.
  fit <- phase$active()
  stopifnot(length(ids) == 80L, identical(dim(fit$fit$scores), c(80L, 30L)))
  # Create a small, deterministic graph and both layouts before changing methods.
  session$setInputs(gr_npcs = 10, gr_k = 5, gr_metric = "cosine", um_epochs = 30,
                    um_seed = 17, cl_seed = 93, cl_res = 0.7, gr_all = 1)
  # Collect the actual objects so empty or relabelled maps cannot satisfy equality checks.
  state <- function() list(a = phase$active(), g = graph$graph(), two = graph$map2(),
                           three = graph$map3(), groups = graph$part(), run = run())
  baseline <- state()
  stopifnot(!is.null(baseline$groups), is.null(phase$evidence()))
  session$setInputs(pill = "Compare & export", rp_change = "pearson", rp_run = 1)
  stopifnot(is.null(phase$evidence()))                    # A draft is never the active analysis.
  session$setInputs(rp_name = "Private Trial", rp_apply = 1)
  pair <- phase$evidence()
  stopifnot(pair$links$kept == 295L, pair$links$links == 400L, identical(pair$before$key, fit$key),
            identical(pair$after$key, phase$active()$key), !is.null(pair$groups$pairs))
  # Compare each directed neighbor intersection with a separate loop over saved graph indices.
  current <- graph$graph()
  expected <- vapply(seq_along(ids), function(i) {
    length(intersect(baseline$g$ids[baseline$g$idx[i, ]], current$ids[current$idx[i, ]]))
  }, integer(1))
  stopifnot(identical(unname(pair$links$rows$kept), expected))
  cat("PASS comparison uses the actual previous graph, including all 80 directed intersections\n")
  # A label table from another capture must not be joined merely because the IDs overlap.
  stopifnot(identical(capture, pair$after$capture))
  wrong <- reference
  wrong$capture <- "unrelated"
  write_reference(wrong)
  session$setInputs(ne_labels = data.frame(datapath = file, name = "wrong.tsv", type = "text/plain",
                                           size = file.info(file)$size))
  stopifnot(!phase$evidence()$external, nzchar(phase$evidence()$problem))
  write_reference(reference)
  original <- state()
  session$setInputs(ne_repeat = 1)
  repeat_result <- phase$evidence()$repeat_check
  stopifnot(!is.null(repeat_result), identical(state(), original))
  # A user can annotate a sample without changing a single model input or random seed.
  session$setInputs(ne_labels = data.frame(datapath = file, name = "sample.tsv", type = "text/plain",
                                           size = file.info(file)$size))
  session$setInputs(gene = "CD79A", bc = "ATGCCAGAACGACT")
  x <- phase$evidence()
  stopifnot(identical(x$gene, "CD79A"), identical(x$barcode, "ATGCCAGAACGACT"),
            any(x$pop$rows$group == "Confidential-A"), identical(x$repeat_check, repeat_result),
            identical(state(), original))
  cat("PASS repeat and linked observations preserve the fit and separate sample groups\n")
  directory <- tempfile()
  dir.create(directory)
  pl_export_next(directory, run(), phase, FALSE)
  out <- file.path(directory, "after_pca")
  files <- list.files(out, pattern = "^normalization_evidence")
  stopifnot(all(c("normalization_evidence.csv", "normalization_evidence.json",
                  "normalization_evidence_groups.csv", "normalization_evidence_populations.csv") %in% files))
  # The archive may contain graph metadata but no rendering of an uploaded group, sample or barcode.
  lines <- unlist(lapply(file.path(out, files), readLines))
  stopifnot(!any(grepl("Private Trial|Confidential-|Donor-X|Donor-Y", lines)),
            !any(vapply(ids, function(id) any(grepl(id, lines, fixed = TRUE)), logical(1))))
  edges <- read.csv(file.path(out, "normalization_evidence.csv"))
  stopifnot(sum(edges$status == "retained") == 295, sum(edges$status == "lost") == 105,
            sum(edges$status == "gained") == 105, all(startsWith(edges$barcode, "bag")),
            all(startsWith(edges$neighbor, "bag")))
  cat("PASS aliased export preserves every retained, lost and gained ID without sensitive labels\n")
  # Verify the group and sample crosswalk without exposing user strings in the public ZIP.
  check_export <- function(path) {
    populations <- read.csv(file.path(path, "normalization_evidence_populations.csv"))
    cells <- read.csv(file.path(path, "normalization_evidence_cells.csv"))
    if (!all(c("group", "sample") %in% names(cells))) return(FALSE)
    all(vapply(seq_len(nrow(populations)), function(i) {
      sum(cells$group == populations$group[i] & cells$sample == populations$sample[i]) == populations$cells[i]
    }, logical(1)))
  }
  joined <- check_export(out)
  cat(if (joined) "PASS" else "FAIL", "aliased cells link to the matching group and sample totals\n")
  # Replacing the table while an edited PCA input hides the fit must revoke the old identities immediately.
  upload <- function(rows, filename) {
    write_reference(rows)
    session$setInputs(ne_labels = data.frame(datapath = file, name = filename, type = "text/plain",
                                             size = file.info(file)$size))
  }
  session$setInputs(npc = 12)
  stopifnot(is.null(phase$active()))
  upload(wrong, "wrong-again.tsv")
  session$setInputs(npc = 30)
  revoked <- !phase$evidence()$external && !is.null(phase$evidence()$problem)
  cat(if (revoked) "PASS" else "FAIL", "late rejected metadata cannot restore a prior table\n")
  # Nonempty columns can still have no complete group and sample rows after joining by barcode.
  disjoint <- reference
  disjoint$sample[1:40] <- ""
  disjoint$group[41:80] <- ""
  upload(disjoint, "disjoint.tsv")
  stopifnot(nrow(phase$evidence()$pop$rows) == 0L)
  pl_export_next(directory, run(), phase, FALSE)
  meta <- jsonlite::read_json(file.path(out, "normalization_evidence.json"))
  no_rows <- identical(meta$population_available, FALSE) &&
    grepl("No retained cell", output$ne_population$html, fixed = TRUE)
  cat(if (no_rows) "PASS" else "FAIL", "disjoint group and sample annotations have no estimates\n")
  stopifnot(joined, revoked, no_rows)
  session$setInputs(ne_clear = 1)
  stopifnot(!phase$evidence()$external, is.null(phase$evidence()$samples))
  # Keep and defer refer to the named normalization fit, even when its QC run ID is unchanged.
  session$setInputs(ne_accept = 1)
  stopifnot(identical(phase$checkpoint()$decision$id, x$after$id),
            identical(phase$checkpoint()$decision$status, "Trial kept"))
  session$setInputs(ne_defer = 1)
  stopifnot(identical(phase$checkpoint()$decision$status, "Decision deferred"),
            identical(phase$checkpoint()$decision$id, x$after$id))
  cat("PASS keep and defer record the fitted normalization identity\n")
  # Changing the trial partition resets the repeat. A draft k leaves the graph intact until applied.
  session$setInputs(cl_seed = 109, cl_run = 1, gr_k = 4)
  stopifnot(is.null(phase$evidence()$repeat_check), !is.null(phase$evidence()$links))
  session$setInputs(gr_build = 1)
  stopifnot(is.null(phase$evidence()), !grepl("295 / 400", output$ne_body$html, fixed = TRUE))
  session$setInputs(rp_return = 1)
  stopifnot(is.null(phase$evidence()), identical(phase$active()$key, fit$key))
  cat("PASS graph changes, seed changes and return cannot inherit a stale result\n")
  # Exercise a parent that had a graph but no completed partition, then the direct Compare return button.
  session$setInputs(gr_npcs = 7, gr_build = 2)
  stopifnot(is.null(graph$part()))
  session$setInputs(rp_change = "pearson", rp_run = 2)
  # With seven PCs and four cosine neighbors, the 80-cell Pearson trial exposed a
  # nonconverged 3D start. An affected worker must discard that result and disclose the retry.
  withCallingHandlers(session$setInputs(rp_name = "Second trial", rp_apply = 2),
    warning = function(w) if (grepl("did not converge", conditionMessage(w))) stop(w))
  trial <- state()
  stopifnot(length(trial$g$idx) == 320L, identical(trial$g$settings$npcs, 7L),
            identical(trial$g$metric, "cosine"), !is.null(trial$groups))
  pl_export_next(directory, run(), phase, FALSE)             # Check the actual downloadable provenance.
  manifest <- jsonlite::read_json(file.path(out, "after_pca.json"))
  for (d in 2:3) {                                        # Each map has its own initializer.
    u <- if (d == 2) trial$two else trial$three
    s <- u$settings
    saved <- manifest[[sprintf("umap_%dd", d)]]
    stopifnot(identical(u$ids, ids), all(is.finite(u$coords)), identical(s$seed, 17L),
              s$pca_method %in% c("auto", "svd"), identical(saved$pca_method, s$pca_method))
    if (identical(s$pca_method, "svd")) {
      # Confirm that the retry appears in both the on-screen status and the exported settings.
      stopifnot(grepl("did not converge", s$initialization_warning),
                identical(saved$initialization_warning, s$initialization_warning),
                identical(saved$irlba_version, pl_pkg_version("irlba")),
                grepl(paste0(d, "D"), output$um_status$html, fixed = TRUE),
                grepl("full SVD", output$um_status$html, fixed = TRUE))
      # A direct fit with full SVD must reproduce the retained coordinates exactly.
      g <- trial$g
      pcs <- trial$a$fit$scores[ids, seq_len(g$settings$npcs), drop = FALSE]
      nn <- list(idx = cbind(seq_along(ids), g$idx), dist = cbind(0, g$dist))
      ref <- pl_with_seed(s$seed, uwot::umap(pcs, nn_method = nn, n_neighbors = g$k + 1L,
        n_components = d, init = s$init, pca_method = "svd", n_epochs = s$n_epochs,
        min_dist = s$min_dist, spread = s$spread, seed = s$seed, n_threads = 1L,
        n_sgd_threads = 1L, set_op_mix_ratio = 1, local_connectivity = 1, ret_extra = "fgraph"))
      stopifnot(max(abs(u$coords - ref$embedding)) == 0)
    } else stopifnot(is.null(s$initialization_warning))
    cat("UMAP", d, "D PCA initialization policy", s$pca_method, "\n")
  }
  stopifnot(is.null(phase$evidence()$p0), is.null(phase$evidence()$repeat_check))
  session$setInputs(ne_repeat = 2)
  stopifnot(phase$evidence()$reconstructed, !is.null(phase$evidence()$groups$pairs))
  session$setInputs(ne_previous = 1)
  stopifnot(is.null(phase$evidence()), is.null(graph$part()), identical(phase$active()$key, fit$key))
  cat("PASS temporary parent Leiden stays separate from the saved graph-only parent\n")
})
