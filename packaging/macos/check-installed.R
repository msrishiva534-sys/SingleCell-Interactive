# Executed by test-dmg.sh inside the copied app with a new HOME and its bundled R.
stopifnot(identical(R.home(), normalizePath("../runtime")))
for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(f)
root <- pl_setup_environment()
stopifnot(pl_mac_active(), startsWith(root, path.expand("~")),
          all(startsWith(.libPaths(), root) | startsWith(.libPaths(), R.home())))
# A native startup should install the packages, leaving the first choice to the user.
stopifnot(pl_setup_first(), !length(pl_mac_plan(pl_setup_core())$drift))
full <- identical(commandArgs(TRUE), "--full")
plan <- if (full) pl_setup_plan("full", demos = names(pl_demo_catalog())) else pl_setup_plan("basic")
# Exercise the same worker boundary as the wizard. Any failed or skipped step fails the test.
worker <- function(verify) {
  result <- callr::r(pl_setup_worker, list(getwd(), plan, verify, tempfile()), libpath = .libPaths())
  if (!result$ok) stop(paste(names(result$errors), result$errors, collapse = "\n"))
  stopifnot(setequal(names(result$results), plan$steps))
  if (full) {
    details <- paste(result$results, collapse = "\n")
    stopifnot(sum(gregexpr("PBMC, 80 cells", details, fixed = TRUE)[[1]] > 0) == 6L,
              sum(gregexpr("SHA-256 verified", details, fixed = TRUE)[[1]] > 0) == 3L)
  }
}
worker(FALSE)
# Verify even transitive dependencies in the new home, independent of loaded namespaces.
packages <- pl_setup_core()
if (full) packages <- unique(c(packages, unlist(pl_setup_package_set("all"), use.names = FALSE)))
installed <- pl_mac_plan(packages)
stopifnot(!length(installed$drift), length(installed$expected) == if (full) 250L else 94L)
if (full) stopifnot(all(c("edgeR", "DESeq2", "locfit", "MAST", "progress", "hms", "harmony", "RhpcBLASctl") %in% names(installed$expected)))
cat("PASS", length(installed$expected), "pinned packages in the private library\n")
stopifnot(!pl_setup_first(), !dir.exists(file.path(root, "setup.lock")))
# A separate R process must resolve the same bundled runtime.
stopifnot(identical(callr::r(function() R.home()), R.home()))
blocked <- "http://127.0.0.1:1"
Sys.setenv(http_proxy = blocked, https_proxy = blocked,
           NO_PROXY = "127.0.0.1,localhost", no_proxy = "127.0.0.1,localhost")
Sys.unsetenv("SCI_RELEASE_DIR")
worker(TRUE)
# Check the bundled files and the worker's quantitative answer on observed UMI data.
stopifnot(all(file.exists(c("www/normalization-landscape.js", "www/normalization-landscape.css"))))
blood <- read_counts_mex("data/examples/pbmc1k_v3/filtered_feature_bc_matrix")
blood$labels <- blank_labels(blood$barcodes)
blood$features$is_mt <- startsWith(blood$features$name, "MT-")
case <- run_pipeline(blood, list(top_k = 20L, target_fixed = 10000, input_mode = "filtered",
                                 units = "umi", correction = "no"))
# Verify the released questionnaire, fixtures and trace with the bundled R.
stopifnot(file.exists("www/normalization-advisor.css"))
profile <- pl_advisor_profile(case$raw, case$retained, pl_identity(blood)$hash)
route <- pl_advisor_route("major", "mixed", "within")
stopifnot(profile$n == 1064L, profile$g == 33538L, profile$depth[2] == 7069,
          identical(route$choices, c("log10k", "log1k", "pearson")))
archive <- pl_example_case("major", "MS_3", "opposite", NULL, NULL)
miss <- pl_example_reveal(archive)$conditions[[2]]
stopifnot(!miss$near, miss$top == "Pearson100_var", miss$picked == "Pearson100",
          !any(miss$data$method == "Pearson10"), abs(miss$gap - .01648073) < 1e-7)
cat("PASS packaged Normalization Advisor and archived benchmark reveal\n")
panel <- pl_landscape_prepare(case, keep_index = TRUE)
index <- panel$index
panel$index <- NULL
z <- pl_landscape_compute(panel)
entry <- pl_map_entry(case, z, index, "both", 8L, "Log1k")
stopifnot(entry$count == 1, entry$cell_total == 1588, entry$total == 402103,
          length(entry$columns) == 133L, length(entry$rows) == 1732L,
          case$raw[entry$gene, entry$barcode] == entry$count,
          sum(entry$cell_sums) == entry$total, sum(entry$gene_sums) == entry$total)
cat("PASS packaged raw entry, cell total and complete 133 by 1732 block\n")
stopifnot(z$technical, z$n == 1064L, z$genes == 13863L, z$total == 8607417,
          abs(z$risk[["Log10k"]] - 0.156698451309) < 1e-8,
          z$orders$both$detected[1] == 1017L, z$orders$both$detected[9] == 1247L,
          all(vapply(z$orders, function(a)
            abs(sum(a$contribution$Log10k) - z$risk[["Log10k"]]) < 1e-8, logical(1))))
cat("PASS packaged raw landscape, log target example and technical estimate\n")
# Exercise all six held groups without turning a preview into a saved analysis.
stencil <- pl_landscape(case, cap=96L, terrain=TRUE)
preview <- stencil$orders$both
stopifnot(stencil$n == 96L, identical(stencil$terrain$version, "scTerrain 0.2 experimental"),
          length(stencil$terrain$alpha) == 6L, all(stencil$terrain$alpha >= 0 & stencil$terrain$alpha <= 1),
          isTRUE(stencil$terrain$zeroMass > 0 & stencil$terrain$zeroMass < 1),
          length(preview$values$Terrain) == 64L, all(is.finite(preview$values$Terrain)),
          all(preview$values$Terrain >= 0), any(preview$fit$movement > 0),
          all(preview$fit$movement+1e-11 >= abs(preview$values$Terrain-preview$raw)),
          all(preview$fit$mapMovement+1e-11 >= abs(preview$values$Terrain-preview$values$GeneFit)))
cat("PASS packaged scTerrain fitted and observed surfaces in the private library\n")
cat("PASS", plan$mode, "worker, completion marker and local verification\n")
