# Build a ZIP named for the checkout next to this project folder, then extract it to a temp
# folder and check that the app starts from the clean copy.
#   Rscript --vanilla tools/package.R
# Excludes caches, model files, private inputs, local libraries, browser profiles,
# screenshots and R session files. Exclude the optional archives even if stored inside the checkout.
user_lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_lib) && dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
stopifnot(file.exists("app.R"), file.exists("SingleCell-Interactive.Rproj"))
root <- normalizePath(".")
name <- basename(root)
files <- list.files(".", recursive = TRUE, all.files = TRUE, no.. = TRUE)
drop <- grepl("(^|/)(\\.Rproj\\.user|\\.git|renv|packrat|__pycache__|\\.ipynb_checkpoints|node_modules)(/|$)", files) |
  grepl("(^|/)\\.(Rhistory|RData|DS_Store)$", files) |
  grepl("\\.(rds|RData|pkl|h5|h5ad|loom|log|errors|tmp)$", files, ignore.case = TRUE) |
  grepl("^tests/e2e/(screens|screens-next)/", files) |
  grepl("(^|/)(browser-profile|celltypist-venv|PencilLab|SingleCellInteractive|runtime-r[0-9.]+-[^/]+)(/|$)", files)
# Keep the optional downloads out of a source distribution, including custom cache locations.
drop <- drop | grepl("^(dist|[.]build-inputs|[.]r-build|scratch-python)/", files) | basename(files) %in% c("GSE84133_RAW.tar", "GSE229791_PDC101.gex.matrix.txt.gz",
                                      "pbmc_1k_protein_v3_filtered_feature_bc_matrix.tar.gz")
ship <- files[!drop]
big <- ship[file.size(ship) > 20 * 2^20]
if (length(big)) stop("Unexpected large files: ", paste(big, collapse = ", "))
cat(sprintf("Shipping %d files, leaving out %d:\n", length(ship), sum(drop)))
if (any(drop)) cat(paste0("  - ", files[drop], collapse = "\n"), "\n")
out <- file.path(dirname(root), paste0(name, ".zip"))
unlink(out)
old <- setwd(dirname(root))
zip::zip(out, file.path(name, ship), mode = "mirror")
setwd(old)
cat(sprintf("Wrote %s (%.1f MB)\n", out, file.size(out) / 2^20))

# Clean extraction check: unzip, start the app headless, request the page.
tmp <- tempfile("pencil-extract-"); dir.create(tmp)
zip::unzip(out, exdir = tmp)
app_dir <- file.path(tmp, name)
stopifnot(file.exists(file.path(app_dir, "app.R")), file.exists(file.path(app_dir, "data/examples/pbmc1k_v3/filtered_feature_bc_matrix/matrix.mtx.gz")))
port <- 8800L + sample.int(400, 1)
p <- callr::r_bg(function(dir, port) { setwd(dir); shiny::runApp(".", port = port, launch.browser = FALSE) },
                 list(app_dir, port), libpath = .libPaths(), stderr = "2>&1")
ok <- FALSE
for (i in 1:60) {
  Sys.sleep(1)
  page <- tryCatch(suppressWarnings(readLines(sprintf("http://127.0.0.1:%d/", port), warn = FALSE)), error = function(e) NULL)
  if (length(page) && any(grepl("SingleCell Interactive", page)) && any(grepl("Load PBMC 1k", page))) { ok <- TRUE; break }
  if (!p$is_alive()) break
}
log <- tryCatch(p$read_output(), error = function(e) "")
p$kill()
unlink(tmp, recursive = TRUE)
if (!ok) { cat(log, "\n"); stop("The extracted app did not start.") }
cat("PASS clean extraction starts and serves Learn, Explore and the PBMC 1k button on port", port, "\n")
