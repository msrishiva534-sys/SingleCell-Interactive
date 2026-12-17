# Run from the project root. Only installation commands use the internet.
# Rscript tools/setup_annotation.R                          Install and test all optional groups.
# Rscript tools/setup_annotation.R --check                  Local inventory, even before installation.
# Rscript tools/setup_annotation.R --group=analysis         Install and test only this group.
# Rscript tools/setup_annotation.R --group=singler --check  Verify offline with bundled PBMC counts.
# Group names are analysis, singler, celltypist and all.
if (!file.exists("R/setup_backends.R")) stop("Run from the SingleCell Interactive project folder.")
args <- commandArgs(TRUE)
selected <- grep("^--group=", args, value = TRUE)
check_only <- "--check" %in% args
if (length(selected) > 1L || anyDuplicated(args) ||
    any(!args %in% c("--check", paste0("--group=", c("analysis", "singler", "celltypist", "all")))))
  stop("Use [--check] [--group=analysis|singler|celltypist|all].", call. = FALSE)
group <- if (length(selected)) sub("^--group=", "", selected) else "all"
# Match the wizard's library and cache settings. Never create directories on --check.
if (file.exists("R/setup_plan.R")) {
  source("R/setup_plan.R")
  source("R/setup_versions.R")
  source("R/setup_macos.R")
  source("R/setup_demos.R")
  source("R/setup_storage.R")
  pl_setup_environment(create = !check_only)
}
for (file in c("import", "phase_math", "phase_run", "graph_math", "norm_math",
               "annotate_math", "annotate_backends", "setup_backends", "setup_python"))
  source(file.path("R", paste0(file, ".R")))
inventory <- check_only && !length(selected)
run_group <- function() {
  # Share the wizard's lock so two installers cannot repair the same environment concurrently.
  if (!check_only && exists("pl_setup_acquire", mode = "function")) {
    release <- pl_setup_acquire(pl_setup_root())
    on.exit(release())
    pl_mac_start(".")
  }
  pl_setup_backends(group, check_only, probe = !inventory)
}
result <- run_group()
for (key in names(result$details)) {
  # Preserve the reference lines read by existing command-line checks.
  if (key %in% names(pl_references())) cat(sprintf("%-14s %s\n", key, result$details[[key]]))
  else cat(sprintf("%s: %s\n", key, result$details[[key]]))
}
# A plain inventory can report unavailable tools. Requested installations and probes must succeed.
if (!inventory && !result$ok) quit(status = 1L)
