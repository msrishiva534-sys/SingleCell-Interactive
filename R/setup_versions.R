# Read the tested release without activating renv or changing a user's RStudio project.
pl_version_plan <- function(packages, project = ".", installed = NULL) {
  if (pl_mac_active()) return(pl_mac_plan(packages, project, installed))
  lock <- jsonlite::read_json(file.path(project, "renv.lock"), simplifyVector = FALSE)
  records <- lock$Packages
  unknown <- setdiff(packages, names(records))
  if (length(unknown)) stop("No tested version for ", paste(unknown, collapse = ", "))
  # Follow runtime and compilation dependencies. Suggested packages are not required.
  wanted <- unique(unname(packages))
  pending <- wanted
  while (length(pending)) {
    edges <- unlist(lapply(records[pending], function(x) x[c("Depends", "Imports", "LinkingTo")]),
                    use.names = FALSE)
    # A record can contain version constraints. Only package names identify other records.
    names_only <- sub("[[:space:](].*$", "", as.character(edges))
    pending <- setdiff(intersect(names_only, names(records)), wanted)
    wanted <- c(wanted, pending)
  }
  expected <- vapply(records[wanted], function(x) x$Version, character(1))
  if (is.null(installed)) {
    # R searches libraries in order. Index by package name to compare the first copy only.
    db <- utils::installed.packages(noCache = TRUE)
    installed <- setNames(db[, "Version"], db[, "Package"])
  }
  have <- installed[wanted]
  drift <- wanted[is.na(have) | have != expected]
  list(expected = expected, drift = drift, r = lock$R$Version, bioc = lock$Bioconductor$Version)
}

# Keep existing installations intact. Only mismatched packages need a private override.
pl_match_versions <- function(packages, project = ".", check_only = FALSE) {
  plan <- pl_version_plan(packages, project)
  if (pl_mac_active()) {
    # RStudio can retain an old namespace even after we change the library path.
    loaded <- intersect(names(plan$expected), loadedNamespaces())
    active <- vapply(loaded, function(p) as.character(getNamespaceVersion(p)), character(1))
    wrong <- loaded[active != plan$expected[loaded]]
    if (length(wrong)) stop("Restart R before opening SingleCell Interactive. Already loaded versions differ for ",
                            paste(wrong, collapse = ", "), ".")
  }
  if (!length(plan$drift)) return(invisible(FALSE))
  # A different R series can require a different Bioconductor series or compiled binary.
  series <- function(v) paste(head(strsplit(as.character(v), ".", fixed = TRUE)[[1L]], 2L), collapse = ".")
  if (series(getRversion()) != series(plan$r)) {
    message("Version differences from tested R ", plan$r, ". Leaving this R series unchanged.")
    return(invisible(FALSE))
  }
  change <- paste(plan$drift, plan$expected[plan$drift], collapse = ", ")
  if (check_only) stop("Version differences. Run Install selected to restore ", change)
  if (pl_mac_active()) return(pl_mac_install(packages, project))
  message("Restoring tested versions in private storage: ", change)
  # The child starts clean so an already-loaded package cannot dictate the resolver's choice.
  command <- file.path(R.home("bin"), "Rscript")
  script <- file.path(project, "tools", "restore_versions.R")
  result <- system2(command, c("--vanilla", shQuote(script), shQuote(normalizePath(project)), plan$drift))
  if (result != 0L) stop("Could not restore ", change, ". Check internet access and package availability.")
  pl_setup_environment()
  left <- pl_version_plan(packages, project)$drift
  if (length(left)) stop("Still different after restoration: ", paste(left, collapse = ", "))
  invisible(TRUE)
}
