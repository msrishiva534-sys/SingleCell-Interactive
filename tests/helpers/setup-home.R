# These tests open Setup directly, after the stage that run.R normally performs.
# A new home must use the same lock as the library providing the running Shiny.
setup_test_library <- function(home, optional = FALSE) {
  source("R/setup_plan.R", local = TRUE)                # Use the launcher's own library location.
  source("R/setup_macos.R", local = TRUE)               # Resolve dependencies from the shipped Mac lock.
  lib <- dirname(find.package("shiny", quiet = TRUE))   # Read the active profile before redirecting any paths.
  target <- pl_mac_library(home)                       # All test writes belong to the disposable home.
  if (!identical(basename(lib), basename(target))) {
    # Source installations use renv.lock and read their existing search path.
    return(list(files = character(), verify = function() stopifnot(!dir.exists(target))))
  }

  # Reproduce Basic first. The backend checks also need any installed optional dependencies.
  roots <- pl_setup_core()
  if (optional) {
    source("R/setup_backends.R", local = TRUE)
    roots <- c(roots, unlist(pl_setup_package_set("all"), use.names = FALSE))
  }
  pins <- pl_mac_plan(roots, installed = character())$expected
  supplied <- names(pins)[dir.exists(file.path(lib, names(pins)))]
  stopifnot(pl_mac_supported(), length(supplied) > 0L,
            dir.create(target, recursive = TRUE, mode = "0700"))
  # Clone on APFS. A symlink would expose the real library to a repair operation.
  args <- c("-cRP", shQuote(file.path(lib, supplied)), shQuote(target))
  stopifnot(system2("/bin/cp", args) == 0L)
  # Check the private inventory before Setup can try an installation or repair.
  db <- utils::installed.packages(lib.loc = target, noCache = TRUE)
  installed <- setNames(db[, "Version"], db[, "Package"])
  stopifnot(!length(pl_mac_plan(pl_setup_core(), installed = installed)$drift),
            setequal(names(installed), supplied), all(installed[supplied] == pins[supplied]))
  # Track all initial files, including hidden ones. Reject links and reject any change on exit.
  hash <- pl_mac_tree_hash(target)
  stopifnot(!is.na(hash))
  files <- list.files(target, all.files = TRUE, recursive = TRUE, full.names = TRUE)
  list(files = files, verify = function() stopifnot(identical(pl_mac_tree_hash(target), hash)))
}
