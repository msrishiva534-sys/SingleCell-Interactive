# Load only in a test process, after the application code.
# Track the same barcode by name across filtering, reordering and restoration.
cell <- "ATCATCTGACACCA"
# Keep the real job starter available for every other computation.
real_start <- pl_job_start
# Intercept only the two artifact workers to give the test predictable results.
pl_job_start <- function(fun, args, key, label, mode) {
  # Allow PCA, graph and other jobs to follow their usual dispatch path.
  if (!fun %in% c("pl_run_decontx", "pl_run_scdblfinder"))
    return(real_start(fun, args, key, label, mode))
  # Start with the counts that the server actually sent to the worker.
  m <- args$counts
  # Tag the result as simulated so exported provenance can identify it.
  result <- list(versions = c(mock = "test"), settings = list(seed = 42L))
  # The correction case changes one entry and leaves cell membership intact.
  if (fun == "pl_run_decontx") {
    # Changing GP9 from three counts to two also lowers this cell's depth by one.
    m["GP9", cell] <- 2
    # Include the method label used when recording the correction.
    result$method <- "DecontX"
    # Return the edited matrix in the same field as the real worker.
    result$corrected <- m
    # Supply a placeholder per cell so the preview can be rendered.
    result$contamination <- rep(0, ncol(m))
  } else {
    # Only the tracked barcode should be excluded in the doublet scenario.
    result$class <- setNames(ifelse(colnames(m) == cell, "doublet", "singlet"), colnames(m))
    # Keep mock scores in the exact submitted order for the export integrity checks.
    result$score <- setNames(ifelse(colnames(m) == cell, 0.9, 0.1), colnames(m))
    # Provide a fixed display threshold for the simulated result.
    result$threshold <- 0.5
  }
  # Report completion immediately and preserve the registry key for result lookup.
  list(key = key, value = result, poll = function() "done", label = label)
}
