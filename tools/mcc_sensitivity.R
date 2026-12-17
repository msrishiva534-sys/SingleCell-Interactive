# From the SingleCell Interactive folder, run
# Rscript --vanilla tools/mcc_sensitivity.R /path/to/MCC-001-06-1A.counts.matrix.tsv
# Uses the app's own import, QC, and normalization functions. Prints to the console only.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the path to MCC-001-06-1A.counts.matrix.tsv")
path <- normalizePath(args[1], mustWork = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(dirname(normalizePath(script, mustWork = TRUE)))
for (module in c("import", "qc", "review", "normalize", "pipeline")) {
  source(file.path(root, "R", paste0(module, ".R")))
}

example <- c(HBB = "AAACCTGAGCCGGTAA-1", B2M = "AACCATGGTGCCTGTG-1")
data <- read_counts_tsv(path)
if (!all(names(example) %in% rownames(data$counts)) || !all(example %in% data$barcodes)) {
  stop("This matrix lacks genes or barcodes used in the MCC examples.")
}
data$labels <- blank_labels(data$barcodes)
settings <- list(top_k = 20, target_rule = "fixed", target_fixed = 10000, mt_pct_min = 8,
                 nmads = c(total = 5, genes = 5, topk = 5, mt = 3))
cat(sprintf("%s | %d genes x %d barcodes | %d counts\n",
            basename(path), nrow(data$counts), ncol(data$counts), sum(data$counts)))
cat("All supplied barcodes are candidates. Prior filtering and correction are unknown.\n")
cat("Two-sided 5 MADs for log1p totals, log1p genes and top-20 share.\n")
cat("MT flag requires both >8% and log odds above the median + 3 unscaled MADs.\n")
cat("Displayed decimals are rounded. Calculations use full precision.\n")

check_prefix <- function(prefix) {
  # In this TSV the feature name and ID are the same. A blank prefix disables MT QC.
  mt <- nzchar(prefix) & startsWith(toupper(data$features$name), prefix)
  data$features$is_mt <- if (any(mt)) mt else NA
  run <- run_pipeline(data, settings)
  f <- run$flags
  other <- f$flag_total | f$flag_genes | f$flag_topk
  cat(sprintf("\nPrefix %s | %d matched genes\n", if (nzchar(prefix)) prefix else "(blank)", sum(mt)))
  cat(sprintf("Non-MT flags: %d total, %d genes, %d top-20. Union = %d barcodes.\n",
              sum(f$flag_total), sum(f$flag_genes), sum(f$flag_topk), sum(other)))
  if (any(mt)) {
    l <- subset(run$limits, metric == "mt")
    cat(sprintf("MT log odds limit = %.8f + 3 x %.8f = %.8f\n", l$median, l$mad, l$upper))
    cat(sprintf("MT: %d above relative limit, %d above 8%%, %d above both.\n",
                sum(f$flag_mt_relative), sum(f$flag_mt_pct), sum(f$flag_mt)))
    i <- match(example["HBB"], run$metrics$barcode)
    m <- run$metrics[i, ]
    cat(sprintf("MT at %s = %d / %d x 100 = %.5f%%\n",
                m$barcode, m$mt, m$total, m$mt_pct))
    cat(sprintf("Log odds = ln((%d + 1) / (%d - %d + 1)) = %.8f\n",
                m$mt, m$total, m$mt, m$mt_logodds))
  } else cat("MT measurements unavailable. MT check skipped.\n")
  cat(sprintf("MT and another flag = %d. MT alone = %d.\n",
              sum(f$flag_mt & other), sum(f$flag_mt & !other)))
  cat(sprintf("Retained = %d - (%d + %d - %d) = %d\n", nrow(f), sum(other),
              sum(f$flag_mt), sum(other & f$flag_mt), length(run$retained)))
  stopifnot(all(run$metrics$scorable), identical(f$barcode[!f$flagged], run$retained))
  patterns <- with(f, paste0(as.integer(flag_total), as.integer(flag_genes),
                             as.integer(flag_topk), as.integer(flag_mt)))
  cat("Exact combinations in order total, genes, top-20, MT (1 means flagged)\n")
  print(table(patterns))

  for (gene in names(example)) {
    before <- sum(run$raw[gene, ])
    trace <- trace_gene(run$branch, gene, run$target)
    kept <- sum(trace$input)
    cat(sprintf("%s excluded = %d - %d = %d (%.4f%% of original), %d retained zeros.\n",
                gene, before, kept, before - kept, 100 * (before - kept) / before, sum(trace$input == 0)))
    one <- trace[trace$barcode == example[gene], ]
    if (nrow(one) != 1L) stop("Expected a retained barcode for ", gene)
    cat(sprintf("%s at %s = %d / %d x %d = %.8f. ln(1 + %.8f) = %.8f.\n",
                gene, one$barcode, one$input, one$total, run$target, one$scaled, one$scaled, one$logged))
    stopifnot(one$input == run$raw[gene, one$barcode],
              one$total == sum(run$raw[, one$barcode]),
              abs(one$logged - log1p(one$input / one$total * run$target)) < 1e-10)
  }
  run$retained
}

standard <- check_prefix("MT-")
single <- check_prefix("MT-CO1")
disabled <- check_prefix("")
stopifnot(setequal(single, disabled), all(standard %in% disabled),
          length(standard) == 3530L, length(single) == 3648L)
cat(sprintf("\nMT-CO1 and blank retain the same barcodes. MT- excludes %d additional barcodes.\n",
            length(setdiff(disabled, standard))))
