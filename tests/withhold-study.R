# Run from the app root with Rscript --vanilla tests/withhold-study.R.
suppressPackageStartupMessages(library(shiny))
for (f in list.files("R", "[.]R$", full.names = TRUE)) source(f)
failures <- character()
check <- function(label, expr) {
  # Exercise independent cases even if one required helper is missing.
  tryCatch({ force(expr); cat("PASS", label, "\n") }, error = function(e) {
    failures <<- c(failures, label)
    cat("FAIL", label, conditionMessage(e), "\n")
  })
}
panel <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")
panel$labels <- blank_labels(panel$barcodes)
settings <- list(n = 2000L, npc = 30L, scale = TRUE, seed = 42L)
run <- run_pipeline(panel, list(top_k = 20L, target_fixed = 10000))
s <- pl_snapshot(run, pl_identity(panel), settings, pl_versions())
a <- c(s, pl_compute(pl_payload(s)))
g <- pl_graph(a$fit$scores, 30L, 15L, fit_key = a$key)
part <- pl_leiden(g)
id <- "ATCATCTGACACCA"
snapshot <- pl_hash(a, g, part)
check("show all competitors including tied groups, splits, mergers and zero overlaps", {
  old <- c(a="A", b="A", c="B", d="B", e="C")
  new <- c(e="A", c="X", d="Y", a="X", b="Y")
  match <- pl_withhold_matches(old, new, "A")
  stopifnot(nrow(match)==3L, setequal(match$after[match$best], c("X","Y")),
            all(match$tied[match$best]), all(match$merge[match$best]), all(match$split),
            all(match$jaccard[match$best]==1/3), match$jaccard[match$after=="A"]==0)
  same <- pl_withhold_matches(old, setNames(c("3","3","2","2","1"),names(old)), "C")
  stopifnot(sum(same$best)==1, max(same$jaccard)==1, same$after[same$best]=="1")
})
check("independent GP9 deviance and denominators across 80 retained cells", {
  m <- panel$counts
  total <- Matrix::colSums(m[!rownames(m) %in% c("PPBP","PF4"), ])
  y <- as.numeric(m["GP9", ])
  p <- sum(y) / sum(total)
  term <- function(count, mu) ifelse(count == 0, 0, count * log(count / mu))
  d <- 2 * (term(y, total*p) + term(total-y, total*(1-p)))
  tab <- pl_withhold_counts(a, "GP9", total, names(part$membership)[part$membership==part$membership[id]])
  stopifnot(sum(total)==19035, sum(y)==37, nrow(tab)==80, identical(tab$barcode, colnames(m)),
            max(abs(d-tab$deviance))<1e-10, abs(tab$deviance[tab$barcode==id]-9.950698672981606)<1e-11)
  # An estimated zero must not replace an imported detection.
  corrected <- a                                            # Isolate the synthetic adjustment from later real-data tests.
  corrected$expr$counts["GP9",id] <- 0
  adjusted <- pl_withhold_counts(corrected, "GP9", total - 3*(names(total)==id), id)
  stopifnot(adjusted$observed[adjusted$barcode==id]==3, adjusted$input[adjusted$barcode==id]==0)
})
check("platelet study freezes the 228-gene reference, recovers IDs and audits each link", {
  x <- pl_withhold_study(a, g, part, "GP9", part$membership[[id]], TRUE)
  stopifnot(length(x$members)==9L, sum(x$before[x$members])==1438, sum(x$after[x$members])==1401,
            x$before[id]==118, x$after[id]==115, nrow(x$coordinates)==80L,
            nrow(x$matches)==length(unique(x$trial)), max(x$matches$jaccard)==1,
            identical(x$before-x$after, setNames(as.numeric(panel$counts["GP9",]),g$ids)),
            x$links$links==1200L, x$links$kept==1195L, sum(lengths(x$links$retained[x$members]))==133L,
            x$recipe$pairs==639, x$recipe$wins==639, abs(sum(x$counts$deviance)-199.62646236)<1e-6, all(x$ward==1), all(is.finite(x$repeat_ari)))
  stopifnot(identical(snapshot,pl_hash(a,g,part)))
})
check("isolated worker reproduces the public study with no shared app session", {
  args <- pl_withhold_args(a,g,part,"GP9",part$membership[[id]],TRUE)
  job <- pl_job_start("pl_withhold_study",args,"test-study","Withholding","process")
  if (job$poll() != "done") stop(pl_job_error(job))
  x <- pl_job_value(job)
  stopifnot(length(x$members)==9L, x$before[id]==118, x$after[id]==115)
})
check("ordinary run removes exactly one stable ID and supports private and aliased export", {
  # Duplicate symbols in the display must never substitute a different row.
  labelled <- a
  labelled$run$features$name[1:2] <- "GP9"
  x <- pl_withhold_study(labelled,g,part,"GP9",part$membership[[id]],FALSE)
  stopifnot(identical(x$omitted,"GP9"), x$before[id]==168, x$after[id]==165, identical(x$coordinates,a$fit$scores[,1:2]))
  for (private in c(FALSE, TRUE)) {
    where <- tempfile()
    dir.create(where)
    alias <- function(v) if (private) v else paste0("bag",match(v,g$ids))
    pl_export_withhold(where,x,alias)
    # Simulate a one-axis display. A valid one-PC fit should export without an invented PC2.
    if (private) {
      x$coordinates <- x$coordinates[, 1, drop = FALSE]
      pl_export_withhold(where,x,alias)
    }
    cells <- read.csv(file.path(where,"withhold_cells.csv"))
    stopifnot(("PC2" %in% names(cells)) == !private)
    # A bare version string loses its package name when jsonlite unboxes the vector.
    metadata <- jsonlite::read_json(file.path(where, "withhold.json"))
    stopifnot(identical(metadata$recipe$model$versions[["Matrix"]], pl_pkg_version("Matrix")))
    stopifnot(setequal(cells$barcode,alias(g$ids)),nrow(cells)==80L)
    text <- paste(unlist(lapply(list.files(where,full.names=TRUE),readLines)),collapse=" ")
    stopifnot(all(vapply(g$ids, function(b) grepl(b,text,fixed=TRUE),logical(1))==private))
  }
})
check("the GP9 lesson exposes original counts and each first-step subtraction", {
  x <- pl_withhold_study(a, g, part, "GP9", part$membership[[id]], TRUE)
  # Reconstruct both denominators from imported rows and verify the displayed arithmetic.
  stopifnot(identical(x$counts$full, as.numeric(Matrix::colSums(panel$counts))),
            identical(x$counts$PPBP, as.numeric(panel$counts["PPBP", ])),
            identical(x$counts$PF4, as.numeric(panel$counts["PF4", ])),
            all(x$counts$full - x$counts$PPBP - x$counts$PF4 == x$counts$before),
            grepl("168 − 36 − 14 = 118", as.character(pl_withhold_trace(x, id)), fixed = TRUE))
  folder <- tempfile()
  dir.create(folder)
  pl_export_withhold(folder, x, function(v) paste0("bag", match(v, g$ids)))
  cells <- read.csv(file.path(folder, "withhold_cells.csv"))
  stopifnot(identical(cells$full - cells$PPBP - cells$PF4, cells$before), length(cells$full) == 80L)
})
check("an all-zero measured gene is distinct from an unavailable observation", {
  # Synthetic zero row. Hiding it cannot change depth or produce artificial signal.
  zero <- a
  zero$expr$counts["GP9", ] <- 0
  zero$run$raw["GP9", ] <- 0
  totals <- Matrix::colSums(zero$expr$counts)
  cells <- pl_withhold_counts(zero, "GP9", totals, id)
  stopifnot(all(cells$deviance == 0), all(cells$before == cells$after))
  zero$run$raw["GP9", id] <- NA_real_
  err <- tryCatch(pl_withhold_counts(zero, "GP9", totals, id), error = conditionMessage)
  stopifnot(is.character(err), grepl("unavailable", err))
})
if (length(failures)) stop(length(failures), " withholding study checks failed.")
