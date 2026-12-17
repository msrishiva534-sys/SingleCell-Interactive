# Evaluate the cell typing backends against independent labels (acceptance D05, D07).
# Data: Zheng et al. 2017 FACS-sorted PBMC populations, DuoClustering2018
# sce_full_Zhengmix8eq (3,994 cells, 8 sorted types, hg19). The sort labels come
# from antibodies, not from expression models. The data are not shipped; fetch
# them once with BiocManager::install("DuoClustering2018") and an internet
# connection, or pass a saved list(counts, rows, cols) .rds as the first argument.
#
#   Rscript tools/evaluate_zheng.R [zheng8.rds] [out.md]
#
# Writes a Markdown report. Every number is per sorted class with denominators.
user_lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_lib) && dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
suppressPackageStartupMessages({ library(shiny); library(Matrix) })
for (file in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(file)
args <- commandArgs(TRUE)
out_md <- if (length(args) >= 2) args[2] else "docs/EVALUATION-ZHENG.md"
if (length(args) >= 1 && file.exists(args[1])) {
  z <- readRDS(args[1])
} else {
  if (!requireNamespace("DuoClustering2018", quietly = TRUE)) stop("Install DuoClustering2018 or pass a saved .rds.")
  s <- DuoClustering2018::sce_full_Zhengmix8eq()
  z <- list(counts = methods::as(SingleCellExperiment::counts(s), "dgCMatrix"),
            rows = as.data.frame(SummarizedExperiment::rowData(s)), cols = as.data.frame(SummarizedExperiment::colData(s)))
}
truth <- z$cols$phenoid
counts <- z$counts
# Original column names contain the sort label. Replace them so no model sees the answer.
cells <- sprintf("zheng%04d", seq_len(ncol(counts)))
colnames(counts) <- cells
rownames(counts) <- z$rows$id
features <- data.frame(feature_id = z$rows$id, name = z$rows$symbol, stringsAsFactors = FALSE)
sym <- pl_symbol_layer(counts, features)
cat(sprintf("Zheng 8 sorted types: %d cells, %d genes (%d duplicate symbols, first ID kept)\n",
            ncol(counts), nrow(counts), length(sym$duplicated)))
truth_coarse <- c(b.cells = "B cell", cd14.monocytes = "Monocyte / macrophage", cd56.nk = "NK / ILC",
                  cd4.t.helper = "T cell", memory.t = "T cell", naive.t = "T cell", regulatory.t = "T cell",
                  naive.cytotoxic = "T cell")[truth]
fmt_pct <- function(x) ifelse(is.na(x), "undefined", sprintf("%.1f%%", 100 * x))
section <- function(title, ev, note) {
  p <- ev$per_class
  c(sprintf("### %s", title), "", note, "",
    sprintf("Coverage (called, not Unknown): %s · rejected: %s · correct among called and mapped: %s", fmt_pct(ev$coverage), fmt_pct(ev$rejection),
            fmt_pct(ev$accuracy_called_mapped)), "",
    "| Sorted class (coarse) | Cells | Called | Predicted as class | Correct | Precision | Recall | Rejected | No mapping |",
    "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    sprintf("| %s | %d | %d | %d | %d | %s | %s | %d | %d |", p$class, p$cells, p$called, p$predicted_as, p$correct,
            fmt_pct(p$precision), fmt_pct(p$recall), p$rejected, p$unmapped), "")
}
report <- c("# Cell typing against independent sort labels (Zheng et al. 2017)", "",
  sprintf("Generated %s by `Rscript tools/evaluate_zheng.R`. Data: DuoClustering2018 `sce_full_Zhengmix8eq`, %d cells, 8 FACS-sorted populations, all from one donor.",
          format(Sys.time(), "%Y-%m-%d %H:%M"), ncol(counts)),
  "", "Precision and recall are computed after an explicit coarse mapping (`pl_suggest_coarse`, the app default). Sorted T-cell subsets are pooled to `T cell` because the coarse vocabulary has no CD4/CD8 split.",
  "Limits: one donor, so donor hold-out is impossible. Each sorted population was a separate 10x capture mixed in silico, so labels are confounded with capture, and there are no cross-type doublets or shared ambient RNA. Sorted populations are cleaner than a real sample. CellTypist's training data overlap with these cells is unknown; Monaco and HPCA are bulk references with no cell overlap.",
  "This is evidence about these sorted cells, not about your sample.", "")
results <- list()
for (ref_id in c("monaco_main", "hpca_main")) {
  st <- pl_backend_status(ref_id)
  if (!st$ok) { report <- c(report, sprintf("### SingleR · %s", ref_id), "", paste("SKIP:", st$reason), ""); next }
  r <- pl_run_singler(sym$counts, cells, ref_id, st$path)
  pred <- ifelse(is.na(r$raw$pruned), "Unknown", r$raw$pruned)
  ev <- pl_evaluate(truth_coarse, pred, pl_suggest_coarse(r$labels))
  results[[ref_id]] <- ev
  report <- c(report, section(sprintf("SingleR %s · %s", r$versions[["SingleR"]], pl_references()[[ref_id]]$label), ev,
    if (ref_id == "hpca_main") "Intentionally mismatched reference: mostly cultured primary cells, microarray. Expect lower precision for subsets it lacks." else
      "Matched tissue: sorted blood immune populations, bulk RNA-seq."))
}
for (ref_id in c("immune_high", "immune_low")) {
  st <- pl_backend_status(ref_id)
  if (!st$ok) { report <- c(report, sprintf("### CellTypist · %s", ref_id), "", paste("SKIP:", st$reason), ""); next }
  r <- pl_run_celltypist(sym$counts, cells, ref_id, st$python, st$path, normalizePath("."))
  ev <- pl_evaluate(truth_coarse, r$raw$label, pl_suggest_coarse(r$labels))
  results[[ref_id]] <- ev
  report <- c(report, section(sprintf("CellTypist %s · %s", r$versions[["celltypist"]], pl_references()[[ref_id]]$label), ev,
    "Best-match mode, no majority voting. CellTypist has no Unknown call here, so every cell receives a label."))
}
# D05: hold B cells out of Monaco and query the sorted B cells.
st <- pl_backend_status("monaco_main")
if (st$ok) {
  ref <- pl_load_reference("monaco_main", st$path)
  keep <- ref$labels != "B cells"
  d <- tempfile("pencil-ref-"); dir.create(d)
  ex <- data.frame(gene = rownames(ref$logcounts), ref$logcounts[, keep], check.names = FALSE)
  utils::write.table(ex, file.path(d, "expression.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  utils::write.table(data.frame(sample = colnames(ref$logcounts)[keep], label = ref$labels[keep]), file.path(d, "labels.tsv"),
                     sep = "\t", quote = FALSE, row.names = FALSE)
  r <- pl_run_singler(sym$counts, cells, "local_ref", local = list(expression = file.path(d, "expression.tsv"), labels = file.path(d, "labels.tsv")))
  pred <- ifelse(is.na(r$raw$pruned), "Unknown", r$raw$pruned)
  ho <- pl_holdout_report(truth, pred, "b.cells", r$raw$delta_next)
  results$holdout <- ho
  unlink(d, recursive = TRUE)
  report <- c(report, "### Held-out type (D05): Monaco without `B cells`, queried with the sorted B cells", "",
    sprintf("Reference loaded through the plain-text local-reference path (%d samples, %d labels, B cells removed).", sum(keep), length(unique(ref$labels[keep]))),
    sprintf("Of %d sorted B cells, %d were pruned to Unknown. The rest received a label the reference does contain:", ho$cells, ho$rejected), "",
    "| Assigned label | Cells |", "|---|---:|", sprintf("| %s | %d |", names(ho$destinations), as.integer(ho$destinations)), "",
    "SingleR delta.next (gap between the best and next label after fine-tuning), 10th / 50th / 90th percentile:", "",
    "| Group | 10% | 50% | 90% |", "|---|---:|---:|---:|",
    sprintf("| %s | %.3f | %.3f | %.3f |", c("Held-out B cells", "Other sorted cells"), ho$score[, 1], ho$score[, 2], ho$score[, 3]), "",
    "A forced match can look confident. Check MS4A1, CD79A and CD79B in Marker review before accepting a label for such a group.", "")
}
dir.create(dirname(out_md), showWarnings = FALSE, recursive = TRUE)
writeLines(report, out_md, useBytes = TRUE)
saveRDS(results, file.path(tempdir(), "zheng-results.rds"))
cat("Wrote", out_md, "\n")
invisible(results)
