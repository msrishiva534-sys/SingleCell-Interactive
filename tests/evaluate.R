# Run at the project root: Rscript --vanilla tests/evaluate.R
# Arithmetic of the independent-label evaluation (D07) and held-out report (D05).
# The real run on Zheng 2017 sorted PBMCs is tools/evaluate_zheng.R (data not shipped).
user_lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_lib) && dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
suppressPackageStartupMessages(library(shiny))
for (file in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(file)
truth <- c("T", "T", "T", "B", "B", "Mono")
pred <- c("CD4 T", "CD8 T", "Unknown", "Naive B", "CD4 T", "Weird")
map <- c("CD4 T" = "T", "CD8 T" = "T", "Naive B" = "B")
ev <- pl_evaluate(truth, pred, map)
p <- ev$per_class
stopifnot(identical(ev$status, c("Correct", "Correct", "Rejected", "Correct", "Wrong", "No mapping")))
stopifnot(p$precision[p$class == "T"] == 2 / 3, p$recall[p$class == "T"] == 2 / 3,
          p$precision[p$class == "B"] == 1, p$recall[p$class == "B"] == 1 / 2,
          is.na(p$precision[p$class == "Mono"]), p$recall[p$class == "Mono"] == 0, p$unmapped[p$class == "Mono"] == 1L)
stopifnot(ev$coverage == 5 / 6, ev$accuracy_called_mapped == 3 / 4)
cat("PASS D07 arithmetic: T precision 2/3 recall 2/3, B 1/1 and 1/2, unmapped never scored as a class error, rejected kept apart\n")
ho <- pl_holdout_report(c("B", "B", "B", "T"), c("DC", "DC", "Unknown", "T"), "B", c(.5, .4, .1, .3))
stopifnot(ho$cells == 3L, ho$rejected == 1L, ho$destinations[["DC"]] == 2L, nrow(ho$score) == 2L)
cat("PASS D05 held-out report counts destinations, rejections and score spread for the absent type\n")
