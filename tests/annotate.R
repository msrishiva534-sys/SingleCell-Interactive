# Run at the project root: Rscript --vanilla tests/annotate.R
# Acceptance D01-D03 and D06 state checks. Backend runs are in tests/annotate-backends.R.
user_lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_lib) && dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
suppressPackageStartupMessages(library(shiny))
for (file in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(file)
fx <- function(name) utils::read.delim(file.path("tests", "acceptance", "fixtures", name), stringsAsFactors = FALSE)
A <- fx("labels-A.tsv"); B <- fx("labels-B.tsv")
cells <- unique(rbind(A[c("capture", "barcode")], B[c("capture", "barcode")]))
cells <- cells[order(cells$capture, cells$barcode), ]
for (flip in c(FALSE, TRUE)) {
  a <- pl_join_labels(cells, if (flip) A[nrow(A):1, ] else A)
  b <- pl_join_labels(cells, if (flip) B[nrow(B):1, ] else B)
  cmp <- pl_compare_labels(a, b)
  stopifnot(cmp$n == 5L, cmp$both == 3L, cmp$agree == 2L, cmp$disagree == 1L, cmp$called_a == 4L, cmp$called_b == 4L,
            cmp$only_a == 1L, cmp$only_b == 1L)
  hit <- which(cmp$status == "Disagree")
  stopifnot(identical(cells$capture[hit], "one"), identical(cells$barcode[hit], "B"))
  stopifnot(sum(cells$barcode == "A") == 2L)
}
cat("PASS D01 five composite keys, 3 called by both, 2 agree, disagreement = capture one / barcode B (both file orders)\n")

# D02 · missing, unknown, duplicate, unmapped.
a <- pl_join_labels(cells, A[-3, ])
stopifnot(a$state[a$capture == "one" & a$barcode == "C"] == "missing",
          a$state[a$capture == "one" & a$barcode == "D"] == "unknown")
dup <- rbind(A, A[1, ])
stopifnot(inherits(try(pl_join_labels(cells, dup), silent = TRUE), "try-error"))
fine <- B; fine$label[fine$label == "T"] <- "CD8 T"
map_b <- c("CD8 T" = "T", "B" = "B")
a <- pl_join_labels(cells, A); b <- pl_join_labels(cells, fine)
raw <- pl_compare_labels(a, b)
mapped <- pl_compare_labels(a, b, map_a = c(T = "T", B = "B", Myeloid = "Myeloid"), map_b = map_b)
stopifnot(raw$agree == 1L, mapped$agree == 2L)
partial <- pl_compare_labels(a, b, map_a = c(T = "T", B = "B"), map_b = c("B" = "B"))
stopifnot(partial$unmapped >= 1L, partial$disagree + partial$agree + partial$unmapped == partial$both)
cat("PASS D02 missing vs unknown, duplicate key rejected, raw and mapped labels counted separately, unmapped never scored\n")

# D03 · compatibility.
x <- pl_compatibility("immune_low", "Mus musculus", c("Cd3e", "Ms4a1"), c("CD3E", "MS4A1"))
stopifnot(!x$ok, any(grepl("Homo sapiens", x$problems)))
x <- pl_compatibility("immune_low", "Homo sapiens", c("GENE1", "GENE2"), c("CD3E", "MS4A1"))
stopifnot(!x$ok, x$overlap$matched == 0L)
x <- pl_compatibility("immune_low", "Homo sapiens", c("CD3E", "IL7R", "XIST"), c("CD3E", "MS4A1", "CD14", "IL7R"))
stopifnot(x$ok, x$overlap$matched == 2L, x$overlap$of_model == 0.5, abs(x$overlap$of_measured - 2/3) < 1e-12,
          "MS4A1" %in% x$overlap$missing_decisive)
old <- Sys.getenv("PENCIL_CELLTYPIST_PYTHON"); Sys.setenv(PENCIL_CELLTYPIST_PYTHON = "Z:/no/python.exe", PENCIL_CACHE = tempfile())
st <- pl_backend_status("immune_low")
stopifnot(!st$ok, nzchar(st$action))
Sys.setenv(PENCIL_CELLTYPIST_PYTHON = old); Sys.unsetenv("PENCIL_CACHE")
cat("PASS D03 species mismatch and zero overlap blocked, partial overlap reported both ways, unavailable backend named with an action\n")

# D06 · review edits, exceptions, preview count and exact undo.
r <- pl_empty_review(cells)
stopifnot(inherits(try(pl_review_edit(r, "A", "accepted", "T", "why", "x"), silent = TRUE), "try-error"))
e1 <- pl_review_edit(r, cells$barcode[cells$capture == "one"], "accepted", "T cell", "markers CD3E", "cluster C1",
                     exceptions = "C", capture = "one")
stopifnot(e1$changed == 3L, identical(e1$skipped, "C"), is.na(e1$review$label[e1$review$barcode == "C"]),
          is.na(e1$review$label[e1$review$capture == "two"]))
undone <- pl_review_undo(e1$review, e1)
stopifnot(identical(undone, r))
e2 <- pl_review_edit(e1$review, "C", "unresolved", reason = "conflicting markers", source = "cell", capture = "one")
stopifnot(e2$review$status[e2$review$barcode == "C" & e2$review$capture == "one"] == "unresolved")
stopifnot(inherits(try(pl_review_edit(r, "A", "accepted", "T", "", "x", capture = "one"), silent = TRUE), "try-error"))
pred <- pl_join_labels(cells, B)
conf <- pl_review_conflicts(e1$review, pred, map = c(T = "T cell", B = "B cell", Myeloid = "Myeloid"))
stopifnot(length(conf) == 1L, e1$review$barcode[conf] == "B")
keys <- paste(cells$capture, cells$barcode, sep = "")
own <- pl_review_edit(r, cells$barcode[cells$capture == "one"], "accepted", stats::setNames(c("T", NA, "B", NA, "M"), keys), "accept model calls", "A", capture = "one")
stopifnot(own$changed == 2L)
cat("PASS D06 cluster edit with exception, preview count, exact undo, new predictions flag conflicts without overwriting\n")

# Coarse mapping suggestions are explicit and editable. Unknown stays unmapped.
s <- pl_suggest_coarse(c("Classical monocytes", "Tcm/Naive helper T cells", "Naive B cells", "MAIT cells", "CD16+ NK cells",
                         "Plasmacytoid dendritic cells", "Plasma cells", "Megakaryocytes/platelets", "Progenitors", "Something odd"))
stopifnot(identical(unname(s), c("Monocyte / macrophage", "T cell", "B cell", "T cell", "NK / ILC", "Dendritic cell",
                                 "Plasma cell", "Platelet", "Progenitor", NA)))
cat("PASS coarse label suggestions, unmatched label left unmapped\n")
