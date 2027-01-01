# Run from the project root with Rscript --vanilla tests/pca.R
source(file.path("R", "import.R"))
source(file.path("R", "step_motivation.R"))
source(file.path("R", "pca.R"))
fixture <- classroom_data()
pca <- pca_classroom(fixture)
stopifnot(
  identical(dim(pca$raw), c(36L, 25L)), identical(dim(pca$parents), c(27L, 2L)),
  identical(pca$names[9], "BagX"), !("Bob + Mia" %in% pca$names),
  all(pca$raw[9, ] == pca$raw[1, ] + pca$raw[4, ]),
  all(pca$raw[10:36, ] == pca$raw[1 + pca$parents[, 1], ] + pca$raw[1 + pca$parents[, 2], ]),
  identical(vapply(pca$fits, function(fit) fit$rank, integer(1)), c(2L, 3L, 12L))
)
z <- scale(log1p(60 * pca$raw / rowSums(pca$raw)))
for (i in seq_along(pca$fits)) {
  fit <- pca$fits[[i]]
  values <- z[, fit$cols + 1L]
  scores <- values %*% fit$weights
  ss <- colSums(scores^2)
  stopifnot(
    max(abs(crossprod(fit$weights) - diag(ncol(values)))) < 1e-10,
    max(abs(rowSums(scores^2) - rowSums(values^2))) < 1e-10,
    abs(sum(ss) - 35 * ncol(values)) < 1e-9,
    abs(sum(ss[1:2]) / sum(ss) - c(1, .8932863, .6040672)[i]) < 1e-6
  )
  if (i == 1) {
    red_green <- cbind(z[, 1] - z[, 7], z[, 1] + z[, 7]) / sqrt(2)
    stopifnot(max(abs(scores - red_green)) < 1e-10)
  }
  if (i == 3) {
    nearest <- function(k) {
      gap <- sweep(scores[, seq_len(k), drop = FALSE], 2, scores[9, seq_len(k)], "-")
      pca$names[order(rowSums(gap^2))[2]]
    }
    stopifnot(nearest(1) == "Amy", nearest(2) == "Joe + Mia")
  }
}
page <- as.character(pcaUI(fixture))
stopifnot(grepl("data-classroom=", page, fixed = TRUE), grepl("pca-rulers", page, fixed = TRUE))
cat("PCA lesson passed for all three fits, the right triangle and the two nearest neighbors.\n")
