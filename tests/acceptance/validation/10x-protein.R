# From the application root, run Rscript --vanilla tests/acceptance/validation/10x-protein.R /path/to/pbmc_1k_protein_v3_filtered_feature_bc_matrix.tar.gz
# 10x Genomics. 1k PBMCs from a healthy donor, TotalSeq-B, Cell Ranger 3.0.0. CC BY 4.0.
# https://www.10xgenomics.com/datasets/1-k-pbm-cs-from-a-healthy-donor-gene-expression-and-cell-surface-protein-3-standard-3-0-0
# https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_protein_v3/pbmc_1k_protein_v3_filtered_feature_bc_matrix.tar.gz
# CITEViz illustrates CD3/CD19 gating on a different dataset (https://doi.org/10.1186/s12859-024-05762-1).
# This local exploratory gate uses raw antibody counts. Its cutoffs have no clinical calibration.
# Both assays come from the same barcodes. RNA feature withholding is a computational intervention.

# Use the production numerical path without starting Shiny or running an external annotation service.
for (module in c("import", "review", "qc", "normalize", "pipeline", "phase_run", "phase_math",
                 "graph_math", "norm_math", "normalization_overlap", "withhold_refit", "artifact_math", "research_sensitivity"))
  source(file.path("R", paste0(module, ".R")))                  # Read each module once from the app root.
args <- commandArgs(trailingOnly = TRUE)                       # Require exactly one local filtered archive.
stopifnot(length(args) == 1L, file.exists(args[[1L]]))         # A missing fixture fails the check.
archive <- normalizePath(args[[1L]])                            # Keep the original file untouched.
sha <- digest::digest(file = archive, algo = "sha256")         # Verify the compressed bytes before unpacking.
stopifnot(sha == "4e37acda6a67f905d9eb8fd66b70e6197bb5efe5e4020e1e88633f5419f0d0d5")
cat("10x pbmc_1k_protein_v3 SHA-256", sha, "\n")                # Identify this assay separately from RNA-only PBMC1k.
print(c(pl_graph_versions(), irlba = pl_pkg_version("irlba"))) # Record PCA, graph and Leiden software versions.
root <- tempfile("protein-mex-")                               # Use a fresh session directory for this public capture.
stopifnot(dir.create(root))                                    # Never reuse another run's extraction.
utils::untar(archive, exdir = root)                            # Extract the verified three-file MEX.
mex <- file.path(root, "filtered_feature_bc_matrix")            # Locate feature, barcode and count files.

# Compare import to an independent Matrix Market reader before using antibodies as held-out observations.
raw <- local({
  con <- gzfile(file.path(mex, "matrix.mtx.gz"), "rt")         # Stream compressed triplets without a dense copy.
  on.exit(close(con))                                          # Close the stream even on an invalid coordinate.
  methods::as(Matrix::readMM(con), "CsparseMatrix")            # Convert to a sparse column-oriented matrix.
})
feat <- read.delim(file.path(mex, "features.tsv.gz"), header = FALSE, quote = "", colClasses = "character")
ids <- readLines(file.path(mex, "barcodes.tsv.gz"))  # The archive uses one barcode per column.
dimnames(raw) <- list(feat$V1, ids)                            # Join stable IDs in the deposited axis order.
adt <- feat$V3 == "Antibody Capture"                           # All antibodies are excluded from every RNA fit.
rna <- feat$V3 == "Gene Expression"                            # This mask alone defines eligible RNA molecules.
stopifnot(length(ids) == 713L, sum(rna) == 33538L, sum(adt) == 17L, all(adt | rna), !anyDuplicated(ids))
d <- read_counts_mex(mex)                                      # Exercise the app's actual default import.
stopifnot(identical(d$barcodes, ids), identical(d$features$feature_id, feat$V1[rna]),
          all(d$features$type == "Gene Expression"), !any(rownames(d$counts) %in% feat$V1[adt]),
          identical(d$counts, raw[rna, , drop = FALSE]))       # Require all 713 × 33,538 entries to match.
ab <- as.matrix(raw[adt, , drop = FALSE])                     # Only these 17 rows need a dense representation.
stopifnot(all(Matrix::colSums(raw) == Matrix::colSums(d$counts) + colSums(ab)))
stopifnot(sum(d$counts) == 5167044, sum(ab) == 3686238)          # Check assay totals independently of PCA behavior.
cat("PASS separated", sum(d$counts), "RNA counts from", sum(ab), "antibody counts across", length(ids), "barcodes.\n")

# Freeze the protein-only rule before inspecting any PCA, RNA groups or withheld expression.
# A +1 pseudocount keeps a threefold comparison meaningful if the comparator has zero counts.
gate <- function(fold) {
  ig <- apply(ab[c("IgG1", "IgG2a", "IgG2b"), ], 2L, median)   # Take the middle control for each barcode.
  high <- function(y) y >= 10 & y + 1 >= fold * (ig + 1)        # Require both an absolute and a relative signal.
  b <- ab["CD19", ]                                            # Hold out B-associated antibody measurements.
  t <- ab["CD3", ]                                             # Hold out T-associated antibody measurements.
  label <- ifelse(high(b) | high(t), "ambiguous", "below")     # Neither high means below this gate, not proven negative.
  label[high(b) & b + 1 >= fold * (t + 1)] <- "CD19"           # Assign only a clear excess over the other marker.
  label[high(t) & t + 1 >= fold * (b + 1)] <- "CD3"            # Apply the symmetric rule to the other side.
  stopifnot(identical(names(label), ids), !anyNA(label))       # Require one observation for every barcode.
  label
}
folds <- c(3L, 2L, 4L)                                       # Three is primary. Two and four check threshold sensitivity.
gates <- lapply(folds, gate)                                  # Freeze all calls on the complete filtered capture.
cat("Marker high if y >= 10 and y+1 >= F*(median Ig+1). Dominant if also y+1 >= F*(other+1).\n")
cat("F=3 primary. Neither high is below gate. High without dominance is ambiguous.\n")
symbols <- c("CD19", "CD3D", "CD3E", "CD3G")                    # Remove the RNA markers together, regardless of their rank.
omit <- c("ENSG00000177455", "ENSG00000167286", "ENSG00000198851", "ENSG00000160654")
stopifnot(identical(d$features$name[match(omit, d$features$feature_id)], symbols))

# Withholding begins only after the cohort has been fixed by standard RNA QC.
d$features$is_mt <- startsWith(d$features$name, "MT-")         # Use the human mitochondrial prefix on RNA genes.
d$labels <- blank_labels(ids)                                  # No antibody calls, curated labels or prior overrides.
d$source_md5 <- unname(tools::md5sum(archive))                 # Bind the fit to the immutable input.
qc <- run_pipeline(d, list(top_k = 20L, target_fixed = 10000, units="umi",correction="no"))  # Default MADs 5/5/5/3, MT floor 8%, fixed log target.
keep <- qc$retained                                           # Retain every accepted barcode in all subsequent fits.
stopifnot(identical(qc$branch, raw[rna, keep, drop = FALSE]))  # No protein counts or altered RNA values reach PCA.
cat("RNA QC top 20, 5/5/5/3 MADs, MT > 8%, kept", length(keep), "of", length(ids), "\n")
# Post hoc check of differential attrition. A flagged cell need not be biologically invalid.
flags <- qc$flags[match(ids, qc$flags$barcode), ]              # Pair flags and protein groups by ID.
stopifnot(identical(flags$barcode, ids), identical(ids[!flags$flagged], keep))
cat("Primary gate and RNA QC. Individual flag categories can overlap.\n")
print(rowsum(cbind(total = rep(1, length(ids)), excluded = as.integer(flags$flagged),
                   depth = flags$flag_total, genes = flags$flag_genes,
                   top20 = flags$flag_topk, mt = flags$flag_mt), gates[[1L]]))
# Estimate doublets as a separate diagnostic. No matched empty droplets were supplied in this filtered archive.
db <- pl_run_scdblfinder(qc$branch, "TotalSeq-B", seed = 42L)
stopifnot(identical(names(db$class), keep), all(is.finite(db$score)))
cat("scDblFinder predicted", sum(db$class == "doublet"), "of", length(keep),
    "doublets. No exclusion or ambient correction applied.\n")
settings <- list(n = 2000L, npc = 30L, scale = TRUE, seed = 42L) # Freeze the feature budget and PCA settings.
s <- pl_snapshot(qc, pl_identity(d), settings, pl_versions())  # Attach the cohort and software provenance.
a <- c(s, pl_compute(pl_payload(s)))                           # Fit scaled log RNA at a fixed target of 10,000.
stopifnot(!is.null(a$fit), ncol(a$fit$scores) == 30L, a$expr$target == 10000)
g <- pl_graph(a$fit$scores, 30L, 15L, "euclidean", a$key)       # Use all 30 PCs and 15 other cells per source.
part <- pl_leiden(g, resolution = 1, seed = 42L)                # Partition the weighted graph, never the UMAP.
before <- pl_hash(a, g, part, gates)                           # Detect accidental changes in the parent or gate.
z <- pl_withhold_refit(a, g, part, omit)                       # Recompute totals, ranking, PCA, graph and Leiden.
rest <- raw[rna & !feat$V1 %in% omit, keep, drop = FALSE]      # Independently reconstruct reduced RNA totals.
stopifnot(identical(z$totals, Matrix::colSums(rest)), identical(z$graph$ids, keep),
          !any(z$genes %in% omit), all(z$genes %in% rownames(rest)), z$target == 10000,
          identical(z$graph$settings, g$settings), identical(z$partition$seed, part$seed))
cat("PASS RNA totals", sum(qc$branch), "minus", sum(qc$branch[omit, ]), "=", sum(z$totals), "\n")
print(data.frame(symbols, omit, counts = unname(Matrix::rowSums(qc$branch[omit, ])), in_parent_PCA = omit %in% a$fit$genes))
cat("Requested 2000 genes, 30 scaled PCs, fixed 10000, Euclidean k=15, resolution 1. Effective genes",
    length(a$fit$genes), length(z$genes), "solver", a$fit$solver, z$info$pca$solver, "\n")
if (length(z$info$warnings)) print(z$info$warnings)            # Keep any reported solver limitation visible.

# Reconstruct each directed choice by sorting ordinary pairwise distances on this small capture only.
check_edges <- function(scores, graph) {
  delta <- as.matrix(stats::dist(scores))                       # Euclidean distances from the fitted scores.
  diag(delta) <- Inf                                            # Each source must exclude itself.
  nearest <- t(apply(delta, 1L, function(x) head(order(x), 15L))) # Input order breaks exact distance ties.
  stopifnot(identical(graph$ids, keep), all(nearest == graph$idx))
}
check_edges(a$fit$scores, g)                                   # Recheck the parent links independently.
check_edges(z$scores, z$graph)                                 # Repeat with the withheld RNA representation.
change <- pl_link_changes(g, z$graph)                          # Count retained destinations for each source once.
same <- vapply(seq_along(keep), function(i)                    # Direct row intersections verify production totals.
  length(intersect(g$idx[i, ], z$graph$idx[i, ])), integer(1))
stopifnot(change$links == 15 * length(keep), change$kept == sum(same), all(change$rows$kept == same))
cat("PASS exact neighbors in both fits. Retained directed links", sum(same), "/", change$links, "\n")

# Report barcode coverage, retaining a separate denominator for each held-out protein group.
coverage <- function(label, subset_ids) {
  counts <- table(factor(label[subset_ids], levels = c("CD19", "CD3", "below", "ambiguous")))
  stopifnot(sum(counts) == length(subset_ids))                  # Never drop a missing gate silently.
  paste(paste0(names(counts), "=", as.integer(counts)), collapse = " ")
}
link_table <- function(label, graph) {
  src <- rep(label, each = graph$k)                            # Each source contributes its full set of 15 links.
  dst <- label[as.vector(t(graph$idx))]                        # Recover the destination gate by retained row index.
  take <- src %in% c("CD19", "CD3")                            # Only classified sources define a comparison.
  hit <- ifelse(!dst %in% c("CD19", "CD3"), "unclassified",
                ifelse(src == dst, "same", "opposite"))         # Keep every destination in the denominators.
  tab <- table(source = factor(src[take], levels = c("CD19", "CD3")),
               destination = factor(hit[take], levels = c("same", "opposite", "unclassified")))
  stopifnot(all(rowSums(tab) == graph$k * c(sum(label == "CD19"), sum(label == "CD3"))))
  cbind(tab, total = rowSums(tab))                             # Each fraction uses all outgoing links of the source gate.
}

# Count unordered pairs co-clustered by RNA without assigning a cell type to a cluster label.
pairs <- function(label, p) {
  stopifnot(identical(names(p$membership), names(label)))       # Check correspondence before tabulating pairs.
  tab <- table(p$membership, factor(label, levels = c("CD19", "CD3")))
  b <- tab[, "CD19"]                                          # Count CD19-dominant barcodes per RNA group.
  t <- tab[, "CD3"]                                           # Count CD3-dominant barcodes in the same groups.
  together <- c(sum(choose(b, 2)), sum(choose(t, 2)), sum(b * t)) # Each within-class pair is unordered.
  possible <- c(choose(sum(b), 2), choose(sum(t), 2), sum(b) * sum(t))
  stopifnot(all(together <= possible), sum(possible) == choose(sum(b) + sum(t), 2))
  # Cross-check the aggregate from actual barcode pairs. This dense check is only for the small public fixture.
  known <- which(label %in% c("CD19", "CD3"))                   # Explicitly omit below-gate and ambiguous barcodes.
  ij <- utils::combn(known, 2L)                               # Enumerate each eligible unordered pair once.
  joint <- p$membership[ij[1, ]] == p$membership[ij[2, ]]     # Did both barcodes get the same RNA assignment?
  group <- (label[ij[1, ]] == "CD3") + (label[ij[2, ]] == "CD3") # Count zero, one or two CD3-dominant endpoints.
  stopifnot(all(together == tabulate(group[joint] + 1L, nbins = 3)[c(1, 3, 2)]))
  paste(paste0(c("CD19 ", "CD3 ", "cross "), together, "/", possible), collapse = ", ")
}
# Verify this exact fixed gate and cohort. Agreement can move either way when a marker is removed.
stopifnot(coverage(gates[[1L]], ids) == "CD19=82 CD3=434 below=190 ambiguous=7",
          coverage(gates[[1L]], keep) == "CD19=76 CD3=306 below=176 ambiguous=7",
          sum(qc$branch[omit, ]) == 2116L, sum(z$totals) == 4879377L)
graphs <- list(parent = g, removed = z$graph)                  # Same cohorts and frozen gates apply on both graphs.
fits <- list(parent = part, removed = z$partition)             # Reuse the applied partition for the main seed.
repeat_fits <- lapply(graphs, pl_leiden, resolution = 1, seed = 43L) # Vary only the Leiden seed.
for (i in seq_along(folds)) {
  cat("Fold", folds[i], "all", coverage(gates[[i]], ids), "retained", coverage(gates[[i]], keep), "\n")
  label <- gates[[i]][keep]                                     # Align by barcode after the recorded RNA exclusions.
  stopifnot(all(c("CD19", "CD3") %in% label))                     # A missing comparison group invalidates this check.
  for (which_fit in names(graphs)) {
    cat(which_fit, "RNA directed links by protein gate\n")
    print(link_table(label, graphs[[which_fit]]))               # Report same, opposite and unclassified destinations.
    for (p in list(fits[[which_fit]], repeat_fits[[which_fit]])) {
      cat("Leiden", p$seed, "groups", length(p$sizes), "pairs together / possible", pairs(label, p), "\n")
    }
  }
}

# Compare directed RNA neighbors with protein gates excluded from every fit.
# Unknown and ambiguous endpoints stay outside the denominator. No agreement threshold is a pass criterion.
gate_labels <- gates[[1L]]
gate_labels[!gate_labels %in% c("CD3","CD19")] <- NA_character_
sample_spec <- pl_thin_spec(a,g,part,NULL,omit[1],"fixed","active")
thin <- pl_thin_study(sample_spec, .5, c(17L,18L))
stopifnot(all(thin$summary$status=="ok"), length(keep)==565,
          thin$summary$links[1]==length(keep)*15, !identical(thin$summary$matrix_id[2],thin$summary$matrix_id[3]))
for (i in seq_along(thin$trials)) {
  graph <- thin$trials[[i]]$graph
  x <- pl_thin_evidence(graph,gate_labels)
  direct <- link_table(gates[[1L]][graph$ids],graph)
  n <- sum(direct[,c("same","opposite")])
  stopifnot(x$known==sum(!is.na(gate_labels[keep])), x$links==n,
            isTRUE(all.equal(x$agreement,sum(direct[,"same"])/n)))
  cat("Protein-gated RNA neighbors",thin$summary$retention[i],"seed",thin$summary$seed[i],
      "all observed",sum(!is.na(gate_labels)),"retained",x$known,
      "same-gate links",sum(direct[,"same"]),"of",n,"on",length(keep)*graph$k,"links\n")
}
cat("PASS raw and thinned graphs match the independent held-out protein denominator\n")

stopifnot(identical(before, pl_hash(a, g, part, gates)))        # Neither analysis nor phenotype was overwritten.
cat("PASS paired RNA and held-out protein checks. Single donor, no accuracy or causal claim.\n")
