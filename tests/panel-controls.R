# Run from SingleCell Interactive with Rscript --vanilla tests/panel-controls.R.
for (f in list.files("R", "[.]R$", full.names = TRUE)) source(f)
failures <- character()
check <- function(label, expr) {
  # Evaluate every case even when an earlier one finds a missing helper.
  tryCatch({ force(expr); cat("PASS", label, "\n") }, error = function(e) {
    failures <<- c(failures, label)
    cat("FAIL", label, conditionMessage(e), "\n")
  })
}
reject <- function(expr, pattern) {
  # A different failure (for example, no helper) cannot satisfy an expected error.
  message <- tryCatch({force(expr); ""}, error = conditionMessage)
  if (!grepl(pattern, message, ignore.case = TRUE)) stop("Expected ", pattern, ". Saw ", message)
}

# Public, post hoc worksheet panel, in the handoff's order. Only this fixture supplies fixed IDs.
x <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")$counts
m <- x[!rownames(x) %in% c("PPBP", "PF4"), , drop = FALSE]
nine <- c("ATCATCTGACACCA", "AGTCTTACTTCGGA", "ATTCAGCTCATTGG", "GACGCTCTCTCTCG",
          "GAGTTGTGGTAGCT", "GGAACACTTCAGAC", "GGCATATGGGGAGT", "GTCATACTTCGCCT", "TTACGTACGTTCAG")
panel <- c("GP9", "GNG11", "CLU", "SDPR", "CD9", "SPARC", "HIST1H2AC", "CA2", "ITGA2B", "TUBB1",
           "NGFRAP1", "TMEM40", "NRGN", "PGRMC1", "TREML1", "PTCRA", "MYL9", "RUFY1", "NCOA4", "TPM4",
           "ACRBP", "ODC1", "TSC22D1", "PARVB", "FERMT3", "IFITM2", "TYROBP", "LGALS1", "GPX1",
           "S100A11", "CCL5", "HLA-DPA1", "NFKBIA", "ANXA2", "HLA-DRB1", "CTSS", "YWHAB", "SSR2",
           "EIF4A2", "EIF3G", "LTB", "HLA-DPB1")
stopifnot(length(panel) == 42L, sum(m[, nine]) == 1438, sum(m[panel, nine]) == 1201)
check("100 seeded uniform panels reproduce the handoff without changing the caller's RNG", {
  set.seed(636L)
  previous <- .Random.seed
  z <- pl_panel_controls(m, panel, nine, draws = 100L)
  stopifnot(identical(previous, .Random.seed), identical(names(z$panels), z$summary$id))
  # An analysis can set a generator and then clear its seed. Restore both states after the worksheet.
  local({
    kind <- RNGkind()
    on.exit({ do.call(RNGkind, as.list(kind)); assign(".Random.seed", previous, envir = .GlobalEnv) })
    set.seed(22L, kind = "L'Ecuyer-CMRG")
    alternate <- RNGkind()
    state <- .Random.seed
    with_seed <- pl_panel_controls(m, panel, nine, draws = 1L)
    stopifnot(identical(.Random.seed, state), identical(RNGkind(), alternate))
    rm(".Random.seed", envir = .GlobalEnv)
    without_seed <- pl_panel_controls(m, panel, nine, draws = 1L)
    stopifnot(!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE), identical(RNGkind(), alternate),
              identical(with_seed, without_seed), identical(with_seed$panels[[1]], z$panels[[1]]))
  })
  # Generate the historical draws directly, before any candidate matching can consume randomness.
  expected <- pl_with_seed(42L, replicate(100, sample(rownames(m), 42L), simplify = FALSE))
  r <- subset(z$summary, strategy == "random")
  stopifnot(nrow(r) == 100L, !any(r$matched), identical(unname(z$panels[r$id]), expected),
            all(r$overlap == vapply(expected, function(ids) sum(ids %in% panel), integer(1))))
  remaining <- 1438 - r$removed_in
  stopifnot(min(remaining) == 827, median(remaining) == 1172, max(remaining) == 1386)
})
check("42-gene matched removal is impossible on the public nine and stays unmatched", {
  z <- pl_panel_controls(m, panel, nine, draws = 2L, seed = 0L)
  r <- subset(z$summary, strategy == "matched")
  stopifnot(nrow(r) == 2L, !any(r$matched), all(r$target_in == 1201), all(r$max_in == 237),
            all(r$removed_in <= r$max_in), all(r$target_total == 5645), all(r$target_detected == 1039),
            all(grepl("impossible", r$reason, ignore.case = TRUE)))
  for (ids in z$panels[r$id]) stopifnot(length(ids) == 42L, !anyDuplicated(ids), !any(ids %in% panel))
})

# Synthetic controls isolate the matching logic from clustering and biological labels.
toy <- rbind(A = c(5, 0, 2, 0), B = c(1, 1, 0, 1), C = c(1, 1, 0, 1), D = c(5, 0, 2, 0))
colnames(toy) <- letters[1:4]
inside <- c("a", "b")
labels <- c(d = "T", b = "T", a = "B", c = "B")                 # Reverse barcode order deliberately.
check("exact matches survive label alignment and flag repeated control sets", {
  z <- pl_panel_controls(toy, c("A", "B"), inside, labels, 3L, tolerance = 0)
  r <- subset(z$summary, strategy == "matched")
  diagnostics <- subset(z$balance, id %in% r$id)
  stopifnot(all(r$matched), all(r$overlap == 0), identical(r$repeated, c(FALSE, TRUE, TRUE)),
            nrow(diagnostics) > 0L, all(diagnostics$within), all(diagnostics$target == diagnostics$actual),
            all(r$removed_in == 7), all(r$removed_out == 3), all(r$detected == 5))
  for (ids in z$panels[r$id]) stopifnot(setequal(ids, c("C", "D")))
  # More equal-distance candidates than panel positions must remain eligible beyond the cutoff.
  ties <- matrix(1, 8, 6, dimnames = list(LETTERS[1:8], letters[1:6]))
  tied <- function() pl_panel_controls(ties, c("A", "B"), inside, draws = 30L, seed = 42L)
  u <- tied()
  chosen <- u$panels[u$summary$strategy == "matched"]
  stopifnot(identical(u, tied()), all(lengths(chosen) == 2L), all(u$summary$matched[31:60]),
            all(vapply(chosen, function(p) !anyDuplicated(p), logical(1))),
            setequal(unlist(chosen, use.names = FALSE), LETTERS[3:8]))
})
check("matching counts alone cannot hide different detection or different label-specific signal", {
  # First keep the same total counts but change the number of positive cells.
  d <- rbind(A = c(2, 0, 0, 1), B = c(1, 1, 0, 1))
  colnames(d) <- letters[1:4]
  audit <- function(labels = NULL) {
    z <- pl_panel_controls(d, "A", inside, labels, draws = 1L, tolerance = 0)
    subset(z$summary, strategy == "matched")
  }
  stopifnot(!audit()$matched)
  # Next move identical counts across labels within the same group.
  d["B", ] <- c(0, 2, 0, 1)
  stopifnot(audit()$matched, !audit(labels)$matched)
})
check("insufficient disjoint features never result in recycled genes or a fallback", {
  z <- pl_panel_controls(toy, c("A", "B", "C"), inside, draws = 1L)
  r <- subset(z$summary, strategy == "matched")
  stopifnot(!r$matched, nzchar(r$reason), !length(z$panels[[r$id]]), is.na(r$removed_in))
})
check("invalid memberships, sparse metadata, bad inputs and unbounded draws are rejected", {
  reject(pl_panel_controls(toy, "missing", inside), "feature")
  reject(pl_panel_controls(toy, c("A", "A"), inside), "unique")
  reject(pl_panel_controls(toy, "A", "unknown"), "member|barcode")
  reject(pl_panel_controls(toy, "A", inside, labels[-1]), "label|strat")
  reject(pl_panel_controls(toy, "A", inside, replace(labels, 1L, NA_character_)), "label|strat")
  reject(pl_panel_controls(toy, "A", inside, draws = 101L), "100")
  reject(pl_panel_controls(toy, "A", inside, tolerance = -0.1), "tolerance")
  reject(pl_panel_controls(toy, "A", inside, seed = -1L), "seed")
  local({
    old <- options(pencil.phase.max_mib = 0.00001)
    on.exit(options(old))
    reject(pl_panel_controls(toy, "A", inside), "memory|MiB")
  })
})
if (length(failures)) stop(length(failures), " panel-control checks failed.")
