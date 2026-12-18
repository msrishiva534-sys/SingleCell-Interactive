# Run from the project root with Rscript --vanilla tests/count-graphs.R.
# This synthetic upload tests display behavior. It is not a biological benchmark.
suppressPackageStartupMessages(library(shiny))
for (file in list.files("R", "[.]R$", full.names = TRUE)) source(file)
options(pencil.project = normalizePath("."), pencil.jobs.inline = TRUE)

# Keep depths equal so a constant positive row has defined, exactly zero residuals.
j <- seq_len(24)
counts <- rbind(Absent = 0, Rare = as.integer(j == 1), Flat = 5,
                A = 2 + 12 * (j <= 12), B = 2 + 12 * (j > 12),
                C = 1 + j %% 3, D = 1 + j %% 5, E = 1 + j %% 7)
counts <- rbind(counts, Other = 100 - colSums(counts))
colnames(counts) <- paste0("Cell", j)
path <- tempfile(fileext = ".tsv")
write.table(counts, path, sep = "\t", quote = FALSE, col.names = NA)
upload <- data.frame(name = basename(path), datapath = path, size = file.size(path), type = "text/plain")

# Capture each output separately so a broken chart cannot hide a mislabeled result.
failures <- character()
check <- function(label, code) {
  tryCatch({ force(code); cat("PASS", label, "\n") }, error = function(e) {
    failures <<- c(failures, label)
    cat("FAIL", label, conditionMessage(e), "\n")
  })
}
visible_text <- function(html) trimws(gsub("[[:space:]]+", " ", gsub("<[^>]+>", "", html)))
image_ready <- function(plot) stopifnot(isTRUE(nzchar(plot$src, keepNA = TRUE)))
# Accept only an intentional Shiny validation message, never a graphics error.
notice <- function(out, pattern) {
  msg <- tryCatch({ force(out); "" }, validation = conditionMessage)
  stopifnot(grepl(pattern, msg, ignore.case = TRUE))
}

testServer(exploreServer, args = list(classroom_mex_dir = normalizePath("data/classroom/mex")), {
  session$setInputs(filtered = "filtered", mt_prefix = "MT-", top_k = 3,
    nm_total = 5, nm_genes = 5, nm_topk = 5, nm_mt = 3, mt_pct = 8,
    target_rule = "fixed", target_fixed = 10000, raw_ok = TRUE, units = "umi",
    correction = "no", nfeat = 8, npc = 3, standard = TRUE, pill = "Counts & models",
    nm_filter = "all", members = "All", md_fit_theta = FALSE, md_theta = 100,
    am_source = "proxy", am_markers = "Unknown", am_group = "all", am_rho = 0.05)
  session$setInputs(files = upload, gene = "A", bc = "Cell2")
  session$setInputs(fit = 1)
  a <- phase$active()
  stopifnot(!is.null(a$fit), identical(run()$retained, colnames(counts)))
  image_ready(output$md_resid)

  # Test the same selection with the manual setting and the fitted checkbox.
  for (fitted in c(FALSE, TRUE)) {
    session$setInputs(gene = "Absent", md_fit_theta = fitted)
    check(paste("all-zero gene, fitted =", fitted, "keeps counts and explains undefined residuals"), {
      image_ready(output$md_freq)
      # A hidden plot may still be requested while Shiny replaces the page.
      tryCatch(output$md_resid, shiny.silent.error = function(e) NULL)
      body <- output$md_body$html
      stopifnot(grepl("Absent", body), grepl("0 of 24", visible_text(body)),
                grepl("undefined", body), !grepl("no extra spread|>NA<|md_resid", body))
    })
    check(paste("all-zero gene, fitted =", fitted, "does not invent a fitted theta"), {
      math <- output$md_calc$html
      stopifnot(grepl("0 / 0", math, fixed = TRUE), grepl("cannot be estimated", math),
                !grepl("\\bNA\\b|NaN|∞", math))
    })
  }
  session$setInputs(gene = "Rare")
  check("one detection restores the graph even if this cell has zero counts", {
    image_ready(output$md_resid)
    stopifnot(grepl("1 of 24", visible_text(output$md_body$html)), grepl("md_resid", output$md_body$html))
  })
  session$setInputs(gene = "Flat")
  check("constant positive counts have valid zero residuals", {
    image_ready(output$md_resid)
    stopifnot(grepl("no extra spread", output$md_body$html),
              all(pl_gene_model(counts["Flat", ], colSums(counts))$resid == 0))
  })
  # Browser number fields permit direct typing outside their stated limits.
  session$setInputs(md_fit_theta = FALSE, md_theta = -1)
  check("negative theta cannot reach the frequency graph", notice(output$md_freq, "dispersion"))
  session$setInputs(md_theta = 0)
  check("zero theta cannot silently change the model", notice(output$md_body, "dispersion"))
  session$setInputs(md_theta = 100, md_clip = -1)
  check("negative clipping cannot fabricate residuals", notice(output$md_body, "clip"))
  session$setInputs(md_clip = NA_real_, gene = "A")
  check("clearing clip restores both plots without changing the fit", {
    image_ready(output$md_freq)
    image_ready(output$md_resid)
    stopifnot(identical(a, phase$active()))
  })

  # None of these synthetic gene names match the built-in ambient examples.
  check("unmatched markers produce guidance instead of empty axes", notice(output$am_plot, "marker"))
  session$setInputs(am_markers = "Absent")
  check("measured zero is distinct from a missing marker", {
    image_ready(output$am_plot)
    stopifnot(grepl("undefined", output$am_est$html))
  })
  # Reflect a highlight left behind after QC excluded the selected cell.
  ctx$set_focus("Excluded")
  session$setInputs(am_group = "focus", am_markers = "A")
  check("empty retained selection cannot produce a ratio or a chart", {
    notice(output$am_est, "highlight")
    notice(output$am_calc, "highlight")
    notice(output$am_plot, "highlight")
  })
  session$setInputs(am_group = "all")
  check("switching to retained cells restores the ambient chart", image_ready(output$am_plot))

  # Use real PCA, neighbors and Leiden. The selected gene need not be in the ranking.
  session$setInputs(gr_npcs = 3, gr_k = 4, gr_metric = "euclidean", gr_build = 1)
  session$setInputs(cl_seed = 42, cl_res = 1, cl_run = 1)
  stopifnot(length(graph$part()$sizes) > 1L)
  session$setInputs(gene = "Absent")
  check("marker explanation never substitutes another gene", {
    label <- output$cl_marker_calc$html
    stopifnot(grepl("Absent", label), grepl("not tested", label), !grepl("AUC", label))
  })
  session$setInputs(gene = "Flat")
  check("fully tied ranks disclose the neutral convention", {
    stopifnot(grepl("convention", output$cl_marker_calc$html))
  })
  session$setInputs(gene = "Rare")
  check("a tested marker restores the matching calculation", {
    stopifnot(grepl("Rare", output$cl_marker_calc$html), grepl("AUC", output$cl_marker_calc$html))
  })
})

# Explicit zeros in a sparse file carry the same information as absent coordinates.
check("stored sparse zeros cannot change Wilcoxon ranks or the tested gene set", {
  x <- Matrix::sparseMatrix(i = c(1,2,2,3), j = c(1,1,2,4), x = c(0,1,0,1),
    dimnames = list(c("Absent","Rare","Other"), LETTERS[1:4]))
  m <- pl_markers(x, c("A","B"))
  stopifnot(identical(m, pl_markers(Matrix::drop0(x), c("A","B"))),
            !"Absent" %in% m$gene, m$auc[match("Rare",m$gene)] == 0.75)
})
check("the zero probability agrees with the plotted frequency at large theta", {
  y <- c(1,0,0,0)
  n <- rep(100, 4)
  m <- pl_gene_model(y, n, theta = 1e20)
  stopifnot(abs(sum(m$p0_nb) - pl_count_frequencies(y, n, 1e20)$expected[1]) < 1e-12)
})
check("the histogram caps large counts before integer conversion", {
  f <- pl_count_frequencies(c(5e9,0,0,0), rep(5e9,4))
  stopifnot(max(f$x) == 60, tail(f$observed,1) == 1, sum(f$observed) == 4)
})
check("a very sparse fit reports hitting the dispersion search limit", {
  fit <- pl_fit_theta(c(2, rep(0,9999)), rep(100,10000))
  stopifnot(grepl("lower bound", fit$note))
})
check("a stale QC click cannot select a missing histogram", {
  withCallingHandlers(stopifnot(is.null(bin_at(NULL, 0)), is.null(bin_at(data.frame(), 0))),
                      warning = function(w) stop(conditionMessage(w)))
})

check("map colours distinguish missing values from true zero counts", {
  stopifnot(identical(pl_seq_colour(numeric()), character()),
            identical(pl_seq_colour(c(NA_real_, Inf)), rep(PL_MUTED, 2)),
            identical(toupper(pl_seq_colour(c(0, NA_real_, 1))), toupper(c(PL_RAMP[1], PL_MUTED, tail(PL_RAMP, 1)))))
})
check("QC does not draw undefined threshold lines", {
  bins <- hist_bins(c(A = 0, B = 0), c(0, 1))
  p <- plot_bins(bins, vlines = data.frame(x = c(NA_real_, Inf), type = "limit"))
  stopifnot(length(p$layers) == 1L)
})

# In the classroom example Amy has no G18 counts in either layer.
testServer(learnServer, args = list(base_data = classroom_data("data/classroom")), {
  session$setInputs(bag = "Amy", bag2 = "Joe", gene = "G18", guess = FALSE, guess_min = 4,
    nm_total = 5, nm_genes = 5, nm_topk = 5, nm_mt = 3, mt_pct = 8,
    amy = FALSE, target_rule = "fixed", target_fixed = 60)
  check("zero stays zero when the denominator changes", {
    story <- output$explains_itself$html
    stopifnot(sum(gregexpr("width:0%", story, fixed = TRUE)[[1]] > 0) == 2L,
              grepl("stays zero", story), grepl("stays zero", output$norm_table$html))
  })
})

if (length(failures)) stop(length(failures), " graph checks failed")
