# Local acceptance checks, not classifier benchmarks. Run from the app root.
suppressPackageStartupMessages(library(shiny))
for (f in list.files("R", "[.]R$", full.names = TRUE)) source(f)
failures <- 0L
check <- function(label, code) tryCatch({
  force(code)
  cat("PASS", label, "\n")
}, error = function(e) {
  failures <<- failures + 1L
  cat("FAIL", label, "·", conditionMessage(e), "\n")
})
panel <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")
panel$labels <- blank_labels(panel$barcodes)
id <- pl_identity(panel)
r <- run_pipeline(panel, list(top_k = 20L, target_fixed = 10000,
  units = "umi", mt_prefix = "MT-", capture = id$capture))
snap <- pl_snapshot(r, id, list(n = 100L, npc = 10L, scale = TRUE, seed = 42L), pl_versions())
a <- c(snap, pl_compute(pl_payload(snap)))
g <- pl_graph(a$fit$scores, 5L, 5L, "cosine", fit_key = a$key)
p <- pl_leiden(g)
check("sparse thinning samples each recorded molecule and preserves the caller RNG", {
  x <- r$raw
  set.seed(31)
  expected <- stats::rbinom(length(x@x), x@x, 0.5)
  saved <- .Random.seed
  y <- pl_thin_counts(x, .5, 31)
  stopifnot(identical(.Random.seed, saved), identical(x, pl_thin_counts(x, 1, 9)),
    identical(dimnames(x), dimnames(y)), inherits(y, "dgCMatrix"),
    all(as.numeric(y[x != 0]) == expected[x@x != 0]), all(y <= x),
    identical(y, pl_thin_counts(x, .5, 31)), !identical(y, pl_thin_counts(x, .5, 32)))
})
check("100% repeats the PBMC fit and 50% draws are paired across methods", {
  spec <- pl_thin_spec(a, g, p, panel$labels, "LYZ", "fixed", c("active", "target_median"))
  z <- pl_thin_study(spec, c(1, .5), 17:18)
  s <- z$summary
  stopifnot(nrow(s) == 6, all(s$status == "ok"), all(s$links[s$retention == 1] == 400),
            all(s$marker_kept[s$retention == 1] == sum(r$branch["LYZ", ] > 0)),
            all(abs(s$ari[s$retention == 1] - 1) < 1e-12),
            all(vapply(split(s$matrix_id, s$seed), function(y) length(unique(y)) == 1, logical(1))),
            identical(a$run$raw, panel$counts))
  # Retain only the small membership vector to verify the browser export without drawing again.
  at <- which(s$seed==17 & startsWith(s$method,"current "))
  fixed_members <- z$trials[[at]]$partition$membership
})
check("repeat QC recomputes gates from candidate cells, including a 100% control", {
  spec <- pl_thin_spec(a, g, p, panel$labels, "LYZ", "qc", "active")
  z <- pl_thin_study(spec, c(1, .5), 17:18)
  stopifnot(all(z$summary$status == "ok"), z$summary$links[1] == 400)
  replay <- panel
  replay$counts <- pl_thin_counts(panel$counts, .5, 17)
  stopifnot(identical(z$trials[[2]]$graph$ids, run_pipeline(replay, r$settings)$retained))
})
check("missing external data cannot become perfect agreement", {
  missing <- pl_thin_evidence(g, NULL)
  stopifnot(is.na(missing$agreement), missing$known == 0)
  labs <- setNames(c("positive", "negative"), g$ids[c(1, g$idx[1, 1])])
  evidence <- pl_thin_evidence(g, labs)
  stopifnot(evidence$known == 2, evidence$agreement == 0)
})
check("tiny libraries that become empty cannot silently shrink the fixed cohort", {
  spec <- pl_thin_spec(a, g, p, panel$labels, "LYZ", "fixed", "active")
  z <- pl_thin_study(spec, c(1, 1e-12), 17:18)
  stopifnot(z$summary$status[1] == "ok", all(z$summary$zeros[-1] > 0),
            all(z$summary$status[-1] == "failed"), all(is.na(z$summary$links[-1])))
})
check("post-fit protein differences use only measured endpoints", {
  values <- setNames(c(2, 7), g$ids[c(1, g$idx[1, 1])])
  protein <- pl_thin_evidence(g, values, TRUE)
  stopifnot(protein$known == 2, protein$agreement == 5)
})
check("corrected UMI inputs are blocked and unknown correction is provisional", {
  try_spec <- function(correction) {
    changed <- a
    changed$run$settings$correction <- correction
    pl_thin_spec(changed, g, p, panel$labels, "LYZ", "fixed", "active")
  }
  stopifnot(inherits(try(try_spec("yes"), silent = TRUE), "try-error"),
            isTRUE(try_spec("unknown")$provisional), identical(try_spec("no")$provisional, FALSE))
})
check("a frozen group's raw-count marker ranking tracks loss and missing cells", {
  x <- Matrix::Matrix(rbind(A = c(8, 8, 0, 0), B = c(2, 2, 0, 0), C = c(0, 0, 8, 8)), sparse = TRUE)
  colnames(x) <- letters[1:4]
  frozen <- setNames(c("first", "first", "second", "second"), colnames(x))
  old <- pl_thin_markers(x, frozen, 1L)
  x["A", ] <- 0
  new <- pl_thin_markers(x, frozen, 1L)
  lost <- pl_thin_markers(x[, 3:4], frozen, 1L)
  stopifnot(identical(old$first, "A"), identical(new$first, "B"), identical(new$second, "C"),
            is.null(lost$first), is.null(lost$second))
  stopifnot(all(is.na(pl_thin_vote(g, setNames(rep("Unresolved", length(g$ids)), g$ids)))))
})
# The graph never changes. Every synthetic link still contradicts the known types.
check("perfect reproducibility can conflict with fully measured external labels", {
  pairs <- list(ids=letters[1:4],idx=matrix(c(2L,1L,4L,3L),ncol=1L),k=1L)
  labels <- setNames(c("A","B","A","B"),pairs$ids)
  links <- pl_link_changes(pairs,pairs)
  ev <- pl_thin_evidence(pairs,labels)
  stopifnot(links$kept == 4L,ev$links == 4L,ev$agreement == 0)
})
check("cell-type changes align by barcode and exclude missing and pruned calls", {
  old <- data.frame(barcode = c("a","b","c","d"), pruned = c("B","T","T",NA))
  new <- data.frame(barcode = c("d","c","b","a"), pruned = c(NA,NA,"B","B"))
  calls <- pl_thin_compare_calls(old, new, old$barcode)
  stopifnot(identical(calls$changed, c(FALSE,TRUE,NA,NA)),
            inherits(try(pl_thin_compare_calls(old, new[-1,], old$barcode), silent = TRUE), "try-error"))
  # A different seed must never be reported as the draw whose graph is on screen.
  mismatch <- try(pl_thin_draw(r$raw, .5, 17, "wrong-matrix"), silent = TRUE)
  stopifnot(inherits(mismatch, "try-error"), grepl("match", as.character(mismatch)))
})
check("private spreadsheet text cannot execute as a formula", {
  out <- tempfile(fileext=".csv")
  old <- data.frame(text=c("=1+1","  +1","\t@input","-2*3","LYZ",NA_character_),value=-1)
  pl_thin_csv(old,out)
  safe <- read.csv(out,stringsAsFactors=FALSE)
  stopifnot(identical(safe$text,c(paste0("'",old$text[1:4]),"LYZ",NA_character_)),all(safe$value == -1))
  unlink(out)
})
check("a completed job survives unrelated registry changes and the history is downloadable", {
  old <- options(pencil.jobs.inline = TRUE)
  on.exit(options(old), add = TRUE)
  server <- function(input, output, session) {
    reg <- pl_job_registry(session)
    reg$put("graph", g)
    ctx <- list(registry = reg, active = reactive(a), gene = reactive("LYZ"), barcode = reactive(g$ids[24]),
      graph = list(graph = reactive(reg$get("graph")), part = reactive(p)),
      analysis_token = reactive(0), source_token = reactive(0), study_input = reactive(panel),
      labels = reactive(list(Synthetic = p$membership)), private = reactive(isTRUE(input$allow_private)), run = reactive(r))
    pl_research_sensitivity_server(input, output, session, ctx)
  }
  testServer(server, {
    session$setInputs(rs_repeats = 2L, rs_seed = 17L, rs_levels = ".5", rs_methods = "active",
                      rs_mode = "fixed", rs_kind = "none")
    session$setInputs(rs_run = 1L)
    reg$put("unrelated", "another completed result")
    session$setInputs(rs_trial = "2")
    session$setInputs(rs_kind = "reference")
    evidence <- tempfile(fileext = ".tsv")
    write.table(data.frame(capture = id$capture, barcode = g$ids, group = "secret_group"), evidence,
                quote = FALSE, sep = "\t", row.names = FALSE)
    session$setInputs(rs_labels = list(datapath = evidence))
    post <- read.csv(output$rs_checks)
    stopifnot(nrow(post) == 1, post$vote_compared > 0, post$evidence_after == 1,
              !grepl("secret_group|Synthetic", paste(post, collapse = " ")))
    session$setInputs(allow_private = TRUE)
    private <- read.csv(output$rs_checks)
    stopifnot(private$capture == id$capture, private$label_source == "Synthetic",
              !grepl("secret_group", paste(private, collapse = " ")),
              grepl("baseline_rank", private$markers), "settings" %in% names(read.csv(output$rs_download)))
    # Sparse independent measurements still have a denominator even without a usable edge.
    isolated <- tempfile(fileext = ".tsv")
    write.table(data.frame(capture = id$capture, barcode = g$ids[1], group = "one_label"),
                isolated, quote = FALSE, sep = "\t", row.names = FALSE)
    session$setInputs(rs_labels = list(datapath = isolated), allow_private = FALSE)
    sparse <- read.csv(output$rs_checks)
    stopifnot(sparse$status == "incomplete", identical(sparse$measured_before,1L),
              identical(sparse$measured_after,1L), grepl("before QC",output$rs_evidence$html))
    unlink(isolated)
    session$setInputs(rs_labels = list(datapath = evidence), rs_kind = "protein", allow_private = FALSE)
    stopifnot(read.csv(output$rs_checks)$status == "failed")
    unlink(evidence)
    session$setInputs(rs_kind = "none")
    stopifnot(read.csv(output$rs_checks)$status == "none")
    history <- read.csv(output$rs_download)
    stopifnot(nrow(history) == 3, all(history$status == "ok"), !any(c("capture","marker","fit","notes","settings","matrix_id") %in% names(history)),
              history$markers_kept[1] == history$markers_before[1], history$markers_before[1] > 0,
              grepl("Fixed cells", output$rs_result$html), grepl("Neighbor votes", output$rs_detail$html),
              grepl("original neighbors", output$rs_trace$html),
              grepl("No independent evidence", output$rs_evidence$html))
    withheld <- c("candidate_ids","baseline_groups","trial_groups","trial_parameters","reviewed_checks")
    stopifnot(!any(withheld %in% names(history)))
    # A second run replaces the on-screen result. The first attempt must remain inspectable.
    session$setInputs(rs_seed = 71L, rs_run = 2L, allow_private = TRUE)
    recorded <- read.csv(output$rs_download, stringsAsFactors=FALSE)
    if (!all(withheld %in% names(recorded))) stop("Sampling history missing ",paste(setdiff(withheld,names(recorded)), collapse=", "))
    prior <- recorded[recorded$attempt==1L,]
    first <- jsonlite::fromJSON(prior$settings[1])
    candidate <- jsonlite::fromJSON(prior$candidate_ids[1])
    baseline <- jsonlite::fromJSON(prior$baseline_groups[1])
    trial <- jsonlite::fromJSON(prior$trial_groups[2])
    controls <- jsonlite::fromJSON(prior$trial_parameters[2])
    # The private export must retain the same positions as the draw calculated above.
    stopifnot(identical(candidate,r$candidates),identical(first$source,a$source),
              identical(first$normalization$feature_rule,"deviance"),
              identical(controls$feature_rule,"deviance"),controls$pca$seed==a$fit$seed,
              identical(baseline,unname(as.character(p$membership[candidate]))),
              identical(trial,unname(as.character(fixed_members[candidate]))))
    reviews <- jsonlite::fromJSON(prior$reviewed_checks[2])
    stopifnot(all(c("ok","incomplete","failed","none") %in% reviews$status),
              any(reviews$label_source=="Synthetic"),any(reviews$vote_compared>0),
              any(reviews$evidence_before==1,na.rm=TRUE),
              length(unique(reviews$evidence_id[reviews$status %in% c("ok","incomplete")]))>=2L,
              !grepl("secret_group|one_label",paste(recorded,collapse=" ")))
    # Private-only history must never leak back out after the authorization changes.
    session$setInputs(rs_levels = character(), rs_run = 3L, allow_private = FALSE)
    public <- read.csv(output$rs_download)
    stopifnot(tail(public$status, 1L) == "rejected",!any(withheld %in% names(public)),
              !grepl("secret_group|one_label|Synthetic",paste(public,collapse=" ")))
  })
})
if (failures) stop(failures, " sensitivity checks failed")
