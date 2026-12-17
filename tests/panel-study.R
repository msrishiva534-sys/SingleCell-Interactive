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
# All comparisons below start with exactly the same applied fit and ordered cohort.
target <- c("PPBP", "PF4")
args_for <- function(genes = target, example = FALSE, draws = 2L, strata = NULL) {
  pl_panel_args(a, g, part, genes, part$membership[[id]], example, draws, 42L, 0.10, strata)
}
study <- function(...) do.call(pl_withhold_study, args_for(...))
check("ranked PBMC panel removes exactly 1,201 counts and recovers the two documented mergers", {
  z <- study(pl_platelet_panel(), TRUE)
  stopifnot(length(z$panel$ids)==42L, identical(z$omitted,c(target, z$panel$ids)),
    length(z$members)==9, sum(z$before[z$members])==1438, sum(z$after[z$members])==237,
    max(z$matches$jaccard)==9/19, max(z$panel$ward$jaccard)==9/17,
    z$matches$shared[z$matches$best]==9, z$panel$ward$shared[z$panel$ward$best]==9,
    identical(a$run$retained,z$ids), all(!z$omitted %in% z$recipe$genes_after),
    all(z$counts$input==Matrix::colSums(panel$counts[z$panel$ids,,drop=FALSE])),
    all(z$counts$before-z$counts$input==z$counts$after), sum(z$panel$profile$input_in)==1201,
    identical(pl_hash(a,g,part),snapshot))
  ctrl <- z$panel$controls$summary
  # A disjoint pool containing only 237 counts cannot match removal of 1,201.
  stopifnot(nrow(ctrl)==4L, all(ctrl$status[ctrl$strategy=="matched"]=="unmatched"),
    all(is.na(ctrl$jaccard[ctrl$strategy=="matched"])), all(ctrl$jaccard[ctrl$strategy=="random"]==1))
})
check("the 41-gene prefix and 42-gene result are independently refitted", {
  z <- study(head(pl_platelet_panel(),41L), TRUE,1L)
  stopifnot(max(z$panel$ward$jaccard)==1, length(z$panel$ids)==41L, length(z$recipe$genes_after)==187L)
})
check("two-gene trial starts afresh and audits every barcode regardless of order", {
  z <- study()
  frozen <- names(part$membership)[part$membership==part$membership[[id]]]
  stopifnot(identical(z$omitted,target),setequal(z$members,frozen), z$before[id]==168, z$after[id]==118,
    sum(z$before[frozen])==2026, sum(z$after[frozen])==1438, max(z$matches$jaccard)==1,
    identical(z$after,Matrix::colSums(panel$counts[!rownames(panel$counts)%in%target,,drop=FALSE])))
  # A joint panel's deviance is computed for the pooled count against the remaining genes.
  yy <- Matrix::colSums(panel$counts[target, ])
  p <- sum(yy)/sum(z$before)
  term <- function(y,mu) ifelse(y>0,y*log(y/mu),0)
  d <- 2*(term(yy,z$before*p)+term(z$after,z$before*(1-p)))
  stopifnot(max(abs(d-z$counts$deviance))<1e-9)
  reverse <- study(rev(target))
  stopifnot(identical(reverse$trial, z$trial), identical(reverse$before, z$before), identical(reverse$after,z$after))
})
check("one ID, duplicate IDs, unavailable features and unsafe refits stop explicitly", {
  reject <- function(expr, part) {
    reason <- tryCatch({force(expr); ""}, error=conditionMessage)
    stopifnot(grepl(part,reason,ignore.case=TRUE))
  }
  reject(study("GP9"), "two|2")
  reject(study(c("GP9","GP9")), "unique|duplicate")
  reject(study(c("GP9","unknown")), "measured|missing|available")
  reject(study(c("GP9","PPBP"),TRUE), "prefix|ranked")
  reject(study(target, FALSE, 101), "100")
  # Removing every detected row in this barcode must fail instead of silently dropping it.
  reject(study(rownames(panel$counts)[panel$counts[,id]>0]), "zero counts|empty")
})
check("privacy-aware export retains feature IDs, balance, controls and all outcome statuses", {
  labs <- setNames(rep(c("secret population A","secret population B"),40L),rev(g$ids))
  z <- study(strata=labs)
  out <- tempfile()
  dir.create(out)
  pl_export_withhold(out,z,function(v) paste0("bag",match(v,g$ids)))
  files <- list.files(out,full.names=TRUE)
  corpus <- paste(unlist(lapply(files,readLines)),collapse=" ")
  stopifnot(!grepl("secret population",corpus), !any(vapply(g$ids,grepl,logical(1),x=corpus,fixed=TRUE)))
  read <- function(s) read.csv(file.path(out,paste0("withhold_",s,".csv")))
  meta <- jsonlite::read_json(file.path(out,"withhold.json"))
  stopifnot(identical(read("panel")$gene,target),nrow(read("controls"))==4L,
    nrow(read("control_genes"))>=4L,nrow(read("balance"))>0,
    meta$recipe$panel$draws==2L,meta$recipe$panel$seed==42,meta$recipe$panel$tolerance==0.1,
    isTRUE(meta$recipe$panel$stratified))
})
check("an isolated worker uses the exact panel and preserves reference identities", {
  args <- args_for(pl_platelet_panel(),TRUE,1L)
  worker <- pl_job_start("pl_withhold_study",args,"panel-test","Panel","process")
  if (worker$poll()!="done") stop(pl_job_error(worker))
  z <- pl_job_value(worker)
  stopifnot(z$before[id]==118,z$after[id]==10,z$panel$controls$summary$status[1]=="ok",
    length(z$panel$controls$panels[[1]])==42,identical(pl_hash(a,g,part),snapshot))
})
check("Pearson refit preserves the log marker scale and exact cross-group wins", {
  preview <- pl_representation(a$expr$counts, a$fit$scores, "pearson", theta=37,
    baseline_graph=g, baseline_genes=a$fit$genes, keep_fit=TRUE)
  b <- pl_adopt_preview(a, g, preview, "Residuals")
  graph <- preview$trial_graph
  graph$fit_key <- b$key
  p <- pl_leiden(graph)
  z <- do.call(pl_withhold_study,pl_panel_args(b,graph,p,target,p$membership[[id]],draws=1L))
  # Check every paired win and half-tie directly, without ranks or signed residuals.
  score <- Matrix::colSums(a$expr$counts[target, ])/Matrix::colSums(a$expr$counts)
  pairs <- outer(score[z$members],score[setdiff(z$ids,z$members)],"-")
  stopifnot(z$recipe$method=="pearson", z$recipe$model$theta==37,
    z$recipe$pairs==length(pairs), z$recipe$wins==sum(pairs>0)+sum(pairs==0)/2)
})
check("a feasible public disjoint comparison has a real score and passes every balance test", {
  # Deliberately selected as a software positive control. It supplies no external benchmark.
  pair <- c("AIF1", "IFITM2")
  x <- study(pair, draws=3L)
  controls <- x$panel$controls
  hits <- subset(controls$summary, matched)
  stopifnot(nrow(hits)>0L, all(hits$status=="ok"), all(hits$overlap==0))
  for (i in seq_len(nrow(hits))) {
    key <- hits$id[i]
    omit <- controls$panels[[key]]
    trial <- pl_withhold_refit(a,g,part,omit)
    clusters <- split(g$ids,trial$partition$membership)
    j <- vapply(clusters, function(s) length(intersect(x$members,s))/length(union(x$members,s)),numeric(1))
    stopifnot(!any(omit %in% pair),all(controls$balance$within[controls$balance$id==key]),hits$jaccard[i]==max(j))
  }
})
check("a zero-depth random control stays failed with no score and no barcode disclosure", {
  # Synthetic edge case. One cell has counts only in the first uniformly sampled row.
  fixture <- run
  first <- pl_with_seed(42L, sample(rownames(fixture$branch), 2L))
  keep <- head(setdiff(rownames(fixture$branch),first), 2L)
  fixture$branch[,id] <- 0
  fixture$branch[first[1],id] <- 10
  fixture$raw <- fixture$branch
  fixture$branch <- Matrix::drop0(fixture$branch)
  base <- pl_snapshot(fixture,pl_identity(panel),settings,pl_versions())
  b <- c(base,pl_compute(pl_payload(base)))
  graph <- pl_graph(b$fit$scores,30L,15L,fit_key=b$key)
  p <- pl_leiden(graph)
  x <- do.call(pl_withhold_study,pl_panel_args(b,graph,p,keep,p$membership[[id]],draws=1L))
  r <- x$panel$controls
  stopifnot(x$after[id]==10,identical(r$panels$random1,first),r$summary$status[1]=="failed",
            is.na(r$summary$jaccard[1]),grepl(id,r$errors$random1,fixed=TRUE))
  out <- tempfile()
  dir.create(out)
  pl_export_withhold(out,x,function(ids) paste0("bag",match(ids,g$ids)))
  stopifnot(!any(grepl(id,unlist(lapply(list.files(out,full.names=TRUE),readLines)),fixed=TRUE)))
})
if(length(failures)) stop(length(failures)," panel study checks failed.")
