# Run Rscript --vanilla tests/curve-study.R from the application root.
# Public PBMC measurements test the historical numbers. Synthetic memberships below test ties.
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

# Use one control of each type so every curve also exercises the Phase 3B endpoint.
args_for <- function(genes = pl_platelet_panel(), guided = TRUE, order = "reverse", seed = 42L) {
  pl_panel_args(a, g, part, genes, part$membership[[id]], guided, 1L, seed, curve = order)
}
trial <- function(...) do.call(pl_withhold_study, args_for(...))
check("a panel study can save both complete paths, including the unperturbed step", {
  z <- trial()
  curve <- z$curve
  b <- subset(curve$scores, best)
  stopifnot(nrow(b) == 2*43*4, identical(dim(curve$cells), c(80L, 344L)),
    identical(rownames(curve$cells), g$ids), all(table(b$path,b$model) == 43),
    setequal(b$model, c("Leiden 42","Leiden 43","Ward 5","Ward 6")),
    all(b$recovery == 1), all(b$inside[b$step == 0] == 1438), all(b$inside[b$step == 42] == 237),
    identical(pl_hash(a,g,part),snapshot), identical(z$recipe$curve$ward_cuts,c(5L,6L)))
})
check("ties with unequal numerators, renamed clusters and disjoint groups retain separate rates", {
  # A,B,C share the reference. One stays alone. Two join D,E,F. G is completely separate.
  before <- setNames(c(1,1,1,2,2,2,2), LETTERS[1:7])
  after <- setNames(c(4,5,5,5,5,5,6), names(before))
  m <- pl_curve_matches(before,rev(after),1)
  stopifnot(sum(m$tied)==2, all(m$jaccard[m$best]==1/3), m$jaccard[m$after==6]==0,
    setequal(m$recovery[m$best], c(1/3,2/3)), setequal(m$purity[m$best], c(1,2/5)),
    max(pl_curve_matches(before,rev(before+7),1)$jaccard)==1)
})
check("the two removal orders yield different first changes and a common endpoint", {
  at <- function(path, model) b[b$path==path & b$model==model,]
  l <- at("given","Leiden 42")
  w <- at("given","Ward 5")
  r <- at("reverse","Leiden 42")
  stopifnot(identical(l$step,0:42), min(l$step[l$jaccard<1])==17, l$gene[18]=="MYL9",
    l$inside[18]==714, l$links[18]==1021, min(r$step[r$jaccard<1])==37, r$gene[38]=="SPARC",
    r$inside[38]==573, min(w$step[w$jaccard<1])==42, w$purity[43]==9/17, l$purity[43]==9/19,
    l$groups[1]==6, l$groups[43]==5, l$links[43]==862, l$links_in[43]==125,
    all(b$jaccard[b$model=="Ward 6"]==1), identical(curve$cells[,l$key[43]], z$trial),
    identical(curve$cells[,r$key[43]], z$trial))
  # Equal overlap can conceal different outsider IDs. More omissions can also increase overlap.
  who <- function(i) z$ids[curve$cells[,l$key[i+1]]==l$after[i+1]]
  repeat_run <- at("given","Leiden 43")
  stopifnot(all(is.na(curve$scores$entered[!curve$scores$best])), l$entered[36]==10, l$exited[36]==10,
    l$jaccard[35]==l$jaccard[36], !setequal(who(34),who(35)),
    repeat_run$jaccard[42]==9/20, repeat_run$jaccard[43]==9/19)
})
check("all 86 depth histories are independent sums over the retained original rows", {
  masked <- panel$counts[!rownames(panel$counts) %in% c("PPBP","PF4"),]
  for (path in c("given","reverse")) {
    rows <- b[b$path==path & b$model=="Leiden 42",]
    for (i in seq_len(nrow(rows))) {
      # Drop the prefix once from the original 228 rows. Never subtract twice from a previous total.
      keep <- !rownames(masked) %in% rows$gene[seq_len(i)]
      depth <- Matrix::colSums(masked[keep,,drop=FALSE])
      stopifnot(sum(depth[z$members])==rows$inside[i],sum(depth[!names(depth)%in%z$members])==rows$outside[i])
    }
  }
})
check("aliased curves export every assignment and the recipe without source barcodes", {
  out <- tempfile()
  dir.create(out)
  alias <- function(x) paste0("cell",match(x,g$ids))
  pl_export_withhold(out,z,alias)
  scores <- read.csv(file.path(out,"withhold_curve.csv"))
  cells <- read.csv(file.path(out,"withhold_curve_cells.csv"),check.names=FALSE)
  recipe <- jsonlite::read_json(file.path(out,"withhold.json"))$recipe$curve
  payload <- paste(unlist(lapply(list.files(out,full.names=TRUE),readLines)),collapse=" ")
  stopifnot(!any(vapply(g$ids,grepl,logical(1),x=payload,fixed=TRUE)),recipe$alternative=="reverse",
    identical(cells$barcode,alias(g$ids)),nrow(scores)==nrow(curve$scores),
    identical(unname(as.matrix(cells[-1])),unname(curve$cells)),
    identical(names(cells)[-1],unique(scores$key)))
})
check("custom shuffled curves are seeded, bounded, and use the active cohort without Ward", {
  genes <- c("PPBP","PF4","GP9","CLU","CD9")
  x <- trial(genes,FALSE,"shuffle",77L)
  y <- trial(genes,FALSE,"shuffle",77L)
  s <- x$curve$scores
  order <- unique(s$gene[s$path=="shuffle" & s$step>0])
  stopifnot(identical(x$curve,y$curve),setequal(genes,order),!identical(genes,order),
    all(grepl("Leiden",s$model)),all(s$inside[s$step==0]==2026),
    all(s$inside[s$step==5]==sum(x$after[x$members])),identical(pl_hash(a,g,part),snapshot))
})
check("invalid orders, oversized scans and memory excess fail before worker launch", {
  reject <- function(expr,pattern) stopifnot(grepl(pattern,tryCatch({force(expr); ""},error=conditionMessage)))
  reject(args_for(order="typo"),"order")
  reject(args_for(head(rownames(a$expr$counts),43),FALSE),"42")
  options(pencil.phase.max_mib=2)
  tryCatch(reject(args_for(),"memory"),finally=options(pencil.phase.max_mib=NULL))
})
check("step zero preserves active model warnings locally and exports only their count", {
  marked <- a
  # A synthetic message containing a real public barcode lets the test detect privacy failures.
  marked$normalization$info$warnings <- paste("Test warning",id)
  x <- do.call(pl_withhold_study,pl_panel_args(marked,g,part,c("PPBP","PF4"),
    part$membership[[id]],draws=1L,curve="reverse"))
  s <- x$curve$scores
  out <- tempfile()
  dir.create(out)
  pl_export_withhold(out,x,function(v) paste0("cell",match(v,g$ids)))
  payload <- unlist(lapply(list.files(out,full.names=TRUE),readLines))
  stopifnot(all(s$warnings[s$step==0]==1L),identical(x$curve$warnings[["given 0"]],marked$normalization$info$warnings),
    !any(grepl(id,payload,fixed=TRUE)), !any(grepl("Test warning",payload,fixed=TRUE)))
})
if(length(failures)) stop(length(failures)," curve study checks failed.")
