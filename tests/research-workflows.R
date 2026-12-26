# Public panel. Test the complete preset separately from the transform-only experiment.
suppressPackageStartupMessages(library(shiny))
for (f in list.files("R", "[.]R$", full.names = TRUE)) source(f)
panel <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")
panel$labels <- blank_labels(panel$barcodes)
id <- pl_identity(panel)
r <- run_pipeline(panel, list(top_k = 20L, target_fixed = 10000, input_mode = "filtered",
  called_md5 = NA_character_, units = "umi", correction = "no", mt_prefix = "MT-", capture = id$capture))
s <- pl_snapshot(r, id, list(n = 50L, npc = 10L, scale = TRUE, seed = 42L), pl_versions())
a <- c(s, pl_compute(pl_payload(s)))
g <- pl_graph(a$fit$scores, 8L, 5L, "cosine", fit_key = a$key)
p <- pl_leiden(g)
trial <- pl_representation(a$expr$counts, a$fit$scores, "wagner", baseline_graph = g,
                           baseline_genes = a$fit$genes, keep_fit = TRUE, n_genes = 50L)
# Check all 18,400 entries and the centering identity without the application transform.
x <- as.matrix(r$branch)
z <- sweep(x, 2, colSums(x), "/") * median(colSums(x))
expected <- sqrt(z) + sqrt(z + 1)
actual <- as.matrix(trial$values)
stopifnot(length(z) == 18400, max(abs(actual + 1 - expected)) < 1e-10,
          max(abs((actual - rowMeans(actual)) - (expected - rowMeans(expected)))) < 1e-10,
          identical(trial$genes, rownames(x)[apply(expected, 1, sd) > 0]),
          !trial$scale, trial$target == 180, trial$metric == "euclidean", trial$k == 5,
          ncol(trial$fit$scores) == 10L, trial$npcs == 8L, a$expr$target == 10000)
cat("PASS all-gene median transform and PCA controls\n")
w <- pl_adopt_preview(a, g, trial, "All genes")
stopifnot(!w$settings$scale, w$normalization$method == "wagner", w$expr$method == "freeman_tukey",
          w$normalization$info$feature_rule == "all_variable", w$run$target == 180,
          identical(w$run$raw, a$run$raw), identical(w$fit$scores,trial$fit$scores))
recipe <- pl_recipe(w$run,w,w,"LYZ",g$ids[24])
stopifnot(recipe$normalization$path$step_1$method == "wagner",
          recipe$normalization$path$step_1$target == 180, recipe$model$scale)
cat("PASS adopted preset, original matrix and replay lineage\n")

base <- pl_study_base(a,g,p,"LYZ",NULL,list())
control <- pl_study_run(base,"controlled","repeat")
stopifnot(control$summary$kept == 400, control$summary$ari == 1,
  identical(control$features$gene[control$features$trial], a$fit$genes))
cat("PASS controlled repeat preserves actual links and populations\n")
trial <- pl_study_run(base,"controlled","target_median")
stopifnot(trial$summary$shared_genes == length(a$fit$genes), trial$summary$k == 5,
          trial$summary$metric == "cosine", length(trial$links$retained) == 80,
          abs(trial$depth$rho[1] - cor(log(trial$cells$total), trial$cells$PC1, method = "spearman")) < 1e-10)
cat("PASS controlled method refits PCs and preserves identifiers and graph settings\n")
wf <- pl_study_run(base,"workflow","wagner")
stopifnot(wf$summary$features == 230, wf$summary$target == 180, wf$summary$metric == "euclidean")
reject <- try(pl_study_run(base,"controlled","wagner"),silent=TRUE)
stopifnot(inherits(reject,"try-error"), length(pl_study_interpret(wf,base)) == 7)
stopifnot(identical(wf$parameters$model$feature_rule,wf$summary$rule),
          identical(trial$parameters$model$feature_rule,trial$summary$rule))
cat("PASS isolated and combined comparisons cannot be interchanged\n")
more <- pl_study_run(base,"step","neighbors",6L)
stopifnot(more$summary$kept==400,more$summary$gained==80,
          !grepl("No link or membership change",pl_study_interpret(more,base)[[5]],fixed=TRUE))
cat("PASS a larger neighborhood can add directed links even if every old link survives\n")

# The next checks vary only the factor under study. Use real barcodes and synthetic review labels.
cells <- g$ids
meta <- data.frame(capture=a$capture, barcode=cells, donor=rep(c("sample1","sample2"),40),
                   condition="one",batch=rep(1:2,each=40),cell_type=c("rare",rep("common",79)))
annot <- setNames(rep("monocyte",length(cells)),cells)
with_labels <- pl_study_base(a,g,p,"LYZ",meta,list(expert=annot))
edited <- with_labels
edited$labels <- list(review=replace(annot,c(1,2,3),c("different","Missing","Unknown")))
pair <- pl_study_run(with_labels,"step","annotation",c("expert","review"),edited)
stopifnot(pair$summary$label_changes==1, sum(!is.na(pair$annotations$changed))==78,
  identical(pair$summary$kept,control$summary$kept),
  identical(pair$populations$before[pair$populations$population=="rare"],1L))
cat("PASS absent and undecided labels are excluded from contradictory paired calls\n")
for (field in c("donor","batch","cell_type")) {
  rows <- pair$depth[pair$depth$field==field & pair$depth$pc=="PC1",]
  z <- pair$cells
  stopifnot(nrow(rows)>0)
  for (i in seq_len(nrow(rows))) {
    v <- z[z[[field]]==rows$group[i],]
    stopifnot(rows$n[i]==nrow(v),
      isTRUE(all.equal(rows$rho[i],cor(v$total,v$PC1,method="spearman"))))
  }
}
cat("PASS PC associations agree with ranks within each annotated group\n")
# Synthetic donors have identical within-donor trends but their first PC means differ by 10.
# The final row lacks a donor ID. Its extreme values must not alter the comparison.
demo <- data.frame(donor = c(rep(c("A","B"), each=3), " "), batch = "same",
  total = c(1,2,4,32,64,128,1000), expression = c(1,1,1,2,2,NA,100),
  PC1 = c(0,1,2,10,11,12,100), PC2 = c(1,2,3,1,2,3,100))
demo_g <- list(settings=list(npcs=2L, metric="euclidean"))
bt <- pl_study_between(demo, demo_g)
donor <- bt[bt$field=="donor",]
lookup <- function(m) donor$share[donor$measure==m]
stopifnot(abs(lookup("PC1") - 150/154) < 1e-12, lookup("PC2")==0,
          abs(lookup("Graph PCs") - 150/158) < 1e-12,
          abs(lookup("Log total") - summary(lm(log(total)~donor,demo[1:6,]))$r.squared)<1e-12,
          abs(lookup("Selected gene") - 1) < 1e-12,
          donor$measured[donor$measure=="Selected gene"]==5, donor$missing[donor$measure=="PC1"]==1,
          all(is.na(bt$share[bt$field=="batch"])))
demo$batch <- seq_len(nrow(demo))
demo$expression <- 0
bad <- pl_study_between(demo, demo_g)
stopifnot(all(is.na(bad$share[bad$field=="batch" | bad$measure=="Selected gene"])),
          is.null(control$between))
# Independently regress the row-normalized graph PCs on a categorical donor label.
pc <- as.matrix(pair$cells[paste0("PC",1:8)])
unit <- pc / sqrt(rowSums(pc^2))
rss <- sum(resid(lm(unit~factor(meta$donor)))^2)
fraction <- 1 - rss / sum(scale(unit,scale=FALSE)^2)
observed <- subset(pair$between, field=="donor" & measure=="Graph PCs")
stopifnot(nrow(observed)==1, abs(observed$share - fraction) < 1e-12)
cat("PASS between-donor and batch comparisons distinguish offsets, missing labels and cosine geometry\n")
for (step in c("dimensions","neighbors","metric","resolution","features","withhold_pca","withhold_counts")) {
  # A withholding comparison needs a gene that was actually in the PCA.
  b <- pl_study_base(a,g,p,a$fit$genes[1])
  param <- switch(step,dimensions=6L,neighbors=4L,metric="euclidean",resolution=.9,features=40L,NULL)
  out <- pl_study_run(b,"step",step,param)
  stopifnot(identical(out$cells$barcode,cells),out$summary$common_cells==80)
  if (step=="withhold_counts") {
    w <- out$features$new_weight[out$features$trial]
    stopifnot(all(out$cells$total==colSums(x)-x[b$gene,]),all(is.finite(w)),
              abs(sum(w)-g$settings$npcs)<1e-7,nzchar(out$parameters$solver))
  }
  else stopifnot(all(out$cells$total==colSums(x)))
  if (step=="resolution") stopifnot(out$summary$kept==400)
  if (step=="metric") stopifnot(out$summary$metric=="euclidean")
  if (step=="neighbors") stopifnot(ncol(out$idx)==4)
  if (step=="dimensions") stopifnot(out$summary$pcs==6)
  if (startsWith(step,"withhold")) stopifnot(!b$gene %in% out$features$gene[out$features$trial])
}
cat("PASS graph, resolution, feature, PCA-only and count-removal routes preserve the intended denominators\n")
# In a changed cohort, one override changes who is present. The denominator excludes links to the absent cell.
settings <- r$settings
settings$overrides <- data.frame(barcode=cells[2],keep=FALSE,reason="private note")
r2 <- run_pipeline(panel,settings)
s2 <- pl_snapshot(r2,id,s$settings,pl_versions())
a2 <- c(s2,pl_compute(pl_payload(s2)))
g2 <- pl_graph(a2$fit$scores,8L,5L,"cosine",fit_key=a2$key)
p2 <- pl_leiden(g2)
changed <- pl_study_base(a2,g2,p2,"LYZ")
qc <- pl_study_run(with_labels,"step","snapshot",current=changed)
stopifnot(qc$summary$common_cells==79, identical(qc$links$only_before,cells[2]),
          qc$summary$eligible==sum(g$idx[-2,]!=2),
          is.na(qc$membership$after[qc$membership$barcode==cells[2]]))
cat("PASS before-and-after snapshots account for lost cells and their incident links\n")
# Only group runs with the same frozen input AND comparison mode.
item <- function(fit, method, mode="controlled", ref=1L)
  list(reference=ref,mode=mode,choice=method,result=fit,status=if(is.null(fit)) "Failed" else "Complete")
book <- list(item(control,"repeat"),item(trial,"target_median"),item(wf,"wagner","workflow"),
             item(NULL,"scran"), item(control,"repeat",ref=2L))
combined <- pl_study_across(book,1L,"controlled")
stopifnot(identical(combined$attempts,1:2), combined$failed==1L,
          identical(combined$cells$barcode,control$cells$barcode),
          identical(combined$cells$neighbors_differ,trial$membership$kept < trial$membership$eligible),
          sum(combined$populations$different) == sum(combined$cells$neighbors_differ))
# A renumbered partition and reordered list leave group mates and neighbor IDs untouched.
same <- control
same$cells$cluster <- paste0("renamed-",same$cells$cluster)
same$idx <- same$idx[,rev(seq_len(ncol(same$idx)))]
nochange <- pl_study_across(list(item(control,"repeat"),item(same,"repeat")),1L,"controlled")
stopifnot(!any(nochange$cells$neighbors_differ),!any(nochange$cells$groups_differ))
cat("PASS multiple methods compare actual IDs and ignore order, names, failures, mixed modes and other baselines\n")
# Never leak saved cell names, donor identities, label source names, free text or errors in a public summary.
attempts <- list(list(choice="annotation",mode="step",reference=1,parameter=c("expert","review"),
                      status="Complete",result=pair,seconds=.6,reason=""),
                 list(choice="scran",mode="controlled",reference=1,
                      status="Failed",reason=paste("private note",cells[1]),seconds=.3))
# A label check leaves the graph untouched. A perfect graph score would answer the wrong question.
summary_rows <- pl_study_summary(attempts)
stopifnot(identical(summary_rows[["Changed / paired labels"]][1],"1 / 78 (1.28%)"),
  summary_rows[["Unpaired labels"]][1]==2L,
  identical(summary_rows[["Links kept"]][1],""),
  is.na(summary_rows[["Group agreement"]][1]),
  identical(summary_rows[["Changed / paired labels"]][2],""))
cat("PASS Annotation history measures the labels and omits unchanged graph scores\n")
ref <- pl_study_record(with_labels)
stopifnot(is.data.frame(ref$qc),nrow(ref$qc)==80)
for (private in c(FALSE,TRUE)) {
  destination <- tempfile(fileext=".zip")
  pl_study_zip(destination,attempts,list(ref),private)
  location <- tempfile()
  files <- unzip(destination,exdir=location)
  rows <- read.csv(file.path(location,"attempts.csv"))
  stopifnot(nrow(rows)==2, rows$Status[2]=="Failed")
  content <- unlist(lapply(files,readLines,warn=FALSE))
  for (secret in c(cells[1],"private note","sample1","expert"))
    stopifnot(identical(any(grepl(secret,content,fixed=TRUE)),private))
  if (private) {
    for (prefix in c("baseline-1","attempt-1")) {
      bt <- read.csv(file.path(location,paste0(prefix,"-between.csv")))
      stopifnot(any(bt$field=="donor"), any(bt$field=="batch"), all(bt$measured==80))
    }
    all_ids <- read.csv(file.path(location,"attempt-1-neighbors.csv"))
    stopifnot(identical(all_ids$rank_1,cells[g$idx[,1]]))
  }
  unlink(c(location,destination),recursive=TRUE)
}
cat("PASS public and private comparison exports separate identity, QC history and measured results\n")
