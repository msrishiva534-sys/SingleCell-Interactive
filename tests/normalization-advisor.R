# Rscript --vanilla tests/normalization-advisor.R
suppressPackageStartupMessages(library(shiny))
for (file in list.files("R","[.]R$",full.names=TRUE)) source(file)
options(pencil.project=normalizePath("."),pencil.jobs.inline=TRUE)
reject <- function(expr, text) {
  e <- tryCatch({force(expr);NULL},error=identity)
  stopifnot(inherits(e,"error"),grepl(text,conditionMessage(e),fixed=TRUE))
}
panel <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")
panel$labels <- blank_labels(panel$barcodes)
id <- pl_identity(panel)
r <- run_pipeline(panel,list(top_k=20L,target_fixed=6300,target_rule="median",input_mode="filtered",
  called_md5=NA_character_,units="umi",correction="no",mt_prefix="MT-",capture=id$capture))
x <- r$raw
cells <- r$retained
p <- pl_advisor_profile(x,cells,id$hash)
q <- pl_guide_stats(x[,cells])
stopifnot(p$n==80, p$g==230, p$zeros==q$zeros, p$top10==median(q$cells$top10),
          identical(p$depth,as.numeric(quantile(q$cells$total,c(.1,.5,.9)))),
          identical(p$detected,as.numeric(quantile(q$cells$genes,c(.1,.5,.9)))),
          identical(p,pl_advisor_profile(x,cells,id$hash)),
          p$key!=pl_advisor_profile(x,rev(cells),id$hash)$key)
for (units in c("unknown","other","reads")) stopifnot(nzchar(pl_advisor_input(units,TRUE,"no")))
stopifnot(is.null(pl_advisor_input("umi",TRUE,"no")),
          nzchar(pl_advisor_input("umi",FALSE,"no")),nzchar(pl_advisor_input("umi",TRUE,"unknown")),
          nzchar(pl_advisor_input("umi",TRUE,"yes")),nzchar(pl_advisor_input("umi",TRUE,"no",TRUE)))
bad <- x
bad@x[1] <- 0.5
reject(pl_advisor_profile(bad,cells,id$hash),"whole RNA counts")
bad[,1] <- 0
reject(pl_advisor_profile(bad,cells,id$hash),"zero-total")
reject(pl_advisor_profile(x,character(),id$hash),"No retained")
reject(pl_advisor_profile(x,cells,id$hash,limit=.001),"memory")
# Dense expansion would require ~8 GB. Stored values occupy one position per cell.
huge <- Matrix::sparseMatrix(i=seq_len(10000),j=seq_len(10000),x=1,
  dims=c(100000,10000),dimnames=list(paste0("g",seq_len(100000)),paste0("b",seq_len(10000))))
large <- pl_advisor_profile(huge,colnames(huge),"sparse",limit=20)
stopifnot(large$zeros==.99999,large$ratio==1,large$top10==1)
cat("PASS retained raw profile, identity and order, input and memory guards, billion-entry sparse fixture\n")

major <- pl_advisor_route("major","mixed","within")
rare <- pl_advisor_route("rare","mixed","conditions","yes")
stopifnot(identical(major$choices,c("log10k","log1k","pearson")),
          identical(rare$choices,c("log10k","log1k","FT10k")),!identical(major$reason,rare$reason),
          identical(pl_advisor_route("state")$choices,c("log10k","pearson")),
          identical(pl_advisor_route("unsure")$choices,"log10k"),
          !length(pl_advisor_route("absolute")$choices),!length(pl_advisor_route("marker")$choices),
          !length(pl_advisor_route("de",design="yes")$choices),!length(pl_advisor_route("de")$choices),
          !length(pl_advisor_route("major",block="unknown")$choices),
          identical(pl_advisor_route("major",unavailable=pl_advisor_unavailable(matrix_ok=FALSE))$kind,"blocked"),
          all(nzchar(pl_advisor_unavailable(cells=301L,worker=FALSE))),
          !any(nzchar(pl_advisor_unavailable(cells=300L,worker=FALSE))),
          identical(pl_advisor_route("rare",unavailable=pl_advisor_unavailable(methods="target_fixed"))$choices,
                    c("log10k","log1k")))
cat("PASS goal routes, non-UMI abstention, simulated missing package and unavailable method\n")

fit <- function(markers=NULL) {
  m <- list(n=5L,npc=3L,scale=TRUE,seed=42L)
  m$include_genes <- markers
  s <- pl_snapshot(r,id,m,pl_versions())
  c(s,pl_compute(pl_payload(s)))
}
a <- fit()
b <- fit(c("LYZ","GP9"))
marker <- function(id,a0=a,matrix=x) pl_advisor_marker(matrix,cells,id,a0)
zero <- x
zero["GP9",] <- 0
dup <- data.frame(name=c("same","same"),feature_id=c("gene1","gene2"))
unmodeled <- a
unmodeled$expr$values <- a$expr$log[a$fit$genes,,drop=FALSE]
unmodeled$expr$method <- "pearson"
constant <- a
constant$expr$log["GP9",] <- 1
constant$expr$values <- NULL
stopifnot(marker("missing")$state=="absent",marker("GP9",a,zero)$state=="zero",
  marker("GP9",NULL)$state=="unfitted",marker("GP9")$state=="below",
  marker("GP9",b)$state=="forced",marker("LYZ",b)$state=="included",
  marker("GP9",unmodeled)$state=="unavailable",marker("GP9",constant)$state=="constant",
  identical(unname(pl_marker_choices(dup)),dup$feature_id),!anyDuplicated(names(pl_marker_choices(dup))),
  marker("GP9")$fraction==mean(x["GP9",cells]>0),marker("GP9")$mean==mean(x["GP9",cells]))
freeze <- function(a0) {
  g <- pl_graph(a0$fit$scores,2L,5L,"cosine",fit_key=a0$key)
  pl_study_base(a0,g,pl_leiden(g),"GP9")
}
base <- freeze(a)
# A worker can have room for a sparse preview but not the dense residuals.
peak <- function(residuals) pl_preview_mib(a$expr$counts,length(a$fit$genes),ncol(a$fit$scores),base$graph$k,residuals)
budget <- mean(c(peak(FALSE),peak(TRUE)))
blocked <- pl_advisor_unavailable(a,base$graph,limit=budget)
stopifnot(identical(names(blocked)[nzchar(blocked)],"pearson"),
          identical(pl_advisor_route("major",unavailable=blocked)$choices,c("log10k","log1k")),
          all(nzchar(pl_advisor_unavailable(a,base$graph,limit=peak(FALSE)/2))))
local({
  previous <- options(pencil.phase.max_mib=budget)
  on.exit(options(previous))
  reject(pl_representation(a$expr$counts,a$fit$scores,"pearson",baseline_graph=base$graph,
    baseline_genes=a$fit$genes,keep_fit=TRUE),"Retaining this preview")
})
cat("PASS agreement between the Advisor and preview worker under a partial memory limit\n")
add <- pl_study_alternative(base,"step","include_pca")
remove <- pl_study_alternative(freeze(b),"step","withhold_pca")
stopifnot(identical(add$fit$genes,c(a$fit$genes,"GP9")),identical(add$totals,a$expr$totals),
          identical(remove$fit$genes,setdiff(b$fit$genes,"GP9")),identical(remove$totals,b$expr$totals),
          identical(add$graph$settings,base$graph$settings),identical(add$graph$ids,base$graph$ids),
          ncol(add$fit$scores)==3L,add$scale==a$settings$scale,identical(a$run$raw,b$run$raw))
reject(pl_study_alternative(freeze(b),"step","include_pca"),"already in PCA")
cat("PASS marker states, duplicate symbols, GP9 add/withhold, totals, fixed PCA and graph controls\n")

original <- pl_scran_factors
pl_scran_factors <- function(counts,...) list(factors=setNames(rep(0,ncol(counts)),colnames(counts)))
reject(pl_study_alternative(base,"controlled","scran"),"positive, finite")
pl_scran_factors <- original
if (requireNamespace("sctransform",quietly=TRUE)) {
  reject(pl_trial_layer(zero,c("GP9","LYZ"),"sct",NULL,5,10000,100,42,frozen_sct=TRUE),
         "five or more detections")
} else reject(pl_study_alternative(base,"controlled","sct"),"sctransform package")
cat("PASS invalid injected scran factors and unavailable frozen SCT gene fail without substitution\n")

for (key in names(pl_advisor_methods())) {
  spec <- pl_preview_spec(key)
  trial <- pl_representation(a$expr$counts,a$fit$scores,spec$method,
    n_genes=a$settings$n,baseline_graph=base$graph,baseline_genes=a$fit$genes,
    scale=a$settings$scale,seed=a$fit$seed,target=a$expr$target,keep_fit=TRUE,fixed_target=spec$fixed)
  stopifnot(identical(trial$genes,a$fit$genes),identical(trial$ids,cells),trial$scale,
    identical(trial$trial_graph$settings,base$graph$settings),ncol(trial$fit$scores)==3L,
    trial$npcs==2L,trial$seed==42L)
  if (key=="pearson") {
    stopifnot(trial$info$theta==100,trial$info$clip==sqrt(length(cells)))
  } else {
    target <- if (key=="log1k") 1000 else 10000
    scaled <- as.numeric(r$branch["LYZ",])/r$totals*target
    expected <- if (key=="FT10k") sqrt(scaled)+sqrt(scaled+1)-1 else log1p(scaled)
    stopifnot(trial$target==target,max(abs(trial$values["LYZ",]-expected))<1e-12)
    trace <- pl_method_trace(a,spec$method,"LYZ",cells[1],trial$info,trial$values)
    stopifnot(trace$available,trace$target==target)
    adopted <- pl_adopt_preview(a,base$graph,trial,key)
    stopifnot(adopted$run$settings$target_rule=="fixed",adopted$run$settings$target_fixed==target,
      adopted$expr$target==target,identical(adopted$expr$log,pl_expression(adopted$run)$log),
      identical(a$expr$counts,adopted$expr$counts),identical(adopted$expr$totals,a$expr$totals))
  }
}
cat("PASS fixed targets from a non-default median, independent formula checks, teaching trace and Pearson clip\n")

# Test every archived slice, including failures. The score reader is never called
# to construct a case. The routing rules can execute with no fixture directory.
archive <- pl_advisor_data_dir()
empty <- tempfile("profile-only")
dir.create(empty)
stopifnot(file.copy(file.path(archive,"pbmc_profiles.csv"),empty))
case <- pl_example_case("major","MS_3","opposite",NULL,NULL,empty)
stopifnot(identical(case$route$choices,major$choices),case$profile$n==4520)
reject(pl_example_reveal(case,empty),"missing")
miss <- pl_example_reveal(case)$conditions[[2]]
stopifnot(!miss$near,miss$top=="Pearson100_var",miss$picked=="Pearson100",abs(miss$gap-.01648073)<1e-7)
coverage <- 0
for (donor in pl_example_read(archive,"pbmc_profiles")$donor) for (reference in c("balanced","opposite")) {
  case <- pl_example_case("major",donor,reference,NULL,NULL)
  z <- pl_example_reveal(case)
  for (outcome in z$conditions) {
    stopifnot(nrow(outcome$data)==6L,!any(outcome$data$method=="Pearson10"),
              all(outcome$data$test_donor==donor),all(startsWith(outcome$data$fold,"balanced_")==(reference=="balanced")))
    coverage <- coverage+outcome$near
  }
}
stopifnot(coverage==30)
profiles <- pl_example_read(archive,"sorted_profiles")
for (i in seq_len(nrow(profiles))) {
  case <- pl_example_case("rare",NULL,NULL,profiles$dataset[i],profiles$scenario[i])
  outcomes <- pl_example_reveal(case)$conditions
  stopifnot("FT10k" %in% case$route$choices,length(outcomes)==2L,
    all(vapply(outcomes,function(s) identical(s$ceiling,max(s$data$rare_recall)),logical(1))))
}
case <- pl_example_case("rare",NULL,NULL,"Zhengmix4uneq","synthetic_rare")
s <- pl_example_reveal(case)$conditions[[2]]
stopifnot(case$profile$ratio<4,s$top=="FT10k",abs(s$ceiling-.8646724)<1e-6,
          max(s$data$cluster_ARI)>s$data$cluster_ARI[s$data$method==s$top])
cat("PASS 32 PBMC conditions (30 within 0.01), 12 sorted conditions, miss, metric conflict, no score dependency\n")
