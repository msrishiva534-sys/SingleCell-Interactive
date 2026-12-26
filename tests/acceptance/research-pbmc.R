# Real PBMC 1k, observed outcomes. No required percentage for a different method.
# Check the same genes and cell IDs across modes and guard the 512 MiB budget.
options(pencil.phase.max_mib=512)
for (file in list.files("R",pattern="[.]R$",full.names=TRUE)) source(file)
x <- read_counts_mex("data/examples/pbmc1k_v3/filtered_feature_bc_matrix",gene_expression_only=FALSE)
x$labels <- blank_labels(x$barcodes)
x$features$is_mt <- startsWith(x$features$name,"MT-")
id <- pl_identity(x)
r <- run_pipeline(x,list(top_k=20L, target_fixed=10000, input_mode="filtered",
  nmads=c(total=5,genes=5,topk=5,mt=3), mt_pct_min=8,
  called_md5=NA_character_,units="umi",correction="no",mt_prefix="MT-",capture=id$capture))
s <- pl_snapshot(r,id,list(n=2000L,npc=30L,scale=TRUE,seed=42L),pl_versions())
a <- c(s,pl_compute(pl_payload(s)))
g <- pl_graph(a$fit$scores,30L,15L,"euclidean",fit_key=a$key)
p <- pl_leiden(g)
gene <- x$features$feature_id[x$features$name=="LYZ"][1]
cat("INPUT", nrow(x$counts),length(g$ids),a$fit$solver,gene,a$capture,"\n")
b <- pl_study_base(a,g,p,gene)
stopifnot(length(g$ids)==1064, length(a$fit$genes)==2000)
for (mode in c("controlled","workflow")) {
  methods <- if (mode=="controlled") c("repeat","sct","target_median","freeman_tukey","pearson","scran") else
                                      c("wagner","pearson","scran","sct")
  for (method in methods) {
    u <- pl_study_run(b,mode,method)
    z <- u$summary
    stopifnot(identical(u$cells$barcode,r$retained), z$eligible==length(r$retained)*15,
              all(is.finite(u$features$new_weight[u$features$trial])),
              identical(u$parameters$model$feature_rule,z$rule))
    if (mode=="controlled") stopifnot(z$features==2000,z$shared_genes==2000,z$scaled,
        identical(u$parameters$graph,g$settings))
    if (method=="repeat") stopifnot(z$kept==z$eligible,z$ari==1)
    if (method=="scran") stopifnot(isTRUE(all.equal(mean(u$factors),1,tolerance=1e-6)))
    if (method=="wagner") stopifnot(!z$scaled,z$features>2000)
    cat("PASS",mode,method,"genes",z$features,"links",z$kept,"of",z$eligible,
        "group agreement",round(z$ari,4),"log depth fraction",round(z$depth,5),"\n")
    if (length(u$warnings)) cat("Reported to researcher",paste(u$warnings,collapse=" "),"\n")
  }
}
