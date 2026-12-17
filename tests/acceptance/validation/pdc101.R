# RNA-only validation on the two technical partitions of the GSE229791 PDC101 sort.
# Usage from the application root: Rscript --vanilla tests/acceptance/validation/pdc101.R prepared_directory results_directory
args <- commandArgs(TRUE)
stopifnot(length(args)==2L,dir.exists(args[1]),dir.create(args[2],recursive=TRUE))
for (file in list.files("R","[.]R$",full.names=TRUE)) source(file)
# Budget for the larger sparse matrix in this test process only. Preserve application defaults.
options(pencil.phase.max_mib=1536)
read_input <- function(name) file.path(args[1],name)
save_output <- function(x,name) write.table(x,file.path(args[2],paste0(name,".tsv")),
  sep="\t",quote=FALSE,row.names=FALSE)
cells <- read.delim(read_input("cells.tsv"),colClasses="character")
genes <- read.delim(read_input("genes.tsv"),header=FALSE,quote="",colClasses="character")
names(genes) <- c("feature_id","name")
genes$type <- "Gene Expression"
genes$is_mt <- startsWith(genes$name,"MT-")
# Six 16-base sequences recur across partitions. A lane-stripped key would lose observations.
stopifnot(nrow(genes)==60725L,nrow(cells)==10487L,!anyDuplicated(cells$barcode),!anyDuplicated(genes$feature_id),
  sum(duplicated(substr(cells$barcode,1,16)))==6L,all(table(cells$lane)==c(3927L,6560L)),
  all(table(cells$lane,cells$truth)>0),length(unique(cells$truth))==8L)
path <- read_input("counts.bin")
triples <- matrix(readBin(path,integer(),n=file.size(path)/4L,size=4L,endian="little"),nrow=3L)
x <- Matrix::sparseMatrix(i=triples[1,],j=triples[2,],x=as.numeric(triples[3,]),
  dims=c(nrow(genes),nrow(cells)),dimnames=list(genes$feature_id,cells$barcode))
stopifnot(Matrix::nnzero(x)==ncol(triples),sum(x)==42259137,all(x@x>0),
          all(Matrix::colSums(x)==scan(read_input("totals.txt"),quiet=TRUE)))
rm(triples)
cat("PASS 10,487 unique keys, six reused sequences, 60,725 RNA IDs and 42,259,137 counts\n")
# Choose these rows before fitting. Sorting labels never participate in normalization, PCA or the graph.
panel <- genes$feature_id[match(c("CD4","CD8A","CD8B"),genes$name)]
stopifnot(identical(panel,c("ENSG00000010610.9","ENSG00000153563.15","ENSG00000172116.21")))
settings <- list(n=2000L,npc=30L,scale=TRUE,seed=42L)
assess <- function(lane) {
  ids <- cells$barcode[cells$lane==lane]
  data <- list(counts=x[,ids,drop=FALSE],features=genes,barcodes=ids,format="PDC101",labels=blank_labels(ids))
  # Evaluate SingleCell Interactive's own default decision rule without tailoring it to a sorted population.
  qc <- run_pipeline(data,list(top_k=20L,target_fixed=10000))
  keep <- qc$retained
  all_labels <- setNames(cells$truth,cells$barcode)[ids]
  truth <- all_labels[keep]
  broad <- setNames(sub("_.*$","",truth),keep)
  depth <- Matrix::colSums(qc$branch)
  stopifnot(identical(names(depth),keep),!anyNA(truth),length(unique(truth))==8L)
  # Separately report agreement with the paper's basic cutoffs on these deposited cells.
  m <- qc$metrics
  study_keep <- m$total>=1000 & m$genes>=200 & m$mt_pct<=10
  coverage <- do.call(rbind,lapply(split(ids,all_labels),function(group) {
    ix <- match(group,m$barcode)
    data.frame(lane=lane,truth=all_labels[group[1]],supplied=length(group),median_depth=median(m$total[ix]),
      default=sum(group%in%keep),paper_cutoffs=sum(study_keep[ix]),both=sum(study_keep[ix] & group%in%keep))
  }))
  print(coverage,row.names=FALSE)
  save_output(coverage,paste0("coverage-",lane))
  # Retain calls as diagnostics only. The deposit has no matched empty-droplet matrix for SoupX.
  cat("Checking scDblFinder in",lane,"on",length(keep),"retained cells\n")
  db <- pl_run_scdblfinder(qc$branch,paste0("PDC101-",lane))
  stopifnot(identical(names(db$class),keep),all(is.finite(db$score)))
  cat("PASS lane",lane,"scDblFinder predicted",sum(db$class=="doublet"),"of",length(keep),
      "doublets. No removal. Matched background unavailable.\n")
  # Fit each technical partition separately with the production estimator.
  state <- pl_snapshot(qc,pl_identity(data),settings,pl_versions())
  a <- c(state,pl_compute(pl_payload(state)))
  if (is.null(a$fit)) stop(a$fit_error)
  graph <- pl_graph(a$fit$scores,30L,15L,fit_key=a$key)
  part <- pl_leiden(graph,seed=42L)
  # A strict omission is a computational sensitivity check on real cells.
  hidden <- pl_withhold_refit(a,graph,part,panel)
  links <- pl_link_changes(graph,hidden$graph)
  stopifnot(identical(keep,hidden$graph$ids),!any(panel %in% hidden$genes),links$links==length(keep)*15,
    all(hidden$totals==depth-Matrix::colSums(qc$branch[panel,,drop=FALSE])))
  cat("PASS lane",lane,"removed 3 measured rows,",sum(panel%in%a$fit$genes),"in baseline PCA,",
      links$kept,"of",links$links,"directed links retained\n")
  # Within each sort, compare naturally occurring depth tails without modifying counts.
  tails <- do.call(rbind,lapply(split(keep,truth),function(group) {
    q <- quantile(depth[group],c(0.25,0.75),names=FALSE)
    stopifnot(q[1]<q[2])
    do.call(rbind,lapply(c("low","high"),function(side) {
      z <- if (side=="low") group[depth[group]<=q[1]] else group[depth[group]>=q[2]]
      i <- match(z,keep)
      same <- function(g) sum(truth[g$idx[i,,drop=FALSE]]==truth[group[1]])
      data.frame(lane=lane,truth=truth[group[1]],tail=side,cells=length(z),median=median(depth[z]),
        no_panel=sum(Matrix::colSums(qc$branch[panel,z,drop=FALSE])==0),
        same=same(graph),same_after=same(hidden$graph),total=length(z)*graph$k)
    }))
  }))
  save_output(tails,paste0("tails-",lane))
  # Evaluate the same assignments against eight fine and three broad external populations.
  fits <- list(base42=part,base43=pl_leiden(graph,seed=43L),omit42=hidden$partition,omit43=pl_leiden(hidden$graph,seed=43L))
  assignments <- list()
  metrics <- list()
  for (model in names(fits)) for (level in c("fine","broad")) {
    y <- if (level=="fine") truth else broad
    cl <- fits[[model]]$membership[keep]
    key <- paste(lane,model,level,sep="-")
    overlap <- pl_group_changes(y,cl)
    best <- subset(overlap$pairs,best)
    # A tied best match contributes its Jaccard score once per class.
    avg <- mean(best$jaccard[!duplicated(best$before)])
    metrics[[key]] <- data.frame(scenario=key,n_scored=length(keep),groups=length(unique(cl)),ari=overlap$ari,macro_jaccard=avg)
    assignments[[key]] <- data.frame(scenario=key,barcode=keep,truth=unname(y),cluster=unname(cl))
  }
  scores <- do.call(rbind,metrics)
  stopifnot(all(is.finite(scores$ari)),all(scores$macro_jaccard>0),all(scores$macro_jaccard<=1))
  print(scores,row.names=FALSE)
  list(scores=scores,assignments=do.call(rbind,assignments))
}
results <- lapply(c("0","1"),assess)
for (name in c("scores","assignments")) save_output(do.call(rbind,lapply(results,"[[",name)),name)
cat("PASS all 16 technical partition, seed, marker and label comparisons\n")
