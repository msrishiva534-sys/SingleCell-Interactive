# A known batch shift with real group differences. These are simulated PC scores.
for (file in list.files("R","[.]R$",full.names=TRUE)) source(file)
check <- function(label,...) { stopifnot(...); cat("PASS",label,"\n") }
blocked <- function(expr,reason) {
  message <- tryCatch({force(expr);""},error=conditionMessage)
  if (!grepl(reason,message,ignore.case=TRUE)) stop("Expected ",reason,". Got ",message)
}
set.seed(123)
id <- sprintf("cell%03d",1:240)
m <- data.frame(barcode=id,batch=rep(c("B","A"),each=120),cell_type=rep(c("alpha","beta"),4,each=30),
                condition=rep(c("one","two"),each=60,times=2))
x <- matrix(rnorm(240*5),240,5,dimnames=list(id,paste0("PC",1:5)))
x[,1] <- x[,1]+ifelse(m$cell_type=="alpha",8,-8)
x[,2] <- x[,2]+ifelse(m$batch=="A",2.5,-2.5)
g <- pl_graph(x,5,12)
spec <- function(meta=m,scores=x,field="batch") pl_harmony_plan(scores,g,meta,field,2,42L)
stopifnot(requireNamespace("harmony",quietly=TRUE))
p <- spec(m[240:1,])
check("Order by cell ID and keep only active PCs",identical(p,spec()),identical(p$info$barcode,id),
      identical(p$scores,x),p$nclust==8L)
blocked(spec(transform(m,condition=batch)),"confounded")
blocked(spec(transform(m,cell_type=batch)),"shared cell type")
blocked(spec(transform(m,batch="X")),"at least two")
blocked(spec(transform(m,batch=replace(batch,1,NA))),"missing")
blocked(spec(transform(m,batch=replace(batch,1,'rare'))),"five")
blocked(spec(m[-1,]),"barcode")
blocked(spec(rbind(m,m[1,])),"barcode")
blocked(spec(field="condition"),"field")
empty <- x; empty[1,] <- 0
blocked(spec(scores=empty),"zero")
empty[1,1] <- Inf
blocked(spec(scores=empty),"finite")
blocked(pl_harmony_plan(x[1:20,],pl_graph(x[1:20,],5,5),m,"batch",2,42L),"30")
old <- options(pencil.phase.max_mib=0.001)
blocked(spec(),"memory")
options(old)
check("Block confounding, incompatible types, tiny batches, bad IDs, zero scores and excess memory",TRUE)
map <- list(seed=13L,min_dist=.1,spread=1,init="random",n_epochs=40L)
part <- list(resolution=1,seed=17L,n_iterations=2L,beta=.01)
before <- serialize(list(m,x,g),NULL)
rng <- .Random.seed
trial <- pl_harmony_fit(p,map,part)
check("Leave original data, graph and caller random state intact",identical(rng,.Random.seed),
      identical(serialize(list(m,x,g),NULL),before))
direct <- pl_with_seed(42L,harmony::RunHarmony(data_mat=x,meta_data=m,vars_use="batch",theta=2,
  nclust=8,max_iter=10,ncores=1,verbose=FALSE))
# Independent exact neighbors, including direction, computed from distances.
distances <- as.matrix(dist(direct)); diag(distances) <- Inf
expected <- t(apply(distances,1,function(v) order(v)[1:12]))
check(paste("Direct Harmony",pl_pkg_version("harmony"),"and every exact neighbor agree"),
      max(abs(direct-trial$scores))<1e-8,all(expected==trial$graph$idx),identical(trial$map$ids,id),
      identical(names(trial$part$membership),id),trial$map$settings$seed==13,trial$part$seed==17)
d <- pl_harmony_diagnostics(g,trial$graph,p$info)
shared <- vapply(seq_along(id),function(i) sum(expected[i,] %in% g$idx[i,]),integer(1))
check("Known artificial batch shift shrinks while distinct cell types stay separate",
      all(d$shared==shared),mean(d$cross_after)>mean(d$cross_before),mean(d$type_after)>.98)
cat(sprintf("Cross-batch %.3f -> %.3f, same type %.3f -> %.3f, same neighbor %.3f\n",
    mean(d$cross_before),mean(d$cross_after),mean(d$type_before),mean(d$type_after),mean(d$shared)/g$k))
no_labels <- spec(m[c("barcode","batch")])
check("Missing biology remains unknown",all(is.na(pl_harmony_diagnostics(g,trial$graph,no_labels$info)$type_after)))
blocked(pl_harmony_export(tempfile(),p,g,trial,map,part,FALSE),"private")
zipfile <- tempfile(fileext=".zip")
pl_harmony_export(zipfile,p,g,trial,map,part,TRUE)
out <- tempfile(); dir.create(out); unzip(zipfile,exdir=out)
z <- readRDS(file.path(out,"inputs.rds"))
replay <- new.env(parent=globalenv())
source(file.path(out,"replay.R"),local=replay,chdir=TRUE)
check("Private archive replays with the same projections, neighbor graph and memberships",
      identical(z$plan,p),max(abs(replay$trial$scores-trial$scores))<1e-8,
      identical(replay$trial$graph$idx,trial$graph$idx),
      identical(replay$trial$part$membership,trial$part$membership))
