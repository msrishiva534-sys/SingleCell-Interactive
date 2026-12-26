# Real cell profiles and author labels from Baron et al. GSE84133.
# Donor is deliberately used for a sensitivity check. It may contain real biology.
for (f in list.files("R","[.]R$",full.names=TRUE)) source(f)
arg <- commandArgs(TRUE)
archive <- if (length(arg)) arg[1] else file.path(pl_setup_root(),"data","GSE84133_RAW.tar")
if (!file.exists(archive)) stop("SKIP missing GSE84133_RAW.tar, supply the local file to run this check.")
stopifnot(identical(digest::digest(file=archive,algo="sha256"),
                    "aed2d208d47a36658aa0e63629afe5d4144ef465a8e3d9a0f377422b1f1073dc"))
source("tests/helpers/baron-files.R")
take <- function(member) {
  utils::untar(archive,files=member,exdir=tempdir())
  x <- read_baron(file.path(tempdir(),member))
  i <- unlist(lapply(c("alpha","beta"),function(t) head(which(x$label==t),40L)))
  stopifnot(length(i)==80L)
  list(m=x$counts[,i,drop=FALSE],labels=x$label[i])
}
d <- lapply(members,take)
genes <- Reduce(intersect,lapply(d,function(v) rownames(v$m)))
raw <- do.call(cbind,lapply(d,function(v) v$m[genes,,drop=FALSE]))
ids <- colnames(raw)
info <- data.frame(barcode=ids,donor=rep(paste0("donor",1:4),each=80),
                   cell_type=unlist(lapply(d,function(v) v$labels)))
e <- pl_expression(list(branch=raw,retained=ids,target=10000))
r <- pl_features(e,2000)
fit <- pl_fit(e,r$gene[r$selected & !r$zero_variance],30L,TRUE,42L)
g <- pl_graph(fit$scores,30L,15L)
p <- pl_harmony_plan(fit$scores,g,info,"donor")
trial <- pl_harmony_fit(p,list(n_epochs=100L,seed=42L),list(resolution=1,seed=42L))
z <- pl_harmony_diagnostics(g,trial$graph,p$info)
# Compute both rates again directly from the donor labels in source file order.
verify <- function(idx,other,same) {
  for (i in seq_along(ids)) {
    stopifnot(abs(mean(info$donor[idx[i,]]!=info$donor[i])-other[i])<1e-10,
              abs(mean(info$cell_type[idx[i,]]==info$cell_type[i])-same[i])<1e-10)
  }
}
verify(g$idx,z$cross_before,z$type_before)
verify(trial$graph$idx,z$cross_after,z$type_after)
stopifnot(identical(z$barcode,ids),length(unique(ids))==320L,identical(trial$graph$ids,ids))
cat("PASS Baron 4 donors x 40 alpha and 40 beta cells. All before/after label checks agree.\n")
print(round(colMeans(z[-1]),4))
# Gross collapse of two distinct published types would fail this fixture.
# This is a regression check on these 320 cells, never a universal cutoff.
stopifnot(mean(z$type_before)>.8,mean(z$type_after)>.8)
cat("PASS Both maps retain strong same-type neighborhoods in the underlying graphs.\n")
