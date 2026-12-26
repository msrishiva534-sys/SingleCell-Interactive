# Do our two short RNA lists track an independent measurement of DNA content?
# Buettner et al., E-MTAB-2805. Use all submitted wells, not the 182-cell subset
# used in later work. The three sorting groups were processed separately.
for (file in list.files("R","[.]R$",full.names=TRUE)) source(file)
folder <- commandArgs(TRUE)[1]
files <- c(paste0(c("G1","S","G2M"),"_singlecells_counts.txt"),"E-MTAB-2805.sdrf.txt")
sha <- c("ad05fa286b635fbe7952b471f4b0842226ffdd124d99a479cb4bdba5d36a6b18",
         "724e799c3f45e4044b670795a65836fc978852a0466f06edef23bfbf6b1daab8",
         "0f64bfb20e288445d12f95e7fb6605394f642e2d832a7f6cb509aaacf2deea55",
         "3b53d6f801aced9c01bc2c1bb0f283d206cd607d68557c1743990585877b345a")
paths <- file.path(folder,files)
if (!all(file.exists(paths))) stop("Supply the three count files and the sample sheet from E-MTAB-2805.")
for (i in seq_along(paths)) stopifnot(identical(digest::digest(file=paths[i],algo="sha256"),sha[i]))
# The sample sheet lists both sequenced ends from each well. Count each well once.
sheet <- read.delim(paths[4],quote="",check.names=FALSE)
labels <- unique(sheet[c("Source Name","Characteristics[cell cycle phase]")])
stopifnot(nrow(labels)==288L,!anyDuplicated(labels[[1]]))
sets <- list(s=c("Mcm2","Mcm4","Mcm5","Pcna","Tyms","Rrm2","Cdc45","Gins2"),
             g2m=c("Mki67","Top2a","Ccnb1","Ube2c","Cdc20","Nusap1","Cenpf","Birc5"))
measure <- function(path) {
  tab <- read.delim(path,quote="",check.names=FALSE)
  # Drop artificial RNA standards and mapping summaries. 'Aligned' is not a gene.
  tab <- tab[startsWith(tab$EnsemblGeneID,"ENSMUSG"),]
  x <- as.matrix(tab[,-(1:4)])
  ids <- sub("_count$","",colnames(x))
  rownames(x) <- tab$EnsemblGeneID
  colnames(x) <- ids
  stopifnot(!anyDuplicated(rownames(x)),!anyDuplicated(ids),ncol(x)==96L,
            all(is.finite(x)),all(x>=0),all(colSums(x)>0))
  r <- list(candidates=ids,retained=ids,raw=Matrix::Matrix(x,sparse=TRUE),
            features=data.frame(feature_id=rownames(x),name=tab$AssociatedGeneName),
            settings=list(units="reads",correction="no"))
  # A read count is not a UMI. Never let these wells enter an original-UMI gate.
  err <- tryCatch(pl_detection_groups(r,rownames(x)[1],1),error=conditionMessage)
  stopifnot(is.character(err),grepl("original UMI",err,fixed=TRUE))
  result <- data.frame(id=ids,total=colSums(x))
  for (key in names(sets)) {
    rows <- match(sets[[key]],tab$AssociatedGeneName)
    stopifnot(!anyNA(rows))
    truth <- colSums(x[rows,,drop=FALSE])
    view <- pl_screen_values(r,key)
    stopifnot(identical(view$barcode,ids),all(view$total==result$total),
              all(view$count==truth),all(view$percent==100*truth/result$total))
    result[[key]] <- view$percent
  }
  result
}
# Only join the DNA labels after both RNA signals have been measured.
wells <- do.call(rbind,lapply(paths[1:3],measure))
stopifnot(!anyDuplicated(wells$id),setequal(wells$id,labels[[1]]))
wells$phase <- factor(labels[[2]][match(wells$id,labels[[1]])],levels=c("G1","S","G2/M"))
stopifnot(all(table(wells$phase)==96))
cat("PASS All 288 wells match the sample sheet. Both panels agree with raw read sums. UMI gating refused.\n")
mid <- aggregate(cbind(s,g2m)~phase,wells,median)
print(mid)
# Report the original biological expectation even if the data contradict it.
# A test of the app can verify the measurements, not require a gene set to separate phases.
for (key in names(sets)) {
  target <- if (key=="s") "S" else "G2/M"
  groups <- split(wells[[key]],wells$phase)
  m <- vapply(groups,median,numeric(1))
  above <- sum(groups[["G1"]]>m[target])
  cat("OBSERVATION",key,"median higher in",target,"than G1:",
      if (m[target]>m["G1"]) "SUPPORTED" else "UNSUPPORTED",
      "· G1 wells above the target median:",above,"of",length(groups[["G1"]]),"\n")
  # These reference values were computed separately by summing gene rows in the public text files.
  # Preserve the negative result for S. Changing genes or discarding wells would change the question.
  reference <- if (key=="s") c(.329563,.316190,.311951) else c(.253502,.316580,.648371)
  stopifnot(max(abs(m-reference))<1e-6,above==if (key=="s") 57 else 2)
  cat("PASS Independent well fractions, three group medians and overlap count agree for",key,"\n")
}
