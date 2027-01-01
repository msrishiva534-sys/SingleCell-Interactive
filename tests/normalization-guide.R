# Rscript --vanilla tests/normalization-guide.R
# An independent numerical example. Every column is an observed cell, rows are genes.
suppressPackageStartupMessages(library(shiny))
for (file in sort(list.files("R", "[.]R$", full.names=TRUE))) source(file)
set.seed(247)
n <- 148L
signal <- seq(-1, 1, length.out=n)
d <- matrix(rpois(24*n, lambda=rep(seq(2, 8, length.out=n),each=24)),24)
d[1,] <- round(40+35*signal)
d[2:5,] <- d[2:5,]+matrix(rep(round(20-20*signal),each=4),4)
d[24,] <- 0
d[24,1] <- 7
dimnames(d) <- list(paste0("secretg",1:24),sprintf("%05d",seq_len(n)))
run <- list(branch=methods::as(Matrix::Matrix(d,sparse=TRUE),"dgCMatrix"),retained=colnames(d),
            settings=list(capture="example",units="umi", correction="no",input_mode="filtered"))
err <- function(expr,s) {
  msg <- tryCatch({force(expr); ""},error=function(e)conditionMessage(e))
  stopifnot(grepl(s,msg,fixed=TRUE))
}
file <- tempfile(fileext=".tsv")
write_panel <- function(v) write.table(v,file,sep="\t",row.names=FALSE,quote=FALSE)
ref <- data.frame(capture="example",barcode=colnames(d), measured=signal)
write_panel(ref[rev(seq_len(n)),])
opt <- list(goal="assay",path=file,omit="secretg1",adjust=FALSE,sct=FALSE)
p <- pl_landscape_prepare(run, guide=opt)
out <- pl_landscape_compute(p)
stopifnot(is.null(rownames(p$x)),is.null(colnames(p$x)),is.null(rownames(p$guide$q)),
          !any(grepl("secretg",capture.output(str(out)))),!any(grepl(file,capture.output(str(p)),fixed=TRUE)))
a <- out$guide
stopifnot(a$omitted==1L,a$rank==1L,out$genes==22L,out$n==n,identical(out$total,sum(as.numeric(d))) || out$total==sum(d))
x <- t(d[2:23,])
q <- x/colSums(d)
m <- median(colSums(d))
truth <- function(z) 100*mean(apply(z,2,function(y) summary(lm(y~signal))$adj.r.squared))
stopifnot(abs(a$all$association$Log10k-truth(log1p(10000*q)))<1e-9,
          abs(a$all$association$Median-truth(log1p(m*q)))<1e-9,
          abs(a$all$association$FT-truth(sqrt(10000*q)+sqrt(1+10000*q)-1))<1e-9,
          abs(out$risk['Median']-sum(out$orders$both$contribution$Median))<1e-8,
          a$all$association[[a$all$pick]]>=a$all$association$Log10k-1e-9,
          a$all$loss[[a$all$pick]]<=out$risk['Log10k']+1e-9,
          a$upper$genes+a$lower$genes==out$genes)
for (name in names(out$risk)) stopifnot(abs(out$risk[[name]]-
  (a$upper$loss[[name]]*a$upper$genes+a$lower$loss[[name]]*a$lower$genes)/out$genes)<1e-9)
opt$adjust <- TRUE
p <- pl_landscape_prepare(run,guide=opt,cap=109L)
use <- pl_landscape_sample(run$branch,109L,20261226L)$use
z <- pl_landscape_compute(p)
check <- 100*mean(apply(log1p(1e4*q[use,]),2,function(y) {
  dep <- log(colSums(d)[use])
  1-(deviance(lm(y~dep+signal[use]))/(length(y)-3))/(deviance(lm(y~dep))/(length(y)-2))
}))
stopifnot(abs(z$guide$all$association$Log10k-check)<1e-8,z$n==109L,z$guide$adjust)
opt$adjust <- FALSE
write_panel(rbind(ref,ref[1,]))
err(pl_landscape_prepare(run,guide=opt),"unique")
write_panel(ref[-1,]);err(pl_landscape_prepare(run,guide=opt),"missing")
write_panel(transform(ref,measured=1));err(pl_landscape_prepare(run,guide=opt),"variation")
write_panel(transform(ref,measured=ifelse(seq_len(n)==1,NA_real_,measured)));err(pl_landscape_prepare(run,guide=opt),"finite")
write_panel(ref)
err(pl_landscape_prepare(run,guide=modifyList(opt,list(omit="absent"))),"Unknown")
err(pl_landscape_prepare(run,guide=opt,demo=TRUE),"confirmed")
r <- pl_landscape_compute(pl_landscape_prepare(run,guide=list(goal="loss")))
stopifnot(is.null(r$guide$all$association),r$guide$all$pick==names(which.min(r$risk)),
          identical(r$guide$all$genes,r$genes),is.null(pl_landscape(run)$guide))
stopifnot(identical(colnames(run$branch),run$retained),all(as.matrix(run$branch)==d))
# Do not present a statistical winner if the desired measurement is absolute RNA.
caution <- pl_landscape_compute(pl_landscape_prepare(run,guide=list(goal="amount")))
stopifnot(is.null(caution$guide$all$pick))
write_panel(transform(ref,capture="different"))
err(pl_landscape_prepare(run,guide=opt),"capture")
write_panel(data.frame(ref,second=2*signal))
stopifnot(pl_landscape_prepare(run,guide=opt)$guide$rank==1L)
write_panel(data.frame(ref,second=1))
err(pl_landscape_prepare(run,guide=opt),"variation")
# Check equivalent predictors and exact ties.
ex <- matrix(rep(c(1,1),each=12),ncol=2,dimnames=list(NULL,c("Log10k","FT")))
tie <- pl_terrain_guide_summary(list(goal="assay"),ex,ex,rep(1:2,each=6),1:12)
stopifnot(tie$all$pick=="Log10k",tie$all$ties==2L)
unlink(file)
cat("PASS scTerrain scores, log-depth adjustment, matching, sampling, exclusion, technical-only and invalid inputs\n")
