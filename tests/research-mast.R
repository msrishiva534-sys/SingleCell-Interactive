# Compare an independently built two-part model against the app, then challenge silent failures.
suppressPackageStartupMessages(library(shiny))
for (f in list.files("R", "[.]R$",full.names=TRUE)) source(f)
d <- pl_de_example()
x <- d$run$raw
a <- d$meta$barcode[d$meta$condition=="treated"]
b <- setdiff(colnames(x),a)
ids <- c(a,b)
e <- as.matrix(x[1:24,ids])
# Force some exact zeros in this dense example. Keep equal numbers of cells in each arm.
e[(row(e)*7L+col(e)) %% 5L==0] <- 0
e[1,1:23] <- 0
e <- rbind(e,none=0,one=as.numeric(seq_along(ids)==1),always=1,rare=as.numeric(seq_along(ids)<=6))
x <- Matrix::Matrix(e,sparse=TRUE)
normal <- log1p(sweep(as.matrix(x),2,colSums(e),"/")*10000)
design <- data.frame(wellKey=ids,inA=as.integer(ids %in% a),
  detected=as.numeric(scale(colSums(e>0))),row.names=ids)

manual <- MAST::FromMatrix(normal[1:24,]/log(2),cData=design,
                           fData=data.frame(primerid=rownames(normal)[1:24]))
direct <- MAST::zlm(~inA + detected,manual,parallel=FALSE)
joint <- MAST::lrTest(direct,"inA",parallel=FALSE)
logged <- Matrix::Matrix(normal,sparse=TRUE)
result <- pl_de_mast(x,logged,a,b,adjust=TRUE)
i <- match(rownames(joint),result$gene)
same <- function(u,v) isTRUE(all.equal(as.numeric(u),as.numeric(v),tolerance=1e-8))
stopifnot(!anyNA(i),same(result$detection_log_odds[i],direct@coefD[,"inA"]),
          same(result$positive_log2[i],direct@coefC[,"inA"]),
          same(result$cell_p[i],joint[,"hurdle","Pr(>Chisq)"]),
          same(result$cell_BH[i],p.adjust(joint[,"hurdle","Pr(>Chisq)"],"BH")))
cat("PASS Direct MAST fit agrees on both parts, the joint test and adjustment\n")
# The injected effect points in opposite directions for each part of the same gene.
stopifnot(result$positive_log2[i[1]]>0,result$detection_log_odds[i[1]]<0,
          !any(c("none","one","always","rare") %in% result$gene))
cat("PASS A lower detection rate can coexist with higher expression among detections\n")
unadjusted <- pl_de_mast(x[,rev(ids)],logged[,rev(ids)],a,b,exclude="Gene1",adjust=FALSE)
stopifnot(!"Gene1" %in% unadjusted$gene,nrow(unadjusted)==23L,
          !same(unadjusted$positive_log2,result$positive_log2[match(unadjusted$gene,result$gene)]))
cat("PASS Gene used in selection is excluded and adjustment can be switched off\n")
reject <- function(x,fragment) {
  msg <- tryCatch({force(x);""},error=function(e) conditionMessage(e))
  if (!grepl(fragment,msg,ignore.case=TRUE)) stop("Expected ",fragment,", got ",msg)
}
reject(pl_de_mast(x,logged,a[1:2],b),"cells")
reject(pl_de_mast(x,logged,a,c(a[1],b)),"distinct")
invalid <- logged
invalid[1,1] <- NA
reject(pl_de_mast(x,invalid,a,b),"finite")
reject(pl_de_mast(x,logged[1:2,],a,b),"same")
reject(pl_de_mast(x,logged,a,b,exclude=rownames(x)),"eligible")
old <- options(pencil.phase.max_mib=0.001)
reject(pl_de_mast(x,logged,a,b),"memory")
options(old)
cat("PASS Tiny, overlapping, missing, mismatched and over-budget inputs stop with guidance\n")
