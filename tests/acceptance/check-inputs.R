# Run with Rscript --vanilla tests-to-add/check-inputs.R from the extracted handoff.
# Base R only. Validates the supplied examples, not a future app implementation.
arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
here <- dirname(normalizePath(sub("^--file=", "", arg[1]), mustWork=TRUE))
read_fixture <- function(n) read.delim(file.path(here, "fixtures", paste0(n,".tsv")),
  stringsAsFactors=FALSE, check.names=FALSE)
close_enough <- function(x, y, tolerance=1e-8) {
  stopifnot(length(x)==length(y), all(is.finite(x)), all(is.finite(y)), max(abs(x-y))<tolerance)
}

a <- read_fixture("counts")
x <- as.matrix(a[,-1])
rownames(x) <- a$feature_id
total <- colSums(x)
y <- x["signal",]
mu <- total * sum(y)/sum(total)
stopifnot(all(total==100), all(mu==4), identical(x[,"B"], x[,"D"]))
close_enough((y-mu)/sqrt(mu), c(2,0,-2,0))
close_enough((y-mu)/sqrt(mu+mu^2/4), c(sqrt(2),0,-sqrt(2),0))
d <- read_fixture("scores")
delta <- as.matrix(dist(d[,-1]))
diag(delta) <- Inf
ij <- order(delta[1,],seq_len(nrow(d)))[1:2]
stopifnot(identical(d$barcode[ij],c("B","C")),delta[1,3]==delta[1,4])
close_enough(delta[1,ij], c(0,5))
cat("PASS B01–B02 and C02 fixture arithmetic and ties\n")

left <- read_fixture("labels-A")
right <- read_fixture("labels-B")
k <- c("capture","barcode")
stopifnot(!anyDuplicated(left[k]), !anyDuplicated(right[k]))
m <- merge(left,right,by=k,all=TRUE)
both <- m$label.x!="Unknown" & m$label.y!="Unknown"
stopifnot(nrow(m)==5, sum(both)==3, sum(both & m$label.x==m$label.y)==2,
          sum(m$label.x!="Unknown")==4, sum(m$label.y!="Unknown")==4,
          identical(m$barcode[both & m$label.x!=m$label.y],"B"))
cat("PASS D01 composite key and covered-cell denominators\n")

s <- read_fixture("signal")
p <- read_fixture("corrections")
on <- c("on_1","on_2")
off <- c("off_1","off_2")
close_enough(1-rowSums(p[off])/sum(s[s$feature_id=="marker",off]),c(.80,1))
close_enough(rowSums(p[on])/sum(s[s$feature_id=="marker",on]),c(.98,.10))
z <- read_fixture("doublets")
rates <- function(pred) c(mean(pred), sum(z$truth*pred)/sum(pred), sum(z$truth*pred)/sum(z$truth))
close_enough(rates(z$method_A),c(.2,1,1))
close_enough(rates(z$method_B),c(.2,0,0))
cat("PASS E01 and E03 signal trade-off and conflicting doublet calls\n")

for (src in c("classroom","pbmc")) {
  get_ref <- function(type) read.csv(file.path(here,"from-runner",paste0(src,"-",type,".csv")),
    stringsAsFactors=FALSE, check.names=FALSE)
  pc <- get_ref("scores")
  edges <- get_ref("neighbors")
  uv <- get_ref("umap")
  v <- get_ref("variance")
  ids <- pc$barcode
  n <- length(ids)
  k <- if (src=="pbmc") 15L else 3L
  stopifnot(!anyDuplicated(ids),n==if(src=="pbmc")80L else 7L,
            identical(uv$barcode,ids),all(is.finite(as.matrix(uv[,-1]))),
            all(edges$barcode!=edges$neighbor),nrow(edges)==k*n,
            !anyDuplicated(edges[c("barcode","neighbor")]),all(table(edges$barcode)==k))
  scores <- as.matrix(pc[,-1])
  close_enough(apply(scores,2,var),v$variance,1e-6)
  D <- as.matrix(dist(scores))
  diag(D) <- Inf
  ix <- cbind(match(edges$barcode,ids),match(edges$neighbor,ids))
  close_enough(D[ix],edges$distance)
  close_enough(as.numeric(sapply(seq_len(n),function(i) sort(D[i,])[1:k])),
               edges$distance[order(match(edges$barcode,ids),edges$rank)])
  weights <- matrix(0,n,n)
  weights[ix] <- edges$directed
  close_enough(t(weights)[ix],edges$reverse)
  close_enough((weights+t(weights)-weights*t(weights))[ix],edges$union)
  if(src=="classroom") {
    amy <- edges[edges$barcode=="Amy",]
    stopifnot(identical(amy$neighbor,c("Tess","Sam","Lee")))
    close_enough(sum(amy$directed),2,1e-4)
  } else {
    stopifnot(edges$neighbor[edges$barcode=="ATGCCAGAACGACT" & edges$rank==1]=="GCAGCTCTGTTTCT")
  }
  cat("PASS",src,n,"cells,",nrow(edges),"directed neighbors, distances and fuzzy unions\n")
}
cat("Fixture integrity only. Run the same comparisons against new project outputs separately.\n")
