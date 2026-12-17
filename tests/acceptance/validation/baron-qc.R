# Run in SingleCell Interactive with Rscript --vanilla tests/acceptance/validation/baron-qc.R /path/to/GSE84133_RAW.tar
# Human files only, unchanged counts. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133
# Motivation for local thresholds https://bioconductor.org/books/release/OSCA.basic/quality-control.html
# Compare the reference sets for the same rule. The assigned clusters cannot establish viability.
for (f in c("import","qc")) source(file.path("R",paste0(f,".R"))) # Production observation and QC helpers.
options(width=136)                                              # Keep denominators and changes on the same line.
args <- commandArgs(TRUE)                                        # Require the already available public tar.
stopifnot(length(args)==1L, file.exists(args[1]))
archive <- normalizePath(args[1])                                # Verify the file before extracting any member.
sha <- digest::digest(file=archive, algo="sha256")
stopifnot(sha=="aed2d208d47a36658aa0e63629afe5d4144ef465a8e3d9a0f377422b1f1073dc")
# Reuse only the existing sparse reader, excluding its separate, simulated artifact tests.
reader <- Filter(function(x) is.call(x) && identical(x[[1L]],quote(`<-`)) && identical(x[[2L]],quote(read_baron)),
                 as.list(parse(file="tests/acceptance/baron.R")))
stopifnot(length(reader)==1L)
eval(reader[[1L]])                                              # Define read_baron from the local test.
files <- grep("_human[1-4]_umifm_counts.csv.gz$",utils::untar(archive,list=TRUE),value=TRUE)
stopifnot(length(files)==4L)
utils::untar(archive,files=files,exdir=tempdir())               # Ignore the mouse files to avoid species mixing.
cat("GSE84133",sha,R.version.string,"Matrix",as.character(packageVersion("Matrix")),"\n")
# Read one donor at a time to avoid holding four gene-by-cell matrices in memory.
observe <- function(file) {
  x <- read_baron(file.path(tempdir(),file))                     # Read validated whole counts and library keys.
  genes <- rownames(x$counts)
  stopifnot(!any(startsWith(toupper(genes),"MT-")))             # Missing MT mapping must not become zero percent.
  m <- qc_metrics(x$counts,rep(NA,length(genes)),top_k=20L)       # Compute identical measurements for all comparisons.
  stopifnot(all(is.na(m$mt_pct)),all(m$scorable),identical(m$barcode,colnames(x$counts)))
  donor <- sub(".*_(human[1-4])_.*","\\1",file)
  m$barcode <- paste(donor,m$barcode,sep="/")                   # Protect recurring library names and barcodes.
  m$donor <- donor
  m$sst <- as.numeric(x$counts["SST", ])                         # Inspect somatostatin after flagging, never as an input.
  m$lib <- paste(donor,x$lib,sep="/")                          # Distinguish libraries nested within donors.
  m$label <- x$label                                             # Use only for describing results later.
  cat(file,"cells",nrow(m),"libraries",length(unique(m$lib)),"UMIs",sum(m$total),"\n")
  m
}
m <- do.call(rbind,lapply(files,observe))                       # Combine small measurement tables, never gene rows.
stopifnot(!anyDuplicated(m$barcode),!anyNA(m$label))
# Keep the default two-sided five unscaled MAD limits for log1p total, log1p genes, and top-20 share.
score <- function(keys) {
  flags <- logical(nrow(m))
  for (ix in split(seq_len(nrow(m)),keys)) {                     # Recompute the reference median and MAD per stratum.
    cells <- m[ix,]
    f <- qc_flags(cells,qc_limits(cells))                        # Ask production code which barcodes are unusual.
    direct <- function(y) {                                      # Independently evaluate the exact mathematical rule.
      gap <- abs(y-median(y))
      median(gap)>0 & gap>5*median(gap)
    }
    expected <- direct(log1p(cells$total)) | direct(log1p(cells$genes)) | direct(100*cells$topk_sum/cells$total)
    stopifnot(identical(f$barcode,cells$barcode),all(expected==f$flagged),!any(f$flag_mt))
    flags[ix] <- f$flagged                                       # Restore the original cell order for paired counts.
  }
  flags
}
by_lib <- score(m$lib)                                           # Compare with that library only.
by_donor <- score(m$donor)                                       # Combine libraries within donor.
pooled <- score(rep("all",nrow(m)))                             # Counterfactual reference across all four donors.
# Show the denominator and both directions of disagreement to avoid cancellation in aggregate differences.
report <- function(groups) do.call(rbind,lapply(split(seq_len(nrow(m)),groups),function(i)
  c(n=length(i),UMI=median(m$total[i]),top20_pct=round(median(m$topk_pct[i]),2),
    library=sum(by_lib[i]),donor=sum(by_donor[i]),pooled=sum(pooled[i]),
    local_only=sum(by_lib[i]&!pooled[i]),pooled_only=sum(pooled[i]&!by_lib[i]))))
cat("Medians of totals and top-20 share. Remaining columns count flags and paired differences. MT unavailable.\n")
print(report(m$lib))
print(report(m$donor))
print(report(m$label))
print(report(rep("all",nrow(m))))
# Pin observed denominators and discordant changes to these files and this precise rule.
stopifnot(nrow(m)==8569L,length(unique(m$lib))==12L,sum(by_lib)==39L,sum(by_donor)==14L,
          sum(pooled)==11L,sum(by_lib & !pooled)==33L,sum(pooled & !by_lib)==5L)
# Descriptive follow-up selected after reviewing the aggregate table. Trace each delta call to real counts.
delta <- which(by_lib & !pooled & m$label=="delta")
stopifnot(sum(m$label=="delta")==601L,length(delta)==9L)
top_upper <- function(limits) limits$upper[limits$metric=="topk"]
global <- top_upper(qc_limits(m))                                # Same pooled cutoff for all nine cells.
cases <- lapply(delta,function(i) {
  lim <- qc_limits(m[m$lib==m$lib[i],])                          # This library's own cutoffs, including this cell.
  f <- qc_flags(m[i,],lim)                                      # Reveal every reason for its local flag.
  data.frame(library=m$lib[i],total=m$total[i],SST=m$sst[i],top20=m$topk_sum[i],
             share=round(m$topk_pct[i],2),local_upper=round(top_upper(lim),2),pooled_upper=round(global,2),
             total_flag=f$flag_total,genes_flag=f$flag_genes,top20_flag=f$flag_topk)
})
cat("Exploratory delta examples flagged by library only vs pooled. Percent shares and local flags.\n")
print(do.call(rbind,cases),row.names=FALSE)
cat("PASS human public QC sensitivity. Reference sets changed while all measurements stayed fixed.\n")
