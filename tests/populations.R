# Exercise marker selection and subsets independently of the browser, with no downloads.
suppressPackageStartupMessages(library(shiny))
for (f in list.files("R", "[.]R$", full.names=TRUE)) source(f)
check <- function(label, expr) {
  tryCatch({force(expr); cat("PASS",label,"\n")}, error=function(e) {
    failures <<- failures + 1L
    cat("FAIL",label,"-",conditionMessage(e),"\n")
  })
}
failures <- 0L
reject <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
# Real public PBMCs. Build the same quality decisions used in the graph acceptance test.
x <- read_counts_mex("data/examples/pbmc1k_v3/filtered_feature_bc_matrix",gene_expression_only=FALSE)
x$labels <- blank_labels(x$barcodes)
x$features$is_mt <- startsWith(x$features$name,"MT-")
capture <- pl_identity(x)$capture
r <- run_pipeline(x,list(top_k=20L,target_fixed=10000,input_mode="filtered",
  nmads=c(total=5,genes=5,topk=5,mt=3),mt_pct_min=8,called_md5=NA_character_,units="umi",
  correction="no",mt_prefix="MT-",capture=capture))
gene <- function(symbol) x$features$feature_id[match(symbol,x$features$name)]
## NKG7 and GNLY can overlap without every cell showing both. The 55 single counts
# challenge a stricter cutoff and catch accidental reassignment to the zero group.
gate <- gene("NKG7")
other <- gene("GNLY")
# The answers below were also counted directly from Matrix Market triples and feature IDs.
check("Detection groups use original NKG7 UMIs, even when estimates have changed", {
  a <- pl_detection_groups(r,gate,1)
  z <- as.vector(r$raw[gate,r$retained])
  stopifnot(length(a$a)==244L,length(a$b)==820L,identical(a$a,r$retained[z>=1]),
            identical(a$b,r$retained[z==0]),sum(r$raw[other,a$a]>0)==107,sum(r$raw[other,a$b]>0)==21)
  corrected <- r
  corrected$branch[gate,] <- 0
  corrected$settings$artifact <- list(layer="corrected")
  stopifnot(identical(pl_detection_groups(corrected,gate,1)$a,a$a))
  t <- pl_detection_groups(r,gate,2)
  stopifnot(length(t$a)==189L,identical(t$b,a$b),t$omitted==55L,!identical(t$key,a$key))
})
check("A different gene and a sparse all-zero row work without names or a PCA fit", {
  m <- r; m$features$name[] <- "duplicate"
  g <- gene("LYZ")
  l <- pl_detection_groups(m,g,1)
  stopifnot(length(l$a)==446L, all(m$raw[g,l$a] > 0), all(m$raw[g,l$b] == 0))
  zero <- rownames(m$raw)[which(Matrix::rowSums(m$branch)==0)[1]]
  reject(pl_detection_groups(m,zero,1))
  reject(pl_detection_groups(m,"duplicate",1))
  for (bad in list(0,-1,0.5,Inf,NA_real_,NULL,100)) reject(pl_detection_groups(m,gate,bad))
  m$settings$units <- "other"
  reject(pl_detection_groups(m,gate,1))
})
check("The selecting gene cannot rank itself and remaining raw fractions agree", {
  a <- pl_detection_groups(r,gate,1)
  tab <- pl_de_marker(r$raw,pl_expression(r)$log,a$a,a$b,exclude=a$exclude)
  cd <- tab[tab$gene==other,]
  stopifnot(!gate %in% tab$gene,nrow(cd)==1L,abs(cd$detected_A-107/244)<1e-12,
            abs(cd$detected_B-21/820)<1e-12,!any(c("PValue","FDR","p") %in% names(tab)))
  # Recompute both means from a single row and the original library sizes.
  avg <- function(ids) mean(log1p(as.numeric(r$raw[other,ids])*10000/Matrix::colSums(r$raw[,ids,drop=FALSE])))
  stopifnot(abs(cd$difference-(avg(a$a)-avg(a$b))) < 1e-12)
})
check("Bar selection includes every member, handles commas and respects the last boundary", {
  ids <- c("one,cell", paste0("c",seq_len(61)))
  v <- setNames(c(rep(0,60),1,2),ids)
  bins <- pl_cell_bins(v,c(0,1,2))
  stopifnot(identical(pl_bin_ids(bins,.5),ids[1:60]),identical(pl_bin_ids(bins,1),ids[61:62]),
            identical(pl_bin_ids(bins,2),ids[61:62]),!length(pl_bin_ids(bins,NA_real_)),
            identical(pl_range_ids(bins,0,1),ids[1:61]))
})
check("Two saved selections cannot overlap, change capture or revive QC failures", {
  a <- pl_cell_group(r,rev(r$retained[1:80]),"First","map")
  b <- pl_cell_group(r,r$retained[81:130],"Second","cluster")
  stopifnot(identical(a$ids,r$retained[1:80]),length(pl_group_comparison(r,a)$b)==984,
            identical(pl_group_comparison(r,a,b)$b,b$ids))
  reject(pl_group_comparison(r,a,a))
  reject(pl_cell_group(r,rep(r$retained[1],2),"Repeated","map"))
  reject(pl_cell_group(r,setdiff(r$candidates,r$retained)[1],"Excluded","map"))
  new <- r; new$settings$capture <- "different"
  reject(pl_group_comparison(new,a,b))
  reject(pl_subset_run(new,a))
})
check("Subset keeps original columns, feature totals, source indices and exact membership", {
  # Take an out-of-order list as a lasso might return it.
  ids <- r$retained[seq(1,170,2)]
  a <- pl_cell_group(r,rev(ids),"Subset","map")
  z <- pl_subset_run(r,a)
  stopifnot(identical(z$retained,ids),identical(z$candidates,ids),identical(z$raw,r$raw),
            identical(z$branch,r$branch[,ids,drop=FALSE]),identical(z$totals,r$totals[ids]),
            identical(z$metrics$barcode,ids),identical(z$review$barcode,ids),
            !identical(z$id,r$id),length(r$retained)==1064,is.null(r$settings$population))
  # A fresh fit must use precisely those cells. The original run still has all its cells.
  s <- pl_snapshot(z,pl_identity(x),list(n=100L,npc=5L,scale=TRUE,seed=42L),pl_versions())
  fit <- pl_compute(pl_payload(s))
  stopifnot(identical(rownames(fit$fit$scores),ids))
  reject(pl_subset_run(z,pl_cell_group(z,ids[1:10],"Another","map")))
  reject(pl_subset_run(r,pl_cell_group(r,r$retained,"All","map")))
  reject(pl_subset_run(r,pl_cell_group(r,r$retained[1],"One","map")))
})
check("Subset donors with no coverage stay out of sample sums and in the coverage report", {
  sheet <- data.frame(capture=capture,barcode=r$candidates,sample="S1",donor="D1",condition="C",cell_type="T")
  for (i in 1:4) {
    rows <- match(r$retained[(i-1)*20+1:20],sheet$barcode)
    sheet$donor[rows] <- paste0("D",i)
    sheet$sample[rows] <- paste0("S",i)
    sheet$condition[rows] <- if (i<=2) "C" else "T"
  }
  sub <- pl_subset_run(r,pl_cell_group(r,r$retained[1:60],"Subset","map"))
  plan <- pl_de_plan(sub,sheet,"T","C","T")
  stopifnot(ncol(plan$counts)==3,plan$units$status[plan$units$donor=="D4"]=="No coverage",
            !is.null(plan$problem),sum(plan$ledger$status=="Included")==60L,
            all(plan$ledger$status[plan$ledger$barcode %in% r$retained[61:80]]=="Outside subset"))
})
check("Brush picks actual coordinates including tied dots and rejects stale or nonfinite inputs", {
  pts <- pl_region_points(c("a","b","c","d"),c(0,20,20,30),c(-5,3,3,NA),"test")
  box <- list(xmin=20,xmax=30,ymin=3,ymax=5)
  stopifnot(identical(pl_region_ids(pts,box),c("b","c")),
            !length(pl_region_ids(pts,list(xmin=NA_real_,xmax=30,ymin=3,ymax=5))),
            !identical(pl_region_key(pts,"first"),pl_region_key(pts,"next")),
            !identical(pl_region_key(pts,"first"),pl_region_key(transform(pts,x=x+1),"first")))
})
check("A pooled count bar includes the full tail and never counts predicted cells", {
  ids <- c("A","B","C","D")
  counts <- c(0,1,3,10000)
  bins <- pl_count_frequencies(counts,c(500,500,500,20000),max_x=3L)
  pts <- pl_count_locations(ids,counts,bins)
  mid <- as.numeric(graphics::barplot(bins$observed,plot=FALSE))
  stopifnot(identical(pts$x,mid[c(1,2,4,4)]),
    identical(pl_region_ids(pts,list(xmin=mid[4]-.1,xmax=mid[4]+.1)),c("C","D")))
})
check("Every PCA reconstruction fraction matches the individual triangle, including zero spread", {
  a <- pl_compute(pl_payload(pl_snapshot(r,pl_identity(x),list(n=100L,npc=5L,scale=TRUE,seed=42L),pl_versions())))
  f <- a$fit
  # Compare a sparse block calculation with direct one-cell projections for every cell.
  total <- pl_pca_totals(a$expr,f)
  pcs <- 3L
  fraction <- pl_pca_percent(f,total,pcs)
  stopifnot(identical(names(total),rownames(f$scores)),all(is.finite(fraction)),all(fraction>=0 & fraction<=100))
  for (bc in names(total)) {
    z <- pl_triangle(a$expr,f,bc,pcs)
    stopifnot(abs(total[bc]-z$total)<1e-8,abs(fraction[bc]-100*z$kept/z$total)<1e-8)
  }
  total[1] <- 0
  stopifnot(is.na(pl_pca_percent(f,total,pcs)[1]))
})
# These donors and treatment effects are simulated. Only the numerical checks have known answers.
check("Highlighted cells add up separately for every donor and condition in both engines", {
  ex <- pl_de_example()
  m <- ex$meta
  # Six paired donors. Select the first six cells of each sample, without using gene values.
  ids <- m$barcode[(seq_len(nrow(m))-1L) %% 12L < 6L]
  chosen <- pl_cell_group(ex$run,rev(ids),"Half of each sample","map")
  p <- pl_de_plan(ex$run,m,"T","control","treated",paired=TRUE,selection=chosen)
  stopifnot(is.null(p$problem),ncol(p$counts)==12L,all(p$units$cells==6L),all(p$donors==6L),
    sum(p$ledger$status=="Outside selection")==72L,all(p$ledger$barcode[p$ledger$status=="Included"] %in% ids))
  for(i in seq_len(nrow(p$units))) {
    these <- intersect(ids,m$barcode[m$sample==p$units$sample[i]])
    expected <- Matrix::rowSums(ex$run$raw[,these,drop=FALSE])
    stopifnot(all(as.numeric(p$counts[,i])==expected))
  }
  for(engine in c("edgeR","DESeq2")) {
    result <- pl_de_fit(p$counts,p$design,engine)
    stopifnot(identical(result$engine,engine),nrow(result$table)>0,all(is.finite(result$table$logFC)))
  }
})
check("A saved group can span donors without a cell type label, but only by explicit choice", {
  ex <- pl_de_example()
  m <- ex$meta
  m$cell_type <- ""
  selected <- pl_cell_group(ex$run,m$barcode[seq(1,nrow(m),by=2)],"Selected cells","map")
  reject(pl_de_plan(ex$run,m,NULL,"control","treated",paired=TRUE,selection=selected))
  reject(pl_de_plan(ex$run,m,NULL,"control","treated",paired=TRUE,combine_types=TRUE))
  p <- pl_de_plan(ex$run,m,NULL,"control","treated",paired=TRUE,selection=selected,combine_types=TRUE)
  stopifnot(is.null(p$problem),all(p$units$cells==6L),isTRUE(p$combined))
  m$barcode[1] <- "another-cell"
  reject(pl_de_plan(ex$run,m,NULL,"control","treated",paired=TRUE,selection=selected,combine_types=TRUE))
})
check("Unbalanced drawing cannot create donors or substitute a zero for missing coverage", {
  ex <- pl_de_example()
  m <- ex$meta
  ids <- m$barcode[m$donor=="D1" | (m$condition=="control" & m$donor=="D2")]
  selected <- pl_cell_group(ex$run,ids,"Small group","map")
  p <- pl_de_plan(ex$run,m,"T","control","treated",paired=TRUE,selection=selected)
  stopifnot(grepl("incomplete pair",p$problem),ncol(p$counts)==3L,sum(p$units$status=="No coverage")==9L)
  selected <- pl_cell_group(ex$run,m$barcode[m$donor=="D1"],"One donor","map")
  q <- pl_de_plan(ex$run,m,"T","control","treated",paired=TRUE,selection=selected)
  stopifnot(grepl("independent donors",q$problem),ncol(q$counts)==2L,all(q$donors==1L))
})
# A and B are drawn from the same library within each donor. Keep the donor as the replicate.
check("A versus B pairs the same donor, preserves the true study and never tests its own gate", {
  ex <- pl_de_example()
  m <- ex$meta
  ctrl <- m$condition=="control"
  a <- pl_cell_group(ex$run,m$barcode[ctrl & seq_len(nrow(m))%%2==0],"Group A","map","Gene1")
  b <- pl_cell_group(ex$run,m$barcode[ctrl & seq_len(nrow(m))%%2==1],"Group B","map")
  p <- pl_de_pairs(ex$run,m,a,b,2)
  stopifnot(is.null(p$problem),p$alt=="A",p$ref=="B",isTRUE(p$paired),all(p$donors==6L),
    all(p$units$cells==6L),nrow(p$design)==12L,identical(p$ledger$condition,m$condition),
    all(p$ledger$sample==m$sample),sum(p$ledger$status=="Included")==72L,
    identical(p$selection_genes,"Gene1"),all(p$design[,"treated"]==as.integer(p$units$condition=="A")))
  for (i in seq_len(nrow(p$units))) {
    u <- p$units[i,]
    use <- m$donor==u$donor & m$barcode %in% (if (u$condition=="A") a$ids else b$ids)
    stopifnot(all(p$counts[,i]==Matrix::rowSums(ex$run$raw[,use,drop=FALSE])))
  }
  reject(pl_de_pairs(ex$run,m,a,a,1))
  bad <- pl_cell_group(ex$run,m$barcode[!ctrl],"Treated","map")
  reject(pl_de_pairs(ex$run,m,a,bad,1))
  incomplete <- b
  incomplete$ids <- setdiff(b$ids,m$barcode[m$donor==m$donor[1]])
  stopifnot(grepl("incomplete pair",pl_de_pairs(ex$run,m,a,incomplete,1)$problem))
})
check("Within one donor, two cell groups stay exploratory even with many cells", {
  ex <- pl_de_example()
  m <- ex$meta
  use <- m$barcode[m$sample==m$sample[1]]
  a <- pl_cell_group(ex$run,use[1:6],"A","map")
  b <- pl_cell_group(ex$run,use[7:12],"B","map")
  p <- pl_de_pairs(ex$run,m,a,b,2)
  stopifnot(grepl("independent donors",p$problem))
  # AUC is the normalized Wilcoxon statistic, including half of each tie.
  logx <- log1p(ex$run$raw)
  res <- pl_de_marker(ex$run$raw,logx,a$ids,b$ids)
  g <- "Gene4"
  delta <- outer(as.numeric(logx[g,a$ids]),as.numeric(logx[g,b$ids]),"-")
  stopifnot(all.equal(unname(res$AUC[res$gene==g]),mean((delta>0)+.5*(delta==0))))
})
if(failures) stop(failures," population checks failed.")
