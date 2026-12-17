# Run from the project root. The example and this test work without Seurat.
suppressPackageStartupMessages(library(shiny))
for (file in list.files("R",pattern="[.]R$",full.names=TRUE)) source(file)
fixture <- normalizePath("data/classroom/mex")
pbmc_barcode <- "ATGCCAGAACGACT"
stopifnot(grepl("explore-pbmc", as.character(exploreUI("explore")), fixed=TRUE))
testServer(exploreServer, args=list(classroom_mex_dir=fixture), {
  # TestServer does not echo browser input updates. Supply those values explicitly.
  session$setInputs(filtered="filtered",mt_prefix="MT-",top_k=20,nm_total=5,nm_genes=5,nm_topk=5,
    nm_mt=3,mt_pct=8,target_rule="fixed",target_fixed=10000,raw_ok=TRUE,units="umi",
    correction="unknown",nfeat=2000,npc=30,standard=TRUE,pill="PCA",nm_filter="all",members="All")
  session$setInputs(pbmc=1,bc=pbmc_barcode,gene="IL7R")
  x <- loaded()
  stopifnot(output$loaded,x$pbmc,!x$demo,is.null(phase$active()),
            grepl("PBMC EXAMPLE",output$context$html,fixed=TRUE),
            !grepl("Low-count droplets",output$import_report$html,fixed=TRUE),
            identical(dim(x$counts),c(230L,80L)),sum(x$counts)==19633,
            x$counts["IL7R",pbmc_barcode]==5,sum(x$counts[,pbmc_barcode])==70,
            identical(run()$retained,colnames(x$counts)),all(is.na(run()$metrics$mt_pct)))
  if (requireNamespace("SeuratObject",quietly=TRUE) && packageVersion("SeuratObject") >= "5.0.0") {
    utils::data("pbmc_small",package="SeuratObject",envir=environment())
    counts <- SeuratObject::LayerData(pbmc_small,assay="RNA",layer="counts")
    stopifnot(identical(dimnames(x$counts),dimnames(counts)),Matrix::nnzero(x$counts-counts)==0L)
  }
  session$setInputs(fit=1)
  a <- phase$active()
  f <- a$fit
  stopifnot(ncol(f$scores)==30,abs(a$expr$log["IL7R",pbmc_barcode]-log1p(5*10000/70))<1e-12)
  tr <- pl_triangle(a$expr,f,pbmc_barcode,2)
  # Directly sum each cell's squared reconstruction error, independent of the variance shortcut.
  z <- scale(t(as.matrix(a$expr$log[f$genes,,drop=FALSE])))
  axes <- f$loadings[f$genes,1:2,drop=FALSE]
  residual <- z - (z %*% axes) %*% t(axes)
  lost <- sum(residual^2)/(nrow(z)-1)
  stopifnot(abs(sum(residual[pbmc_barcode,]^2)-tr$residual)<1e-8,
            abs(lost-(f$total_variance-sum(f$variance[1:2])))<1e-8,
            round(sqrt(tr$residual),2)==17.07,round(100*lost/f$total_variance,2)==73.79,
            grepl("73.79%",output$p1_triangle$html,fixed=TRUE))
  session$setInputs(lock=1)
  stopifnot(!is.null(phase$locked()))
  session$setInputs(demo=1,mt_prefix="MT",top_k=5,target_fixed=60,correction="no",gene="G01",bc="Joe")
  stopifnot(loaded()$demo,!loaded()$pbmc,is.null(phase$active()),is.null(phase$locked()),is.null(ref()))
  session$setInputs(pbmc=2,mt_prefix="MT-",top_k=20,target_fixed=10000,correction="unknown",gene="IL7R",bc=pbmc_barcode)
  stopifnot(loaded()$pbmc,is.null(phase$active()),identical(loaded()$counts,x$counts))
  session$setInputs(files=data.frame(name="test.tsv.gz",datapath=src()$tsv,size=file.size(src()$tsv),
                                    type="application/gzip"),raw_ok=FALSE,units="unknown",filtered="unknown")
  stopifnot(!loaded()$pbmc,!loaded()$demo,!output$loaded,is.null(phase$active()))
})
cat("PASS bundled PBMC example, count trace, residuals, switching and upload reset\n")
