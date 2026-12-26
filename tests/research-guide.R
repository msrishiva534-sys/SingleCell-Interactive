# From the project root, run Rscript --vanilla tests/research-guide.R using the pinned library.
suppressPackageStartupMessages(library(shiny))
for (f in list.files("R", "[.]R$", full.names = TRUE)) source(f)
fail <- character()
check <- function(name, task) {
  tryCatch({force(task); cat("PASS", name, "\n")}, error=function(e) {
    fail <<- c(fail, name)
    cat("FAIL", name, conditionMessage(e), "\n")
  })
}
# Real data, with independent dense arithmetic strictly limited to this 80-cell test fixture.
x <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")$counts
m <- as.matrix(x)
check("Retained totals, detection, variance, top shares and grouping", {
  z <- pl_guide_stats(x)
  stopifnot(identical(z$cells$barcode, colnames(m)), median(z$cells$total) == 180,
    max(abs(z$genes$variance - apply(m, 1, var))) < 1e-9,
    max(abs(z$genes$detected - rowSums(m > 0))) == 0, z$zeros == mean(m == 0))
  for (k in c(1,5,10,20)) {
    expected <- apply(m, 2, function(v) sum(head(sort(v, decreasing=TRUE), k))/sum(v))
    stopifnot(max(abs(z$cells[[paste0("top", k)]] - expected)) < 1e-12)
  }
  meta <- data.frame(barcode=rev(colnames(m)), sample=rep(c("S1","S2"),each=40))
  tab <- pl_guide_groups(z$cells, meta, "sample")
  stopifnot(tab$median[tab$group=="S2"] == median(colSums(m[,1:40])))
})
check("Label-specific distributions use the current metric and its own denominator", {
  z <- pl_guide_stats(x)
  # Synthetic labels on the real panel test joining and arithmetic, not donor biology.
  meta <- data.frame(barcode=rev(colnames(m)), batch=rep(c("one","two"),each=40))
  a <- pl_guide_groups(z$cells, meta, "batch", "genes")
  b <- pl_guide_groups(z$cells, meta, "batch", "top5")
  gene_rows <- pl_guide_groups(z$cells, meta, "batch", "mean", rev(m["LYZ",]))
  stopifnot(all(a$used == 40), a$p10[2] == quantile(colSums(m[,1:40] > 0), .1),
    b$median[2] == median(z$cells$top5[1:40]*100),
    gene_rows$detected[2] == sum(m["LYZ",1:40] > 0), isTRUE(all.equal(gene_rows$variance[2],var(m["LYZ",1:40]))))
  tiny <- data.frame(barcode=c("x","y","z"),total=c(10,0,0),top1=c(.5,NA,NA))
  labels <- data.frame(barcode=tiny$barcode,sample=c("A","A",""))
  shares <- pl_guide_groups(tiny,labels,"sample","top1")
  stopifnot(shares$used[shares$group=="A"] == 1L, shares$cells[shares$group=="A"] == 2L,
    shares$median[shares$group=="A"]==50, is.na(shares$mean[shares$group=="(unlabelled)"]))
})
check("Sparse synthetic matrix, ties, all zeros and a single cell", {
  s <- Matrix::Matrix(matrix(c(3,3,0,0,0,0),3,dimnames=list(letters[1:3],c("p","q"))), sparse=TRUE)
  z <- pl_guide_stats(s)
  stopifnot(z$cells$top1[1] == 0.5, z$cells$leader[1] == "a", z$cells$top20[1] == 1,
            is.na(z$cells$top1[2]), all(is.na(pl_guide_stats(s[,1,drop=FALSE])$genes$variance)))
})
check("A. Fixed proportions, exact mass, wider sampling at low depth", {
  a <- pl_guide_sampling(20, .02, 2, 100)
  b <- pl_guide_sampling(2000, .02, 2, 100)
  stopifnot(a$observed == 1, a$target == b$target,
    abs(a$bin[1] - .98^20) < 1e-12, abs(a$nb[1] - (100/100.4)^100) < 1e-12,
    sum(a$bin) > .99999, sum(a$nb) > .99999,
    a$sd/20 > b$sd/2000, b$score > a$score,
    pl_guide_span(a)==pl_guide_span(b),pl_guide_span(b)==10,pl_guide_span(b,TRUE)==100,
    abs(b$score - 40/sqrt(56)) < 1e-12)
})
check("B. Composition changes the denominator, unaffected ratios stay fixed", {
  a <- pl_guide_bias(30); b <- pl_guide_bias(300)
  stopifnot(a$raw[1] == b$raw[1], a$raw[1]/a$raw[2] == b$raw[1]/b$raw[2],
    a$log[1] > b$log[1], abs(sum(b$share)-1) < 1e-12)
})
check("C. Recover the cell divisors independently from the pool sums", {
  for (v in c(1,4,20)) {
    fit <- pl_guide_pools(v)
    stopifnot(all(fit$factor > 0), abs(mean(fit$factor)-1)<1e-12,
      max(abs(fit$pool %*% fit$solution - fit$median)) < 1e-10,
      max(abs(fit$median - apply(fit$ratio,1,median))) < 1e-12)
  }
})
check("D. Two distinct absolute changes produce identical shares", {
  z <- pl_guide_same(4)
  stopifnot(any(z[,2] != z[,3]), all(z[,2]/sum(z[,2]) == z[,3]/sum(z[,3])))
})
check("D. Distinguish no change from the ambiguity after total-count normalization", {
  unchanged <- as.character(pl_guide_same_lesson(1))
  shifted <- as.character(pl_guide_same_lesson(2))
  stopifnot(grepl("Nothing changes",unchanged), !grepl("C falls",unchanged),
    grepl("same normalized values",shifted), grepl("10 / 60",shifted), grepl("20 / 120",shifted))
})
# Exercise the actual Shiny observers and rendered outputs without an independent analysis fit.
guide_server <- function(input, output, session) {
  seen <- reactiveVal(NULL)
  ctx <- list(run = reactive(list(branch=x, retained=colnames(x), totals=Matrix::colSums(x))),
    loaded=reactive(list(demo=FALSE)), gene=reactive("LYZ"), barcode=reactive(colnames(x)[24]),
    study_meta=reactive(data.frame(barcode=colnames(x),sample=rep(c("S1","S2"),each=40))),
    pick=function(gene=NULL,barcode=NULL) seen(list(gene=gene,barcode=barcode)))
  pl_research_guide_server(input, output, session, ctx)
}
check("The data panel keeps the same measured observations while demonstrations change", {
  testServer(guide_server, {
    session$setInputs(gd_view="total", gd_group="sample", gd_n=100, gd_p=2, gd_fold=2,
      gd_theta=100, gd_dominant=90, gd_pool=4, gd_amplify="2", rp_change="target_fixed")
    stopifnot(grepl("180",output$gd_head$html), grepl("LYZ",output$gd_observation$html),
      nzchar(output$gd_plot$src), nzchar(output$gd_prop$src), nzchar(output$gd_score$src),
      grepl("10 ÷[[:space:]]+120",output$gd_bias$html), grepl("I [+] II",output$gd_pools$html),
      grepl("final proportions match",output$gd_same$html),
      grepl("LYZ",output$gd_leaders$html))
    keep <- output$gd_observation$html
    session$setInputs(gd_n=5000,gd_p=.1,gd_fold=0,gd_theta=1,gd_dominant=0,gd_cells_rows_selected=24L)
    stopifnot(identical(output$gd_observation$html,keep), grepl("10 ÷[[:space:]]+30",output$gd_bias$html),
      identical(seen()$barcode,colnames(x)[24]), grepl("rounds to", output$gd_math$html))
    session$setInputs(gd_view="mean",gd_group="batch")
    stopifnot(nzchar(output$gd_plot$src), grepl("unavailable",output$gd_group_note$html))
  })
})
check("Show the selected statistic and substitute the actual PBMC values", {
  testServer(guide_server, {
    session$setInputs(gd_view="total", gd_group="sample", gd_subset="S1")
    stopifnot(grepl("cell total",output$gd_story$html), grepl("71.8",output$gd_worked$html),
              grepl("40 of 40",output$gd_subset_note$html), nzchar(output$gd_subset_plot$src))
    session$setInputs(gd_view="genes",gd_subset="S2")
    stopifnot(grepl("detected genes",output$gd_story$html),grepl("S2",output$gd_subset_note$html),
      nzchar(output$gd_subset_plot$src))
    session$setInputs(gd_view="top5")
    stopifnot(grepl("top 5",output$gd_story$html), grepl("102 / 231",output$gd_worked$html))
    session$setInputs(gd_view="mean")
    stopifnot(grepl("LYZ",output$gd_story$html), grepl("1,181 / 80",output$gd_worked$html),
              grepl(" / 79",output$gd_worked$html), grepl("LYZ",output$gd_group_note$html))
  })
})
if (length(fail)) stop(length(fail), " guide checks failed")
