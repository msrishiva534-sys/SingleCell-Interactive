# Rscript --vanilla tests/research-de.R from the app root. All labels here are synthetic.
suppressPackageStartupMessages(library(shiny))
for (f in list.files("R", "[.]R$", full.names = TRUE)) source(f)
errors <- character()
check <- function(name, expr) tryCatch({ force(expr); cat("PASS", name, "\n") }, error = function(e) {
  errors <<- c(errors, name)
  cat("FAIL", name, conditionMessage(e), "\n")
})
reject <- function(expr) inherits(try(force(expr), silent = TRUE), "try-error")

# Show what a zero in an observed group means before running a sample-level test.
check("Marker fractions count zero observations in both denominators", {
  raw <- Matrix::Matrix(rbind(target = c(0,0,3,5,0,1,0,0), other = rep(9,8), absent = rep(0,8)),
                         sparse = TRUE, dimnames = list(c("target","other","absent"), letters[1:8]))
  tab <- pl_de_marker(raw, log1p(raw), letters[1:4], letters[5:8])
  row <- tab[tab$gene == "target", ]
  stopifnot(nrow(row) == 1L, row$detected_A == 2/4, row$detected_B == 1/4,
            !("absent" %in% tab$gene), abs(row$difference - (log(4)+log(6)-log(2))/4)<1e-12)
})
check("Paired study keys and raw gene sums match independent per-sample additions", {
  ex <- pl_de_example()
  r <- ex$run
  m <- pl_de_validate(ex$meta[nrow(ex$meta):1, ], r)
  plan <- function(data=m, run=r, ...) pl_de_plan(run, data, "T", "control", "treated", paired=TRUE, ...)
  p <- plan()
  stopifnot(is.null(p$problem), ncol(p$counts) == 12L, ncol(p$design) == 7L)
  manual <- vapply(p$units$sample, function(s) {
    ids <- m$barcode[m$sample == s & m$cell_type == "T"]
    rowSums(as.matrix(r$raw[,ids,drop=FALSE]))
  }, numeric(nrow(r$raw)))
  stopifnot(all(manual == as.matrix(p$counts)))
})
if (length(errors)) stop("Missing marker or pseudobulk support. Design and fit checks not run.")
check("Duplicated, missing, wrong-capture and contradictory labels are refused", {
  wrong <- m; wrong$capture[1] <- "another"
  bad <- m; bad$donor[1] <- "other"
  stopifnot(reject(pl_de_validate(rbind(m, m[1, ]), r)), reject(pl_de_validate(m[-1, ], r)),
            reject(pl_de_validate(wrong, r)), reject(pl_de_validate(bad, r)))
})
check("Missing study annotations never create donors or groups, and capture keys remain literal", {
  # In the annotation columns a whitespace-padded missing token must also count as missing.
  for (field in c("donor","sample","condition","cell_type","batch","covariate")) {
    z <- m
    if (field %in% c("batch","covariate")) z[[field]] <- "1"
    z[[field]][z$donor=="D2"] <- " NA "
    stopifnot(reject(pl_de_validate(z,r)))
  }
  # A barcode is matched to a matrix ID, never interpreted as missing study information.
  q <- r
  z <- m
  q$candidates[1] <- z$barcode[1] <- "NA"
  z$batch <- "NA"
  stopifnot(identical(pl_de_validate(z,q)$barcode,q$candidates), all(pl_de_validate(z,q)$batch==""))
})
check("Zero coverage is visible, not a sample with zero expression", {
  missing <- m; missing$cell_type[m$sample == m$sample[1]] <- "B"
  z <- plan(missing)
  stopifnot(grepl("pair", z$problem), any(z$units$cells == 0), ncol(z$counts) == 11L)
})
check("One donor, repeated donors without pairing and PDC101 are descriptive only", {
  one <- m; one$donor <- "one"
  stopifnot(!is.null(plan(one, merge=TRUE)$problem),
            grepl("paired",pl_de_plan(r,m,"T","control","treated")$problem),
            grepl("PDC101",plan(known_single=TRUE)$problem))
})
check("Technical samples are merged only with explicit confirmation", {
  aliases <- m; aliases$sample[1] <- "technical"
  stopifnot(!is.null(plan(aliases)$problem),nrow(plan(aliases)$units)==13L,
            is.null(plan(aliases, merge=TRUE)$problem),
            all(plan(aliases, merge=TRUE)$counts == p$counts))
})
check("Confounded batch and incomplete pairing block fitting", {
  bad <- m; bad$batch <- bad$condition
  stopifnot(grepl("confound",plan(bad)$problem))
  solo <- m; solo$donor <- solo$sample
  stopifnot(grepl("pair",plan(solo)$problem), is.null(pl_de_plan(r,solo,"T","control","treated")$problem))
})
check("QC exclusions use imported counts and changing the transformation alone has no effect", {
  child <- r; child$branch <- r$raw * 0; child$target <- 1
  stopifnot(identical(plan(run=child)$counts,p$counts))
  remove <- m$barcode[m$cell_type=="T"][1]
  child$retained <- setdiff(r$retained, remove)
  stopifnot(sum(plan(run=child)$counts) == sum(p$counts) - sum(r$raw[,remove]))
})
check("Only allowed sheet columns reach metadata, comparison keys and the export ledger", {
  extra <- m
  extra$clinical_note <- "private-canary"
  extra$patient_identifier <- "private-id"
  z <- pl_de_validate(extra,r)
  stopifnot(!any(c("clinical_note","patient_identifier") %in% names(z)),
            identical(plan(extra)$ledger,p$ledger),identical(plan(extra)$counts,p$counts))
})
check("Separate libraries never count as separate donors or connect within one condition", {
  mixed <- m
  mixed$sample[1] <- "repeat"
  mixed$cell_type[mixed$donor=="D1" & mixed$condition=="treated"] <- "B"
  z <- plan(mixed)
  stopifnot(nrow(z$units)==13L, identical(unname(z$donors),c(6L,5L)),
            !any(z$units$link_pair[z$units$donor=="D1"]),sum(z$units$link_pair)==10L)
  stopifnot(all(p$units$link_pair))
})
check("The condition test names missing libraries and provides a recovery path", {
  msg <- pl_de_packages(available=function(pkg) pkg=="edgeR")
  stopifnot(grepl("limma",msg),grepl("statmod",msg),grepl("Setup",msg),
            grepl("Analysis",msg),is.null(pl_de_packages(available=function(pkg) TRUE)))
})
if (!requireNamespace("edgeR", quietly=TRUE)) stop("SKIP edgeR unavailable. Fit checks incomplete.")
check("Independent raw pseudobulk edgeR fit reproduces the tested genes, effect, p and BH family", {
  colnames(manual) <- colnames(p$counts)
  design <- model.matrix(~factor(donor) + I(condition == "treated"), p$units)
  y <- edgeR::DGEList(manual)
  pass <- edgeR::filterByExpr(y, design=design)
  y <- y[pass,,keep.lib.sizes=FALSE]
  y <- if ("normLibSizes" %in% getNamespaceExports("edgeR")) edgeR::normLibSizes(y) else edgeR::calcNormFactors(y)
  model <- edgeR::glmQLFit(y, design=design, robust=TRUE)
  tab <- edgeR::glmQLFTest(model, coef=ncol(design))$table
  result <- pl_de_fit(p$counts,p$design)
  z <- result$table[match(rownames(tab), result$table$gene), ]
  stopifnot(nrow(z) == nrow(result$table), identical(z$gene,rownames(tab)), !("Absent" %in% z$gene),
            max(abs(z$logFC-tab$logFC)) < 1e-7, max(abs(z$PValue-tab$PValue)) < 1e-7,
            max(abs(z$FDR-p.adjust(tab$PValue, "BH"))) < 1e-7)
})
check("Reversing the contrast negates the effect, preserving two-sided p-values", {
  q <- pl_de_plan(r,m,"T","treated","control",paired=TRUE)
  s <- pl_de_fit(q$counts, q$design)$table
  x <- result$table[match(s$gene,result$table$gene),]
  stopifnot(max(abs(s$logFC + x$logFC)) < 1e-6, max(abs(s$PValue - x$PValue)) < 1e-6)
})
check("Unpaired donor directions match exhaustive comparison, including tied observations", {
  reference <- c(0,0,1,2,5)
  comparison <- c(0,1,6)
  for (direction in c(-1,0,1)) {
    expected <- sum(sign(outer(comparison,reference,"-"))==direction)
    tally <- pl_de_directions(comparison,reference,direction)
    stopifnot(tally[["same"]]==expected, tally[["total"]]==15)
  }
})
check("Study assignment changes follow donor IDs even when conditions stay fixed", {
  before <- data.frame(barcode=letters[1:3],sample=c("S1","S1","S2"),donor=c("D1","D1","D2"),condition="control")
  after <- before[c(3,1),]
  after$donor[2] <- "D3"
  delta <- pl_de_membership_change(before,after)
  stopifnot(setequal(delta$barcode,c("a","b")),delta$donor_after[delta$barcode=="a"]=="D3")
})
if (length(errors)) stop(paste(errors, collapse=", "))
