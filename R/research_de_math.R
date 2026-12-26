# Count agreement between the fitted effect and unpaired donor observations without
# allocating the full pairwise difference matrix. A tie agrees only with a zero effect.
pl_de_directions <- function(comparison,reference,direction) {
  a <- comparison[is.finite(comparison)]
  b <- sort(reference[is.finite(reference)])
  # Each interval index counts how many reference values fall below this observation.
  less <- findInterval(a,b,left.open=TRUE)
  at_most <- findInterval(a,b)
  same <- if (direction>0) less else if (direction<0) length(b)-at_most else at_most-less
  c(same=sum(same),total=as.double(length(a))*length(b))
}

# Compare stable barcode assignments. Unit numbers can change just because rows were reordered.
pl_de_membership_change <- function(before,after) {
  d <- merge(before,after,by="barcode",all=TRUE,suffixes=c("_before","_after"))
  changed <- rep(FALSE,nrow(d))
  for (field in setdiff(names(before),"barcode")) {
    a <- d[[paste0(field,"_before")]]
    b <- d[[paste0(field,"_after")]]
    changed <- changed | is.na(a) | is.na(b) | a!=b
  }
  d[changed,,drop=FALSE]
}

# Only these columns may enter study calculations or the private inclusion ledger.
pl_de_fields <- c("capture","barcode","sample","donor","condition","cell_type","batch","covariate")

# The original PCA stays fixed. Sheet labels support optional screens, Harmony and donor comparisons.
pl_de_validate <- function(sheet, r) {
  required <- c("capture", "barcode")
  if (!is.data.frame(sheet) || anyDuplicated(names(sheet)) || !all(required %in% names(sheet)))
    stop("Start from this capture’s template. Keep its capture and barcode columns and use unique headings.")
  # Discard extra sheet columns before hashing, joining or caching their contents.
  sheet <- sheet[,intersect(pl_de_fields,names(sheet)),drop=FALSE]
  rownames(sheet) <- NULL
  # Read keys as strings so leading zeros in donor IDs survive.
  sheet[] <- lapply(sheet, function(x) trimws(as.character(x)))
  pl_check_ids(sheet$barcode, "barcode entries")
  if (anyNA(sheet$capture) || any(sheet$capture != r$settings$capture))
    stop("This sheet belongs to another capture. Download the template for this matrix.")
  # Keep the original study roster when a subset loses all cells from one donor.
  roster <- if (is.null(r$source_candidates)) r$candidates else r$source_candidates
  if (!setequal(sheet$barcode, roster))
    stop("Include each candidate barcode exactly once, including cells later excluded by QC.")
  sheet <- sheet[match(roster, sheet$barcode), , drop = FALSE]
  # A partial set of annotations is useful for interpretation but cannot support a condition test.
  for (field in c("sample","donor","condition","cell_type","batch","covariate")) {
    if (is.null(sheet[[field]])) sheet[[field]] <- ""
    x <- sheet[[field]]
    # R writes missing annotations as NA. A missing donor must never count as another person.
    # Apply this only to study annotations so barcode and capture IDs stay literal.
    x[is.na(x) | x == "NA"] <- ""
    if (any(nzchar(x)) && any(!nzchar(x)))
      stop("Missing ", field, ". Fill the column for every row or leave the whole column blank.")
    sheet[[field]] <- x
  }
  if (any(nzchar(sheet$sample))) {
    for (field in c("donor","condition","batch","covariate"))
      if (any(sheet[[field]] != sheet[[field]][match(sheet$sample, sheet$sample)]))
        stop("One sample has conflicting ", field, " entries. Assign a separate sample ID to each technical library.")
  }
  if (any(nzchar(sheet$covariate)) && any(!is.finite(suppressWarnings(as.numeric(sheet$covariate)))))
    stop("Optional covariate must contain one finite number per sample, e.g. age.")
  sheet
}

# A small local teaching dataset with known paired donors. Never alter the user's analysis or RNG.
pl_de_example <- function() {
  meta <- expand.grid(cell = 1:12, condition = c("control","treated"), donor = paste0("D",1:6),
                      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  meta$cell_type <- ifelse(meta$cell <= 8, "T", "B")
  meta$sample <- paste(meta$donor, meta$condition, sep = "-")
  meta$capture <- "synthetic"
  meta$barcode <- paste0("example-",seq_len(nrow(meta)))
  m <- pl_with_seed(42, {
    baseline <- matrix(runif(160, 0.1, 8), 160, nrow(meta))
    baseline[1:8, meta$condition == "treated" & meta$cell_type == "T"] <-
      3 * baseline[1:8, meta$condition == "treated" & meta$cell_type == "T"]
    baseline[160,] <- 0
    matrix(rnbinom(length(baseline), mu = baseline, size = 4), 160,
           dimnames = list(c(paste0("Gene",1:159),"Absent"), meta$barcode))
  })
  r <- list(raw = Matrix::Matrix(m,sparse=TRUE), retained = meta$barcode, candidates = meta$barcode,
            settings = list(capture="synthetic",units="umi",correction="no"), id = "example-42")
  list(run=r, meta=pl_de_validate(meta,r))
}

# Reuse the cluster rank calculation. Detection always uses the imported observations.
pl_de_marker <- function(raw, logged, a, b, exclude=character()) {
  if (pl_sparse_mib(logged) * 3 > pl_memory_limit())
    stop("Ranking the entire expression layer exceeds the current memory limit. Reduce the study size or raise the configured limit.")
  z <- pl_markers(logged, a, b)
  # A selection rule already guarantees separation for its defining gene. Never report that as a discovery.
  if (length(exclude)) z <- z[!z$gene %in% exclude,,drop=FALSE]
  detect <- function(ids) unname(Matrix::rowMeans(raw[z$gene, ids, drop=FALSE] > 0))
  data.frame(gene=z$gene, detected_A=detect(a), detected_B=detect(b), mean_log_A=z$mean_group,
             mean_log_B=z$mean_rest, difference=z$difference, AUC=z$auc)
}

# Draw the observed dots with all counts, but never re-test a gene that defined the selection.
pl_de_test_counts <- function(plan) {
  if (!length(plan$selection_genes)) return(plan$counts)
  plan$counts[!rownames(plan$counts) %in% plan$selection_genes,,drop=FALSE]
}

# This is a within-sample comparison. The two columns for a donor are observations of
# separate cell groups from the *same* sample. They must not represent different treatments.
pl_de_pairs <- function(r, meta, a, b, min_cells) {
  if (is.null(a) || is.null(b)) stop("Save two separate groups as A and B first.")
  pair <- pl_group_comparison(r,a,b)
  original <- pl_de_validate(meta,r)
  if (!all(nzchar(original$sample)) || !all(nzchar(original$donor)))
    stop("Record a sample and donor for every barcode before comparing A and B across people.")
  # Preserve sample identifiers and conditions for the private inclusion table.
  selected <- pl_union_groups(r,a,b,"Saved A and B")
  used <- original[original$barcode %in% selected$ids,,drop=FALSE]
  if (any(used$sample != used$sample[match(used$donor,used$donor)]))
    stop("Use one sample per donor for A versus B. For different treatments choose Compare conditions instead.")
  # The design is donor + group. Construct unique column names without touching the imported sheet.
  work <- original
  work$condition <- ifelse(work$barcode %in% pair$a,"A",ifelse(work$barcode %in% pair$b,"B","Outside"))
  work$sample <- paste0("library",match(work$sample,unique(work$sample)),".",work$condition)
  p <- pl_de_plan(r,work,NULL,"B","A",paired=TRUE,min_cells=min_cells,selection=selected,combine_types=TRUE)
  p$units$sample <- original$sample[match(p$units$sample,work$sample)]
  p$ledger$group <- p$ledger$condition
  p$ledger$condition <- original$condition
  p$ledger$sample <- original$sample
  p$ledger$status[p$ledger$group=="Outside"] <- "Outside selection"
  p$within <- TRUE
  p$selection <- pair$question
  p
}

# One independent observation is a donor in one condition. Pool technical samples only by consent.
pl_de_plan <- function(r, meta, type, ref, alt, paired=FALSE, merge=FALSE, min_cells=1L, known_single=FALSE,
                       selection=NULL, combine_types=FALSE) {
  meta <- pl_de_validate(meta, r)
  # A population restricts observations, never the original study roster. Missing pairs stay visible.
  use_ids <- r$retained
  if (!is.null(selection)) use_ids <- pl_check_group(r,selection)$ids
  if (combine_types && is.null(selection) && is.null(r$settings$population))
    stop("Highlight or save cells first, or provide a cell type for this comparison.")
  needed <- c("sample","donor","condition",if (!combine_types) "cell_type")
  if (!all(nzchar(unlist(meta[needed], use.names=FALSE))))
    stop("Add ",paste(needed,collapse=", ")," for every barcode to compare conditions.")
  if (!all(c(ref,alt) %in% meta$condition) || ref == alt) stop("Select two different conditions.")
  if (!combine_types && !isTRUE(type %in% meta$cell_type)) stop("Choose a cell type in the sample sheet.")
  min_cells <- pl_integer(min_cells, "Minimum cells per donor and condition")
  x <- meta[meta$condition %in% c(ref,alt),,drop=FALSE]
  # Integer keys avoid ambiguities when a donor or condition contains punctuation.
  key <- paste(match(x$donor, unique(x$donor)), match(x$condition, c(ref,alt)))
  # Never pool two libraries, even for description, until the researcher confirms they are repeats.
  first <- match(key, key)
  repeated <- any(x$sample != x$sample[first])
  inconsistent <- any(x$batch != x$batch[first] | x$covariate != x$covariate[first])
  if (!merge || inconsistent) key <- x$sample
  j <- match(key, unique(key))
  units <- x[!duplicated(j), c("sample","donor","condition","batch","covariate"), drop=FALSE]
  rownames(units) <- paste0("unit", seq_len(nrow(units)))
  units$unit <- rownames(units)
  technical <- lengths(lapply(split(x$sample,j),unique))
  units$libraries <- technical
  units$sample[technical>1] <- "(multiple)"
  eligible <- if (combine_types) rep(TRUE,nrow(x)) else x$cell_type == type
  use <- eligible & x$barcode %in% use_ids
  units$before_QC <- tabulate(j[eligible], nrow(units))
  if (!is.null(selection) || !is.null(r$settings$population))
    units$in_selection <- tabulate(j[x$barcode %in% use_ids],nrow(units))
  units$cells <- tabulate(j[use], nrow(units))
  units$status <- ifelse(units$cells==0, "No coverage",
                         ifelse(units$cells<min_cells, "Below cell minimum", "Included"))
  ok <- units$status == "Included"
  # Libraries from one person cannot inflate the number of independent donors.
  donors <- vapply(c(ref,alt), function(group)
    length(unique(units$donor[ok & units$condition==group])), integer(1))
  id <- match(units$donor,unique(units$donor))
  ref_n <- tabulate(id[ok & units$condition==ref], nrow(units))
  alt_n <- tabulate(id[ok & units$condition==alt], nrow(units))
  # Do not join incomplete pairs or any donor whose technical repeats remain unresolved.
  has_repeats <- id %in% c(which(tabulate(id[units$condition==ref]) > 1L),
                           which(tabulate(id[units$condition==alt]) > 1L))
  units$link_pair <- paired & ok & !has_repeats & ref_n[id]==1L & alt_n[id]==1L
  units$measurement <- ifelse(technical>1L, "Merged libraries", "Single library")
  units$pair_status <- ifelse(has_repeats,"Unresolved repeats",
    ifelse(!paired,"Unpaired",ifelse(units$link_pair,"Complete pair","Incomplete pair")))
  # Keep missing populations in the coverage ledger, never as zero-expression columns.
  take <- use & ok[j]
  idx <- match(j[take], which(ok))
  ids <- x$barcode[take]
  u <- units[ok,,drop=FALSE]
  if (nrow(u) * as.double(nrow(r$raw)) * 160 / 1024^2 > pl_memory_limit())
    stop("The sample-level fit exceeds the current memory limit. Reduce the study size or raise the limit explicitly.")
  map <- Matrix::sparseMatrix(i=seq_along(ids), j=idx, x=rep(1,length(ids)),
                              dims=c(length(ids), nrow(u)), dimnames=list(ids,u$unit))
  sums <- r$raw[,ids,drop=FALSE] %*% map
  units$total <- NA_real_
  units$total[ok] <- Matrix::colSums(sums)
  # Retain cell-level provenance for every exclusion and each count that was added.
  ledger <- meta
  ledger$unit <- units$unit[j[match(meta$barcode, x$barcode)]]
  ledger$status <- ifelse(is.na(ledger$unit), "Other condition",
    ifelse(!ledger$barcode %in% r$retained,"QC exclusion",
      ifelse(if (combine_types) rep(FALSE,nrow(ledger)) else ledger$cell_type != type,
             "Other cell type",units$status[match(ledger$unit,units$unit)])))
  if (!is.null(selection))
    ledger$status[ledger$barcode %in% r$retained & !ledger$barcode %in% use_ids & !is.na(ledger$unit)] <- "Outside selection"
  # An intentional population selection and a QC rejection have different interpretations.
  if (!is.null(r$source_candidates))
    ledger$status[!ledger$barcode %in% r$candidates & !is.na(ledger$unit)] <- "Outside subset"
  result <- list(units=units, donors=donors, ledger=ledger, counts=sums, ref=ref, alt=alt,
                 type=if (combine_types) "selected" else type, combined=combine_types,
                 selection=selection$label, selection_genes=union(r$settings$population$genes,selection$genes),
                 paired=paired, merge=merge, minimum=min_cells, omitted=character(), run=r$id)
  block <- function(message) {result$problem <- message; result}
  if (known_single || identical(r$format, "pdc101"))
    return(block("PDC101 contains technical partitions from one volunteer. They cannot supply independent donors."))
  if (!identical(r$settings$units, "umi") || !identical(r$settings$correction, "no"))
    return(block("Confirm original UMI counts and no prior correction in Open my data before testing."))
  if (repeated && !merge)
    return(block("Several samples share a donor and condition. Confirm they are technical repeats before combining them."))
  if (inconsistent)
    return(block("Technical repeats disagree on batch or covariate. This simple model cannot account for them."))
  if (any(Matrix::colSums(sums) <= 0)) return(block("A sample has no measured RNA. Review its original counts."))
  if (paired && any(table(u$donor) != 2L))
    return(block("An incomplete pair remains. Review coverage and require both conditions for each paired donor."))
  if (!paired && anyDuplicated(u$donor))
    return(block("A donor occurs in both conditions. Use a paired design for repeated measurements."))
  if (any(donors < 2L))
    return(block("At least two independent donors are needed per condition. More cells from one donor cannot replace them."))
  # Bound memory for the dense fixed-effect model even when the gene panel is small.
  columns <- 3 + (if (paired) length(unique(u$donor)) else 0) + length(unique(u$batch))
  if (nrow(u) * columns * 40 / 1024^2 > pl_memory_limit())
    return(block("The donor and batch design exceeds the memory budget. Check for accidental per-cell batch labels."))
  # Place the comparison indicator last so the fitted coefficient always means alt minus ref.
  d <- data.frame(treated = as.integer(u$condition == alt), donor=factor(u$donor),
                  batch=factor(u$batch), row.names=u$unit)
  terms <- if (paired) "donor" else character()
  if (any(nzchar(u$covariate))) d$covariate <- as.numeric(u$covariate)
  for (v in intersect(c("batch","covariate"), names(d))) {
    if (length(unique(d[[v]])) == 1L || (paired && all(d[[v]] == d[[v]][match(u$donor,u$donor)]))) {
      if (any(nzchar(u[[v]]))) result$omitted <- c(result$omitted,v)
    } else terms <- c(terms, v)
  }
  design <- stats::model.matrix(stats::reformulate(c(terms,"treated")),d)
  if (qr(design)$rank < ncol(design))
    return(block("Condition, donor, batch or covariate are confounded. Their effects cannot be separated."))
  if (nrow(design) <= ncol(design)) return(block("No residual degrees of freedom. Add independent donors."))
  result$design <- design
  result
}

# Report unavailable dependencies at the point of use, including a failed namespace load.
pl_de_packages <- function(available=function(pkg) {
  requireNamespace(pkg,quietly=TRUE) && (pkg!="edgeR" || utils::packageVersion(pkg)>="4.0.0")
},engine="edgeR") {
  if (!isTRUE(engine %in% c("edgeR","DESeq2"))) stop("Select edgeR or DESeq2 to compare conditions.")
  libraries <- if (engine=="DESeq2") "DESeq2" else c("edgeR","limma","statmod")
  missing <- libraries[!vapply(libraries,available,logical(1))]
  if (length(missing)) paste0("Missing or incompatible packages — ",paste(missing,collapse=", "),
    ". Open Setup, select Analysis methods and click Install selected. Restart R before retrying. ",
    if (engine=="DESeq2") "DESeq2 is required for the Wald test." else "The edgeR test requires edgeR 4 or 5, limma and statmod.")
}

# The two engines share sample sums and the validated design. Only their own methods set
# library scaling, the eligible gene family and the uncertainty attached to the coefficient.
pl_de_wald <- function(totals,design) {
  # DESeq2 uses signed integer counts. Refuse overflowing or fractional counts before coercion.
  if (any(!is.finite(totals)) || any(totals<0 | totals>.Machine$integer.max | totals!=floor(totals)))
    stop("DESeq2 needs original nonnegative integer totals up to 2,147,483,647 per gene and sample.")
  storage.mode(totals) <- "integer"
  keep <- rowSums(totals)>0
  if (sum(keep)<2L) stop("Too few genes have counts to estimate variation between samples.")
  # The geometric mean used for ratios is positive only for genes observed in every sample.
  shared <- sum(rowSums(totals>0)==ncol(totals))
  if (!shared) stop("DESeq2 median ratios require a positive count for at least one gene in every sample. Check coverage and the chosen cell type. No alternative was run.")
  totals <- totals[keep,,drop=FALSE]
  # Preserve the intercept and comparison column. Unique nuisance names avoid collisions
  # when two donor or batch IDs differ only in punctuation. The exported design retains the IDs.
  colnames(design) <- c("Intercept",if (ncol(design)>2L) paste0("term",seq_len(ncol(design)-2L)),"treated")
  dds <- DESeq2::DESeqDataSetFromMatrix(totals,data.frame(row.names=rownames(design)),design)
  # The Wald statistic uses the unshrunk coefficient and its standard error. Do not replace counts.
  dds <- DESeq2::DESeq(dds,test="Wald",sfType="ratio",betaPrior=FALSE,
                       fitType="parametric",minReplicatesForReplace=Inf,quiet=TRUE)
  # Keep default Cook's filtering. Disable adaptive filtering to declare a single explicit family.
  res <- DESeq2::results(dds,name="treated",independentFiltering=FALSE,pAdjustMethod="BH")
  tested <- is.finite(res$pvalue)
  if (!any(tested)) stop("DESeq2 returned no usable p-values. Check the design, sample totals and influential donors.")
  # Keep genes where the package withheld evidence, with missing p and FDR, never zero.
  tab <- data.frame(gene=rownames(res),baseMean=res$baseMean,logFC=res$log2FoldChange,
                    lfcSE=res$lfcSE,Wald=res$stat,PValue=res$pvalue,FDR=res$padj)
  factors <- DESeq2::sizeFactors(dds)
  list(table=tab[order(tab$PValue),],factors=data.frame(unit=colnames(totals),size_factor=unname(factors)),
       excluded=names(keep)[!keep],engine="DESeq2",version=as.character(getNamespaceVersion("DESeq2")),
       normalization="Median of ratios",positive_genes=shared,
       dispersion=attr(DESeq2::dispersionFunction(dds),"fitType"),
       filter="All-zero genes excluded. Independent filtering off. Default Cook's check. No count replacement.")
}

# Also exported verbatim with sample sums and design. No implicit fallback if a method fails.
pl_de_fit <- function(counts, design, engine="edgeR") {
  issue <- pl_de_packages(engine=engine)
  if (!is.null(issue)) stop(issue)
  stopifnot(identical(colnames(counts), rownames(design)), qr(design)$rank==ncol(design),
            nrow(design)>ncol(design), tail(colnames(design),1)=="treated")
  if (engine=="DESeq2") return(pl_de_wald(as.matrix(counts),design))
  y <- edgeR::DGEList(as.matrix(counts))
  pass <- edgeR::filterByExpr(y, design=design)
  if (sum(pass)<2L) stop("Too few genes passed the expression filter. Inspect the raw sample totals.")
  y <- y[pass, ,keep.lib.sizes=FALSE]
  if (any(y$samples$lib.size == 0)) stop("No counts remain for a sample after filtering.")
  y <- if ("normLibSizes" %in% getNamespaceExports("edgeR")) edgeR::normLibSizes(y, method="TMM") else edgeR::calcNormFactors(y, method="TMM")
  fit <- edgeR::glmQLFit(y, design=design, robust=TRUE)
  test <- edgeR::glmQLFTest(fit, coef=ncol(design))
  tab <- data.frame(gene=rownames(test$table),test$table, FDR=stats::p.adjust(test$table$PValue, "BH"),
                    df=test$df.total, row.names=NULL)
  if (any(!is.finite(tab$PValue))) stop("A gene could not be tested. Check sample totals and design.")
  list(table=tab[order(tab$PValue),], factors=data.frame(unit=rownames(y$samples),
       filtered_total=y$samples$lib.size, TMM=y$samples$norm.factors),
       excluded=rownames(counts)[!pass], engine="edgeR",version=as.character(getNamespaceVersion("edgeR")),
       normalization="TMM",filter="filterByExpr with the full design",dispersion="Robust quasi-likelihood")
}
