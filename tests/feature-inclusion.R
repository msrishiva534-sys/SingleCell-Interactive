# Run from the application root with Rscript --vanilla tests/feature-inclusion.R.
# Keep the real panel and deliberately constructed ties separate.
suppressPackageStartupMessages(library(shiny))
for (f in list.files("R", "[.]R$", full.names = TRUE)) source(f)
failures <- 0L
check <- function(label, expr) tryCatch({
  force(expr)
  cat("PASS", label, "\n")
}, error = function(e) {
  failures <<- failures + 1L
  cat("FAIL", label, "·", conditionMessage(e), "\n")
})
panel <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")
panel$labels <- blank_labels(panel$barcodes)
id <- pl_identity(panel)
r <- run_pipeline(panel, list(top_k=20L, target_fixed=10000, input_mode="filtered",
  called_md5=NA_character_, units="umi", correction="no", mt_prefix="MT-", capture=id$capture))
model <- list(n=5L,npc=3L,scale=TRUE,seed=42L)
make_fit <- function(requested=NULL, previous=NULL, data=r) {
  m <- model
  m$include_genes <- requested
  s <- pl_snapshot(data, id, m, pl_versions())
  c(s, pl_compute(pl_payload(s, previous)))
}
base <- make_fit()
a <- make_fit(c("GP9","LYZ"), base)
gp <- match("GP9", a$features$gene)
ly <- match("LYZ", a$features$gene)
check("Top five plus GP9 and already ranked LYZ give six distinct genes", {
  cat("Observed PCA genes ·", paste(a$fit$genes, collapse=", "), "\n")
  stopifnot(length(base$fit$genes)==5L, base$features$rank[gp]==83L, "LYZ" %in% base$fit$genes,
    length(a$fit$genes)==6L, setequal(a$fit$genes, c(base$fit$genes,"GP9")),
    sum(a$features$marker_added)==1L, a$features$marker_added[gp],
    !a$features$marker_added[ly], a$features$marker_requested[ly])
})
check("Marker changes invalidate only the feature cache and leave measured values and ranks intact", {
  stopifnot(!identical(a$feature,base$feature), identical(a$expression,base$expression),
    identical(a$expr,base$expr), identical(a$run$raw,base$run$raw),
    identical(a$features$deviance,base$features$deviance),
    identical(a$features$deviance_selected,base$features$selected),
    identical(pl_layer_mask(a)$cutoff,pl_layer_mask(base)$cutoff),
    identical(make_fit(c("LYZ","GP9","GP9"))$key,a$key),
    identical(make_fit(character(),a)$key,base$key),
    identical(make_fit(NULL,a)$fit$genes,base$fit$genes))
})
check("Recalculate each cell score directly from the six original gene rows", {
  x <- as.matrix(r$branch)
  expected <- rownames(x)[rownames(x) %in% c(base$fit$genes,"GP9")]
  cells <- t(log1p(sweep(x[expected,,drop=FALSE],2,colSums(x),"/")*10000))
  stopifnot(identical(rownames(a$fit$loadings),expected),
            max(abs(scale(cells) %*% a$fit$loadings-a$fit$scores))<1e-9)
})
check("Tied genes stay selected and a silent marker cannot get a PCA weight", {
  # Synthetic pair of equal deviances plus one lower-ranked gene and one completely silent gene.
  x <- Matrix::Matrix(rbind(X=c(10,0,0,10),Y=c(0,10,10,0),Z=c(2,2,3,3),Silent=0),sparse=TRUE)
  colnames(x) <- letters[1:4]
  e <- pl_expression(list(branch=x,target=10000))
  f <- pl_features(e,1L,include_genes=c("Silent","Z","X"))
  stopifnot(identical(f$gene[f$deviance_selected],c("X","Y")),f$marker_requested[4],
            f$zero_variance[4],!f$selected[4],identical(f$gene[f$marker_added],"Z"))
})
check("Unknown IDs fail explicitly while distinct IDs sharing a symbol stay separate", {
  stopifnot(inherits(try(make_fit("NOT_IN_PANEL"),silent=TRUE),"try-error"))
  meta <- r$features
  meta$name[c(gp,ly)] <- "Shared"
  picks <- pl_marker_choices(meta)
  stopifnot(sum(startsWith(names(picks),"Shared ("))==2L,
            identical(unname(picks[picks=="GP9"]), "GP9"))
})
check("Saved marker IDs and reasons round-trip through private exports and reject invalid recipes", {
  out <- tempfile()
  dir.create(out)
  on.exit(unlink(out,recursive=TRUE),add=TRUE)
  pl_export(out,r,a,NULL,a,list(),"Ready",TRUE,"GP9",r$retained[1],list())
  path <- file.path(out,"recipe.json")
  f <- read.csv(file.path(out,"features.csv"))
  saved <- pl_read_recipe(path,r,base)
  stopifnot(identical(saved$model$include_genes,a$settings$include_genes),
    "GP9" %in% f$gene[f$marker_added & f$used_in_pca])
  bad <- jsonlite::read_json(path,simplifyVector=TRUE)
  bad$model$include_genes <- "UNKNOWN"
  jsonlite::write_json(bad,path,auto_unbox=TRUE,na="null",null="null")
  stopifnot(inherits(try(pl_read_recipe(path,r,base),silent=TRUE),"try-error"))
})
b <- make_fit(c("GP9","MS4A1"))
g <- pl_graph(b$fit$scores,3L,5L,"euclidean",fit_key=b$key)
p <- pl_leiden(g)
study <- pl_study_base(b,g,p,"GP9")
check("A trial that changes the gene budget keeps both requested markers", {
  v <- pl_study_alternative(study,"step","features",4L)
  stopifnot(all(c("GP9","MS4A1") %in% v$fit$genes))
  z <- pl_study_alternative(study,"workflow","pearson")
  stopifnot(all(c("GP9","MS4A1") %in% z$fit$genes))
})
check("Withholding one marker takes precedence without discarding the other", {
  m <- pl_study_alternative(study,"step","withhold_pca")
  n <- pl_study_alternative(study,"step","withhold_counts")
  stopifnot(!"GP9" %in% m$fit$genes,!"GP9" %in% n$fit$genes,
    "MS4A1" %in% m$fit$genes,"MS4A1" %in% n$fit$genes,
    all(m$totals==b$expr$totals),all(n$totals==b$expr$totals-b$expr$counts["GP9",]))
})
check("Full-capture repeat and frozen transform reproduce the intended marker set", {
  spec <- pl_thin_spec(b,g,p,panel$labels,"GP9","fixed","active")
  y <- pl_thin_refit(spec,b$expr$counts,"active")
  z <- pl_study_alternative(study,"controlled","freeman_tukey")
  stopifnot(all(c("GP9","MS4A1") %in% y$genes),identical(y$genes,b$fit$genes),
            identical(y$graph$idx,g$idx),identical(z$fit$genes,b$fit$genes))
})
# Add one deliberately unmeasured gene to exercise selection separately from the real panel.
silent_input <- panel
silent_input$counts <- rbind(panel$counts, Silent=rep(0,ncol(panel$counts)))
extra <- panel$features[1L,,drop=FALSE]
extra$feature_id <- extra$name <- "Silent"
silent_input$features <- rbind(panel$features,extra)
silent <- run_pipeline(silent_input,r$settings)
z <- make_fit(c("Silent","GP9"),data=silent)
graph <- function(a) pl_graph(a$fit$scores,3L,5L,"euclidean",fit_key=a$key)
adopt <- function(a,method) {
  g <- graph(a)
  trial <- pl_representation(a$expr$counts,a$fit$scores,method,n_genes=model$n,
    baseline_graph=g,baseline_genes=a$fit$genes,keep_fit=TRUE,
    target=a$expr$target,scale=a$settings$scale,include_genes=a$settings$include_genes)
  pl_adopt_preview(a,g,trial,method)
}
recheck <- function(active) {
  gr <- graph(active)
  spec <- pl_thin_spec(active,gr,pl_leiden(gr),panel$labels,"GP9","fixed","active")
  fit <- pl_thin_refit(spec,active$expr$counts,"active")
  stopifnot(identical(fit$genes,active$fit$genes),identical(fit$graph$idx,gr$idx),
    !"Silent" %in% fit$genes,"GP9" %in% fit$genes,
    any(grepl("requested marker",fit$info$warnings,fixed=TRUE)))
}
check("An undetected request stays outside a complete Pearson workflow", {
  gr <- graph(z)
  view <- pl_study_alternative(pl_study_base(z,gr,pl_leiden(gr),"GP9"),"workflow","pearson")
  stopifnot(!"Silent" %in% view$fit$genes,"GP9" %in% view$fit$genes)
})
check("Pearson can repeat a marker fit at full capture without inventing residuals for a silent gene", {
  recheck(adopt(z,"pearson"))
})
check("Pearson after an all-variable preset repeats the same usable genes at full capture", {
  recheck(adopt(adopt(z,"wagner"),"pearson"))
})
check("A stale Pearson preview cannot silently undo a preset's centering-only PCA", {
  preset <- adopt(base,"wagner")
  gr <- graph(preset)
  # Deliberately violate the screen's invariant. A stale preview must never get a new parent.
  wrong <- pl_representation(preset$expr$counts,preset$fit$scores,"pearson",n_genes=model$n,
    baseline_graph=gr,baseline_genes=preset$fit$genes,keep_fit=TRUE,
    target=preset$expr$target,scale=TRUE)
  stopifnot(inherits(try(pl_adopt_preview(preset,gr,wrong,"stale"),silent=TRUE),"try-error"))
})
check("Withholding records both the original marker IDs and the remaining request", {
  w <- pl_withhold_study(b,g,p,"GP9",p$membership[[1]],FALSE)
  stopifnot(setequal(w$recipe$markers_before,c("GP9","MS4A1")),
    identical(w$recipe$markers_after,"MS4A1"))
  path <- tempfile()
  dir.create(path)
  on.exit(unlink(path,recursive=TRUE),add=TRUE)
  pl_export_withhold(path,w,function(x)paste0("bag",seq_along(x)))
  public <- jsonlite::read_json(file.path(path,"withhold.json"),simplifyVector=TRUE)$recipe
  stopifnot(is.null(public$markers_before),is.null(public$markers_after),
            public$n_markers_before==2,public$n_markers_after==1)
  pl_export_withhold(path,w,identity,TRUE)
  private <- jsonlite::read_json(file.path(path,"withhold.json"),simplifyVector=TRUE)$recipe
  stopifnot(setequal(private$markers_before,b$settings$include_genes),
            identical(private$markers_after,"MS4A1"))
})
check("SCTransform keeps fitted markers and records the requests in the adopted recipe", {
  fit <- adopt(b,"sct")
  recipe <- pl_recipe(fit$run,fit,fit,"GP9",r$retained[1])
  stopifnot(all(c("GP9","MS4A1") %in% fit$fit$genes),
    !anyDuplicated(fit$fit$genes),identical(recipe$schema,"pencil-recipe-3"),
    identical(recipe$model$include_genes,b$settings$include_genes))
  path <- tempfile()
  on.exit(unlink(path),add=TRUE)
  jsonlite::write_json(recipe,path,auto_unbox=TRUE,na="null",null="null",digits=NA)
  recovered <- pl_read_recipe(path,r,base)
  stopifnot(identical(recovered$model$include_genes,b$settings$include_genes))
})
check("SCTransform explains a request with fewer than five detected cells", {
  rare <- rownames(b$expr$counts)[which(Matrix::rowSums(b$expr$counts>0)<5L)[1L]]
  err <- tryCatch(adopt(make_fit(rare),"sct"),error=conditionMessage)
  stopifnot(is.character(err),grepl(rare,err,fixed=TRUE),grepl("five detections",err,fixed=TRUE))
})
if (failures) stop(failures, " marker checks failed")
