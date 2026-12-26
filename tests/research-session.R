# Exercise the actual Explore server. One small graph is enough for all of these identity checks.
suppressPackageStartupMessages(library(shiny))
for (f in list.files("R", "[.]R$", full.names=TRUE)) source(f)
options(pencil.project=normalizePath("."), pencil.jobs.inline=TRUE)
testServer(exploreServer, args=list(classroom_mex_dir=normalizePath("data/classroom/mex")), {
  session$setInputs(filtered="filtered", mt_prefix="MT-", top_k=20, nm_total=5, nm_genes=5,
    nm_topk=5, nm_mt=3, mt_pct=8, target_rule="fixed", target_fixed=10000, raw_ok=TRUE, units="umi",
    correction="no",nfeat=50,npc=10,standard=TRUE, pill="Neighbors",nm_filter="all",members="All")
  session$setInputs(pbmc=1)
  session$setInputs(bc=run()$retained[24],gene="LYZ",fit=1)
  for (iteration in seq_len(160)) {
    if (!is.null(phase$active())) break
    Sys.sleep(.05)
    session$elapse(400)
  }
  session$setInputs(gr_npcs=8, gr_k=5, gr_metric="cosine",gr_build=1)
  session$setInputs(cl_seed=61, cl_res=.7, cl_run=1)
  snapshot_now <- function() list(a=phase$active(),g=graph$graph(),p=graph$part())
  before <- snapshot_now()
  stopifnot(!is.null(before$p))
  session$setInputs(pill="Normalize",rp_change="wagner",rp_run=1)
  stopifnot(isTRUE(output$rp_ready),identical(before,snapshot_now()))
  session$setInputs(rp_name="Median workflow", rp_apply=1)
  session$setInputs(target_rule="median",standard=FALSE)
  switched <- snapshot_now()
  stopifnot(switched$a$normalization$method=="wagner", !is.null(switched$p),
    identical(switched$g$metric,"euclidean"), length(switched$a$fit$genes)==230,
    identical(before$a$run$branch,switched$a$run$branch))
  session$setInputs(pill="Select features")
  stopifnot(grepl("all varying genes", output$fs_mask$html, fixed=TRUE),
            grepl("separate diagnostic", output$fs_head$html, fixed=TRUE))
  session$setInputs(pill="Normalize",rp_return=1)
  session$setInputs(target_rule="fixed",standard=TRUE)
  stopifnot(identical(before,snapshot_now()))
  cat("PASS preset preview, adoption, and exact count, PC, graph and group restoration\n")
  stopifnot(grepl("explore-study_freeze",as.character(exploreUI("explore")),fixed=TRUE))
  session$setInputs(pill="Compare & export",study_freeze=1)
  session$setInputs(study_mode="controlled",study_methods=c("repeat","scran","target_median"),study_start=1)
  for (i in seq_len(7)) session$elapse(450)
  h <- studies$history()
  stopifnot(length(h)==3L, identical(vapply(unname(h),function(x) x$status,""),c("Complete","Failed","Complete")),
    grepl("200",h[[2]]$reason),identical(snapshot_now(),before))
  # A stopped trial must show what to do next without having to open a disclosure.
  notice <- as.character(output$study_failures$html)
  if (!grepl("<details open", notice, fixed=TRUE) || !grepl("200",notice,fixed=TRUE))
    stop("The 80-cell comparison hides the 200-cell requirement after scran stops.")
  cat("PASS attempted runs include failure between successes and preserve the current fit\n")
  session$setInputs(study_mode="step",study_step="resolution",study_resolution=1.5,study_start=2)
  for (i in seq_len(3)) session$elapse(450)
  h <- studies$history()
  stopifnot(length(h)==4L, h[[4]]$status=="Complete",h[[4]]$result$summary$resolution==1.5,
            h[[4]]$result$summary$kept==400, identical(snapshot_now(),before))
  cat("PASS changing resolution alone retains every directed link\n")
  session$setInputs(study_inspect="4",study_axis="PC1",study_stratum="all",study_focus="All cells",
                    study_view="links")
  stopifnot(grepl("What does this comparison suggest",output$study_readout$html,fixed=TRUE),
            grepl("80[[:space:]]+cells",output$study_rho$html),length(output$study_scatter$src)>0)
  session$setInputs(study_axis="expression",study_view="features")
  stopifnot(grepl("rank correlation",output$study_rho$html,fixed=TRUE))
  cat("PASS selected trial renders the depth chart, numeric result and biological interpretation\n")
  # Simulate a backend non-convergence, not evidence of a problem in the installed package.
  original_layer <- pl_trial_layer
  assign("pl_trial_layer",function(counts,base_genes,change,...) {
    if (change=="sct") stop("Injected SCTransform convergence failure")
    original_layer(counts,base_genes,change,...)
  },envir=.GlobalEnv)
  tryCatch({
    session$setInputs(study_mode="controlled",study_methods=c("sct","freeman_tukey"),study_start=3)
    for (i in seq_len(6)) session$elapse(450)
  },finally=assign("pl_trial_layer",original_layer,envir=.GlobalEnv))
  h <- studies$history()
  stopifnot(h[[5]]$status=="Failed",grepl("convergence failure",h[[5]]$reason),
            h[[6]]$status=="Complete",identical(snapshot_now(),before))
  cat("PASS synthetic SCTransform failure remains in history while the next method succeeds\n")
  session$setInputs(study_inspect="6")
  stopifnot(grepl("same baseline",output$study_across$html,fixed=TRUE))
  session$setInputs(demo=1)
  stopifnot(!length(studies$history()),is.null(studies$base()))
  cat("PASS another capture cannot inherit a previous comparison\n")
})
