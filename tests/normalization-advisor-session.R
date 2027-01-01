# Rscript --vanilla tests/normalization-advisor-session.R
suppressPackageStartupMessages(library(shiny))
for (file in list.files("R","[.]R$",full.names=TRUE)) source(file)
options(pencil.project=normalizePath("."),pencil.jobs.inline=TRUE)
profiles <- 0L
original_profile <- pl_advisor_profile
pl_advisor_profile <- function(...) { profiles <<- profiles+1L; original_profile(...) }
testServer(exploreServer,args=list(classroom_mex_dir=normalizePath("data/classroom/mex")),{
  session$setInputs(filtered="filtered",mt_prefix="MT-",top_k=20,nm_total=5,nm_genes=5,
    nm_topk=5,nm_mt=3,mt_pct=8,target_rule="median",target_fixed=6300,raw_ok=TRUE,units="umi",
    correction="no",nfeat=5,npc=3,standard=TRUE,pill="Normalize",nm_filter="all",members="All",
    adv_mode="live",adv_goal="major",adv_context="within",adv_composition="mixed",adv_specimen="cells",
    adv_intent="see",adv_choice="log1k",rp_change="target_median",md_theta=10)
  session$setInputs(pbmc=1)
  x <- advisor$profile()
  stopifnot(x$n==80,profiles==1L,identical(advisor$route()$choices,c("log10k","log1k","pearson")),
    is.null(phase$active()),!length(models$history$log()))
  session$setInputs(adv_goal="rare",adv_context="reference")
  stopifnot(identical(advisor$profile(),x),profiles==1L,
    identical(advisor$route()$choices,c("log10k","log1k","FT10k")),is.null(phase$active()))
  session$setInputs(units="unknown")
  stopifnot(identical(advisor$route()$kind,"blocked"))
  session$setInputs(units="umi",correction="unknown")
  stopifnot(identical(advisor$route()$kind,"blocked"))
  session$setInputs(correction="no",adv_goal="marker",adv_marker=c("GP9","absent"))
  stopifnot(identical(advisor$marker$markers()[[2]]$state,"absent"),
            identical(advisor$marker$markers()[[1]]$state,"unfitted"))
  session$setInputs(adv_focus="GP9",adv_intent="group",gene="GP9",bc=x$cells[1],fit=1)
  for (i in seq_len(160)) {
    if (!is.null(phase$active())) break
    Sys.sleep(.05);session$elapse(400)
  }
  session$setInputs(gr_npcs=2,gr_k=5,gr_metric="cosine",gr_build=1)
  session$setInputs(cl_seed=42,cl_res=.7,cl_run=1)
  snapshot_now <- function() list(a=phase$active(),g=graph$graph(),p=graph$part(),r=run())
  original <- snapshot_now()
  stopifnot(!is.null(original$p),advisor$marker$selected()$state=="below",output$adv_feature_ready,
    output$adv_can_add,isTRUE(grepl("GP9",output$adv_markers$html)))
  session$setInputs(gene="LYZ",study_freeze=1)
  frozen <- studies$base()
  stopifnot(frozen$gene=="LYZ")
  session$setInputs(adv_feature=1)
  for (i in 1:4) session$elapse(400)
  row <- studies$history()[[advisor$marker$last()]]
  stopifnot(row$status=="Complete",row$choice=="include_pca",row$result$summary$features==6L,
    identical(row$result$cells$total,as.numeric(original$a$expr$totals)),
    identical(snapshot_now(),original),grepl("Feature-only",output$adv_feature_status$html))
  stopifnot(identical(studies$base(),frozen),row$reference!=frozen$reference,
    !grepl("earlier frozen",output$adv_feature_status$html))
  session$setInputs(cl_res=.95,cl_run=2)
  stopifnot(grepl("earlier frozen",output$adv_feature_status$html))
  session$setInputs(cl_res=.7,cl_run=3,study_mode="controlled",study_methods="repeat",study_start=1)
  for (i in 1:4) session$elapse(400)
  manual <- studies$history()[[2]]
  stopifnot(manual$reference==frozen$reference,manual$result$parameters$gene=="LYZ",manual$status=="Complete")
  original <- snapshot_now()
  cat("PASS cached profile, unknown inputs blocked, GP9-only comparison preserves manual baseline and flags old clusters\n")

  session$setInputs(adv_goal="major",adv_choice="log1k",adv_preview=1)
  session$setInputs(rp_change="log1k")
  trial <- ctx$registry$get(models$shown()$key)
  stopifnot(trial$target==1000,output$rp_ready,identical(snapshot_now(),original),
    identical(trial$genes,original$a$fit$genes),identical(trial$ids,x$cells),profiles==1L,
    grepl("Live previews",output$adv_trials$html))
  session$setInputs(rp_change="log10k",rp_name="Wrong target",rp_apply=1)
  stopifnot(!output$rp_ready,identical(snapshot_now(),original))
  session$setInputs(pill="Neighbors")
  session$setInputs(pill="Normalize",rp_change="log1k",rp_name=" ",rp_apply=2)
  stopifnot(identical(snapshot_now(),original))
  session$setInputs(rp_name="Fixed one thousand",rp_apply=3)
  stopifnot(isTRUE(phase$active()$expr$target==1000),identical(phase$active()$fit,trial$fit))
  session$setInputs(target_rule="fixed",target_fixed=1000)
  stopifnot(phase$active()$normalization$method=="target_fixed",run()$target==1000)
  session$setInputs(rp_return=1)
  session$setInputs(target_rule="median",target_fixed=6300)
  stopifnot(identical(snapshot_now(),original),profiles==1L)
  cat("PASS explicit log 1,000 adoption, stale-target and empty-name refusal, exact return to median\n")

  session$setInputs(adv_goal="rare",adv_choice="FT10k",adv_preview=2)
  session$setInputs(rp_change="FT10k")
  ft <- ctx$registry$get(models$shown()$key)
  stopifnot(output$rp_ready,ft$target==10000,ft$info$target==10000,identical(snapshot_now(),original))
  session$setInputs(rp_name="Root at ten thousand",rp_apply=4)
  session$setInputs(target_rule="fixed",target_fixed=10000)
  current <- phase$active()
  stopifnot(identical(current$fit,ft$fit),current$expr$method=="freeman_tukey",
    current$run$settings$target_fixed==10000,current$run$settings$target_rule=="fixed",
    identical(current$expr$log,pl_expression(current$run)$log))
  path <- tempfile(fileext=".json")
  recipe <- pl_recipe(run(),phase$snapshot(),current,"GP9",x$cells[1])
  jsonlite::write_json(recipe,path,auto_unbox=TRUE,null="null",digits=NA)
  replay <- pl_read_recipe(path,run(),phase$snapshot())
  stopifnot(replay$normalization$fixed_target==10000,recipe$normalization$path[[1]]$fixed_target==10000)
  session$setInputs(rp_return=2)
  session$setInputs(target_rule="median",target_fixed=6300)
  stopifnot(identical(snapshot_now(),original))
  cat("PASS FT 10,000 adoption, fixed-source recipe and exact return to median\n")

  session$setInputs(adv_goal="major",adv_choice="pearson",adv_preview=3)
  session$setInputs(rp_change="pearson")
  pr <- ctx$registry$get(models$shown()$key)
  stopifnot(pr$info$theta==100,pr$info$clip==sqrt(80),identical(snapshot_now(),original))
  csv <- read.csv(output$rp_history_csv)
  z <- jsonlite::read_json(output$rp_manifest,simplifyVector=FALSE)
  stopifnot(identical(csv$Target,c(1000L,10000L,NA_integer_)),csv$Theta[3]==100,
    abs(csv$Clip[3]-sqrt(80))<1e-10,z[[1]]$target==1000,z[[2]]$target==10000,
    z[[2]]$target_source=="explicit fixed",z[[3]]$theta==100,z[[3]]$fitted_PCs==3L,
    z[[3]]$graph$npcs==2L,z[[3]]$scaled,is.null(z[[3]]$features))
  session$setInputs(export_ids=TRUE)
  private <- jsonlite::read_json(output$rp_manifest,simplifyVector=FALSE)
  stopifnot(identical(unlist(private[[3]]$features),original$a$fit$genes))
  session$setInputs(adv_keep=1)
  stopifnot(!output$rp_ready,is.null(models$shown()),identical(snapshot_now(),original))
  cat("PASS Pearson theta/clip independent of lesson, exported settings, privacy, Keep current analysis\n")

  session$setInputs(adv_mode="example",ex_goal="major",ex_reference="opposite",ex_donor="MS_3",
    ex_dataset="Zhengmix4uneq",ex_scenario="synthetic_rare")
  stopifnot(is.null(advisor$example$revealed()),!grepl("0.5773",output$ex_profile$html))
  session$setInputs(ex_reveal=1)
  stopifnot(grepl("0.0165",output$ex_results$html),grepl("MS_3",output$ex_results$html))
  session$setInputs(ex_goal="rare")
  stopifnot(is.null(advisor$example$revealed()))
  session$setInputs(ex_reveal=2)
  stopifnot(grepl("0.8647",output$ex_results$html),grepl("0.72199|0.7220",output$ex_results$html))
  session$setInputs(adv_mode="live",adv_goal="de",adv_design="no")
  stopifnot(is.null(advisor$example$revealed()),identical(snapshot_now(),original),profiles==1L,
    !length(advisor$route()$choices),grepl("independent donors",advisor$route()$reason))
  session$setInputs(adv_goal="absolute")
  stopifnot(grepl("calibration",output$adv_answer$html))
  session$setInputs(adv_goal="rare",adv_choice="FT10k",adv_see=1)
  stopifnot(grepl("Read-only",output$nl_view$html),identical(snapshot_now(),original))
  session$setInputs(demo=1)
  stopifnot(profiles==2L,advisor$profile()$key!=x$key,!length(models$history$log()),!length(studies$history()))
  cat("PASS explicit reveal, reset, sample change, no live state mutation, read-only terrain, abstention\n")
})

# Simulate a slow count check without delaying the test. A retry must preserve
# the same session and restart just this one job. No stale result on a QC edit.
start_job <- pl_job_start
delay <- TRUE
cancelled <- FALSE
pl_job_start <- function(fun,args,key,label,mode,...) {
  if (delay && identical(fun,"pl_advisor_profile"))
    return(list(key=key,label=label,poll=function() "running",cancel=function() cancelled <<- TRUE))
  start_job(fun,args,key,label,mode,...)
}
testServer(function(input,output,session) {
  raw <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")$counts
  retained <- reactiveVal(colnames(raw))
  ctx <- list(run=reactive(list(raw=raw,retained=retained(),branch=raw[,retained()])),
              loaded=reactive(list(identity=list(hash="upload1"))),source_token=reactiveVal(1L))
  checked <- pl_advisor_profile_server(input,output,session,ctx,reactive(NULL))
},{
  session$setInputs(pill="Normalize",adv_mode="live")
  stopifnot(output$adv_profiling,is.null(checked()))
  session$setInputs(adv_cancel_profile=1)
  stopifnot(cancelled,output$adv_retryable,!output$adv_profiling)
  delay <<- FALSE
  session$setInputs(adv_retry_profile=1)
  first <- checked()
  stopifnot(first$n==80L,!output$adv_retryable)
  retained(first$cells[-1L])
  session$flushReact()
  stopifnot(checked()$n==79L,checked()$key!=first$key,ctx$source_token()==1L)
})
cat("PASS count job cancellation, retry in place, updated retained cells invalidate the cached profile\n")
