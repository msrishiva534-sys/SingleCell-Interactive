# Rscript --vanilla tests/normalization-landscape-session.R from the project root.
# Hold the job open, invalidate the target, restore it and check the actual registry calls.
suppressPackageStartupMessages(library(shiny))
for (f in list.files("R","[.]R$",full.names=TRUE)) source(f)
x <- matrix(1 + (seq_len(72*16) %% 5), ncol=72)
dimnames(x) <- list(paste0("gene",1:16),paste0("cell",1:72))
x <- methods::as(Matrix::Matrix(x, sparse=TRUE),"dgCMatrix")
probe <- function(input, output, session) {
  valid <- reactiveVal(TRUE)
  source <- reactiveVal("one")
  event <- new.env(parent=emptyenv())
  event$started <- 0L
  event$dropped <- 0L
  event$alive <- FALSE
  ready <- reactiveVal(FALSE)
  preview_id <- reactiveVal("preview-A")
  preview <- list(eligible=ready, shown=reactive(list(key=preview_id(),method="target_fixed")))
  registry <- list(
    get=function(key) {
      stopifnot(identical(key,preview_id()))
      list(fit=list(), values=x, change="target_fixed", target=10000,
           ids=colnames(x), info=list())
    },
    run=function(name,args,key,label,mode) {
      stopifnot(identical(name,"pl_landscape_compute"),!event$alive)
      event$alive <- TRUE
      event$key <- key
      event$started <- event$started+1L
    },
    running=function(key) {
      stopifnot(identical(event$key,key))
      event$alive
    },
    discard=function(key) {
      stopifnot(identical(event$key,key),event$alive)
      event$alive <- FALSE
      event$dropped <- event$dropped+1L
    })
  ctx <- list(run=reactive({
    validate(need(valid(),"Choose a positive fixed target."))
    list(branch=x,retained=colnames(x),id="same run",target=10000,
      settings=list(units="umi",correction="no",input_mode="filtered"))
  }),loaded=reactive(list(demo=FALSE)),active=reactive(list(id="baseline",expr=list(counts=x))),registry=registry,
       analysis_token=reactive(list(source(),1L)))
  pl_landscape_server(input, output, session, ctx, preview)
}
testServer(probe,{
  session$flushReact()
  session$setInputs(nl_advanced=FALSE,nl_terrain=1,nl_suggest=1)
  stopifnot(event$started==0L,!event$alive)
  session$setInputs(nl_advanced=TRUE)
  stopifnot(event$started==0L)
  session$setInputs(nl_terrain=2)
  stopifnot(event$started==1L,event$alive)
  valid(FALSE)
  session$flushReact()
  stopifnot(!event$alive,event$dropped==1L)
  valid(TRUE)
  session$flushReact()
  stopifnot(!event$alive,event$started==1L)
  session$setInputs(nl_terrain=3)
  stopifnot(event$alive,event$started==2L)
  source("two")
  session$flushReact()
  stopifnot(!event$alive,event$dropped==2L)
  session$setInputs(nl_terrain=4)
  session$setInputs(nl_advanced=FALSE)
  stopifnot(!event$alive,event$dropped==3L)
  session$setInputs(nl_terrain=5)
  stopifnot(!event$alive,event$started==3L)
  session$setInputs(nl_start=1)
  stopifnot(event$alive,event$started==4L)
  session$setInputs(nl_cancel=1)
  stopifnot(!event$alive,event$dropped==4L)
  session$setInputs(adv_mode="live",pill="Normalize",nl_advanced=TRUE)
  ready(TRUE)
  session$flushReact()
  stopifnot(output$nl_preview_ready)
  session$setInputs(nl_terrain=6)
  key <- event$key
  stopifnot(event$alive,event$started==5L,!output$nl_preview_ready)
  # Hidden or double-clicked controls cannot cancel a running research fit.
  session$setInputs(nl_preview=1)
  stopifnot(event$alive,event$started==5L,event$dropped==4L,identical(key,event$key))
  session$setInputs(nl_cancel=2)
  stopifnot(!event$alive,output$nl_preview_ready)
  session$setInputs(nl_preview=2)
  stopifnot(event$alive,event$started==6L,!output$nl_preview_ready)
  session$setInputs(nl_preview=3)
  stopifnot(event$alive,event$started==6L,event$dropped==5L)
  preview_id("preview-B")
  session$flushReact()
  stopifnot(!event$alive,event$dropped==6L,output$nl_preview_ready)
  session$setInputs(nl_preview=4)
  ready(FALSE)
  session$flushReact()
  stopifnot(!event$alive,event$dropped==7L,!output$nl_preview_ready)
  session$setInputs(nl_preview=5)
  stopifnot(event$started==7L)
  cat("PASS busy map protection, exact trial identity, cancellation on invalidation and stale inspection guards\n")
})
cat("PASS advanced switch, invalid controls, restore, changed source and manual cancellation\n")
