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
  registry <- list(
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
  }),loaded=reactive(list(demo=FALSE)),active=reactive(NULL),registry=registry,
       analysis_token=reactive(list(source(),1L)))
  pl_landscape_server(input, output, session, ctx)
}
testServer(probe,{
  session$flushReact()
  session$setInputs(nl_terrain=1)
  stopifnot(event$started==1L,event$alive)
  valid(FALSE)
  session$flushReact()
  stopifnot(!event$alive,event$dropped==1L)
  valid(TRUE)
  session$flushReact()
  stopifnot(!event$alive,event$started==1L)
  session$setInputs(nl_terrain=2)
  stopifnot(event$alive,event$started==2L)
  source("two")
  session$flushReact()
  stopifnot(!event$alive,event$dropped==2L)
  session$setInputs(nl_terrain=3)
  session$setInputs(nl_cancel=1)
  stopifnot(!event$alive,event$dropped==3L)
})
cat("PASS invalid controls, restore, changed source and manual cancellation\n")
