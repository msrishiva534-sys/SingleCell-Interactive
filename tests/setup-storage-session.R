# Test the Shiny-to-launcher handoff. No browser input may authorize file removal.
local({
  library(shiny)
  for (f in list.files("R",pattern="[.]R$",full.names=TRUE)) source(f,local=TRUE)
  Sys.unsetenv(c("PENCIL_SETUP_HOME","PENCIL_RUNTIME"))
  home <- tempfile("Desktop test ")
  path.expand <- function(path) base::path.expand(sub("^~",home,path))
  root <- pl_setup_root()
  stopifnot(startsWith(root,paste0(home,"/")), dir.create(root,recursive=TRUE))
  add <- function(id) {
    path <- pl_storage_path(root,id)
    stamp <- pl_storage_before(root,id)
    dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
    writeLines("owned",path)
    stopifnot(pl_storage_record(root,id,stamp))
    path
  }
  files <- vapply(c("pkg:scran","pkg:shiny","demo:baron","setup:marker"),add,character(1))
  before <- tools::sha256sum(files)
  # Supply an actual loopback or forwarded address in place of Shiny's empty mock.
  env <- new.env(parent=asNamespace("shiny"))
  env$http <- list(REMOTE_ADDR="127.0.0.1")
  Session <- R6::R6Class(inherit=MockShinySession, portable=FALSE, lock_objects=FALSE, parent_env=env, active=list(request=function() http))
  handed <- NULL
  stopApp <- function(value) handed <<- value
  options(singlecell.source.storage=TRUE)
  args <- list(refreshed=reactiveVal(0),explore=function() NULL)
  testServer(pl_setup_server, args=args, session=Session$new(), {
    session$setInputs(mode="basic", storage_scan=1)
    stopifnot(grepl("Optional R packages",output$storage_controls$html))
    session$setInputs(storage_groups="demos",storage_manage=1)
    stopifnot(is.null(pending_storage()))
    session$setInputs(storage_groups="extra")
    session$setInputs(storage_manage=2)
    stopifnot(identical(pending_storage()$ids,"pkg:scran"))
    session$setInputs(storage_cancel=1)
    session$setInputs(storage_stop=1)
    stopifnot(is.null(pending_storage()),is.null(handed))
    session$setInputs(storage_uninstall=1)
    session$setInputs(storage_stop=2)
    stopifnot(setequal(handed$preview$ids,c("pkg:shiny","pkg:scran")))
  })
  stopifnot(identical(before,tools::sha256sum(files)))
  cat("PASS Setup sends a package preview only and cancellation clears approval\n")
  # Neither a forwarded request nor a direct app.R session can request maintenance.
  handed <- NULL
  for (forward in c(TRUE,FALSE)) {
    env$http$HTTP_FORWARDED <- if (forward) "origin" else NULL
    options(singlecell.source.storage=forward)
    testServer(pl_setup_server, args=args, session=Session$new(), {
      session$setInputs(mode="basic",storage_scan=1)
      session$setInputs(storage_uninstall=1)
      session$setInputs(storage_stop=1)
      stopifnot(is.null(pending_storage()),is.null(handed))
    })
  }
  stopifnot(identical(before,tools::sha256sum(files)))
  cat("PASS forwarded and direct app.R sessions cannot request maintenance\n")
})
