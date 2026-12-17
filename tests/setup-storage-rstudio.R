# Exercise the source launcher against real receipts in a disposable Mac home.
local({
  project <- normalizePath(".")
  home <- tempfile("RStudio storage [test] ")
  stopifnot(dir.create(home))
  path.expand <- function(path) base::path.expand(sub("^~", home, path))
  Sys.unsetenv(c("PENCIL_SETUP_HOME", "PENCIL_RUNTIME"))
  for (f in c("setup_plan", "setup_macos", "setup_demos", "setup_storage", "setup_storage_rstudio"))
    source(file.path("R", paste0(f, ".R")), local = TRUE)
  root <- pl_setup_root()
  stopifnot(startsWith(root, paste0(home, "/")), pl_mac_supported())
  # Source can be clicked while the working directory is outside the project.
  previous <- setwd(home)
  on.exit(setwd(previous))
  prompts <- character()
  run <- function(answers, before_confirm = function() NULL) {
    i <- 0L
    ask <- function(action, message, choices = NULL) {
      prompts <<- c(prompts, message)
      if (action == "confirm") before_confirm()
      i <<- i+1L
      if (i > length(answers)) stop("Unexpected dialog")
      answers[[i]]
    }
    result <- pl_source_launch(project, ask)
    stopifnot(i == length(answers))
    result
  }
  stopifnot(run("Open App"), !run("Cancel"), !run(NA_character_),
            !run(c("Manage Storage", "OK")), !dir.exists(root))
  cat("PASS only Open App authorizes bootstrap, including on an empty installation\n")
  stopifnot(dir.create(root, recursive=TRUE), pl_storage_root_allowed(root))
  put <- function(path) {
    dir.create(dirname(path), recursive=TRUE, showWarnings=FALSE)
    writeLines("preserve original", path)
  }
  install <- function(id, tracked=TRUE) {
    dest <- pl_storage_path(root,id)
    before <- pl_storage_before(root,id)
    put(if (startsWith(id,"pkg:")) file.path(dest,"DESCRIPTION") else dest)
    if (tracked) stopifnot(pl_storage_record(root,id,before))
    dest
  }
  # Both the marker and the demo have valid receipts but are outside this interface.
  pl_storage_catalog(project)
  marker <- install("setup:marker")
  demo <- install("demo:baron")
  stopifnot(!run(c("Manage Storage","OK")), file.exists(marker))
  basic <- install("pkg:shiny")
  optional <- install("pkg:scran")
  modified <- install("pkg:plotly")
  untracked <- install("pkg:igraph", FALSE)
  put(file.path(modified,".notes"))
  external <- file.path(home,c("Library/R/arm64/4.6/library/shiny/DESCRIPTION",
                               "study/counts.tsv","other/rlib/scran/DESCRIPTION"))
  for (p in external) put(p)
  preserve <- c(marker,demo,external,file.path(untracked,"DESCRIPTION"),file.path(modified,".notes"))
  original <- tools::sha256sum(preserve)
  intact <- function() stopifnot(identical(original,tools::sha256sum(preserve)))
  for (reply in list("Cancel","demos","../","",NA_character_))
    stopifnot(!run(c("Manage Storage",reply)))
  for (reply in list("Cancel", "OK",NA_character_))
    stopifnot(!run(c("Manage Storage","all",reply)))
  stopifnot(all(dir.exists(c(basic,optional))))
  intact()
  cat("PASS invalid categories and cancel at either step leave every package intact\n")
  accept <- c("Manage Storage","all","Remove Permanently")
  reject <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
  unlock <- pl_setup_acquire(root)
  reject(run(accept))
  unlock()
  # Change a private package after its preview and demand atomic refusal.
  reject(run(accept,function() put(file.path(optional,".research"))))
  stopifnot(all(dir.exists(c(basic,optional))))
  intact()
  cat("PASS a busy installer or post-preview edit blocks the entire uninstall\n")
  # An edited package becomes protected on the next scan.
  stopifnot(!run(c("Manage Storage","basic","Remove Permanently","OK")),
            !dir.exists(basic),file.exists(file.path(optional,".research")))
  intact()
  extra <- install("pkg:SingleR")
  basic <- install("pkg:shiny")
  stopifnot(!run(c("Manage Storage","extra","Remove Permanently","OK")),
            !dir.exists(extra),dir.exists(basic))
  extra <- install("pkg:SingleR")
  stopifnot(!run(c(accept,"OK")), !any(dir.exists(c(basic,extra))),
            file.exists(file.path(optional,".research")))
  intact()
  cat("PASS Basic, optional and all remove only owned packages and preserve external files\n")
})
