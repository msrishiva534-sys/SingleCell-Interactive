# Source run.R in a controlled environment and intercept all startup side effects.
local({
  project <- normalizePath(".")
  source_launch <- function(interactive_session, answer) {
    e <- new.env(parent=globalenv())
    e$interactive <- function() interactive_session
    e$started <- e$menu <- FALSE
    # Replace the desktop dialog at the edge. Never open a real window or install packages.
    e$source <- function(file,local) {
      frame <- parent.frame()
      base::source(file,local=frame)
      if (basename(file)=="setup_storage_rstudio.R") {
        frame$pl_source_dialog <- function(action, message, choices=NULL) {
          e$menu <- TRUE
          answer
        }
      }
      if (basename(file)=="setup_plan.R") {
        frame$pl_setup_environment <- function(...) {
          e$started <- TRUE
          stop("bootstrap intercepted")
        }
      }
    }
    attempt <- try(base::source(file.path(project,"run.R"),local=e),silent=TRUE)
    stopifnot(!inherits(attempt,"try-error") || grepl("bootstrap intercepted",attempt,fixed=TRUE))
    c(menu=e$menu, bootstrap=e$started)
  }
  Sys.setenv(RSTUDIO="1")
  Sys.unsetenv(c("PENCIL_SETUP_HOME","PENCIL_RUNTIME"))
  stopifnot(identical(source_launch(TRUE,"Cancel"),c(menu=TRUE,bootstrap=FALSE)))
  stopifnot(identical(source_launch(TRUE,"Open App"),c(menu=TRUE,bootstrap=TRUE)))
  stopifnot(identical(source_launch(FALSE,"Cancel"),c(menu=FALSE,bootstrap=TRUE)))
  cat("PASS interactive menu precedes bootstrap and batch starts are unchanged\n")
})
