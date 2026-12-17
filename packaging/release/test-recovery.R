# Verify partial failures using the release archives at their actual sizes with stock R.
# Reproduce a launch outside the checkout and multiple Setup groups sharing a temporary cache.
args <- commandArgs(TRUE)
if (length(args) != 2L) stop('Supply the source tree and the release directory')
project <- normalizePath(args[1L], mustWork = TRUE)
dist <- normalizePath(args[2L], mustWork = TRUE)
source(file.path(project,'R/setup_plan.R'))
source(file.path(project,'R/setup_macos.R'))
source(file.path(project,'R/setup_backends.R'))
Sys.unsetenv('SCI_RELEASE_DIR')
blank <- setNames(character(),character())
db <- pl_mac_plan(c(pl_setup_core(),unlist(pl_setup_package_set('all'))),project,blank)$records
names_all <- with(db,paste0(package,'_',version,ifelse(source=='data','.tar.gz','.tgz')))
expected <- with(db,ifelse(source=='cran',snapshot,sha256))
names(expected) <- names_all
stopifnot(length(expected)==243L)
pinned <- pl_release_pins()
stopifnot(identical(unname(tools::sha256sum(file.path(dist,names(pinned)))),unname(pinned)))
cat('PASS four release pins match actual files\n')
cache <- tempfile('cache path with spaces ')
dir.create(cache)
# Count downloads to detect unnecessary repeat transfers between setup steps.
seen <- character()
counter <- 0L
download <- function(url,destfile,...) {
  if (all(startsWith(url, pl_release_root()))) {
    seen <<- c(seen,basename(url))
    stopifnot(length(url)==1L, file.copy(file.path(dist, basename(url)),destfile))
    return(0L)
  }
  # In each original batch only the first file is correct. The second is damaged,
  # remaining ones missing. All retried original endpoints are unavailable.
  if (length(url)>1L && grepl('posit',url[1L])) {
    counter <<- counter + 1L
    key <- basename(destfile[1L])
    part <- tempfile('valid package ')
    dir.create(part)
    stopifnot(utils::untar(file.path(dist,'R-basic-macos-arm64-r46.tar'), files=key,
                                 exdir=part,tar='/usr/bin/tar')==0L,
              file.rename(file.path(part,key),destfile[1L]))
    writeLines('broken',destfile[2L])
  }
  stop('Network interrupted')
}
run <- function(pkgs) {
  dest <- tempfile('target package library ')
  dir.create(dest)
  rows <- db[match(pkgs,db$package),]
  files <- pl_mac_fetch(rows,dest,download,project=project,archive_dir=cache)
  stopifnot(identical(unname(tools::sha256sum(files)),unname(expected[basename(files)])))
}
chosen <- c('Matrix','jsonlite','shiny','SingleR','celldex','UCSC.utils','alabaster.base','scran','glmGamPoi')
run(chosen)
stopifnot(counter==1L,identical(seen,names(pinned)[1:2]))
cat('PASS mixed batch with partial transfer, corrupt bytes and unavailable sources recovered exact packages\n')
run(chosen)
stopifnot(counter==2L,identical(seen,names(pinned)[1:2]))
cat('PASS second group reused both verified release archives without downloading again\n')
writeLines('broken',file.path(cache,names(pinned)[2]))
run(chosen)
stopifnot(counter==3L,identical(seen,names(pinned)[c(1,2,2)]))
cat('PASS damaged session cache forced a release re-fetch for only the corrupt archive\n')
