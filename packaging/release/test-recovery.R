# Verify partial failures using the release archives at their actual sizes with stock R.
# Reproduce a launch outside the checkout and multiple Setup groups sharing a temporary cache.
args <- commandArgs(TRUE)
if (length(args) != 2L && !identical(args[-(1:2)], '--r-only')) stop('Supply the source tree, release directory and optional --r-only')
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
stopifnot(length(expected)==250L)
pinned <- pl_release_pins()
if (length(args)==3L) pinned <- pinned[startsWith(names(pinned), 'R-')]
stopifnot(identical(unname(tools::sha256sum(file.path(dist,names(pinned)))),unname(pinned)))
cat('PASS',length(pinned),'release pins match actual files\n')
cache <- tempfile('cache path with spaces ')
dir.create(cache)
# Count downloads to detect unnecessary repeat transfers between setup steps.
seen <- character()
counter <- 0L
download <- function(url,destfile,...) {
  if (length(url)==1L && identical(url,paste0(pl_release_root(basename(url)),basename(url)))) {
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
  invisible(setNames(files, pkgs))
}
chosen <- c('Matrix','jsonlite','shiny','SingleR','celldex','UCSC.utils','alabaster.base','DESeq2','locfit','hms','progress','MAST','RhpcBLASctl','harmony','scran','glmGamPoi')
archives <- c('R-basic-macos-arm64-r46.tar','R-extra-macos-arm64-r46.tar','R-de-macos-arm64-r46.tar')
verified <- run(chosen)
stopifnot(counter==1L,identical(seen,archives))
cat('PASS mixed batch with partial transfer, corrupt bytes and unavailable sources recovered exact packages\n')
run(chosen)
stopifnot(counter==2L,identical(seen,archives))
cat('PASS second group reused all three verified R archives without downloading again\n')
writeLines('broken',file.path(cache,archives[2]))
run(chosen)
stopifnot(counter==3L,identical(seen,c(archives,archives[2])))
cat('PASS damaged session cache forced a release re-fetch for only the corrupt archive\n')

# Check reuse against the actual supplement binaries rather than a synthetic tree.
local({
  source(file.path(project, 'R/setup_macos.R'), local = TRUE)
  packages <- c("DESeq2", "locfit", "MAST", "progress", "hms", "harmony", "RhpcBLASctl")
  original <- tempfile("verified binaries ")
  stage <- tempfile("private copies ")
  stopifnot(dir.create(original), dir.create(stage))
  for (path in verified[packages])
    stopifnot(utils::untar(path, exdir = original, tar = "/usr/bin/tar") == 0L)
  pl_mac_reuse_roots <- function() original
  rows <- db[match(packages, db$package), ]
  stopifnot(identical(pl_mac_reuse(rows, stage, project), packages))
  cat('PASS all seven supplemental binaries match the installed-tree reuse manifest\n')
})
