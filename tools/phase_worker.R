# Started only by pl_start(). No server, external connections, or additional installations.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
folder <- args[1L]
project <- args[2L]
step <- function(txt) {
  if (!dir.exists(folder)) quit("no",status=0)
  writeLines(txt,file.path(folder,"progress"))
}
result <- tryCatch({
  data <- readRDS(file.path(folder,"data.rds"))
  .libPaths(data$libs)
  loadNamespace("Matrix") # register S4 dim() and [ before inspecting sparse inputs
  options(pencil.phase.max_mib=data$limit)
  for (f in c("normalize.R","phase_math.R","phase_run.R")) source(file.path(project,"R",f))
  pl_compute(data,step)
},error=function(e) list(error=conditionMessage(e)))
step("Returning results")
saveRDS(result,file.path(folder,"writing"),compress=FALSE)
invisible(file.rename(file.path(folder,"writing"),file.path(folder,"result.rds")))
