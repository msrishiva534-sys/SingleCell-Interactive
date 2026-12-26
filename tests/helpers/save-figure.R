# Capture actual local browser downloads in the disposable test directory.
save_figure <- function(key,name=key) {
  png_dir <- tempfile("figures-")
  stopifnot(dir.create(png_dir))
  on.exit(unlink(png_dir,recursive=TRUE),add=TRUE)
  selector <- sprintf("button[data-pl-save='%s']",paste0("explore-",key))
  # A map can still hold its last set of coordinates while Shiny is updating it.
  app$wait_for_js(sprintf("(() => {
    const b=document.querySelector(\"%s\"), el=document.getElementById('explore-%s');
    return !!b?.getClientRects().length && !b.disabled &&
      (!el?.matches('.plotly') || !!(el._fullLayout && el.data?.length && el.clientWidth));
  })()",selector,key),timeout=30000)
  visible <- app$get_js(sprintf("Array.from(document.querySelectorAll(\"%s\")).filter(b=>b.getClientRects().length&&!b.disabled).length",selector))
  if (visible!=1) stop("Expected one visible Save PNG button for ",key,". Saw ",visible)
  page <- app$get_chromote_session()$Page
  page$setDownloadBehavior(behavior="allow",downloadPath=normalizePath(png_dir))
  on.exit(page$setDownloadBehavior(behavior="default"),add=TRUE)
  files <- function() list.files(png_dir,pattern="[.]png$",full.names=TRUE)
  prior <- files()
  app$run_js(sprintf("document.querySelector(\"%s\").click()",selector))
  until <- Sys.time()+20
  while (!length(setdiff(files(),prior)) && Sys.time()<until) Sys.sleep(.15)
  path <- setdiff(files(),prior)
  if (length(path)!=1) stop("Missing PNG for ",key,". ",app$get_js("Array.from(document.querySelectorAll('.pl-save-note')).map(x=>x.innerText).join(' ')"))
  bytes <- readBin(path,what="raw",n=24L)
  dim <- readBin(bytes[17:24],what="integer",size=4L,n=2L,endian="big")
  stopifnot(identical(as.integer(bytes[1:8]),c(137L,80L,78L,71L,13L,10L,26L,10L)),
            dim[1]>200,dim[2]>150,file.size(path)>1500)
  folder <- Sys.getenv("SCI_WALKTHROUGH")
  if (nzchar(folder)) file.copy(path,file.path(folder,paste0("export-",name,".png")),overwrite=TRUE)
  invisible(dim)
}
