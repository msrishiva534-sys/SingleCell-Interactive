# Run from the app root with Rscript --vanilla tests/e2e/test-normalization-guide.R.
# Test the new controls on both built-in panels with the ordinary background worker.
Sys.setenv(NOT_CRAN="true", no_proxy="127.0.0.1,localhost")
run <- function() {
  browser <- chromote::Chromote$new(browser=chromote::Chrome$new(args=c(
    chromote::default_chrome_args(),"--no-first-run","--disable-background-networking",
    "--use-angle=swiftshader","--enable-unsafe-swiftshader")))
  on.exit(browser$close())
  chromote::set_default_chromote_object(browser)
  app <- shinytest2::AppDriver$new(".", name="normalization-guide", width=1280, height=850,
                                    load_timeout=90000, timeout=160000)
  on.exit(app$stop(), add=TRUE, after=FALSE)
  part <- function(name, suffix) sprintf("document.querySelector('[data-nl=\"%s\"]')%s",name,suffix)
  read <- function(name) app$get_js(part(name,"?.innerText || ''"))
  view <- function() app$get_js("document.getElementById('explore-nl_view').innerText")
  change <- function(name, value) {
    app$run_js(sprintf("{ const el=%s; el.value='%s'; el.dispatchEvent(new Event('change',{bubbles:true})); }",
                       part(name, ""), value))
  }
  click <- function(name) app$run_js(part(name,".click()"))
  action <- function(x) {
    app$click(paste0("explore-",x), wait_=FALSE)
    cat('Clicked',x,'at',as.character(Sys.time()),'\n')
    if (x != 'nl_suggest') app$wait_for_idle()
  }
  expect <- function(needle, message=view, timeout=60) {
    end <- Sys.time()+timeout
    while (!grepl(needle, message(), fixed=TRUE)) {
      if (Sys.time()>end) stop("Missing ",needle,". Saw ",substr(message(),1,400))
      Sys.sleep(.2)
    }
  }
  open <- function(panel) {
    action(panel)
    app$set_inputs("explore-pill"="Normalize")
    app$wait_for_idle()
  }
  app$set_inputs(top="explore")
  open("pbmc1k")
  app$set_inputs("explore-nl_advanced"=TRUE)
  snapshot <- function(name) {
    root <- Sys.getenv("SCTERRAIN_SCREENSHOTS")
    if (!nzchar(root)) return(invisible(NULL))
    # Document coordinates are needed when selecting a control has scrolled the page.
    for (selector in c(".nl-guide-result",".nl-guide-input",".nl-main")) {
      rect <- app$get_js(sprintf("(() => {const r = document.querySelector('%s').getBoundingClientRect();
         return {x: r.left + window.scrollX, y: r.top + window.scrollY, width: r.width, height:r.height, scale:1};})()",selector))
      raw <- app$get_chromote_session()$Page$captureScreenshot(format="png",
        captureBeyondViewport=TRUE,clip=as.list(rect))
      writeBin(jsonlite::base64_dec(raw$data),file.path(root,paste0(name,selector,".png")))
    }
  }
  payload <- function(suffix) app$get_js(paste0("JSON.parse(document.querySelector('[data-landscape]').dataset.landscape)",suffix))
  trace <- function(id) app$run_js(sprintf("document.querySelector('[data-guide-method=\"%s\"]').click()",id))
  action("nl_suggest")
  expect("MOLECULE LOSS ONLY",timeout=115)
  stopifnot(app$get_js(part("order",".value"))=="both",app$get_js(part("stencil",".checked")),
            app$get_js(part("method",".value"))==payload(".guide.all.pick"))
  expect("Gold point",function() read("guideTrace"))
  at <- function() (as.integer(app$get_js(part("row",".value")))-1L)*8L+as.integer(app$get_js(part("col",".value")))
  trace("FT")
  contribution <- function(method) unlist(payload(paste0(".orders.both.contribution.",method)))
  stopifnot(at()==which.max(abs(contribution("FT")-contribution("Log10k"))))
  trace("Median")
  expect("median total",function()read("formula"))
  click("guideJump")
  stopifnot(app$get_js(part("method",".value"))==payload(".guide.all.pick"))
  snapshot("loss")
  cat("PASS linked recommendation, signed block contrast, median and return to suggestion\n")
  app$set_inputs("explore-nl_goal"="amount")
  app$wait_for_idle()
  stopifnot(!nzchar(view()))
  action("nl_suggest")
  expect("No choice from these counts alone",timeout=115)
  stopifnot(!app$get_js(part("stencil",".checked")))
  app$set_inputs("explore-nl_goal"="assay")
  app$wait_for_idle()
  action("nl_suggest")
  expect("completed measurement table")
  path <- tempfile(fileext=".tsv")
  on.exit(unlink(path),add=TRUE)
  app$get_download("explore-nl_template",filename=path)
  cat('Template download OK\n')
  tab <- read.delim(path,colClasses="character",na.strings=NULL,quote="")
  stopifnot(nrow(tab)==1064L,identical(names(tab),c("capture","barcode","measurement")))
  # Artificial measurements are UI fixtures only. Never interpret their scores biologically.
  tab$measurement <- sin(seq_len(nrow(tab)))
  write.table(tab[nrow(tab):1,],path,sep="\t",quote=FALSE,row.names=FALSE)
  app$upload_file("explore-nl_panel"=path)
  app$wait_for_idle()
  stopifnot(app$get_js("document.querySelector('.nl-guide-files .btn').getBoundingClientRect().height < 60"))
  app$set_inputs("explore-nl_sct"=TRUE)
  action("nl_suggest")
  expect("MEASURED ASSOCIATION AND LOSS",timeout=180)
  expect("Strongest measured association")
  stopifnot(payload(".guide.rank")==1L, payload(".guide.sct"),payload(".guide.all.genes")==13863L)
  stopifnot(!grepl(tab$barcode[10],app$get_js("document.querySelector('[data-landscape]').dataset.landscape"),fixed=TRUE))
  trace("Active")
  expect("SCTransform",function()read("formula"))
  stopifnot(is.finite(as.numeric(payload(".guide.all.association.Active"))))
  snapshot("measurement")
  app$set_inputs("explore-nl_adjust"=TRUE)
  app$wait_for_idle()
  stopifnot(!nzchar(view()))
  tab$capture <- "wrong"
  write.table(tab,path,sep="\t",quote=FALSE,row.names=FALSE)
  app$upload_file("explore-nl_panel"=path)
  app$wait_for_idle()
  action("nl_suggest")
  expect("capture does not match")
  open("pbmc")
  app$set_inputs("explore-nl_goal"="loss","explore-nl_sct"=FALSE)
  action("nl_suggest")
  expect("confirmed UMI")
  stopifnot(!grepl("MOLECULE LOSS ONLY",view(),fixed=TRUE))
  cat("PASS independent TSV, SCT v2, changed controls, rejection and unknown units\n")
}
run()
