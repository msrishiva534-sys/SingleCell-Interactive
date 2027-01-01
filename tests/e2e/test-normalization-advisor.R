# Rscript --vanilla tests/e2e/test-normalization-advisor.R
# Exercise real Shiny bindings, local workers, uploads and target echoes in Chrome.
Sys.setenv(NOT_CRAN="true",no_proxy="127.0.0.1,localhost")
if(nzchar(Sys.getenv("ADVISOR_SCREENSHOTS"))) options(chromote.timeout.command=60)
run <- function(){
  copy <- tempfile("advisor-browser-")
  stopifnot(dir.create(copy),all(file.copy(c("app.R","R","www","data","tools"),copy,recursive=TRUE)))
  browser <- chromote::Chromote$new(browser=chromote::Chrome$new(args=c(
    chromote::default_chrome_args(),"--no-first-run","--disable-background-networking",
    "--use-angle=swiftshader","--enable-unsafe-swiftshader")))
  on.exit(browser$close())
  chromote::set_default_chromote_object(browser)
  app <- shinytest2::AppDriver$new(copy,name="advisor",width=1366,height=950,
                                    load_timeout=90000,timeout=120000)
  on.exit(app$stop(),add=TRUE,after=FALSE)
  text <- function(id) app$get_js(sprintf("document.getElementById('explore-%s')?.innerText || ''",id))
  visible <- function(id) isTRUE(app$get_js(sprintf(
    "!!document.getElementById('explore-%s')?.getClientRects().length",id)))
  value <- function(id) app$get_value(input=paste0("explore-",id))
  tab <- function(name) app$set_inputs("explore-pill"=name)
  click <- function(id){
    if (!visible(id)) stop("Hidden control ",id," in ",text("adv_panel"))
    app$click(paste0("explore-",id),wait_=FALSE)
    app$wait_for_idle()
  }
  wait <- function(id,needle,timeout=90){
    end <- Sys.time()+timeout
    while (!grepl(needle,text(id),fixed=TRUE)) {
      if (Sys.time()>end) stop("Missing ",needle," in ",id,". Saw ",substr(text(id),1,600))
      Sys.sleep(.2)
    }
  }
  shot <- function(name,selector="#explore-adv_panel"){
    root <- Sys.getenv("ADVISOR_SCREENSHOTS")
    if (!nzchar(root)) return(invisible(NULL))
    rect <- app$get_js(sprintf("(() => {const r = document.querySelector('%s').getBoundingClientRect();
      return {x:r.left+scrollX,y:r.top+scrollY,width:r.width,height:r.height,scale:1};})()",selector))
    raw <- app$get_chromote_session()$Page$captureScreenshot(format="png",captureBeyondViewport=TRUE,clip=as.list(rect))
    writeBin(jsonlite::base64_dec(raw$data),file.path(root,paste0(name,".png")))
  }
  app$set_inputs(top="explore")
  click("pbmc1k")
  tab("Normalize")
  app$set_inputs("explore-adv_goal"="major","explore-adv_composition"="mixed","explore-adv_context"="within")
  wait("adv_profile","1,064")
  wait("adv_choice","Pearson θ = 100")
  cases <- function(needle) {
    wait("adv_why",needle,12)
    stopifnot(all(vapply(c("When it can help","When it can mislead","What to check","Illustrations only"),
      function(s) grepl(s,text("adv_why"),fixed=TRUE),logical(1))))
  }
  cases("B cells from T cells")
  stopifnot(visible("adv_panel"),!visible("adv_preview"),!visible("rp_apply"),
     !grepl("θ = 10[^0]",text("adv_choice")),grepl("33,538",text("adv_profile")))
  shot("major")
  app$set_window_size(390,844)
  stopifnot(app$get_js("(() => {const e=document.getElementById('explore-adv_panel');return e.scrollWidth<=e.clientWidth+1;})()"))
  shot("narrow")
  app$set_window_size(1366,950)
  app$set_inputs("explore-adv_choice"="log1k")
  cases("GP9")
  click("adv_see")
  wait("nl_view","Read-only comparison")
  method <- function() app$get_js("document.querySelector('[data-nl=method]').value")
  stopifnot(method()=="Log1k",!visible("adv_preview"))
  stopifnot(app$get_js("document.querySelector('[data-nl=canvas]').getAttribute('aria-label').includes('group average divided by map average')"))
  shot("terrain-live",".nl-main")
  stopifnot(!visible("nl_terrain"),!visible("nl_suggest"),visible("nl_advanced"))
  panelCount <- function() app$get_js("document.querySelectorAll('.nl-stencil-panel').length")
  stopifnot(panelCount()==4, app$get_js("document.querySelectorAll('.nl-tile[aria-current]').length") == 4)
  charts <- function() app$get_js("Array.from(document.querySelectorAll('.nl-stencil-canvas')).map(c =>
    c.getContext('2d').getImageData(0,0,c.width,c.height).data.reduce((s,v,i)=>s+(i%61)*v,0))")
  stopifnot(app$get_js("Array.from(document.querySelectorAll('.nl-stencil-canvas')).every(el=>
    el.clientWidth > 0 && el.getAttribute('aria-label').includes('X gene groups, Y cell groups, Z '))"),
    app$get_js("document.querySelector('[data-layer=Pearson100] canvas').getAttribute('aria-label').includes('Z mean residual')"))
  # PBMC reference values were independently evaluated over 133 × 1,732
  # selected pairs and 1,064 × 13,863 displayed pairs, including zeros.
  readout <- function(layer,field) app$get_js(sprintf(
    "document.querySelector('[data-layer=%s] .nl-stencil-%s').textContent",layer,field))
  stopifnot(readout("raw","value")=="1.746 counts",readout("raw","reference")=="0.583 counts",
    readout("raw","ratio")=="2.994× map average",readout("Log1k","reference")=="0.04016 log",
    readout("Log1k","ratio")=="5.234× map average",readout("Pearson100","reference")=="0",
    readout("Pearson100","ratio")=="Below expected")
  toggle_blocks <- function(){
    app$run_js("document.querySelector('#explore-nl_blocks summary').click()")
    app$wait_for_idle()
  }
  toggle_blocks()
  stopifnot(app$get_js("document.querySelectorAll('[data-nl=blockGrid] td button').length")==64,
    grepl("12,132–13,863",text("nl_blocks"),fixed=TRUE),
    grepl("row 1, column 19",text("nl_blocks"),fixed=TRUE),
    app$get_js("document.querySelector('[data-nl=blockGrid] [aria-current]').innerText")=="402,103")
  shot("matrix-blocks","#explore-nl_blocks")
  app$run_js("document.querySelectorAll('[data-nl=blockGrid] td button')[0].click()")
  stopifnot(app$get_js("document.querySelector('[data-nl=col]').value")=="1",
    app$get_js("document.querySelector('[data-nl=perCell]').textContent")=="1,064 counts ÷ 133 cells ≈ 8",
    grepl("gene j = 1,196",text("nl_blocks"),fixed=TRUE))
  app$run_js("document.querySelector('[data-nl=blockGrid] [aria-current]').dispatchEvent(new KeyboardEvent('keydown',{key:'ArrowRight',bubbles:true}))")
  stopifnot(app$get_js("document.querySelector('[data-nl=col]').value")=="2",
    app$get_js("document.querySelector('[data-nl=blockGrid] [aria-current]').innerText")=="2,610",
    app$get_js("Array.from(document.querySelectorAll('.nl-mini-map')).every(e=>e.children[1].getAttribute('aria-current')==='true')"))
  app$run_js("document.querySelectorAll('[data-nl=blockGrid] td button')[7].click()")
  toggle_blocks()
  cat("PASS 64 raw blocks, ranges, entry positions, linked clicks and arrow keys\n")
  shot("stencils-3d",".nl-stencils")
  calc <- function() text("nl_calc")
  open_math <- function(layer,field="value"){
    app$run_js(sprintf("document.querySelector('[data-layer=%s] .nl-stencil-%s').click()",layer,field))
    stopifnot(app$get_js("document.getElementById('explore-nl_math').open"))
  }
  close_math <- function(){
    app$run_js("document.querySelector('#explore-nl_math [data-pl-close]').click()")
    stopifnot(!app$get_js("document.getElementById('explore-nl_math').open"))
  }
  check_math <- function(values) {
    for (value in values) if (!grepl(value,calc(),fixed=TRUE)) stop("Missing ",value," in ",calc())
  }
  stopifnot(!app$get_js("document.getElementById('explore-nl_math').open"),
    grepl("Counts per cell in this block",text("nl_view"),fixed=TRUE),
    app$get_js("document.querySelector('[data-nl=perCell]').textContent")=="402,103 counts ÷ 133 cells ≈ 3,023.33",
    app$get_js("document.querySelector('[data-nl=perPair]').textContent")=="3,023.33 ÷ 1,732 genes ≈ 1.74557")
  open_math("raw")
  check_math(c("Counts per cell in this block","Counts per gene per cell","139,097 entries with 0",
    "49,123 entries with 1","42,136 entries with 2 or more","0 + 49,123 + 352,980 = 402,103",
    "8,598,676 ÷ (1,064 × 13,863)","8,607,417 counts","1.74557 counts ÷ 0.582952 counts ≈ 2.994×",
    "ln(1 + 1,000 × count ÷ cell total)","48,422.62 ÷ 133 cells ≈ 364.08",
    "364.08 ÷ 1,732 genes ≈ 0.210208","1,000 × 1 ÷ 1,588 ≈ 0.629723","ln(1 + 0.629723) ≈ 0.48841",
    "0 + 11,788.85 + 36,633.77 ≈ 48,422.62","gene j = 12,150","row 1, column 19","xᵢⱼ = 1",
    "0.210208 log ÷ 0.0401632 log ≈ 5.234×",
    "Dividing cancels those units"))
  stopifnot(app$get_js("document.querySelector('#explore-nl_math [data-pl-copy]').dataset.plCopy==='explore-nl_calc'"))
  shot("counts-math","#explore-nl_math")
  shot("counts-and-charts",".nl-stencils")
  matrix_trace <- function(){
    app$run_js("document.getElementById('explore-nl_trace').open=true")
    wait("nl_entry_view","Imported RNA matrix",20)
    stopifnot(!grepl("Saved size factor",text("nl_entry_view"),fixed=TRUE))
  }
  matrix_trace()
  stopifnot(grepl("402,103",text("nl_entry_view"),fixed=TRUE),
            grepl("1,588 counts",text("nl_entry_view"),fixed=TRUE),
            grepl("1 count.",text("nl_entry_view"),fixed=TRUE))
  shot("trace-raw","#explore-nl_trace")
  app$run_js("document.getElementById('explore-nl_trace').open=false")
  cat("PASS Advisor block identifies its imported entry, full depth and raw total before a fit\n")
  toggle_logs <- function() app$run_js("document.querySelector('.nl-log-compare summary').click()")
  toggle_logs()
  check_math(c("0.4884100138","1.987494717","48,422.62114","171,625.1692","0.2102077703","0.7450431906",
    "2,713,473.416","592,416.35","5.233841673×","4.049997264×"))
  shot("logs-compare",".nl-log-compare")
  open_math("Log10k")
  check_math(c("10,000 × 1 ÷ 1,588 ≈ 6.29723","ln(1 + 6.29723) ≈ 1.98749",
    "0 + 63,869.83 + 107,755.3 ≈ 171,625.2","1,290.41 ÷ 1,732 genes ≈ 0.745043"))
  stopifnot(app$get_js("document.querySelector('.nl-log-compare').open"))
  toggle_logs()
  shot("counts-log10k","#explore-nl_math")
  close_math()
  open_math("Pearson100","reference")
  check_math(c("expected² ÷ 100","±√1,064","-0.02253 residual units","Zero is the reference",
    "562 ÷ 8,607,417","0.1036845316","0.3221677148","2.782139325","32 residuals were limited",
    "139,097 raw zeros","-97,656.71001","30,280.35953","62,187.18501",
    "73,060 above + 157,296 below + 0 at expectation = 230,356",
    "109,091.5078 − 114,280.6733 ≈ -5,189.165464",
    "-5,189.165464 ÷ 133 cells ≈ -39.01628168","-39.01628168 ÷ 1,732 genes ≈ -0.02252672153"))
  stopifnot(app$get_js("!document.querySelector('.nl-log-compare')"))
  stopifnot(!grepl("Normalized height",calc(),fixed=TRUE))
  shot("counts-pearson","#explore-nl_math")
  open_math("Log1k","ratio")
  stopifnot(method()=="Log1k",!grepl("Pearson height",calc(),fixed=TRUE))
  close_math()
  cat("PASS raw count categories, counts per cell in this block, counts per gene per cell and signed math\n")
  height_mode <- function(actual) {
    part <- if (actual) "actualHeight" else "relativeHeight"
    app$run_js(sprintf("document.querySelector('[data-nl=%s]').click()",part))
    app$wait_for_idle()
    stopifnot(app$get_js(sprintf("document.querySelector('[data-nl=%s]').getAttribute('aria-pressed')==='true'",part)))
  }
  field <- function(part) app$get_js(sprintf("document.querySelector('[data-nl=%s]').value",part))
  selection <- function() sapply(c("row","col","order","method","stencilAngle","angle","lift"),field)
  original <- selection()
  relative <- unlist(charts())
  height_mode(TRUE)
  native <- unlist(charts())
  # Chromium's canvas readback can switch rasterizers after a redraw.
  # Check the numerical outputs exactly and allow minor edge antialiasing changes.
  close_pixels <- function(a,b) all(a>0 & abs(a-b)/a<.01)
  stopifnot(identical(original,selection()),all(relative[1:3]!=native[1:3]),close_pixels(relative[4],native[4]),
    readout("Pearson100","ratio")=="Below expected",readout("Pearson100","reference")=="0",
    readout("raw","reference")=="0.583 counts",readout("Log1k","value")=="0.2102 log",
    app$get_js("document.querySelector('[data-layer=raw] .nl-stencil-ratio').hidden"),
    app$get_js("document.querySelector('[data-layer=raw] canvas').getAttribute('aria-label').includes('Z mean count')"),
    app$get_js("document.querySelector('[data-layer=Log1k] canvas').getAttribute('aria-label').includes('Z mean log value')"),
    app$get_js("document.querySelector('[data-nl=canvas]').getAttribute('aria-label').includes('Stencil mean log value')"),
    app$get_js("document.querySelector('[data-nl=arrange]').hidden"))
  shot("stencils-actual",".nl-stencils")
  shot("terrain-actual",".nl-main")
  open_math("Log1k")
  check_math(c("1.746 counts per gene per cell","0.2102 log per gene per cell","Actual average"))
  stopifnot(!grepl("2.994×",calc(),fixed=TRUE))
  shot("counts-actual","#explore-nl_math")
  height_mode(FALSE)
  check_math(c("2.994×","5.234×"))
  close_math()
  stopifnot(identical(original,selection()),close_pixels(relative,unlist(charts())),
    readout("raw","ratio")=="2.994× map average",readout("Log1k","ratio")=="5.234× map average",
    readout("Pearson100","ratio")=="Below expected")
  app$run_js("document.querySelector('[data-nl=overlay]').click()")
  height_mode(TRUE)
  height_mode(FALSE)
  stopifnot(field("lift")=="0",app$get_js("document.querySelector('[data-nl=overlay]').getAttribute('aria-pressed')==='true'"))
  app$run_js("document.querySelector('[data-nl=stack]').click()")
  cat("PASS actual and relative heights, signed invariance, fixed selection and overlay restoration\n")
  app$run_js("document.querySelector('[data-layer=Log10k] canvas').scrollIntoView({block:'center'})")
  rect <- app$get_js("document.querySelector('[data-layer=Log10k] canvas').getBoundingClientRect().toJSON()")
  mouse <- app$get_chromote_session()$Input
  gesture <- function(dx) {
    x <- rect$x+(rect$width+29)/2
    y <- rect$y+rect$height-32
    mouse$dispatchMouseEvent(type="mousePressed",x=x,y=y,button="left",buttons=1,clickCount=1)
    if (dx) mouse$dispatchMouseEvent(type="mouseMoved",x=x+dx,y=y,button="left",buttons=1)
    mouse$dispatchMouseEvent(type="mouseReleased",x=x+dx,y=y,button="left",buttons=0,clickCount=1)
    app$wait_for_idle()
  }
  gesture(0)
  stopifnot(method()=="Log10k",app$get_js("document.querySelector('[data-nl=col]').value")=="1")
  stopifnot(readout("raw","value")!="1.746 counts",readout("raw","reference")=="0.583 counts")
  cat("PASS group and map averages, relative height and a separate signed residual reference\n")
  before <- unlist(charts())
  label <- app$get_js("document.querySelector('[data-nl=stencilFocus]').textContent")
  gesture(-55)
  stopifnot(all(before!=unlist(charts())), label==app$get_js("document.querySelector('[data-nl=stencilFocus]').textContent"))
  app$run_js("document.querySelector('[data-nl=stencilFlat]').click()")
  stopifnot(app$get_js("Array.from(document.querySelectorAll('.nl-map-frame')).every(el=>el.clientWidth>0)"))
  cat("PASS labeled 3D stencil views, direct selection, synchronized drag, stable pin and top-down switch\n")
  shot("stencils",".nl-stencils")
  rotated <- selection()
  height_mode(TRUE)
  stopifnot(identical(rotated,selection()),app$get_js("document.querySelector('[data-layer=raw] .nl-flat-z').innerText==='Z · Mean count'"))
  shot("stencils-actual-flat",".nl-stencils")
  height_mode(FALSE)
  stopifnot(identical(rotated,selection()),app$get_js("document.querySelector('[data-layer=raw] .nl-flat-z').innerText.includes('× map avg.')"))

  app$run_js("document.querySelectorAll('[data-layer=Pearson100] .nl-tile')[25].click()")
  stopifnot(method()=="Pearson100",app$get_js("document.querySelector('[data-nl=row]').value")=="4",
    app$get_js("document.querySelector('[data-nl=col]').value")=="2",
    app$get_js("Array.from(document.querySelectorAll('.nl-mini-map')).every(e=>e.children[25].getAttribute('aria-current')==='true')"))
  shot("stencils-pinned",".nl-stencils")
  app$run_js("document.querySelectorAll('[data-layer=raw] .nl-tile')[25].dispatchEvent(new KeyboardEvent('keydown',{key:'ArrowRight',bubbles:true}))")
  stopifnot(app$get_js("document.querySelector('[data-nl=col]').value")=="3")
  app$set_window_size(390,844)
  app$wait_for_idle()
  shot("stencils-mobile",".nl-stencils")
  stopifnot(app$get_js("(() => {const e=document.querySelector('.nl-stencils');return e.scrollWidth<=e.clientWidth+1;})()"))
  app$run_js("document.querySelector('[data-nl=stencil3d]').click()")
  app$wait_for_idle()
  shot("stencils-mobile-3d",".nl-stencils")
  toggle_blocks()
  stopifnot(app$get_js("Array.from(document.querySelectorAll('.nl-blocks,.nl-block-grid,.nl-stencils')).every(e=>e.scrollWidth<=e.clientWidth+1)"),
    grepl("Cell group 4",text("nl_blocks"),fixed=TRUE),grepl("Gene group 3",text("nl_blocks"),fixed=TRUE))
  shot("matrix-mobile","#explore-nl_blocks")
  toggle_blocks()
  open_math("Log10k")
  check_math(c("Cell group 4 · gene group 3","ln(1 + 10,000 × count ÷ cell total)","8,598,676"))
  stopifnot(!grepl("402,103 counts",calc(),fixed=TRUE))
  shot("counts-mobile","#explore-nl_math")
  toggle_logs()
  stopifnot(app$get_js("Array.from(document.querySelectorAll('.nl-log-compare, .nl-log-compare table, .nl-log-compare td')).every(e=>e.scrollWidth<=e.clientWidth+1)"))
  shot("logs-mobile",".nl-log-compare")
  height_mode(TRUE)
  stopifnot(!grepl("Relative height · block average",calc(),fixed=TRUE))
  toggle_logs()
  check_math(c("Cell group 4 · gene group 3","Actual average"))
  shot("counts-mobile-actual","#explore-nl_math")
  stopifnot(app$get_js("Array.from(document.querySelectorAll('.nl-stencils, .nl-count-math, .nl-stencil-panel, .nl-count-math dd')).every(e=>e.scrollWidth<=e.clientWidth+1)"))
  close_math()
  shot("stencils-mobile-actual",".nl-stencils")
  height_mode(FALSE)
  stopifnot(all(unlist(charts())>0))
  stopifnot(app$get_js("(() => {const e=document.querySelector('.nl-stencils');return e.scrollWidth<=e.clientWidth+1;})()"))
  app$set_window_size(1366,950)
  cat("PASS four maps, interactive pins, keyboard and phone width\n")

  # Independent browser controls can drift from the last Advisor choice. Re-open
  # the requested method from the cached summary without changing the analysis.
  app$run_js("(() => { const el=document.querySelector('[data-nl=method]'); el.value='Log10k'; el.dispatchEvent(new Event('change',{bubbles:true})); })()")
  stopifnot(method()=="Log10k",app$get_js("document.querySelector('[data-nl=col]').value")=="3")
  click("adv_see")
  app$wait_for_idle()
  stopifnot(method()=="Log1k",app$get_js("document.querySelector('[data-nl=cross]').hidden"))
  app$set_inputs("explore-nl_advanced"=TRUE)
  stopifnot(visible("nl_terrain"),visible("nl_suggest"))
  app$set_inputs("explore-nl_advanced"=FALSE)
  stopifnot(!visible("nl_terrain"),!visible("nl_suggest"),method()=="Log1k")
  cat("PASS exact overlay on reopen, research opt-in leaves Advisor views intact\n")
  # Hiding and restoring a goal can re-mount the same cached map. The first
  # trace on the new mount must never accept the old block's cached response.
  trace_key <- function() app$get_js("document.querySelector('#explore-nl_entry_view [data-entry-key]:not([hidden])')?.dataset.entryKey || ''")
  open_math("raw")
  matrix_trace()
  first_key <- trace_key()
  stopifnot(nzchar(first_key))
  app$set_inputs("explore-adv_goal"="rare")
  wait("adv_choice","Freeman–Tukey 10,000")
  stopifnot(!nzchar(text("nl_view")))
  app$set_inputs("explore-adv_goal"="major")
  wait("nl_view","Read-only comparison")
  app$run_js("document.querySelectorAll('[data-nl=blockGrid] td button')[0].click()")
  open_math("raw")
  matrix_trace()
  wait("nl_entry_view","gene group 1 ·",12)
  stopifnot(nzchar(trace_key()),trace_key()!=first_key,sub("/.*","",trace_key())==sub("/.*","",first_key))
  close_math()
  cat("PASS remounted map assigns a fresh trace to the new block on the same data\n")
  app$set_inputs("explore-adv_goal"="rare")
  wait("adv_choice","Freeman–Tukey 10,000")
  shot("rare")
  stopifnot(!nzchar(text("nl_view")))
  app$set_inputs("explore-adv_choice"="FT10k")
  cases("antibody genes")
  click("adv_see")
  wait("nl_view","Read-only comparison")
  stopifnot(method()=="FT",panelCount()==4)
  shot("stencils-rare-live",".nl-stencils")
  open_math("FT")
  check_math(c("√s + √(s + 1) − 1","Counts per cell in this block","Normalized height"))
  height_mode(TRUE)
  check_math(c("FT per gene per cell"))
  height_mode(FALSE)
  close_math()
  cat("PASS bundled PBMC 1k and background profile, goal-specific choices before PCA\n")
  app$set_inputs("explore-adv_mode"="example","explore-ex_donor"="MS_3","explore-ex_reference"="opposite")
  wait("ex_profile","4,520")
  stopifnot(!visible("adv_see"),!visible("nl_start"),!visible("rp_panel"),
            !nzchar(text("ex_results")),!grepl("0.5773",text("ex_profile")))
  click("ex_reveal")
  wait("ex_results","0.0165")
  stopifnot(grepl("0.5773",text("ex_results")),grepl("missed",text("ex_results")))
  shot("archive")
  app$set_inputs("explore-ex_goal"="rare")
  wait("ex_profile","6,121")
  stopifnot(!nzchar(text("ex_results")))
  click("ex_reveal")
  wait("ex_results","0.8647")
  stopifnot(grepl("0.7220",text("ex_results")))
  shot("archive-rare")
  app$set_inputs("explore-adv_mode"="live")
  wait("adv_profile","1,064")
  stopifnot(visible("nl_start"),visible("rp_panel"),method()=="FT",value("adv_choice")=="FT10k")
  cat("PASS separate archive, reveal required, misses and rare recall, cleared on case change\n")

  # Keep the real PBMC 1k defaults. Cancel a background comparison, then
  # finish a Pearson preview with the one-gene lesson deliberately set to 10.
  click("fit")
  wait("fit_status","Ready",150)
  initial <- text("fit_status")
  tab("Neighbors")
  click("gr_build")
  wait("gr_status","directed links")
  tab("Normalize")
  app$set_inputs("explore-adv_goal"="major","explore-md_theta"=10)
  app$set_inputs("explore-adv_choice"="pearson")
  cases("CD79A")
  cat("PASS method-specific benefits, limitations and checks for all Advisor choices\n")
  stopifnot(visible("adv_preview"))
  app$click("explore-adv_preview",wait_=FALSE)
  end <- Sys.time()+30
  while (!visible("adv_stop") && Sys.time()<end) Sys.sleep(.05)
  click("adv_stop")
  wait("adv_trials","Cancelled")
  stopifnot(!visible("rp_apply"),identical(initial,text("fit_status")))
  click("adv_preview")
  wait("rp_status","Preview ready",120)
  wait("adv_trials","Pearson θ = 100")
  stopifnot(visible("rp_apply"),value("rp_change")=="pearson",value("adv_choice")=="pearson",
            identical(initial,text("fit_status")))
  # Reading an explanation must not close a pending preview, recompute
  # the active analysis, or change the preview the user is considering.
  for (part in c("check","purpose")) {
    app$run_js(sprintf("document.getElementById('explore-why_normalize_%s').click()",part))
    stopifnot(visible(paste0("why_normalize_",part,"_panel")),visible("rp_apply"),
              grepl("Preview ready",text("rp_status"),fixed=TRUE),value("rp_change")=="pearson",
              identical(initial,text("fit_status")))
  }
  cat("PASS explanation subtabs preserve an unadopted preview and the active baseline\n")
  shot("pbmc-preview")
  click("nl_preview")
  wait("nl_view","Read-only preview stencil",150)
  stopifnot(app$get_js("document.querySelector('[data-nl=method]').selectedOptions[0].textContent==='Preview · Pearson θ = 100'"),
            visible("rp_apply"),identical(initial,text("fit_status")))
  app$run_js("document.querySelector('#explore-nl_math summary').click()")
  check_math(c("Gene share across all retained cells","8,607,417","Saved residual","±√1,064","Sum of signed residuals"))
  shot("preview-math-pearson","#explore-nl_math")
  cat("PASS read-only analytic preview uses saved θ = 100, retained count denominator and fitted clipping bounds\n")
  # Leave and return with a completed live preview. It must remain inspectable
  # and must never appear beneath an archived donor's outcome.
  app$set_inputs("explore-adv_mode"="example")
  stopifnot(!visible("rp_apply"),!visible("adv_trials"),!visible("nl_start"))
  app$set_inputs("explore-adv_mode"="live")
  wait("rp_status","Preview ready")
  stopifnot(visible("rp_apply"),value("rp_change")=="pearson",identical(initial,text("fit_status")))
  app$run_js("document.getElementById('explore-rp_manifest').closest('details').open=true")
  export <- jsonlite::read_json(app$get_download("explore-rp_manifest",filename=tempfile(fileext=".json")))
  exported <- export[[length(export)]]
  stopifnot(exported$draft=="pearson",exported$theta==100,
    abs(exported$clip-sqrt(1064))<1e-9,is.null(exported$features))
  cat("PASS browser settings download reports actual clipping and theta and omits gene IDs\n")

  app$run_js("document.querySelector('#explore-adv_trials a.adv-link').click()")
  stopifnot(app$get_js("document.getElementById('explore-rp_panel').getBoundingClientRect().top < innerHeight"))
  click("adv_keep")
  stopifnot(!visible("rp_apply"),identical(initial,text("fit_status")))
  cat("PASS full PBMC 1k defaults, actual worker cancellation, Pearson preview, keep and unchanged current fit\n")

  # A second suggested setting adds a bar for the same frozen reference.
  # Only the latest matching preview can be selected for named adoption.
  app$set_inputs("explore-adv_choice"="log1k")
  click("adv_preview")
  wait("rp_status","Preview ready",120)
  wait("adv_trials","Review Log 1,000")
  stopifnot(identical(initial,text("fit_status")),value("rp_change")=="log1k",
            grepl("Pearson θ = 100",text("adv_trials"),fixed=TRUE),
            app$get_js("document.querySelectorAll('#explore-adv_trials meter').length===2"),
            app$get_js("document.querySelectorAll('#explore-adv_trials a.adv-link').length===1"))
  shot("pbmc-two-previews")
  click("adv_keep")
  stopifnot(!visible("rp_apply"),identical(initial,text("fit_status")))
  cat("PASS Log 1,000 and Pearson bars coexist on the same baseline, with one matching preview link\n")
  app$set_inputs("explore-adv_goal"="de","explore-adv_design"="yes","explore-adv_specimen"="nuclei")
  # Upload through the normal file input. The panel is a test fixture for controls.
  app$upload_file("explore-files"=normalizePath("data/examples/pbmc_small.tsv.gz"))
  app$wait_for_idle()
  stopifnot(value("adv_design")=="unsure",value("adv_specimen")=="unsure",
            value("adv_composition")=="unsure",value("adv_context")=="unsure")
  app$set_inputs("explore-adv_goal"="major","explore-units"="umi","explore-correction"="no","explore-raw_ok"=TRUE)
  tab("Normalize")
  wait("adv_answer","empty droplets")
  stopifnot(!visible("adv_preview"))
  app$set_inputs("explore-filtered"="filtered","explore-units"="reads","explore-raw_ok"=TRUE)
  stopifnot(!visible("adv_panel"))
  app$set_inputs("explore-units"="other")
  stopifnot(!visible("adv_panel"))
  app$set_inputs("explore-units"="unknown")
  tab("Normalize")
  wait("adv_answer","Check the data source")
  stopifnot(!visible("adv_preview"))
  app$set_inputs("explore-units"="umi","explore-correction"="no","explore-target_rule"="median",
                 "explore-target_fixed"=6300,"explore-nfeat"=5,"explore-npc"=3)
  wait("adv_profile","80 × 230")
  click("nl_start")
  wait("nl_view","What went into these numbers?",30)
  app$run_js("document.getElementById('explore-nl_math').open=true")
  matrix_trace()
  wait("nl_entry_view","TSV line",10)
  shot("trace-upload","#explore-nl_trace")
  app$run_js("document.getElementById('explore-nl_trace').open=false")
  cat("PASS uploaded TSV example links to an imported matrix row, column, source line and field\n")
  app$set_inputs("explore-adv_goal"="marker","explore-adv_intent"="group")
  app$set_inputs("explore-adv_marker"="GP9")
  wait("adv_markers","GP9")
  click("fit")
  wait("fit_status","Ready")
  wait("adv_markers","outside the grouping list")
  click("adv_show")
  stopifnot(value("pill")=="Trace a gene",value("gene")=="GP9")
  tab("Neighbors")
  app$set_inputs("explore-gr_npcs"=2,"explore-gr_k"=5,"explore-gr_metric"="cosine")
  click("gr_build")
  wait("gr_status","400 directed links")
  tab("Clusters")
  click("cl_run")
  tab("Normalize")
  wait("adv_markers","outside the grouping list")
  click("adv_feature")
  wait("adv_feature_status","Complete")
  stopifnot(grepl("5 → 6",text("adv_feature_status")),!visible("rp_apply"))
  shot("gp9")
  cat("PASS upload guards, GP9 trace and feature-only comparison on a frozen five-gene fit\n")

  app$set_inputs("explore-adv_goal"="major","explore-adv_choice"="log1k")
  # Input updates from changing goal may select the first candidate. Set the final radio explicitly.
  app$set_inputs("explore-adv_choice"="log1k")
  click("adv_preview")
  wait("adv_trials","Live previews")
  wait("rp_status","Preview ready")
  stopifnot(value("adv_choice")=="log1k",value("rp_change")=="log1k",visible("rp_apply"),value("target_rule")=="median",value("target_fixed")==6300)
  shot("preview")
  app$set_inputs("explore-rp_change"="log10k")
  stopifnot(!visible("rp_apply"))
  app$set_inputs("explore-rp_change"="log1k","explore-rp_name"="Log test")
  click("rp_apply")
  wait("rp_active","Log test")
  wait("adv_choice","Log 1,000 · current")
  stopifnot(value("target_fixed")==1000,value("target_rule")=="fixed",!visible("rp_apply"))
  click("rp_return")
  wait("adv_answer","Median-depth")
  stopifnot(value("target_rule")=="median",value("target_fixed")==6300)
  app$set_inputs("explore-adv_goal"="rare")
  app$set_inputs("explore-adv_choice"="FT10k")
  click("adv_preview")
  wait("rp_status","Preview ready")
  stopifnot(value("adv_choice")=="FT10k",value("rp_change")=="FT10k",value("target_rule")=="median")
  app$set_inputs("explore-rp_name"="FT test")
  click("rp_apply")
  wait("rp_active","FT test")
  wait("adv_choice","Freeman–Tukey 10,000 · current")
  stopifnot(value("target_fixed")==10000,value("target_rule")=="fixed")
  click("rp_return")
  wait("adv_answer","Median-depth")
  stopifnot(value("target_fixed")==6300,value("target_rule")=="median")
  cat("PASS fixed log and FT with nonmatching active depth, draft guard, named use and exact sidebar rollback\n")
  app$set_inputs("explore-adv_choice"="FT10k")
  click("adv_see")
  wait("nl_view","Read-only comparison")
  stopifnot(app$get_js("document.querySelector('[data-nl=method]').value")=="FT",
            app$get_js("document.querySelector('[data-nl=stencil]').checked"),
            app$get_js("Array.from(document.querySelector('[data-nl=method]').options).map(o=>o.value).join(',')")=="Log1k,Log10k,FT",
            !grepl("Pearson θ 10",text("nl_view"),fixed=TRUE),
            value("target_rule")=="median")
  shot("terrain",".nl-main")
  stopifnot(panelCount()==4, app$get_js("document.querySelector('[data-nl=residualKey]').hidden"))
  shot("stencils-rare",".nl-stencils")
  app$set_inputs("explore-adv_goal"="marker","explore-adv_intent"="group")
  click("adv_add")
  stopifnot("GP9" %in% value("include_genes"))
  click("fit")
  wait("adv_markers","Added by Always include")
  app$set_inputs("explore-adv_goal"="absolute")
  wait("adv_answer","calibration")
  stopifnot(!visible("adv_preview"))
  app$set_inputs("explore-adv_goal"="de","explore-adv_design"="no")
  wait("adv_answer","independent donors")
  click("adv_de_open")
  stopifnot(value("pill")=="Differential expression",value("de_mode")=="conditions")
  cat("PASS read-only scTerrain method, Always include, calibrated RNA and donor-specific guidance\n")
  click("pbmc")
  tab("Normalize")
  app$set_inputs("explore-adv_goal"="major")
  wait("adv_answer","Check the data source")
  app$set_inputs("explore-adv_goal"="marker","explore-adv_marker"="GP9")
  wait("adv_markers","GP9")
  stopifnot(grepl("9 (11.2%",text("adv_markers"),fixed=TRUE),!visible("adv_preview"))
  cat("PASS bundled 80-cell marker teaching panel with unknown correction history\n")
}
run()
