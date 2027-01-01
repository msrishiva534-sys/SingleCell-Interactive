# Rscript --vanilla tests/e2e/test-step-motivation.R
# Check actual navigation in Chrome. Local explanation buttons must never
# change Shiny inputs, launch an analysis, or hide the controls for a step.
Sys.setenv(NOT_CRAN="true",no_proxy="127.0.0.1,localhost")
run <- function() {
  copy <- tempfile("motivation-browser-")
  stopifnot(dir.create(copy),all(file.copy(c("app.R","R","www","data","tools"),copy,recursive=TRUE)))
  browser <- chromote::Chromote$new(browser=chromote::Chrome$new(args=c(
    chromote::default_chrome_args(),"--no-first-run","--disable-background-networking",
    "--use-angle=swiftshader","--enable-unsafe-swiftshader")))
  on.exit(browser$close())
  chromote::set_default_chromote_object(browser)
  app <- shinytest2::AppDriver$new(copy,name="step-motivation",width=1366,height=950,
                                   load_timeout=90000,timeout=90000)
  on.exit(app$stop(),add=TRUE,after=FALSE)
  shot <- function(name,first,last=first) {
    root <- Sys.getenv("ADVISOR_SCREENSHOTS")
    if (!nzchar(root)) return(invisible(NULL))
    rect <- app$get_js(sprintf("(() => {const a=document.getElementById('%s').getBoundingClientRect(),
      b=document.getElementById('%s').getBoundingClientRect();
      return {x:scrollX+Math.min(a.left,b.left),y:scrollY+a.top,width:Math.max(a.right,b.right)-Math.min(a.left,b.left),
        height:b.bottom-a.top,scale:1};})()",first,last))
    png <- app$get_chromote_session()$Page$captureScreenshot(format="png",captureBeyondViewport=TRUE,clip=as.list(rect))
    writeBin(jsonlite::base64_dec(png$data),file.path(root,paste0("why-",name,".png")))
  }
  visible <- function(id) isTRUE(app$get_js(sprintf("!!document.getElementById('%s')?.getClientRects().length",id)))
  fit <- function() app$get_js("document.getElementById('explore-fit_status').innerText")
  value <- function(id) app$get_value(input=paste0("explore-",id))
  activate <- function(id,part) app$run_js(sprintf("document.getElementById('%s_%s').click()",id,part))
  check <- function(id,primary=TRUE) {
    ok <- app$get_js(sprintf("(() => {
      const el=document.getElementById('%s');
      if (!el || !el.getClientRects().length || (%s && el.parentElement.firstElementChild!==el)) return false;
      const a=el.querySelector('[role=tab][aria-selected=true]');
      const b=el.querySelector('[role=tab][aria-selected=false]');
      if (a.innerText!=='Why this step?' || b.innerText!=='Assumptions & checks') return false;
      function state(chosen,other) {
        const active=document.getElementById(chosen.getAttribute('aria-controls'));
        const hidden=document.getElementById(other.getAttribute('aria-controls'));
        return chosen.tabIndex===0 && other.tabIndex===-1 && active.getClientRects().length &&
          !hidden.getClientRects().length && active.getAttribute('aria-labelledby')===chosen.id &&
          active.innerText.length>55 && active.scrollWidth<=active.clientWidth+1 &&
          el.scrollWidth<=el.clientWidth+1 && [a,b].every(t=>t.clientHeight>=40 && t.scrollWidth<=t.clientWidth+1);
      }
      if (!state(a,b)) return false;
      b.click();
      const checks=state(b,a) && el.innerText.includes('What to check');
      b.dispatchEvent(new KeyboardEvent('keydown',{key:'ArrowLeft',bubbles:true}));
      if (!checks || document.activeElement!==a || !state(a,b)) return false;
      a.dispatchEvent(new KeyboardEvent('keydown',{key:'End',bubbles:true}));
      if (document.activeElement!==b || !state(b,a)) return false;
      a.click();
      return !!state(a,b);
    })()",id,if (primary) "true" else "false"))
    if (!isTRUE(ok)) stop("Motivation navigation or layout failed at ",id,": ",
      app$get_js(sprintf("document.getElementById('%s')?.innerText",id)))
  }
  stopifnot(app$get_js("document.querySelectorAll('.pl-why').length")==25,
    app$get_js("(() => {const a=Array.from(document.querySelectorAll('.pl-why,.pl-why [id]'),e=>e.id);
      return a.every(id=>document.querySelectorAll('#'+id).length===1);})()"))
  # Switching a visible pane may produce no new outputs. Wait for idle and
  # check the actual DOM instead of requiring a server response.
  navigate <- function(...) {
    app$set_inputs(...,wait_=FALSE)
    app$wait_for_idle()
  }
  if (!identical(app$get_value(input="top"),"learn")) navigate(top="learn")
  lessons <- c("1 Matrix"="class_matrix",
               "2 Quality control"="class_qc",
               "3 Background & doublets"="class_artifacts",
               "4 Review"="class_review",
               "5 Expression"="class_expression",
               "6 Compare & export"="class_export")
  for (label in names(lessons)) {
    if (!identical(app$get_value(input="learn-pill"),label)) navigate("learn-pill"=label)
    check(paste0("learn-why_",lessons[[label]]))
    stopifnot(app$get_value(input="learn-pill")==label)
  }
  navigate(top="pca")
  for (key in c("triangle","rulers")) {
    app$run_js(sprintf("document.querySelector('#pencil-pca .nav-pills a[data-value=pca-%s]').click()",key))
    app$wait_for_idle()
    check(paste0("pca-why_",key))
    stopifnot(visible(paste0("pca-",key)))
  }
  cat("PASS all six classroom and both standalone PCA steps, linked tabs and keyboard focus\n")
  navigate(top="explore")
  stopifnot(!visible("explore-why_normalize"),visible("explore-files"))
  app$click("explore-pbmc1k",wait_=FALSE)
  app$wait_for_js("document.getElementById('explore-context').innerText.includes('retained')",timeout=90000)
  app$wait_for_idle()
  start <- fit()
  steps <- c("Import report"="import",
             "Quality control"="qc",
             "Trace a gene"="trace",
             "Artifacts"="artifacts",
             "Normalize"="normalize",
             "Counts & models"="models",
             "Select features"="features",
             "Two-gene PCA"="two",
             "PCA"="pca",
             "Neighbors"="neighbors",
             "UMAP"="umap",
             "Integrate batches"="batches",
             "Clusters"="clusters",
             "Cell typing"="typing",
             "Differential expression"="de",
             "Compare & export"="export")
  for (label in names(steps)) {
    if (!identical(value("pill"),label)) navigate("explore-pill"=label)
    check(paste0("explore-why_",steps[[label]]))
    stopifnot(value("pill")==label,fit()==start)
    if (label=="Artifacts") stopifnot(value("ar_view")=="Ambient RNA")
    if (label=="Normalize") {
      check("explore-why_terrain",FALSE)
      shot("terrain","explore-why_terrain")
      activate("explore-why_terrain","check")
      shot("terrain-check","explore-why_terrain")
      activate("explore-why_terrain","purpose")
    }
    if (label=="Cell typing") stopifnot(visible("explore-ct_run"))
    if (label=="Differential expression") stopifnot(value("de_mode")=="markers")
  }
  cat("PASS all 16 Explore steps and scTerrain, first controls, state and nested tools\n")
  app$set_inputs("explore-pill"="Normalize","explore-adv_goal"="major",
                 "explore-adv_composition"="mixed","explore-adv_context"="within")
  app$wait_for_js("document.getElementById('explore-adv_profile').innerText.includes('1,064')",timeout=90000)
  app$set_inputs("explore-adv_choice"="log1k")
  id <- "explore-why_normalize"
  shot("normalize",id,"explore-adv_panel")
  activate(id,"check")
  stopifnot(visible("explore-adv_see"),visible("explore-rp_panel"),value("adv_choice")=="log1k",
            visible(paste0(id,"_check_panel")),fit()==start)
  stopifnot(app$get_js("document.getElementById('explore-why_normalize_check_panel').innerText.includes('2 of 200')"))
  shot("check",id,"explore-adv_panel")
  activate(id,"purpose")
  for (width in c(390L,320L)) {
    app$set_window_size(width,844)
    app$wait_for_idle()
    check(id)
    check("explore-why_terrain",FALSE)
    activate(id,"check")
    shot(paste0("phone-",width),id)
    activate(id,"purpose")
  }
  app$set_window_size(1366,950)
  app$set_inputs("explore-adv_mode"="example")
  check(id)
  stopifnot(!visible("explore-why_terrain"),!visible("explore-rp_panel"),
            visible("explore-ex_reveal"),value("adv_mode")=="example",fit()==start)
  app$set_inputs("explore-adv_mode"="live")
  stopifnot(value("adv_choice")=="log1k",visible("explore-why_terrain"))
  cat("PASS 320 and 390 px, desktop, archived example isolation and retained Advisor answers\n")
}
run()
