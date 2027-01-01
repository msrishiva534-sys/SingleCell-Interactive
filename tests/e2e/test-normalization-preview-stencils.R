# Rscript --vanilla tests/e2e/test-normalization-preview-stencils.R
# Exercise the actual saved fits in a temporary app. Never touch a user session.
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
  app <- shinytest2::AppDriver$new(copy,name="preview-stencils",width=1366,height=950,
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
  app$set_inputs("explore-adv_goal"="major","explore-adv_composition"="mixed",
                 "explore-adv_context"="within","explore-nfeat"=100,"explore-npc"=8)
  wait("adv_choice","Pearson θ = 100")
  stopifnot(visible("adv_other"),!visible("nl_preview"),!visible("rp_apply"))
  click("fit")
  wait("fit_status","Ready",150)
  tab("Neighbors")
  app$set_inputs("explore-gr_npcs"=6,"explore-gr_k"=5,"explore-gr_metric"="cosine")
  click("gr_build")
  wait("gr_status","directed links")
  tab("Normalize")
  wait("adv_profile","1,064")
  original <- text("rp_active")
  choice <- value("adv_choice")
  stopifnot(nzchar(original),visible("adv_preview"))
  app$run_js("document.getElementById('explore-adv_other').click()")
  stopifnot(app$get_js("document.getElementById('explore-rp_panel').getBoundingClientRect().top < innerHeight"))
  cat("PASS manual route to the existing method chooser\n")
  choose <- function(method) {
    app$set_inputs("explore-rp_change"=method,wait_=FALSE)
    app$wait_for_idle()
    stopifnot(value("rp_change")==method)
  }
  wait_view <- function(needle){
    end <- Sys.time()+150
    repeat {
      current <- text("nl_view")
      if (grepl(needle,current,fixed=TRUE) &&
          isTRUE(app$get_js("!!document.querySelector('#explore-nl_view [data-nl=canvas]')?.getAttribute('aria-label')?.includes('X gene groups')"))) break
      if (Sys.time()>end || (nzchar(current) && !grepl("counts across",current,fixed=TRUE) &&
          !grepl("calculating",current,ignore.case=TRUE))) stop("Waiting for ",needle,". Saw ",substr(current,1,500))
      Sys.sleep(.25)
    }
    app$wait_for_idle()
  }
  view <- function() app$get_js("(() => {
    const e=document.querySelector('#explore-nl_view .nl-work');
    const z=JSON.parse(e.dataset.landscape), s=e.querySelector('[data-nl=method]');
    return {title:s.selectedOptions[0].textContent,choice:s.value,method:z.active,
      preview:!!z.preview,signed:z.signed,n:z.n,g:z.genes,
      raw:z.orders.both.raw,blocks:z.orders.both.values.Active,
      anonymous:!/ENSG[0-9]|[ACGT]{16}-1/.test(e.dataset.landscape)};
  })()")
  for (m in c("scran","sct","FT10k")) {
    cat("Checking ",m,"\n",sep="")
    choose(m)
    stopifnot(!visible("nl_preview"),!visible("rp_apply"))
    if (m!="FT10k") {
      wait("nl_body",if (m=="scran") "one size factor per cell" else "estimate θ for a gene")
      app$run_js("document.getElementById('explore-rp_intuition').open=true")
      wait("rp_intuition","Illustration only")
      wait("rp_intuition",if (m=="scran") "1.09861" else "1.342")
      shot(paste0("intuition-",m),"#explore-rp_intuition")
      if (m=="scran") {
        app$run_js("document.querySelectorAll('#explore-rp_intuition details').forEach(e=>e.open=true)")
        wait("rp_intuition","1 → 3 → 5 → 6 → 4 → 2 → 1")
        stopifnot(grepl("0.1 + 0.1 − 0.1",text("rp_intuition"),fixed=TRUE),
                  app$get_js("document.querySelectorAll('#explore-rp_intuition .pl-pool-focus').length===2"))
        shot("pool-rules","#explore-rp_intuition")
      }
    }
    click("rp_run")
    wait("rp_status","Preview ready",185)
    wait("nl_body","Completed preview")
    stopifnot(identical(original,text("rp_active")),visible("rp_apply"),
              visible("nl_preview"),identical(choice,value("adv_choice")),!visible("rp_return"))
    if (m %in% c("scran","sct")) {
      wait("rp_body","Neighbor links kept")
      stopifnot(!app$get_js("!!document.querySelector('#explore-adv_trials meter')"))
      cat("PASS manual",m,"shows its neighbor result in preview controls outside the Advisor shortlist\n")
    }
    if (m=="scran") shot("preview-controls","#explore-rp_panel")
    if (m=="FT10k") {
      app$set_inputs("explore-adv_mode"="example")
      tab("Counts & models")
      stopifnot(visible("nl_preview"))
    }
    click("nl_preview")
    wait_view("Read-only preview stencil")
    before <- view()
    stopifnot(value("adv_mode")=="live",app$get_js("(() => {
      const note=document.querySelector('.nl-preview-note'), r=note.getBoundingClientRect();
      return r.top>=0 && r.bottom<innerHeight && document.activeElement===note;
    })()"))
    stopifnot(identical(original,text("rp_active")),identical(choice,value("adv_choice")),
      visible("rp_apply"),!visible("rp_return"),value("pill")=="Normalize",
      before$anonymous,before$preview,before$n==1064,before$g>=2,
      before$method==switch(m,FT10k="freeman_tukey",m),before$choice=="Active",
      startsWith(before$title,"Preview · "),before$signed==(m=="sct"),
      length(before$blocks)==64,length(before$raw)==64,all(is.finite(unlist(before$blocks))))
    if (m=="sct") stopifnot(grepl("selects genes by residual variance",text("nl_view"),fixed=TRUE))
    if (m=="FT10k") stopifnot(grepl("10,000",before$title,fixed=TRUE))
    if (m!="FT10k") stopifnot(visible("nl_intuition"))
    shot(paste0("preview-",m),"#explore-nl_view")
    app$run_js("document.querySelector('#explore-nl_math summary').click()")
    label <- switch(m,scran="Size factor for this cell",sct="Fitted θ for this gene",FT10k="Saved Freeman–Tukey value")
    wait("nl_calc",label)
    if (m=="sct") stopifnot(grepl("Spread after applying the variance floor",text("nl_calc"),fixed=TRUE),
                          grepl("±√1,064",text("nl_calc"),fixed=TRUE))
    stopifnot(!grepl("NaN|undefined|Infinity",text("nl_calc")),grepl("saved values for all",text("nl_calc"),fixed=TRUE))
    shot(paste0("preview-math-",m),"#explore-nl_math")
    stopifnot(app$get_js("['When it can help','When it can mislead','What to check','Illustrations only'].every(t=>document.querySelector('.nl-fit-examples').textContent.includes(t))"))
    app$run_js("document.getElementById('explore-nl_trace').open=true")
    wait("nl_entry_view","Imported RNA matrix",20)
    wait("nl_entry_view","Saved entry",15)
    stopifnot(grepl("from the completed preview",text("nl_entry_view"),fixed=TRUE),
      identical(original,text("rp_active")),identical(choice,value("adv_choice")),isTRUE(view()$anonymous))
    if (m=="scran") {
      wait("nl_entry_view","Saved size factor",12)
      stopifnot(grepl("share 20 cells",text("nl_entry_view"),fixed=TRUE),
        grepl("rank ",text("nl_entry_view"),fixed=TRUE),grepl("Reconstructed",text("nl_entry_view"),fixed=TRUE))
      shot("trace-scran","#explore-nl_trace")
      for (id in c("nl_entry_cells","nl_entry_genes","nl_entry_total","nl_pool_members","nl_pool_genes")) {
        app$run_js(sprintf("document.getElementById('explore-%s').closest('details').open=true",id))
        app$wait_for_idle()
        wait(id, switch(id,nl_entry_cells="Imported column",nl_entry_genes="Imported row",
          nl_entry_total="Running total",nl_pool_members="Position",nl_pool_genes="Reference"),18)
        stopifnot(app$get_js(sprintf("document.querySelectorAll('#explore-%s tbody tr').length>=1",id)))
        if (id %in% c("nl_pool_members","nl_pool_genes")) shot(paste0("trace-",id),paste0("#explore-",id))
        app$run_js(sprintf("document.getElementById('explore-%s').closest('details').open=false",id))
      }
      app$set_window_size(390,844)
      app$wait_for_idle()
      stopifnot(app$get_js("(()=>{const t=document.querySelector('#explore-nl_trace');return t.scrollWidth<=t.clientWidth+1&&t.getBoundingClientRect().right<=innerWidth+1})()"))
      shot("trace-scran-phone","#explore-nl_trace")
      app$set_window_size(1366,950)
      app$wait_for_idle()
    } else if (m=="sct") wait("nl_entry_view","cannot determine θ",10)
    cat("PASS ",m," block links to an imported count and an unchanged completed preview\n",sep="")
    app$run_js("document.querySelector('[data-nl=actualHeight]').click()")
    wait("nl_calc","Actual average")
    if (m=="FT10k") {
      stopifnot(grepl("FT per gene per cell",text("nl_calc"),fixed=TRUE),
        app$get_js("document.querySelector('[data-nl=canvas]').getAttribute('aria-label').includes('mean ft value')"))
    }
    # Browsing another formula leaves both the selected block and named trial alone.
    position <- function() app$get_js("['row','col'].map(x=>document.querySelector('[data-nl='+x+']').value).join('/')")
    first <- position()
    app$run_js("(() => {const e=document.querySelector('[data-nl=method]'); e.value='Log1k';e.dispatchEvent(new Event('change',{bubbles:true}))})()")
    wait("nl_calc","ln(1 + 1,000 × count ÷ cell total)")
    stopifnot(!app$get_js("document.getElementById('explore-nl_trace').open"))
    stopifnot(identical(position(),first),value("rp_change")==m,identical(original,text("rp_active")),
              app$get_js("document.querySelector('.nl-preview-note').textContent.includes('would apply')"))
    app$run_js("(() => {const e=document.querySelector('[data-nl=method]'); e.value='Active';e.dispatchEvent(new Event('change',{bubbles:true}))})()")
    wait("nl_calc",label)
    if (m=="sct") {
      app$set_window_size(390,844)
      app$wait_for_idle()
      stopifnot(app$get_js("Array.from(document.querySelectorAll('.nl-preview-note,.nl-count-math,.nl-count-math dd,.pl-method-intuition')).every(e=>e.scrollWidth<=e.clientWidth+1)"))
      shot("preview-sct-phone","#explore-nl_math")
      app$set_window_size(1366,950)
      app$wait_for_idle()
    }
    cat("PASS saved ",m," calculation, display-only formula switch and visible, focused preview heading\n",sep="")
    app$run_js("document.querySelector('.nl-preview-note a').click()")
    stopifnot(app$get_js("document.getElementById('explore-rp_panel').getBoundingClientRect().top < innerHeight"))
    cat("PASS ",m," read-only stencil for ",before$n," cells and ",before$g," genes, suggestion and active fit unchanged\n",sep="")
    if (m=="scran") {
      choose("pearson_genes")
      stopifnot(!visible("nl_preview"),!visible("rp_apply"),!nzchar(text("nl_view")))
      app$click("explore-nl_preview",wait_=FALSE)
      app$wait_for_idle()
      stopifnot(!nzchar(text("nl_view")),identical(original,text("rp_active")))
      choose(m)
      stopifnot(visible("nl_preview"),!nzchar(text("nl_view")))
      cat("PASS stale draft revokes the view and a direct stale click does nothing\n")
    }
    if (m=="sct") {
      app$set_inputs("explore-rp_name"="Stale archive action")
      app$set_inputs("explore-adv_mode"="example")
      stopifnot(!visible("rp_apply"),!visible("nl_preview"),!visible("nl_view"))
      app$click("explore-rp_apply",wait_=FALSE)
      app$wait_for_idle()
      app$set_inputs("explore-adv_mode"="live")
      stopifnot(identical(original,text("rp_active")))
      wait("rp_status","Preview ready")
      stopifnot(visible("nl_preview"),!nzchar(text("nl_view")))
      cat("PASS archive cannot show live results and does not silently reopen the preview\n")
    }
    # Only this next explicit action may change this disposable test run.
    title <- paste("Test fit",m)
    app$set_inputs("explore-rp_name"=title)
    click("rp_apply")
    wait("rp_active",title,120)
    stopifnot(!visible("nl_preview"),!visible("rp_apply"),!nzchar(text("nl_view")))
    click("nl_fit")
    wait_view("eligible genes present in the saved layer")
    after <- view()
    stopifnot(!after$preview,startsWith(after$title,"Fitted · "),
              identical(before$blocks,after$blocks),identical(before$raw,after$raw),
              identical(before$g,after$g),identical(before$method,after$method))
    cat("PASS all 64 raw and saved ",m," blocks match after explicit named adoption\n",sep="")
    click("rp_return")
    wait("rp_active",original,120)
    stopifnot(identical(original,text("rp_active")),!visible("rp_return"),!visible("nl_preview"))
  }
  choose("pearson_genes")
  click("rp_run")
  wait("rp_status","Diagnostic comparison only",120)
  stopifnot(!visible("nl_preview"),!visible("rp_apply"),identical(original,text("rp_active")))
  cat("PASS original run restored, feature-only comparison cannot offer a normalization stencil or adoption\n")
}
run()
