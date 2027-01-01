# Run from the app root with Rscript --vanilla tests/e2e/test-landscape.R.
# Test the new controls on both built-in panels with the ordinary background worker.
Sys.setenv(NOT_CRAN="true", no_proxy="127.0.0.1,localhost")
run <- function() {
  browser <- chromote::Chromote$new(browser=chromote::Chrome$new(args=c(
    chromote::default_chrome_args(),"--no-first-run","--disable-background-networking",
    "--use-angle=swiftshader","--enable-unsafe-swiftshader")))
  on.exit(browser$close())
  chromote::set_default_chromote_object(browser)
  app <- shinytest2::AppDriver$new(".", name="landscape", width=1280, height=850,
                                    load_timeout=90000, timeout=30000)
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
    app$wait_for_idle()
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
  app$click("explore-nl_start", wait_=FALSE)
  expect("Cancel map", function() app$get_js("document.getElementById('explore-nl_progress').innerText"), 20)
  action("nl_cancel")
  stopifnot(!nzchar(view()))
  action("nl_start")
  expect("1,064 cells")
  expect("13,863 genes")
  stopifnot(app$get_js(part("order",".value")) == "file",
            app$get_js(part("raw",".checked")), !app$get_js(part("stencil",".checked")),
            grepl("Raw counts",read("methodTitle")), app$get_js(part("spread",".hidden")))
  # Verify the key against the actual filtered PBMC matrix. The 13,863 displayed genes
  # are not the 33,538 genes contributing to each depth.
  check_axes <- function(mode, flat=FALSE) {
    keys <- read("axes")
    ordered_gene <- mode %in% c("genes", "both")
    ordered_cell <- mode %in% c("cells", "both")
    genes <- if (ordered_gene) "total UMIs across 1,064 displayed cells" else "Gene groups 1–8 · file order"
    cells <- if (ordered_cell) "total UMIs across all 33,538 measured genes" else "Cell groups 1–8 · file order"
    for (msg in c(genes,cells, if (mode!="file") "Equal totals keep file order",
                  if (flat) "cells down" else "numbered axes")) {
      if (!grepl(msg, keys, fixed=TRUE)) stop("Missing order explanation ",msg,". Saw ",keys)
      if (!grepl(msg,app$get_js(part("canvas",".getAttribute('aria-label')")),fixed=TRUE))
        stop("Missing order in the accessible map description ",msg)
    }
    stopifnot(grepl("Equal totals",keys,fixed=TRUE)==(mode!="file"))
  }
  change("order","both")
  check_axes("both")
  app$run_js("document.getElementById('explore-nl_math').open = true")
  stopifnot(grepl("Counts per cell in this block",read("countMath"),fixed=TRUE),
            !grepl("Normalized height",read("countMath"),fixed=TRUE))
  for (mode in c("genes","cells","both","file")) {
    change("order",mode)
    check_axes(mode)
    stopifnot(grepl("8,598,676 ÷ (1,064 × 13,863)",read("countMath"),fixed=TRUE))
    change("view","map")
    check_axes(mode,TRUE)
    change("view","relief")
  }
  click("actualHeight")
  stopifnot(grepl("Actual average", read("countMath")), !grepl("× the raw map",read("countMath")),
            grepl("Z Raw mean count",app$get_js(part("canvas",".getAttribute('aria-label')"))))
  change("view","variation")
  stopifnot(app$get_js(part("heightChoice",".hidden")),app$get_js("document.getElementById('explore-nl_math').hidden"))
  change("view","relief")
  click("relativeHeight")
  app$run_js("document.getElementById('explore-nl_math').open = false")
  cat("PASS order notes and whole-map math for both axes and both map views, with the measured depth denominator\n")
  change("order","both")
  change("col","8")
  change("row","8")
  app$run_js(part("slice", ".open=true"))
  expect("Cell group 7", function() read("interval"))
  stopifnot(grepl("Left to right",read("sliceGuide"),fixed=TRUE),
            grepl("33,538 measured genes",read("sliceGuide"),fixed=TRUE),
            grepl("1,064 displayed cells",read("sliceGuide"),fixed=TRUE))
  change("order","genes")
  stopifnot(grepl("file order",read("sliceGuide"),fixed=TRUE),
            !grepl("33,538 measured genes",read("sliceGuide"),fixed=TRUE))
  change("order","both")
  change("col","8")
  change("row","8")
  # This last interval starts at cell group 7, even with group 8 selected.
  # Independent Hermite midpoint from the three unscaled, measured block means.
  raw <- c(4.0704822101443, 5.18843008213374, 7.31759971522339)
  d <- diff(raw)
  middle <- mean(raw[2:3]) + (2*prod(d)/sum(d) - (3*d[2]-d[1])/2)/8
  stopifnot(grepl("gene group 8",read("sliceGuide")),
            grepl("t³",read("equation")), grepl("t = 0",read("interval"),fixed=TRUE),
            abs(as.numeric(read("midpoint")) - middle) < 1e-6)
  click("linear")
  stopifnot(abs(as.numeric(read("midpoint")) - middle) < 1e-6)
  click("linear")
  change("row","1")
  stopifnot(grepl("Cell group 1",read("interval")))
  change("order","file")
  click("compareBoth")
  stopifnot(app$get_js(part("order",".value")) == "both",
            app$get_js(part("stencil",".checked")), grepl("Log 10,000",read("sliceGuide")))
  app$run_js(part("slice", ".open=false"))
  stopifnot(grepl("0.1567%",read("finding"),fixed=TRUE))
  cat("PASS cancel, restart, original order, measured cell groups and unscaled cubic slice\n")

  # Every contour endpoint must meet a displayed triangle edge. Its floor
  # projection has the same x coordinate and a constant offset for each layer.
  contour_gap <- function() app$get_js("(() => {
    const context = document.querySelector('[data-nl=canvas]').getContext('2d');
    const slider = document.querySelector('[data-nl=cut]');
    const prev = {beginPath:context.beginPath, moveTo:context.moveTo, lineTo:context.lineTo,
                  stroke:context.stroke, fill:context.fill};
    const edges=new Map(), ends=[], floor=[], faces=[];
    const index = x => Math.floor(x/12);
    const record = (p,q) => {
      const left=index(Math.min(p[0],q[0])-1e-6), right=index(Math.max(p[0],q[0])+1e-6);
      for (let u=left;u<=right;u++) {
        if (!edges.has(u)) edges.set(u,[]);
        edges.get(u).push([p,q]);
      }
    };
    let line=[];
    try {
      context.beginPath = function() { line=[]; return prev.beginPath.call(this); };
      context.moveTo = function(x,y) { line=[[x,y]]; return prev.moveTo.call(this,x,y); };
      context.lineTo = function(x,y) { line.push([x,y]); return prev.lineTo.call(this,x,y); };
      context.fill = function(...args) {
        if (line.length === 3) {
          faces.push(line);
          for (let i=0;i<3;i++) record(line[i],line[(i+1)%3]);
        }
        return prev.fill.apply(this,args);
      };
      context.stroke = function(...args) {
        if (line.length === 2 && this.lineWidth === 4) ends.push(...line);
        if (line.length === 2 && this.lineWidth === 1.5) floor.push(...line);
        return prev.stroke.apply(this,args);
      };
      slider.dispatchEvent(new Event('input',{bubbles:true}));
    } finally {
      Object.assign(context, prev);
    }
    if (!ends.length || ends.length !== floor.length || !edges.size)
      throw new Error('Missing contour, triangle or floor projection.');
    // Raw PBMC, halfway from cells 1 to 2 and genes 7 to 8. Independent
    // Hermite evaluation gives 0.8282266464 across first and 0.8293018444
    // down first. The mesh should contain their mean before compression.
    const side=Math.sqrt(faces.length/4), step=side/7;
    if (!Number.isInteger(step) || step<2 || step%2) throw new Error('Missing curved surface.');
    const at=(i,j) => faces[2*(i*step*side+Math.min(j*step,side-1))][j===7?1:0][1];
    const high=[at(0,6),at(0,7),at(1,6),at(1,7)];
    const linear=document.querySelector('[data-nl=linear]').checked;
    const f=x=>linear?x:Math.log1p(8*x/0.5829519156037684);
    const z=[0.1848808403,1.7455720711,0.2433218071,2.3581847228].map(f);
    // Taking the mixed difference cancels the camera's affine base plane.
    const mixed=v=>v[0]+v[3]-v[1]-v[2], scale=mixed(high)/mixed(z);
    const expected=(high[0]+high[3])/2 + scale*(f(0.8287642453838622)-(z[0]+z[3])/2);
    if (!(Math.abs(at(.5,6.5)-expected)<1e-5)) throw new Error('Wrong two-axis interpolation.');
    const distance = ([x,y],[[a,b],[c,d]]) => {
      const dx=c-a, dy=d-b, length2=dx*dx+dy*dy;
      const t = length2 ? Math.min(1,Math.max(0,((x-a)*dx+(y-b)*dy)/length2)) : 0;
      return Math.hypot(x-a-t*dx,y-b-t*dy);
    };
    const offsets = new Set();
    let gap=0;
    for (const [i,p] of ends.entries()) {
      const dy=floor[i][1]-p[1];
      if (dy < -1e-6) throw new Error('Floor above contour.');
      offsets.add(dy.toFixed(5));
      gap=Math.max(gap,Math.abs(floor[i][0]-p[0]));
      if (!(edges.get(index(p[0])) || []).some(e=> Math.min(e[0][0],e[1][0])-1e-6<=p[0] &&
          p[0]<=Math.max(e[0][0],e[1][0])+1e-6 && distance(p,e)<1e-6))
        throw new Error('Contour missed the mesh.');
    }
    if (offsets.size>2) throw new Error('Inconsistent projection offsets.');
    return gap;
  })()")
  for (height in c("Log10k", "Pearson100")) {
    change("method",height)
    stopifnot(app$get_js(part("lift",".hidden"))==startsWith(height,"Pearson"))
    click("overlay")
    stopifnot(contour_gap() < 1e-6)
    click("stack")
    stopifnot(contour_gap() < 1e-6)
    click("linear")
    stopifnot(contour_gap() < 1e-6)
    click("linear")
  }
  change("method","Log10k")
  cat("PASS 3D contours meet the displayed mesh and floor on both height scales\n")

  # A label's minimum width must never affect the nested quantitative mark.
  widths <- app$get_js("(() => {
    const rows=[...document.querySelectorAll('.nl-bars button')];
    const scores=rows.map(x=>parseFloat(x.lastElementChild.textContent));
    return rows.map((x,i)=>{
      const track=x.querySelector('.nl-track');
      return Math.abs(track.firstElementChild.getBoundingClientRect().width /
        track.getBoundingClientRect().width - scores[i]/Math.max(...scores));
    });
  })()")
  if (length(widths)!=6 || max(unlist(widths))>.002)
    stop("Bar lengths disagree with printed percentages by up to ",max(unlist(widths)))
  cat("PASS all six bar lengths proportional to the printed scores\n")

  app$run_js(part("spread", ".open=true"))
  expect("126.0%", function() read("afterLabel"))
  stopifnot(grepl("72.5%", read("spreadText"), fixed=TRUE),
            grepl("53.5%", read("spreadText"), fixed=TRUE))
  pieces <- vapply(c("original","centers","added"), function(partName)
    app$get_js(part(partName, ".getBoundingClientRect().width")), numeric(1))
  stopifnot(abs(pieces[2]/pieces[1] - .72484)<.002, abs(pieces[3]/pieces[1] - .53513)<.002)
  change("method","Equal")
  expect("110.4%", function() read("afterLabel"))
  change("method","Log100k")
  expect("99.3%", function() read("afterLabel"))
  change("method","Log10k")
  app$run_js(part("spread", ".open=false"))
  cat("PASS every-cell loss, variance scales and proportional widths\n")

  # Use one fixed pair of regions and change only the log target.
  app$run_js(part("cross", ".open=true"))
  expect("2 of 56",function() read("crossCount"))
  click("trace")
  stopifnot(grepl("1,017", read("crossDetail")), grepl("1,247", read("crossDetail")),
            grepl("Cell group 1 is taller",read("crossDetail")),
            grepl("Cell group 1 (yellow dot)",read("crossDetail"),fixed=TRUE),
            grepl("Cell group 2 (white circle)",read("crossDetail"),fixed=TRUE),
            grepl("Log 1,000",read("finding")))
  click("trace")
  stopifnot(grepl("Cell group 2 is taller",read("crossDetail")), grepl("Log 100,000",read("finding")))
  change("order","genes")
  stopifnot(app$get_js(part("cross",".hidden")))
  change("order","both")
  change("method","Pearson10")
  stopifnot(app$get_js(part("cross",".hidden")))
  change("method","Log10k")
  stopifnot(!app$get_js(part("cross",".hidden")), !nzchar(read("crossDetail")))
  app$run_js(part("cross", ".open=false"))
  cat("PASS trace a slope reversal using the same blood cells across targets\n")

  click("raw")
  click("stencil")
  stopifnot(grepl("hidden",read("legend")))
  click("stencil")
  click("raw")
  click("vectors")
  stopifnot(grepl("Arrows",read("legend")))
  change("row","3")
  change("col","4")
  for (method in c("Equal", "Log1k", "Log10k", "Log100k", "FT", "Pearson10", "Pearson100")) {
    change("method",method)
    stopifnot(app$get_js(part("row",".value"))=="3",app$get_js(part("col",".value"))=="4")
    change("view","map")
    stopifnot(grepl("Darker",read("legend")), grepl("Mean stencil value",read("detail")))
    change("view","relief")
    if (startsWith(method,"Pearson")) stopifnot(grepl("signed",read("legend")))
  }
  change("view","variation")
  for (mode in c("both","genes","cells","file")) {
    change("order",mode)
    check_axes(mode)
    stopifnot(grepl("reference variance",read("finding")), app$get_js(part("spread",".hidden")))
  }
  change("order","both")
  stopifnot(grepl("14.79",read("finding"),fixed=TRUE))
  change("row","2")
  change("col","3")
  stopifnot(grepl("Cell group 2, gene group 3",read("finding")))
  click("find")
  stopifnot(grepl("Cell group 7, gene group 8",read("finding")))
  app$run_js("document.querySelector('.nl-bars button').click()")
  stopifnot(grepl("Log 1,000",read("finding")), grepl("contributes",read("finding")))
  cat("PASS layer toggles, seven formulas, contours, arrows, four orders and block links\n")

  # Estimate only after deliberately enabling the research controls.
  visible <- function(id) app$get_js(sprintf("!!document.getElementById('explore-%s').getClientRects().length", id))
  stopifnot(!visible("nl_terrain"),!visible("nl_suggest"))
  app$set_inputs("explore-nl_advanced"=TRUE)
  stopifnot(visible("nl_terrain"),visible("nl_suggest"))
  action("nl_terrain")
  expect("Experimental preview.",timeout=300)
  expect("scTerrain",function() read("methodTitle"))
  check_axes("both")
  stopifnot(grepl("Left to right",read("gapGuide"),fixed=TRUE),
            grepl("33,538 measured genes",read("gapGuide"),fixed=TRUE),
            grepl("1,064 displayed cells",read("gapGuide"),fixed=TRUE),
            grepl("Top to bottom",read("fitGuide"),fixed=TRUE))
  for (mode in c("cells","file","genes","both")) {
    change("order",mode)
    check_axes(mode)
    desc <- app$get_js(part("gapPlot",".getAttribute('aria-label')"))
    stopifnot(grepl("33,538 measured genes",desc,fixed=TRUE)==(mode %in% c("cells","both")),
              grepl("1,064 displayed cells",desc,fixed=TRUE)==(mode %in% c("genes","both")))
  }
  stopifnot(app$get_js(part("method",".value"))=="Terrain", app$get_js(part("order",".value"))=="both",
            app$get_js(part("fixedPanel",".hidden")), !app$get_js(part("fitPanel",".hidden")),
            grepl("shared count scale",read("legend"),fixed=TRUE))
  stopifnot(!app$get_js(part("arrange",".hidden")),
            grepl("Gene-only",read("fitIntro"),fixed=TRUE),
            app$get_js(part("stack",".getAttribute('aria-pressed')"))=="true",
            app$get_js(part("lift",".value"))=="100")
  change("row","4")
  change("col","8")
  expect("-0.02213",function() read("gapReadout"))
  expect("gene group 8",function() read("gapTitle"))
  # The slider must redraw while moving, and never refit or change the pinned square.
  height <- function() app$get_js(part("canvas",".height"))
  stacked_height <- height()
  pinned <- c(read("gapReadout"),read("fitEffect"),read("rawBarLabel"),read("fitBarLabel"))
  click("overlay")
  overlay_height <- height()
  stopifnot(overlay_height<stacked_height,app$get_js(part("lift",".value"))=="0",
            app$get_js(part("overlay",".getAttribute('aria-pressed')"))=="true")
  app$run_js(sprintf("{const knob=%s;knob.value='37';knob.dispatchEvent(new Event('input',{bubbles:true}));}",part("lift","")))
  stopifnot(height()>overlay_height, height()<stacked_height,
            grepl("37 percent",app$get_js(part("lift",".getAttribute('aria-valuetext')")),fixed=TRUE),
            app$get_js(part("stack",".getAttribute('aria-pressed')"))=="false",
            app$get_js(part("overlay",".getAttribute('aria-pressed')"))=="false")
  click("stack")
  stopifnot(height()==stacked_height,identical(pinned,c(read("gapReadout"),read("fitEffect"),read("rawBarLabel"),read("fitBarLabel"))))
  stopifnot(grepl("Cell group 4, gene group 8",read("fitTitle"),fixed=TRUE),
            abs(as.numeric(read("rawBarLabel"))-3.170098)<.001,
            abs(as.numeric(read("baseBarLabel"))-3.148421)<.001,
            abs(as.numeric(read("fitBarLabel"))-3.147969)<.001,
            grepl("0.009817",read("fitEffect"),fixed=TRUE))
  app$run_js(part("balance",".open=true"))
  expect("0.3356", function() read("higherLabel"))
  expect("0.3577", function() read("lowerLabel"))
  balance <- function(lo,hi) {
    width <- function(key) app$get_js(part(key,".getBoundingClientRect().width"))
    stopifnot(abs(width("higherShift")/width("lowerShift") - hi/lo) < .002)
  }
  balance(.357680942,.335552830)
  app$run_js(part("zeroPanel",".open=true"))
  expect("111,720",function() read("zeroBasis"))
  expect("7.976%",function() read("zeroFitLabel"))
  frac <- function(key) app$get_js(part(key,".style.width"))
  stopifnot(abs(as.numeric(sub("%","",frac("zeroFit")))-7.976)<.001,
            grepl("%",read("zeroBaseLabel"),fixed=TRUE))
  beforeZero <- frac("zeroFit")
  change("col","1")
  stopifnot(!grepl("111,720",read("zeroBasis"),fixed=TRUE),frac("zeroFit")!=beforeZero)
  change("col","8")
  expect("7.976%",function() read("zeroFitLabel"))
  app$run_js(part("zeroPanel",".open=false"))
  change("view","map")
  stopifnot(app$get_js(part("gap",".hidden")),app$get_js(part("arrange",".hidden")))
  stopifnot(grepl("Cell group 4, gene group 8",read("fitTitle"),fixed=TRUE))
  change("view","relief")
  change("movement","movement")
  check_axes("both")
  stopifnot(grepl("0.6932",read("finding"),fixed=TRUE), app$get_js(part("row",".value"))=="4")
  change("movement","fitted")
  app$run_js(part("slice",".open=true"))
  expect("Orange dashes",function() read("sliceGuide"))
  click("raw")
  stopifnot(app$get_js(part("gap",".hidden")),app$get_js(part("arrange",".hidden")))
  stopifnot(!grepl("Orange",read("legend")),grepl("scTerrain",read("sliceGuide")))
  click("stencil")
  stopifnot(grepl("hidden",read("legend")))
  click("raw")
  stopifnot(!grepl("Teal",read("legend")),grepl("Raw counts",read("sliceGuide")))
  click("stencil")
  click("mapFocus")
  stopifnot(app$get_js(part("row",".value"))=="4",app$get_js(part("col",".value"))=="8",
    grepl("gene-only",read("axes")),grepl("0.009817",read("finding"),fixed=TRUE))
  balance(.00513387,.00468282)
  expect("0.004683", function() read("higherLabel"))
  app$run_js(part("balance",".open=false"))
  change("view","map")
  change("movement","movement")
  change("row","4");change("col","8")
  stopifnot(grepl("0.6932",read("finding"),fixed=TRUE),grepl("observed counts",read("methodTitle")))
  click("mapFocus")
  stopifnot(app$get_js(part("movement",".value"))=="fitted")
  change("view","relief")
  app$run_js(part("slice",".open=false"))
  for (key in c("file","genes","cells","both")) {
    change("order",key)
    change("method","GeneFit")
    stopifnot(grepl("Gene-only",read("methodTitle")),grepl("weight",read("why")),
              grepl("observed to gene-only",app$get_js(part("splitBasis",".textContent")),fixed=TRUE))
    change("method","TerrainLog")
    stopifnot(grepl("10,000",read("methodTitle")),grepl("log step",read("finding")),
              grepl("relative height",read("finding")),grepl("before the log",read("fitGuide")))
    change("method","Terrain")
  }
  change("method","Log10k")
  stopifnot(!app$get_js(part("fixedPanel",".hidden")),app$get_js(part("fitPanel",".hidden")),
            grepl("0.1567%",read("finding"),fixed=TRUE))
  cat("PASS actual fitted scTerrain, shared raw ruler, overlays, slices, movement, map focus and controls\n")
  app$set_inputs("explore-nl_advanced"=FALSE)
  app$wait_for_idle()
  stopifnot(!visible("nl_terrain"),!visible("nl_suggest"),!nzchar(view()))
  app$set_inputs("explore-nl_advanced"=TRUE)
  stopifnot(!nzchar(view()))
  cat("PASS experimental controls default off and closing them clears only the research view\n")

  open("pbmc")
  stopifnot(!nzchar(view()))
  action("nl_terrain")
  expect("verified UMI counts")
  action("nl_start")
  expect("80 cells")
  change("order","both")
  stopifnot(grepl("80 displayed cells",read("axes"),fixed=TRUE),
            !grepl("33,538 measured genes",read("axes"),fixed=TRUE))
  change("order","file")
  expect("confirmed UMI")
  stopifnot(!nzchar(read("bars")), !grepl("1,064 cells",view(),fixed=TRUE))
  # Check the independently saved layer using the original input order.
  action("fit")
  expect("Ready ·", function() app$get_js("document.getElementById('explore-fit_status').innerText"), 120)
  expect("Inspect fitted stencil", function() app$get_js("document.getElementById('explore-nl_fitted').innerText"))
  action("nl_fit")
  expect("eligible genes present in the saved layer")
  stopifnot(app$get_js(part("method",".value"))=="Active",app$get_js(part("order",".value"))=="both")
  for (mode in c("file","cells","genes","both")) {
    change("order",mode)
    stopifnot(grepl("80 displayed cells",read("axes"),fixed=TRUE)==(mode %in% c("genes","both")),
              grepl("measured genes",read("axes"),fixed=TRUE)==(mode %in% c("cells","both")))
  }
  cat("PASS order and membership notes for an actual saved layer\n")
  action("np_try")
  expect("LYZ", function() app$get_js("document.getElementById('explore-np_chart').innerText"))
  app$set_inputs("explore-target_fixed"=5000)
  app$wait_for_idle()
  stopifnot(!nzchar(view()))
  cat("PASS no stale result, no unverified estimate and the two-cell example remains available\n")
}
run()
