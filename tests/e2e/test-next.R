# Browser check for the tabs after PCA. Starts the real app in headless Edge or
# Chrome, clicks through PBMC 1k → graph → maps → clusters → cell typing, and
# saves laptop-size screenshots. Run from the project root:
#   Rscript tests/e2e/test-next.R
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
Sys.setenv(NOT_CRAN = "true")
library(shinytest2)
browser <- Sys.getenv("CHROMOTE_CHROME")
if (!nzchar(browser)) for (b in c("C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe",
                                  "C:/Program Files/Google/Chrome/Application/chrome.exe",
                                  "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
                                  Sys.which("google-chrome"), Sys.which("chromium"))) if (nzchar(b) && file.exists(b)) { browser <- b; break }
port <- 9300L + sample.int(500, 1)
profile <- tempfile("browser-profile"); dir.create(profile)
bproc <- processx::process$new(browser, c("--headless=new", "--disable-gpu", "--no-first-run", "--disable-extensions",
  paste0("--user-data-dir=", profile), paste0("--remote-debugging-port=", port), "about:blank"))
for (k in 1:60) { if (tryCatch({ readLines(sprintf("http://127.0.0.1:%d/json/version", port), warn = FALSE); TRUE }, error = function(e) FALSE)) break; Sys.sleep(.5) }
Sys.setenv(no_proxy = "127.0.0.1,localhost")
chromote::set_default_chromote_object(chromote::Chromote$new(browser = chromote::ChromeRemote$new(host = "127.0.0.1", port = port)))
ok <- 0; fail <- 0
check <- function(desc, cond) { if (isTRUE(cond)) { ok <<- ok + 1; cat("PASS ", desc, "\n") } else { fail <<- fail + 1; cat("FAIL ", desc, "\n") } }
html <- function(sel) paste(app$get_html(sel), collapse = "")
wait_for <- function(sel, pattern, secs = 180) {
  for (i in seq_len(secs)) { h <- tryCatch(html(sel), error = function(e) ""); if (grepl(pattern, h)) return(TRUE); Sys.sleep(1) }
  FALSE
}
shots <- "tests/e2e/screens-next"
dir.create(shots, showWarnings = FALSE)
unlink(file.path(shots, c("neighbors.png", "umap.png", "clusters.png", "cell-typing.png")))
app <- AppDriver$new(".", name = "pencil-next", load_timeout = 90000, timeout = 60000, width = 1366, height = 820)
on.exit({ app$stop(); bproc$kill() })
app$wait_for_idle()
check("Learn tab still opens first", grepl("Bob: 2 / 6 x 60 = 20", html("#learn-intro_answer")))
app$set_inputs(top = "explore"); app$wait_for_idle()
app$click("explore-pbmc1k"); app$wait_for_idle(timeout = 120000)
check("PBMC 1k loads 33,538 genes × 1,222 barcodes", grepl("33,538", html("#explore-import_report")) && grepl("1,222", html("#explore-import_report")))
app$click("explore-fit")
check("PCA fit finishes", wait_for("#explore-fit_status", "Ready ·", 240))
app$set_inputs(`explore-pill` = "Neighbors"); app$wait_for_idle()
app$set_inputs(`explore-um_epochs` = 200)
app$click("explore-gr_all")
check("graph builds in the background", wait_for("#explore-gr_status", "Ready ·", 240))
check("edge table rendered", wait_for("#explore-gr_edges", "Directed", 60))
# Click the first neighbor row: opens the pair arithmetic for that neighbor.
app$run_js("document.querySelector('#explore-gr_edges tbody tr').click();"); app$wait_for_idle()
check("pair math shows squared gaps and the symmetric edge", grepl("a \\+ b − ab", html("#explore-gr_pair")))
Sys.sleep(3); app$get_screenshot(file.path(shots, "neighbors.png"))
app$set_inputs(`explore-pill` = "UMAP"); app$wait_for_idle()
check("UMAP fits finish", wait_for("#explore-um_status", "Ready ·", 240))
check("overlap reported for the selected cell", wait_for("#explore-um_overlap", "Local overlap", 60))
# Keyboard: focus a derived number, press Enter, its math panel opens.
app$run_js("(function(){var b=document.querySelector('#explore-um_overlap .pl-num[data-pl-jump]'); var d=document.getElementById(b.dataset.plJump); if(d) d.open=false; b.focus();})();")
invisible(app$get_chromote_session()$Input$dispatchKeyEvent(type = "keyDown", key = "Enter", code = "Enter", windowsVirtualKeyCode = 13, text = "\r"))
invisible(app$get_chromote_session()$Input$dispatchKeyEvent(type = "keyUp", key = "Enter", code = "Enter", windowsVirtualKeyCode = 13))
Sys.sleep(1)
check("Enter on a focused number opens its math", isTRUE(app$get_js("(function(){var b=document.activeElement; if(!b||!b.dataset.plJump) b=document.querySelector('#explore-um_overlap .pl-num[data-pl-jump]'); var d=document.getElementById(b.dataset.plJump); return !!(d && d.open);})()")))
overlap_js <- "(function(){var maps=[].slice.call(document.querySelectorAll('.tab-pane.active .js-plotly-plot'));var tabs=[].slice.call(document.querySelectorAll('.tab-pane.active .dataTables_wrapper'));var hit=0;maps.forEach(function(m){var a=m.getBoundingClientRect();tabs.forEach(function(t){var b=t.getBoundingClientRect();if(a.width&&b.width&&a.left<b.right&&b.left<a.right&&a.top<b.bottom&&b.top<a.bottom)hit++;});});return hit;})()"
check("no table covers a map at 1366 × 820", identical(as.integer(app$get_js(overlap_js)), 0L))
check("two linked plotly maps drawn", wait_for("#explore-um_map", "plotly", 60) && grepl("plotly", html("#explore-um_pca")))
# Click a point in map B: the selected barcode changes everywhere.
before <- app$get_value(input = "explore-bc")
app$run_js("(function(){var el=document.getElementById('explore-um_map');var d=el.data[0];el.emit('plotly_click',{points:[{data:d,pointNumber:3,curveNumber:0}]});})();")
app$wait_for_idle()
after <- app$get_value(input = "explore-bc")
check("clicking a map point selects that cell", !identical(before, after) && nzchar(after))
app$set_inputs(`explore-um_dims` = "3"); app$wait_for_idle()
check("3D map renders", wait_for("#explore-um_map", "scatter3d|gl-container|scene", 60))
# Headless screenshots cannot capture a WebGL canvas, so export the drawn 3D scene through plotly itself.
Sys.sleep(3)
app$run_js("window._pl3d=null; Plotly.toImage(document.getElementById('explore-um_map'),{format:'png',width:640,height:480}).then(function(u){window._pl3d=u;});")
img <- NULL; for (i in 1:20) { img <- app$get_js("window._pl3d"); if (is.character(img) && nchar(img) > 100) break; Sys.sleep(1) }
png3d <- file.path(shots, "umap-3d-scene.png"); unlink(png3d)
if (is.character(img)) writeBin(jsonlite::base64_dec(sub("^data:image/png;base64,", "", img)), png3d)
check("3D scene exports a drawn image (WebGL)", file.exists(png3d) && file.size(png3d) > 20000)
Sys.sleep(3); app$get_screenshot(file.path(shots, "umap.png"))
app$set_inputs(`explore-pill` = "Clusters"); app$wait_for_idle()
check("Leiden partition carried forward", wait_for("#explore-cl_status", "Carried forward", 120))
app$click("explore-cl_grid"); app$wait_for_idle()
check("marker ranking shows exploratory warning", wait_for("#explore-cl_marker_head", "Exploratory", 60))
Sys.sleep(3); app$get_screenshot(file.path(shots, "clusters.png"))
app$set_inputs(`explore-pill` = "Cell typing"); app$wait_for_idle()
app$set_inputs(`explore-ct_method` = "singler", wait_ = FALSE); app$wait_for_idle()
check("reference card lists coverage before Run", wait_for("#explore-ct_card", "Cannot predict", 30))
app$click("explore-ct_run")
check("SingleR run finishes", wait_for("#explore-ct_status", "1 finished run", 240))
app$set_inputs(`explore-ct_method` = "celltypist"); app$wait_for_idle()
app$set_inputs(`explore-ct_ref` = "immune_low"); app$wait_for_idle()
if (grepl("Ready", html("#explore-ct_card"))) {
  app$click("explore-ct_run")
  check("CellTypist run finishes", wait_for("#explore-ct_status", "2 finished runs", 300))
  check("agreement summary appears", wait_for("#explore-ct_agree", "agree", 60))
  # Both annotation methods have finished. Test the annotated plot itself, beyond a page screenshot.
  source("tests/helpers/save-figure.R",local=TRUE)
  app$wait_for_js("document.getElementById('explore-ct_map_a')?.data?.some(t=>t.customdata?.length)")
  stopifnot(nzchar(app$get_js("document.getElementById('explore-ct_a_title').innerText")))
  # Reproduce a slow redraw on an isolated copy. The real annotation map stays untouched.
  app$run_js("(() => {
    const probe=document.createElement('div');
    probe.id='pl-figure-check';
    probe.className='plotly html-widget recalculating';
    document.body.append(probe);
  })()")
  state <- "document.querySelector('[data-pl-save=pl-figure-check]')?.disabled"
  app$wait_for_js(paste0(state," === true"))
  app$run_js("document.getElementById('pl-figure-check').classList.remove('recalculating')")
  app$wait_for_js(paste0(state," === false"))
  app$run_js("document.getElementById('pl-figure-check').closest('.pl-figure-box').remove()")
  save_figure("ct_map_a")
  check("cross-tab is clickable", grepl("pl-cellbtn", html("#explore-ct_cross")))
  app$run_js("document.querySelector('#explore-ct_cross .pl-cellbtn').click();"); app$wait_for_idle()
  check("cross-tab click filters the cell table", wait_for("#explore-ct_table", "Barcode", 30))
  check("no table covers a map in Cell typing", identical(as.integer(app$get_js(overlap_js)), 0L))
  Sys.sleep(3); app$get_screenshot(file.path(shots, "cell-typing.png"))
} else cat("SKIP CellTypist browser run: backend not ready on this machine\n")
logs <- app$get_logs()
errs <- logs[logs$level %in% "error" | grepl("Error", logs$message), ]
check("no errors in shiny logs", nrow(errs) == 0)
if (nrow(errs)) for (i in which(logs$level %in% "error" | grepl("Error", logs$message))) print(logs$message[max(1, i - 2):min(nrow(logs), i + 25)])
cat(sprintf("\n%d passed, %d failed\n", ok, fail))
if (fail) quit(status = 1)
