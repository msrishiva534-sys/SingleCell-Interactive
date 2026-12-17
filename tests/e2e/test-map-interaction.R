# From the app root, with shinytest2, chromote and Chrome available:
# Rscript --vanilla tests/e2e/test-map-interaction.R
# Add --pbmc1k to exercise point picking in the denser, 11-cluster example.
# Chromote creates a fresh temporary browser profile. Set PENCIL_MAP_SHOT for a screenshot.
# Allow local browser tests outside CRAN and keep loopback traffic off the proxy.
Sys.setenv(NOT_CRAN = "true", no_proxy = "127.0.0.1,localhost")
# Keep the browser, app and counters local to this run, including on failure.
run <- function() {
  # Use software WebGL for reproducible headless 3D gestures on this public example.
  browser <- chromote::Chromote$new(browser = chromote::Chrome$new(args = c(
    chromote::default_chrome_args(), "--no-first-run", "--disable-background-networking",
    "--use-angle=swiftshader", "--enable-unsafe-swiftshader")))
  # Close the test browser even when an assertion or timeout stops the run.
  on.exit(browser$close())
  # Route shinytest2 to this browser and test a laptop-sized viewport.
  chromote::set_default_chromote_object(browser)
  app <- shinytest2::AppDriver$new(".", name = "map-interaction", width = 1366, height = 820,
                                    load_timeout = 60000, timeout = 30000)
  # Stop the Shiny process before closing the browser that drives it.
  on.exit(app$stop(), add = TRUE, after = FALSE)
  # Use the same session for direct pointer events and bounded page queries.
  session <- app$get_chromote_session()
  js <- function(expr) app$get_js(expr, timeout = 7000)
  # Poll a visible condition because a background job can outlive a button click.
  wait_until <- function(expr, seconds = 15) {
    until <- Sys.time() + seconds
    # Stop at the deadline so a redraw loop cannot hold this test indefinitely.
    repeat {
      if (isTRUE(js(expr))) return(TRUE)
      if (Sys.time() >= until) stop("Timed out waiting for ", expr)
      # Pause between queries so the browser can paint the next frame.
      Sys.sleep(.15)
    }
  }
  # Collect independent failures so one run can diagnose several symptoms.
  failures <- 0L
  check <- function(label, ok) {
    cat(if (isTRUE(ok)) "PASS" else "FAIL", label, "\n")
    # Update the enclosing count. Missing or ambiguous outcomes also fail.
    if (!isTRUE(ok)) failures <<- failures + 1L
  }
  # Open the same Explore controls a researcher uses.
  app$set_inputs(top = "explore")
  # Use 80 public cells by default or PBMC 1k for the dense point-picking test.
  load_large <- "--pbmc1k" %in% commandArgs(trailingOnly = TRUE)
  app$click(if (load_large) "explore-pbmc1k" else "explore-pbmc")
  # Wait for the chosen cohort to arrive before fitting. A click alone does not finish the upload.
  cohort <- if (load_large) "1,064 retained" else "80 retained"
  wait_until(sprintf("document.querySelector('#explore-context')?.textContent.includes('%s')", cohort), 180)
  app$wait_for_idle(timeout = 120000)                       # Let the input controls settle on this capture.
  app$click("explore-fit", wait_ = FALSE)
  # "Ready to run" still has no scores. Only the completed fit says "Ready ·" with its fit ID.
  wait_until("document.querySelector('#explore-fit_status')?.textContent.includes('Ready ·')", 180)
  # Use a short optimization here to test interaction, without grading the layout.
  app$set_inputs(`explore-pill` = "Neighbors", `explore-um_epochs` = 100)
  # Request graph, maps and clustering together and watch progress on UMAP.
  app$click("explore-gr_all", wait_ = FALSE)
  app$set_inputs(`explore-pill` = "UMAP")
  # Look up both widgets afresh on each query to detect replaced plots.
  # Compare every trace type with the checked radio button separately.
  # Capture camera positions and fitted coordinates as independent measurements.
  # Camera displacement is sqrt(dx^2 + dy^2 + dz^2) in Plotly camera units.
  # Count cell selections, Shiny plot updates and WebGL reports independently.
  app$run_js(r"--(
    window.maps = () => ['explore-um_pca','explore-um_map'].map(id => document.getElementById(id));
    window.viewIs = d => maps().every(g => g && g.data && g.data.length &&
      g.data.every(t => t.type === (d === 3 ? 'scatter3d' : 'scatter')));
    window.selectedDim = () => document.querySelector('#explore-um_dims input:checked')?.value;
    window.cameras = () => maps().map(g => g._fullLayout.scene.camera);
    window.eyes = () => cameras().map(c => c.eye);
    window.coords = () => JSON.stringify(maps().map(g => g.data.map(t => [t.x,t.y,t.z])));
    window.redraws = 0;
    window.probes = 0;
    window.picks=[];
    $(document).on('shiny:inputchanged', e => { if (e.name === 'explore-map_pick') picks.push(e.value.id); });
    window.barcode = () => document.getElementById('explore-bc').value;
    window.cameraChange = (i, eye) => Math.hypot(...['x','y','z'].map(k => eyes()[i][k]-eye[k]));
    $(document).on('shiny:value', e => { if (['explore-um_map','explore-um_pca'].includes(e.name)) redraws++; });
    $(document).on('shiny:inputchanged', e => { if (e.name === 'explore-um_webgl') probes++; });
  )--")
  # Wait for the fitted maps and check the initial control before changing dimensions.
  wait_until("viewIs(2) && document.querySelector('#explore-um_status').textContent.includes('Ready')", 180)
  check("Both plots start in 2D", js("selectedDim() === '2'"))
  # Click the visible 3D choice and require a camera in each scene.
  app$run_js("document.querySelector('#explore-um_dims input[value=\"3\"]').click()")
  wait_until("viewIs(3) && maps().every(g => !!g._fullLayout.scene?.camera)")
  # Allow initial rendering to settle before counting unintended updates.
  app$wait_for_idle(timeout = 30000)
  Sys.sleep(1)
  check("Both plots agree with the 3D control", js("selectedDim() === '3' && viewIs(3)"))
  # The toolbar must have visible height and finish above the legend on both plots.
  check("Toolbars clear the 3D legends", js(r"--(maps().every(g => {
    const bar = g.querySelector('.modebar'), legend = g.querySelector('g.legend');
    return bar && legend && bar.getBoundingClientRect().height > 0 &&
      bar.getBoundingClientRect().bottom <= legend.getBoundingClientRect().top;
  }))--"))
  # Exclude startup events and freeze the selected cell, coordinates and overlap.
  app$run_js("picks=[]; redraws=0; probes=0; window.initialCell=barcode(); window.originalCoords=coords(); window.initialOverlap=document.querySelector('#explore-um_overlap').textContent")
  # JavaScript indexes the PCA plot at 0 and the UMAP plot at 1.
  drag <- function(i) {
    # Bring this plot into the viewport before measuring pointer positions.
    app$run_js(sprintf("maps()[%d].scrollIntoView({block:'center',behavior:'instant'})", i))
    Sys.sleep(.4)
    # Start near the middle of the drawing canvas, below title and legend.
    centre <- js(sprintf(r"--((() => {
      const g = maps()[%d];
      const r = g.querySelector(".gl-container canvas").getBoundingClientRect();
      return [r.left + r.width*.48, r.top + r.height*.50];
    })())--", i))
    # Copy both camera positions before the gesture. The other index is 1 minus i.
    app$run_js(sprintf("window.beforeEye = {...eyes()[%d]}", i))
    other <- js(sprintf("JSON.stringify(cameras()[%d])", 1L - i))
    # Each step moves nine pixels right and four up in browser coordinates.
    mouse <- function(type, step, pressed) session$Input$dispatchMouseEvent(
      type = type, x = centre[[1]] + step*9, y = centre[[2]] - step*4,
      button = if (type == "mouseMoved" && !pressed) "none" else "left", buttons = as.integer(pressed), clickCount = 1L)
    # Hover first so the test also exercises a possible point under the pointer.
    mouse("mouseMoved", 0, FALSE)
    Sys.sleep(.25)
    mouse("mousePressed", 0, TRUE)
    # Deliver a continuous 90-by-40 pixel drag, then release the left button.
    for (j in 1:10) {mouse("mouseMoved", j, TRUE); Sys.sleep(.04)}
    mouse("mouseReleased", 10, FALSE)
    Sys.sleep(.5)
    # Require a displacement above 0.2 camera units to rule out tiny rendering drift.
    # Only the dragged camera should move. The threshold has no biological meaning.
    check(paste(c("PCA", "UMAP")[i+1], "camera turns independently on pointer drag"),
          js(sprintf("cameraChange(%d, beforeEye) > 0.2", i)) &&
           identical(js(sprintf("JSON.stringify(cameras()[%d])", 1L - i)), other))
  }
  # Save a viewport image only if the caller supplies a destination.
  if (nzchar(Sys.getenv("PENCIL_MAP_SHOT"))) {
    app$run_js("maps()[0].scrollIntoView({block:'center',behavior:'instant'})")
    Sys.sleep(.5)
    writeBin(jsonlite::base64_dec(session$Page$captureScreenshot()$data), Sys.getenv("PENCIL_MAP_SHOT"))
  }
  # Exercise the two cameras independently, then give late Shiny messages time to arrive.
  drag(0L)
  drag(1L)
  Sys.sleep(1)
  # A drag must neither dispatch a selection nor change the active barcode.
  check("Dragging does not pick a different cell", js("picks.length === 0 && initialCell && barcode() === initialCell"))
  # WebGL capability is constant. Camera movement should stay in the browser.
  check("No WebGL feedback or widget redraws during rotation",
        js("redraws === 0 && probes === 0"))
  cat("WebGL events:", js("probes"), "plot renders:", js("redraws"), "\n")
  # Neighbor overlap counts shared neighbor IDs divided by k. Rotation changes neither input.
  check("Rotation preserves coordinates and measured overlap",
        js("coords() === originalCoords && document.querySelector('#explore-um_overlap').textContent === initialOverlap"))
  # Hide the neighbor rings and compare both cameras after the overlay disappears.
  app$run_js("window.afterDrag=JSON.stringify(cameras()); document.querySelector('#explore-um_rings').click()")
  wait_until("maps().every(g => !g.data.some(t => t.name === 'Graph neighbors'))")
  check("Toggling neighbor rings preserves both cameras", js("JSON.stringify(cameras()) === afterDrag"))
  # Fit seed 43 as a comparison while leaving the seed 42 views on screen.
  app$run_js("document.querySelector('#explore-um_seed2').click()")
  # Require completed 2D and 3D rows. A count containing the digits 43 does not identify a seed.
  wait_until(r"--(['2D','3D'].every(dim =>
    [...document.querySelectorAll('#explore-um_seeds tr')].some(row =>
      row.cells[0]?.textContent.trim() === dim && row.cells[1]?.textContent.trim() === '43')))--", 180)
  Sys.sleep(.6)
  # The comparison result must preserve the radio button, ring preference and cameras.
  check("A second seed preserves the current view and controls",
        js("viewIs(3) && selectedDim() === '3' && !document.querySelector('#explore-um_rings').checked && JSON.stringify(cameras()) === afterDrag"))
  if (load_large) {
    # Return to the initial view, then click a real point in the dense cloud.
    app$run_js("maps()[0].querySelector('[data-attr=resetCameraDefault3d], [data-title*=Default], [data-title*=default]').click()")
    Sys.sleep(.8)
    # Measure the canvas again after resetting the view in the larger example.
    centre <- js(r"--((() => {
      const r = maps()[0].querySelector('.gl-container canvas').getBoundingClientRect();
      return [r.left+r.width*.48, r.top+r.height*.50];
    })())--")
    # Send one press and release at the same location to distinguish a click from a drag.
    for (type in c("mouseMoved","mousePressed","mouseReleased")) {
      session$Input$dispatchMouseEvent(type = type, x = centre[[1]], y = centre[[2]],
        button = if (type == "mouseMoved") "none" else "left",
        buttons = as.integer(type == "mousePressed"), clickCount = 1L)
      Sys.sleep(.25)
    }
    # Let the linked selection propagate before comparing the event ID and barcode.
    app$wait_for_idle()
    check("A genuine 3D click still selects exactly one cell", js("picks.length === 1 && picks[0] === barcode() && barcode() !== initialCell"))
  }
  # Return through the visible control and check both trace types again.
  app$run_js("document.querySelector('#explore-um_dims input[value=\"2\"]').click()")
  wait_until("viewIs(2)")
  check("Switch back to 2D restores both planar views", js("selectedDim() === '2' && viewIs(2)"))
  # Include server errors that may have gone unnoticed in the visible controls.
  logs <- app$get_logs()
  check("No Shiny errors", !any(logs$level == "error" | grepl("Error in", logs$message)))
  # Exit with failure if any individual check failed.
  if (failures) stop(failures, " map interaction checks failed.")
}
run()
