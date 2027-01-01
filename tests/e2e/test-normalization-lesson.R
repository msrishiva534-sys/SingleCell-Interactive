# From the application root, run Rscript --vanilla tests/e2e/test-normalization-lesson.R.
# These are browser regression expectations for the bundled panel, not accuracy scores.
Sys.setenv(NOT_CRAN = "true", no_proxy = "127.0.0.1,localhost")

# Keep browser artifacts and worker files out of the application checkout.
run <- function() {
  copy <- tempfile("normalization-browser-")
  stopifnot(dir.create(copy))
  # Copy the production app and its fixtures without replacing any worker or method.
  stopifnot(all(file.copy(c("app.R", "R", "www", "data", "tools"), copy, recursive = TRUE)))
  # Start a private headless Chrome profile and always close it, even on timeout.
  browser <- chromote::Chromote$new(browser = chromote::Chrome$new(args = c(
    chromote::default_chrome_args(), "--no-first-run", "--disable-background-networking",
    "--use-angle=swiftshader", "--enable-unsafe-swiftshader")))
  on.exit(browser$close())
  # Drive the temporary copy in this browser at a laptop-sized viewport.
  chromote::set_default_chromote_object(browser)
  app <- shinytest2::AppDriver$new(copy, name = "normalization-lesson", width = 1366, height = 920,
                                    load_timeout = 90000, timeout = 30000)
  # Stop the app before Chrome so a failing assertion cannot leave a server running.
  on.exit(app$stop(), add = TRUE, after = FALSE)

  # Read what the browser rendered, reducing runs of whitespace around formatted numbers.
  text <- function(id) app$get_js(sprintf(
    "document.getElementById('explore-%s')?.innerText?.replace(/\\s+/g,' ').trim() || ''", id))
  # A background PCA can outlast a button click. Wait for its actual completion message.
  wait_text <- function(id, expected, seconds = 30) {
    deadline <- Sys.time() + seconds
    repeat {
      value <- text(id)
      if (grepl(expected, value, fixed = TRUE)) return(invisible(TRUE))
      if (Sys.time() >= deadline) stop("Expected ", expected, " in ", id, ", observed ", value)
      Sys.sleep(0.15)
    }
  }
  # Report independent problems together, then return a nonzero exit status for any failure.
  failures <- character()
  check <- function(label, ok, detail = "") {
    if (!isTRUE(ok)) failures <<- c(failures, label)
    cat(if (isTRUE(ok)) "PASS" else "FAIL", label, detail, "\n")
  }
  # Switching tabs resumes suspended Shiny outputs, so wait before reading their contents.
  tab <- function(name) {
    app$set_inputs("explore-pill" = name)
    app$wait_for_idle()
  }
  # Require a visible control, not a matching ID hidden in a different tab.
  visible <- function(id) isTRUE(app$get_js(sprintf(
    "!!document.getElementById('explore-%s')?.getClientRects().length", id)))
  # Read a single output after completing an action, including a possible server redraw.
  click <- function(id) {
    stopifnot(visible(id))
    app$click(paste0("explore-", id), wait_ = FALSE)
    app$wait_for_idle()
  }
  # Begin on the public 80-cell example and keep a reference to its original fit.
  app$set_inputs(top = "explore")
  click("pbmc")
  wait_text("context", "80 retained")
  # The two-cell comparison uses the imported panel and can be explored before fitting PCA.
  tab("Normalize")
  # Selectize hides its backing select. Check the visible text box instead.
  check("Two cells can be compared before PCA", visible("np_other-selectized") && visible("np_mode"))
  check("The blood example offers the LYZ comparison and a contrasting pair",
        visible("np_try") && visible("np_contrast"))
  if (length(failures)) stop("Two-cell controls unavailable. Stopping before PCA.")
  wait_text("np_chart", "5 of 70")
  click("fit")
  wait_text("fit_status", "Ready ·", seconds = 120)
  original <- text("fit_status")

  # Independently read the published subset and do the arithmetic without application helpers.
  x <- as.matrix(read.delim("data/examples/pbmc_small.tsv.gz", row.names = 1, check.names = FALSE))
  cell <- "ATGCCAGAACGACT"
  depth <- sum(x[, cell])
  stopifnot(depth == 70, sum(x) == 19633, x["IL7R", cell] == 5, x["CD79A", cell] == 0)
  # Use retained library totals as the denominator, even when changing the selected gene.
  log_value <- function(target) log1p(x["IL7R", cell] * target / depth)
  residual <- function(gene) {
    mu <- depth * sum(x[gene, ]) / sum(x)                   # Cell depth times the observed pooled gene share.
    (x[gene, cell] - mu) / sqrt(mu + mu^2 / 100)            # Analytic Pearson residual at the chosen theta.
  }
  # Test displayed numbers to six decimal places, allowing the mathematical minus sign.
  contains_number <- function(value, expected) {
    value <- gsub("−", "-", value, fixed = TRUE)
    numbers <- regmatches(value, gregexpr("-?[0-9]+[.][0-9]{6,}", value))[[1L]]
    any(abs(as.numeric(numbers) - expected) <= 5.1e-7)
  }
  # Set real browser controls without requiring a redraw for a repeated selection.
  select <- function(gene, method) {
    app$set_inputs("explore-bc" = cell, "explore-gene" = gene, "explore-rp_change" = method,
                   wait_ = FALSE)
    app$wait_for_idle()
  }
  # Opening an explanation must work before a graph or method preview has been requested.
  start <- text("rp_active")
  # Compute the two shares from the file, independently of the displayed trace.
  pct <- function(i) sprintf("%.2f%%", 100 * x["LYZ", i] / sum(x[, i]))
  click("np_try")
  wait_text("np_chart", "98 of 463")
  check("LYZ counts use cells 24 and 25 and all 230 genes",
        grepl("49 of 231", text("np_chart"), fixed = TRUE) && grepl("230 genes", text("np_chart")))
  app$set_inputs("explore-np_mode" = "share")
  wait_text("np_chart", pct(25))
  check("Twice the count can represent almost the same share",
        grepl(pct(24), text("np_chart"), fixed = TRUE) && grepl("21.2%", text("np_chart"), fixed = TRUE))
  click("np_contrast")
  wait_text("np_chart", pct(67))
  check("A higher count can give a smaller share without changing cell A",
        grepl("87 of 745", text("np_chart")) && grepl("smaller share", text("np_chart")) &&
        grepl(colnames(x)[24], text("np_chart"), fixed = TRUE))
  app$run_js("document.querySelector('#explore-np_math > summary').click()")
  check("The calculation identifies the source column and the division",
        grepl(colnames(x)[67], text("np_math"), fixed = TRUE) &&
        grepl("87 ÷ 745", text("np_math"), fixed = TRUE))
  tab("Counts & models")
  check("Counts & models follows the same cell and gene without a second pair panel",
        !visible("np_mode") && grepl("LYZ", text("context")) && grepl(colnames(x)[24], text("context")))
  # The next tab changes the reference from a second cell to all retained cells.
  wait_text("md_body", "LYZ")
  mu <- sum(x[, 24]) * sum(x["LYZ", ]) / sum(x)
  point <- (x["LYZ", 24] - mu) / sqrt(mu + mu^2 / 100)
  check("The selected cell and its expected count come before trial methods",
        grepl("49 observed", text("md_body"), fixed = TRUE) &&
        grepl(sprintf("%.2f expected", mu), text("md_body"), fixed = TRUE) &&
        isTRUE(app$get_js("document.getElementById('explore-md_body').getBoundingClientRect().top < document.getElementById('explore-rp_active').getBoundingClientRect().top")))
  # A low cap makes the difference between the orange point and the limited value visible.
  app$run_js("document.getElementById('explore-md_clip').closest('details').querySelector('summary').click()")
  stopifnot(visible("md_clip"))
  app$set_inputs("explore-md_clip" = 2)
  # Wait for this setting to appear before comparing the plotted and clipped values.
  wait_text("md_body", "After clipping 2")
  check("The orange dot still reports its plotted value when clipping is active",
        grepl(sprintf("Orange dot %.2f", point), text("md_body"), fixed = TRUE) &&
        grepl("After clipping 2", text("md_body"), fixed = TRUE))
  app$set_inputs("explore-md_clip" = NA_real_, wait_ = FALSE)
  tab("Normalize")
  wait_text("np_chart", pct(67))
  select("IL7R", "target_fixed")
  check("Normalize shows the lesson before graph construction", visible("nl_body"))
  summary <- "#explore-nl_work > summary"
  check("The calculation has a native keyboard-accessible disclosure",
        isTRUE(app$get_js(sprintf("!!document.querySelector('%s')", summary))))
  if (length(failures)) stop("Lesson unavailable. Formula and interaction checks were not run.")
  # Focus the summary with the calculation initially closed, then exercise the native Enter action.
  app$run_js(r"--(
    window.lesson = () => document.getElementById('explore-nl_body');
    window.work = () => document.getElementById('explore-nl_work');
    window.heading = () => work().querySelector('summary');
    work().open = false;
    heading().focus();
  )--")
  check("The focused summary exposes an explanation for the value",
        isTRUE(app$get_js(r"--(
          document.activeElement === heading() &&
          [heading(), ...heading().querySelectorAll('[title],[data-tip]')].some(
            el => !!(el.title || el.dataset.tip || '').trim())
        )--")))
  keyboard <- app$get_chromote_session()$Input
  invisible(keyboard$dispatchKeyEvent(type = "keyDown", key = "Enter", code = "Enter",
                                      windowsVirtualKeyCode = 13, text = "\r"))
  invisible(keyboard$dispatchKeyEvent(type = "keyUp", key = "Enter", code = "Enter", windowsVirtualKeyCode = 13))
  check("Enter opens the calculation", isTRUE(app$get_js("work().open")))
  # Each new lesson may start closed. Click the summary to reveal its underlying calculation.
  open_work <- function() {
    app$run_js("work().open = false; heading().click();")
    stopifnot(isTRUE(app$get_js("work().open")))
    text("nl_work")
  }
  fixed <- open_work()
  check("Fixed log explains the selected count, depth and target",
        contains_number(fixed, log_value(10000)) && grepl("log|ln", fixed, ignore.case = TRUE) &&
          grepl("10000", gsub(",", "", fixed)) && grepl("70", fixed, fixed = TRUE))
  # Inspect the median formula without adopting the trial or editing the fixed baseline.
  select("IL7R", "target_median")
  median_work <- open_work()
  target <- median(colSums(x))
  check("Median-depth log uses the retained median of 180",
        target == 180 && contains_number(median_work, log_value(target)) && grepl("180", median_work))
  # Changing just the transform keeps the active fixed depth even after viewing the median lesson.
  select("IL7R", "freeman_tukey")
  root_work <- open_work()
  scaled <- x["IL7R", cell] * 10000 / depth
  check("Freeman-Tukey shows both calculations for the same barcode before building a graph",
        contains_number(root_work, sqrt(scaled) + sqrt(scaled + 1) - 1) &&
          contains_number(root_work, log_value(10000)) && grepl("Freeman", text("nl_body")) &&
          identical(text("rp_active"), start))
  # An observed zero can still be below the fitted mean, giving a negative residual.
  select("CD79A", "pearson")
  zero <- open_work()
  check("CD79A has an observed zero and a negative Pearson residual",
        contains_number(zero, residual("CD79A")) && grepl("CD79A", text("nl_body")) &&
          grepl(cell, text("nl_body"), fixed = TRUE) && grepl("\\b0\\b", zero))
  # A five-count gene in this shallow cell exceeds the square-root clipping threshold.
  select("IL7R", "pearson")
  high <- open_work()
  raw <- residual("IL7R")
  limit <- sqrt(ncol(x))
  check("IL7R shows the raw residual separately from the clipped value",
        raw > limit && contains_number(high, raw) && contains_number(high, limit) &&
          grepl("clip", high, ignore.case = TRUE))
  check("Pearson formula uses the actual totals and variance parameter",
        grepl("sqrt|√", high, ignore.case = TRUE) && grepl("19633", gsub(",", "", high)) &&
          grepl("100", high) && grepl("70", high))
  # Click the displayed result tile with a real Chrome pointer, independently of the summary.
  app$run_js(r"--(
    work().open = false;
    window.resultTile = () => lesson().querySelector('.pl-flow button[data-pl-jump="explore-nl_work"]:last-child');
    resultTile().scrollIntoView({block:'center', behavior:'instant'});
  )--")
  # Re-read the geometry after hover since displaying the unit text may change the tile height.
  for (event in c("mouseMoved", "mousePressed", "mouseReleased")) {
    point <- app$get_js(r"--((() => {
      const r = resultTile().getBoundingClientRect();
      return [r.left + r.width * 0.5, r.top + 14];
    })())--")
    invisible(keyboard$dispatchMouseEvent(type = event, x = point[[1]], y = point[[2]],
      button = if (event == "mouseMoved") "none" else "left",
      buttons = as.integer(event == "mousePressed"), clickCount = 1L))
    # Read real hover colors from the numerical tile. The browser renders its explanation in ::after.
    if (event == "mouseMoved") {
      ratio <- app$get_js(r"--(
        (() => {
          const tile = resultTile();
          const tip = getComputedStyle(tile, '::after');
          if (tip.display === 'none' || !tile.matches(':hover')) return 0;
          // Convert sRGB channels to linear light, then weight them for relative luminance.
          const luminance = color => {
            const channel = color.match(/[0-9.]+/g).slice(0, 3).map(n => Number(n)/255);
            const [r,g,b] = channel.map(c => c <= 0.04045 ? c/12.92 : ((c+0.055)/1.055)**2.4);
            return 0.2126*r + 0.7152*g + 0.0722*b;
          };
          // Normal-size text needs at least 4.5 to 1 contrast against the tile it is drawn on.
          const a = luminance(tip.color), b = luminance(getComputedStyle(tile).backgroundColor);
          return (Math.max(a,b) + 0.05) / (Math.min(a,b) + 0.05);
        })()
      )--")
      check("Residual tile hover text is legible", ratio >= 4.5, sprintf("%.2f to 1", ratio))
    }
  }
  check("Clicking the numerical residual opens its own calculation",
        isTRUE(app$get_js("work().open && document.activeElement === heading()")))
  # Expand the real data table and wait for its asynchronous Shiny binding.
  app$run_js("document.querySelector('#explore-nl_row > summary').click();")
  wait_text("nl_cells", cell)
  # Check the first three fields of the actual barcode row, without depending on its sort position.
  fields <- app$get_js(r"--((() => {
    const rows = [...document.querySelectorAll('#explore-nl_cells tbody tr')];
    const selected = rows.find(r => r.cells[0].innerText.trim() === 'ATGCCAGAACGACT');
    return selected ? [...selected.cells].map(td => td.innerText.trim()).join('|') : '';
  })())--")
  check("Underlying IL7R row shows the imported count and cell depth",
        identical(fields, paste(cell, x["IL7R", cell], depth, sep = "|")))
  # A nested widget must stay inside its section and leave the next calculation readable.
  check("Barcode table stays inside its lesson panel", isTRUE(app$get_js(r"--(
    (() => {
      const box = lesson().getBoundingClientRect();
      const row = document.getElementById('explore-nl_row').getBoundingClientRect();
      const table = document.querySelector('#explore-nl_cells table').getBoundingClientRect();
      return table.width > 0 && table.left >= box.left - 1 && table.right <= box.right + 1 &&
             table.top >= row.top && table.bottom <= row.bottom + 1;
    })()
  )--")))
  # Detect lateral overflow and overlapping sibling cards at the laptop viewport.
  check("The open lesson fits without obscuring adjacent controls", isTRUE(app$get_js(r"--(
    (() => {
      const box = lesson().getBoundingClientRect();
      const controls = document.getElementById('explore-rp_run').getBoundingClientRect();
      const separate = controls.bottom <= box.top || controls.top >= box.bottom ||
                       controls.right <= box.left || controls.left >= box.right;
      return box.width > 0 && box.left >= 0 && box.right <= innerWidth + 1 && separate &&
             lesson().scrollWidth <= lesson().clientWidth + 1;
    })()
  )--")))
  # Methods requiring package estimates must not reuse Pearson arithmetic or fabricate a fit.
  for (method in c("scran", "sct")) {
    select("IL7R", method)
    guidance <- text("nl_body")
    check(paste(method,"presents a biological use, a failure and a check before a fit"),
       all(vapply(c("When it can help","When it can mislead","What to check","Illustrations only",
         if (method=="scran") "activated T cells" else "four cells"), function(x)
           grepl(x,guidance,fixed=TRUE),logical(1))))
    check(paste(method, "gives preview guidance without a fitted result"),
          grepl("preview", guidance, ignore.case = TRUE) &&
            grepl(method, guidance, ignore.case = TRUE) && !contains_number(guidance, raw))
  }
  # Reading numbers and switching diagnostic choices must leave both the fit and graph untouched.
  check("Diagnostics preserve the active PCA and normalization",
        identical(original, text("fit_status")) && identical(start, text("rp_active")) &&
          !visible("rp_apply") && !visible("rp_return"))
  tab("Neighbors")
  wait_text("gr_status", "No graph yet")
  check("No graph was silently built", grepl("No graph yet", text("gr_status"), fixed = TRUE))
  # Changing the source must replace both cells and remove all blood-specific guidance.
  click("demo")
  wait_text("context", "CLASSROOM MTX")
  tab("Normalize")
  app$set_inputs("explore-gene" = "G03", "explore-bc" = "Bob", "explore-np_other" = "Joe")
  wait_text("np_chart", "Joe")
  check("Two zeros in the classroom matrix do not imply absence",
        !visible("np_try") && !grepl("LYZ", text("np_chart")) && grepl("both", text("np_chart")) &&
        grepl("Bob", text("np_chart")) && !grepl("NaN|Inf", text("np_chart")))
  if (length(failures)) stop(sprintf("%d normalization lesson checks failed", length(failures)))
}

# Run in an isolated Chrome profile and release it on any test failure.
run()
