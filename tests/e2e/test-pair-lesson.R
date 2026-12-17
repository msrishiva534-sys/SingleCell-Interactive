# Run Rscript --vanilla tests/e2e/test-pair-lesson.R from the application root.
# Check the bundled public observations in Chrome, independent of any biological labels.
Sys.setenv(NOT_CRAN = "true", no_proxy = "127.0.0.1,localhost")
run <- function() {
  # Give the worker and browser a fresh application and close both on every exit.
  copy <- tempfile("pair-lesson-browser-")
  stopifnot(dir.create(copy), all(file.copy(c("app.R", "R", "www", "data", "tools"), copy, recursive = TRUE)))
  browser <- chromote::Chromote$new(browser = chromote::Chrome$new(args = c(
    chromote::default_chrome_args(), "--no-first-run", "--disable-background-networking",
    "--use-angle=swiftshader", "--enable-unsafe-swiftshader")))
  on.exit(browser$close())
  chromote::set_default_chromote_object(browser)
  app <- shinytest2::AppDriver$new(copy, name = "pair-lesson", width = 1366, height = 920,
                                    load_timeout = 90000, timeout = 120000)
  on.exit(app$stop(), add = TRUE, after = FALSE)

  # A missing control should fail explicitly before dependent actions are attempted.
  check <- function(label, ok) {
    if (!isTRUE(ok)) stop("FAIL ", label)
    cat("PASS", label, "\n")
  }
  # Selectize hides its native select. Check the visible replacement when present.
  visible <- function(id) isTRUE(app$get_js(sprintf(
    "(() => {const e = document.getElementById('explore-%s');
            return !!(e?.selectize?.$control?.[0] || e)?.getClientRects().length;})()", id)))
  click <- function(id) {
    stopifnot(visible(id))
    app$click(paste0("explore-", id), wait_ = FALSE)
    app$wait_for_idle()
  }
  tab <- function(name) {
    app$set_inputs("explore-pill" = name, wait_ = FALSE)
    app$wait_for_idle()
  }
  # Normalize whitespace and thousands separators while keeping numerators and denominators intact.
  text <- function(id) app$get_js(sprintf(
    "document.getElementById('explore-%s')?.innerText?.replace(/,/g,'').replace(/\\s+/g,' ').trim() || ''", id))
  # A background refit can outlast the click. Poll for the requested output instead of sleeping a fixed time.
  wait <- function(id, expected) {
    limit <- Sys.time() + 120
    repeat {
      value <- text(id)
      if (grepl(expected, value)) return(value)
      if (Sys.time() >= limit) stop("Missing ", expected, " in ", id, " · ", value)
      Sys.sleep(0.2)
    }
  }
  # Use the original classroom MTX as a small fixture with known mitochondrial rows.
  app$set_inputs(top = "explore")
  click("demo")
  tab("Quality control")
  check("QC offers a depth plot and a metric choice", visible("q_depth") && visible("q_depth_y"))
  app$set_inputs("explore-q_depth_y" = "mt_pct", "explore-bc" = "Amy", wait_ = FALSE)
  app$wait_for_idle()
  # Convert a count and raw percentage to plot pixels using Shiny's actual axis limits.
  count <- read.csv("data/classroom/counts.csv", row.names = 1)
  mt <- read.csv("data/classroom/features.csv")$is_mt
  total <- sum(count$Joe)
  share <- 100 * sum(count$Joe[mt]) / total
  axes <- app$get_value(output = "explore-q_depth")$coordmap
  panel <- axes$panels[[1]]
  pixel <- function(value, from, to) {
    domain <- panel$domain
    size <- panel$range
    size[[from]] + (value - domain[[from]]) / (domain[[to]] - domain[[from]]) * (size[[to]] - size[[from]])
  }
  # Use real Chrome events on the image so a broken Shiny click binding fails the test.
  app$run_js("document.querySelector('#explore-q_depth img').scrollIntoView({block:'center',behavior:'instant'})")
  rect <- app$get_js("(() => {const r=document.querySelector('#explore-q_depth img').getBoundingClientRect();
                       return [r.x,r.y,r.width,r.height];})()")
  x <- rect[[1]] + pixel(log10(total), "left", "right") * rect[[3]] / axes$dims$width
  y <- rect[[2]] + pixel(share, "bottom", "top") * rect[[4]] / axes$dims$height
  pointer <- app$get_chromote_session()$Input
  for (type in c("mousePressed", "mouseReleased"))
    pointer$dispatchMouseEvent(type = type, x = x, y = y, button = "left", clickCount = 1L)
  app$wait_for_idle()
  wait("q_cell", "Joe")
  check("A point at Joe's depth and MT percentage selects Joe", identical(app$get_value(input = "explore-bc"), "Joe"))
  # The small PBMC panel lacks identified MT genes. The fallback must still show actual measurements.
  click("pbmc")
  wait("context", "80 retained")
  tab("Quality control")
  app$wait_for_idle()
  check("A panel without MT annotation discloses the gene-count view",
        grepl("gene|feature", text("q_depth_note"), ignore.case = TRUE) && isTRUE(app$get_js(
          "document.querySelector('#explore-q_depth img')?.naturalWidth > 0")))
  # Fit the public example and capture both independently optimized maps in one real download.
  click("fit")
  wait("fit_status", "Ready ·")
  tab("Neighbors")
  app$set_inputs("explore-gr_npcs" = 30, "explore-gr_k" = 15, "explore-um_epochs" = 60,
                 "explore-um_init" = "random", wait_ = FALSE)
  app$wait_for_idle()
  click("gr_all")
  tab("UMAP")
  wait("um_status", "Ready ·")
  wait("um_overlap", "Local overlap")
  check("An explicit random start is recorded as requested", grepl("requested start random", text("um_status"), fixed = TRUE))
  snapshot <- function() {
    tab("Compare & export")
    archive <- app$get_download("explore-export", filename = tempfile(fileext = ".zip"))
    files <- utils::unzip(archive, exdir = tempfile("pair-export-"))
    wanted <- c("scores.csv", "clusters.csv", "graph_edges.csv", "umap_2d.csv", "umap_3d.csv")
    stopifnot(all(wanted %in% basename(files)))
    out <- lapply(files[match(wanted, basename(files))], read.csv, check.names = FALSE)
    tab("UMAP")
    setNames(out, wanted)
  }
  before <- snapshot()
  ids <- colnames(read.delim("data/examples/pbmc_small.tsv.gz", row.names = 1, check.names = FALSE))
  aliases <- setNames(paste0("bag", seq_along(ids)), ids)
  chosen <- app$get_value(input = "explore-bc")
  # Follow a non-default partner outside the selected cell's directed PC neighborhood.
  graph <- before[["graph_edges.csv"]]
  directed <- graph$neighbor[graph$barcode == aliases[[chosen]]]
  stopifnot(length(directed) == 15, length(ids) == 80)
  partner <- setdiff(ids, c(chosen, names(aliases)[aliases %in% directed]))[1]
  app$run_js("document.getElementById('explore-um_math').open = true")
  app$wait_for_idle()
  # A late-mounted selectize can look usable while its first server update was lost.
  # Check the actual alternatives before changing the selected barcode or any other inputs.
  limit <- Sys.time() + 12
  repeat {
    available <- unlist(app$get_js("Object.keys(document.getElementById('explore-um_partner')?.selectize?.options || {})"))
    if (setequal(available, setdiff(ids, chosen)) || Sys.time() >= limit) break
    Sys.sleep(0.2)
  }
  check("The first partner list contains all 79 alternatives and excludes self",
        visible("um_partner") && setequal(available, setdiff(ids, chosen)))
  app$set_inputs("explore-um_partner" = partner, wait_ = FALSE)
  app$wait_for_idle()
  # Reconstruct the map distance from all exported coordinates independently of the on-screen calculation.
  # Compare the final answer after the last equals sign in each equation, excluding its operands.
  matches <- function(equation, expected) {
    value <- as.numeric(sub(".*= ([0-9.eE+-]+) .*", "\\1", equation))
    isTRUE(all.equal(value, expected, tolerance = 1e-8))
  }
  ab <- uwot:::find_ab_params(1, 0.1)
  for (d in 2:3) {
    app$set_inputs("explore-um_dims" = as.character(d), wait_ = FALSE)
    app$wait_for_idle()
    z <- before[[paste0("umap_", d, "d.csv")]]
    rows <- match(aliases[c(chosen, partner)], z$barcode)
    coords <- as.matrix(z[rows, paste0("UMAP", seq_len(d))])
    distance <- sqrt(sum((coords[1, ] - coords[2, ])^2))
    # Extract scalars so a coefficient name cannot make equal numerical values compare unequal.
    affinity <- 1 / (1 + ab[[1]] * distance^(2 * ab[[2]]))
    detail <- wait("um_calc", paste0(partner, ".*All ", d, " fitted axes"))
    pair_ids <- sub("Map distance.*", "", detail)
    check(paste0(d, "D partner, map distance and affinity match the export"),
          grepl(chosen, pair_ids, fixed = TRUE) && grepl(partner, pair_ids, fixed = TRUE) &&
            grepl("Map distance", detail, fixed = TRUE) && grepl("Map affinity", detail, fixed = TRUE) &&
            matches(sub("Map rank.*", "", detail), distance) &&
            matches(sub(".*Map affinity", "", detail), affinity))
    check(paste0(d, "D comparison shows map-only neighbors and pruning"),
          grepl("Map-only", detail, ignore.case = TRUE) && grepl("prun", detail, ignore.case = TRUE))
  }
  # Follow the same pair back to the original PC-space rank and directed-weight decision.
  click("um_pair_open")
  app$run_js("document.getElementById('explore-gr_pair_math').open = true")
  detail <- wait("gr_pair", partner)
  check("Neighbors explains why the chosen partner has zero outgoing weight",
        grepl(chosen, detail, fixed = TRUE) && grepl("Directed weight 0 .*outside", detail))
  check("Inspecting a pair and switching dimensions preserves all applied files", identical(before, snapshot()))
  check("No visible Shiny errors", isTRUE(app$get_js(
    "[...document.querySelectorAll('.shiny-output-error')].every(el => !el.getClientRects().length || !el.innerText.trim())")))
}
run()
