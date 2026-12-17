# End-to-end check: start the real app in a headless browser, click through
# the Learn tab, upload an MTX folder in Explore and backtrack a point.
# Run from the project root:  Rscript tests/e2e/test-app.R
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
Sys.setenv(NOT_CRAN = "true")
library(shinytest2)

# On Windows the browser can relaunch itself, which chromote's launcher cannot
# follow. Start a headless browser ourselves with a throwaway profile and connect.
browser <- Sys.getenv("CHROMOTE_CHROME")
if (!nzchar(browser)) {
  for (b in c("C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe",
              "C:/Program Files/Google/Chrome/Application/chrome.exe")) if (file.exists(b)) { browser <- b; break }
}
port <- 9300L + sample.int(500, 1)
profile <- tempfile("browser-profile")
dir.create(profile)
bproc <- processx::process$new(browser, c("--headless=new", "--disable-gpu", "--no-first-run", "--disable-extensions",
                                          paste0("--user-data-dir=", profile), paste0("--remote-debugging-port=", port), "about:blank"))
for (k in 1:60) {
  up <- tryCatch({ readLines(sprintf("http://127.0.0.1:%d/json/version", port), warn = FALSE); TRUE }, error = function(e) FALSE)
  if (up) break
  Sys.sleep(0.5)
}
Sys.setenv(no_proxy = "127.0.0.1,localhost")
chromote::set_default_chromote_object(chromote::Chromote$new(browser = chromote::ChromeRemote$new(host = "127.0.0.1", port = port)))
ok <- 0; fail <- 0
check <- function(desc, cond) {
  if (isTRUE(cond)) { ok <<- ok + 1; cat("PASS ", desc, "\n") } else { fail <<- fail + 1; cat("FAIL ", desc, "\n") }
}
html <- function(app, sel) paste(app$get_html(sel), collapse = "")

app <- AppDriver$new(".", name = "singlecell-interactive", load_timeout = 60000, timeout = 30000, width = 1400, height = 1000)
on.exit({ app$stop(); bproc$kill() })
app$wait_for_idle()

# ---- Learn ----
check("Bob/Joe tie answer shows 20 for both", grepl("Bob: 2 / 6 x 60 = 20", html(app, "#learn-intro_answer")) &&
      grepl("Joe: 4 / 12 x 60 = 20", html(app, "#learn-intro_answer")))
check("context bar shows 7 retained", grepl("7 retained", html(app, "#learn-context")))
check("matrix summary: 98 counts, 77 nonzero", grepl("98 counts, 77 nonzero entries, 10 bags", html(app, "#learn-matrix_summary")))
app$set_inputs(`learn-pill` = "2 Quality control"); app$wait_for_idle()
check("MAD steps show 0.262364", grepl("0.262364", html(app, "#learn-mad_steps")))
check("Nora is the only flagged bag", grepl("Flagged under the current decisions: Nora<", html(app, "#learn-qc_summary")))
app$set_inputs(`learn-nm_mt` = 2); app$wait_for_idle()
check("MT 2 MADs: Bob exceeds relative limit", grepl("Flagged under the current decisions: Bob, Nora", html(app, "#learn-qc_summary")))
app$set_inputs(`learn-nm_mt` = 3, `learn-nm_total` = 3); app$wait_for_idle()
check("Total 3 MADs: Nora and Tess flagged", grepl("Nora, Tess", html(app, "#learn-qc_summary")))
app$set_inputs(`learn-nm_total` = 5); app$wait_for_idle()

app$set_inputs(`learn-pill` = "3 Background & doublets"); app$wait_for_idle()
check("soup (0,100): 37 / 74 = 50%", grepl("37 red / 74 pooled counts = 50", html(app, "#learn-soup_practice")))
app$set_inputs(`learn-soup_range` = c(0, 25)); app$wait_for_idle()
check("soup (0,25): 20 / 43", grepl("20 red / 43 pooled counts = 46.51", html(app, "#learn-soup_practice")))
app$set_inputs(`learn-owned_orange` = 4); app$wait_for_idle()
ch <- html(app, "#learn-contamination")
check("owned orange 4 -> 12%", grepl(">12%<", ch) || grepl(">12.0%<", ch))
if (!grepl(">12%<", ch) && !grepl(">12.0%<", ch)) cat(substr(gsub("<[^>]+>", " ", ch), 1, 600), "\n")

app$set_inputs(`learn-pill` = "5 Expression", `learn-bag` = "Amy", `learn-gene` = "G04"); app$wait_for_idle()
eh <- html(app, "#learn-explains_itself")
check("Amy amber 6 -> 7.5 explained", grepl("from 6 to 7.500", eh) && grepl("denominator fell from 10 to 8", eh))
app$set_inputs(`learn-amy` = TRUE); app$wait_for_idle()
check("context shows Amy example on", grepl("Amy example on", html(app, "#learn-context")))
bt <- html(app, "#learn-backtrace")
check("backtrace Amy/G04 in Amy run: 1 x 60 / 8 = 7.5 and raw entry", grepl("1 x 60 / 8", bt) && grepl("matrix.mtx entry", bt))
app$set_inputs(`learn-bag` = "Nora"); app$wait_for_idle()
check("backtrace of removed Nora explains removal", grepl("was removed", html(app, "#learn-backtrace")))
app$set_inputs(`learn-amy` = FALSE, `learn-bag` = "Bob", `learn-gene` = "G01"); app$wait_for_idle()

app$set_inputs(`learn-target_rule` = "median"); app$wait_for_idle()
check("median target 9 in context", grepl("scale to 9", html(app, "#learn-context")))
app$set_inputs(`learn-target_rule` = "fixed"); app$wait_for_idle()

app$set_inputs(`learn-pill` = "6 Compare & export"); app$click("learn-lock"); app$wait_for_idle()
app$set_inputs(`learn-amy` = TRUE); app$wait_for_idle()
cmp <- html(app, "#learn-compare")
check("compare: Amy changed, nothing added/removed", grepl("changed on the shared set:\\s*</strong>\\s*Amy\\s*</p>", cmp) && grepl("Removed</td>\\s*<td>0</td>", cmp))
app$set_inputs(`learn-amy` = FALSE); app$wait_for_idle()

# ---- Explore: upload MTX ----
app$set_inputs(top = "explore"); app$wait_for_idle()
check("explore asks for files", grepl("Open my data", html(app, "#explore-status")))
fx <- normalizePath("tests/fixtures/mex_dup_barcode")
app$upload_file(`explore-files` = file.path(fx, c("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"))); app$wait_for_idle()
check("bad upload shows import error naming the field", grepl("[barcode]", html(app, "#explore-status"), fixed = TRUE))

mx <- normalizePath("tests/fixtures/mex_mixed_panel")
app$upload_file(`explore-files` = file.path(mx, c("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"))); app$wait_for_idle()
check("upload ok: asks to confirm raw counts", grepl("One more step", html(app, "#explore-status")))
app$set_inputs(`explore-raw_ok` = TRUE, `explore-mt_prefix` = "MT", `explore-top_k` = 5, `explore-target_fixed` = 60); app$wait_for_idle()
rep <- html(app, "#explore-import_report")
check("import report: 25 genes, antibody rows set aside", grepl(">25<", rep) && grepl("Antibody Capture", rep))
check("MT preview finds 3 genes", grepl("3 genes match", html(app, "#explore-mt_preview")))
app$set_inputs(`explore-pill` = "Quality control"); app$wait_for_idle()
# Without classroom labels all 10 bags are candidates: QC itself removes Empty
# (low total) and Nora (MT rule). Bag X passes every numeric check and is kept.
qs <- html(app, "#explore-q_summary")
check("explore QC: 2 removed, 8 retained (Bag X passes numeric QC)",
      grepl("Any flag \\(removed\\)</td>\\s*<td>2</td>", qs) && grepl("Retained</td>\\s*<td>8</td>", qs))
app$set_inputs(`explore-bc` = "BagX"); app$wait_for_idle()
check("explore: Bag X explained as passing every check", grepl("passed every check", html(app, "#explore-q_cell")))
app$set_inputs(`explore-pill` = "Trace a gene"); app$wait_for_idle()
app$set_inputs(`explore-gene` = "G01", `explore-bc` = "Joe"); app$wait_for_idle()
gb <- html(app, "#explore-g_back")
check("explore backtrace Joe/G01: 4 x 60 / 12 and raw entry '1 2 4'", grepl("4 x 60 / 12", gb) && grepl("1 2 4", gb))
check("explore ties: Bob shares Joe's value", grepl("Bob", html(app, "#explore-g_ties")))
app$set_inputs(`explore-bc` = "Mia"); app$wait_for_idle()
check("explore backtrace zero: no entry in sparse file", grepl("No entry in matrix.mtx", html(app, "#explore-g_back")))
app$set_inputs(`explore-bc` = "Nora"); app$wait_for_idle()
check("explore backtrace removed barcode", grepl("was removed", html(app, "#explore-g_back")))

# zip upload of the same folder
zf <- tempfile(fileext = ".zip"); zip::zip(zf, files = c("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"), root = normalizePath("data/classroom/mex"))
app$upload_file(`explore-files` = zf); app$wait_for_idle()
# The confirmation belongs to this upload alone.
app$set_inputs(`explore-raw_ok`=TRUE); app$wait_for_idle()
check("zip upload loads", grepl("10<", html(app, "#explore-import_report")))

unlink("tests/e2e/screens", recursive = TRUE); dir.create("tests/e2e/screens", showWarnings = FALSE)
app$set_inputs(top = "learn", `learn-pill` = "1 Matrix"); app$wait_for_idle()
app$get_screenshot("tests/e2e/screens/learn.png")
app$set_inputs(top = "explore", `explore-pill` = "Trace a gene"); app$wait_for_idle()
app$get_screenshot("tests/e2e/screens/explore.png")

logs <- app$get_logs()
errs <- logs[logs$level %in% c("error") | grepl("Error", logs$message), ]
check("no errors in shiny logs", nrow(errs) == 0)
if (nrow(errs)) { i <- which(logs$level %in% "error" | grepl("Error", logs$message)); for (k in i) print(logs$message[max(1, k - 3):min(nrow(logs), k + 12)]) }
cat(sprintf("\n%d passed, %d failed\n", ok, fail))
if (fail) quit(status = 1)
