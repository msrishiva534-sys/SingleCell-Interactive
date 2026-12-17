library(shiny)
root <- normalizePath(".")
# A retained-cell analysis needs at least one cell. These outputs should explain
# why expression values are unavailable when the final cell is excluded.
expression_outputs <- c("explains_itself", "four_tables", "h_input_totals", "h_scaled_totals",
  "intro_answer", "log1p_story", "nora_scaling", "norm_formula", "norm_table",
  "p_a", "p_b", "p_c", "p_d", "target_story", "trace_table")
# With no candidates there is also no QC reference, decision table or trace.
candidate_outputs <- c(expression_outputs, "amy_current", "amy_status", "amy_story",
  "backtrace", "candidates", "context", "doublet", "h_after", "h_before", "h_genes",
  "h_genes_info", "h_logtotal", "h_logtotal_info", "h_mtlogit", "h_mtlogit_info",
  "h_mtpct", "h_mtpct_info", "h_topk", "h_topk_info", "h_total", "h_total_info",
  "limits_table", "mad_steps", "mad_strip", "mt_table", "qc_selected", "qc_summary",
  "qc_table", "review_steps", "review_table", "topk_table")
# Require an explicit explanation for every suppressed output. Unexpected Shiny
# validation errors used to be counted as skipped even in a populated state.
report <- function(sess, filter = "", except = "export|^$", guarded = character(), reason = NULL) {
  # Probe every registered Learn output except the download handler.
  out <- sort(names(sess$.__enclos_env__$private$outs))
  out <- out[grepl(filter, out) & !grepl(except, out)]
  # Gather the names and error messages, leaving ordinary errors fatal.
  messages <- character()
  for (key in out) {
    tryCatch(sess$getOutput(key), shiny.silent.error = function(e) {
      messages[[key]] <<- conditionMessage(e)
    })
  }
  # Require the exact IDs as well as the validation message. Returning stale
  # numbers for a blocked output is a failure even if another output is hidden.
  expected <- if (length(guarded)) paste0("learn-", guarded) else character()
  stopifnot(setequal(names(messages), expected), !sess$isClosed())
  if (length(expected)) stopifnot(all(messages == reason))
  # Report validated empty states separately from successfully rendered values.
  cat("Learn outputs", length(out) - length(messages), "rendered,",
      length(messages), "expected validation messages checked\n")
}
testServer(shinyAppDir(root),{
 session$setInputs(`learn-bag`="Bob",`learn-bag2`="Joe",`learn-gene`="G01",`learn-guess`=FALSE,`learn-guess_min`=4,`learn-nm_total`=5,`learn-nm_genes`=5,`learn-nm_topk`=5,`learn-nm_mt`=3,`learn-mt_pct`=8,`learn-amy`=FALSE,`learn-target_rule`="fixed",`learn-target_fixed`=60,`learn-umi_reads`="R1 R1 R1 R2 R2",`learn-soup_range`=c(0,100),`learn-owned_orange`=0,`learn-dbl_a`="Bob",`learn-dbl_b`="Mia",
 `explore-filtered`="filtered",`explore-mt_prefix`="MT",`explore-top_k`=5,`explore-nm_total`=5,`explore-nm_genes`=5,`explore-nm_topk`=5,`explore-nm_mt`=3,`explore-mt_pct`=8,`explore-target_rule`="fixed",`explore-target_fixed`=60,`explore-raw_ok`=FALSE)
 show_output <- function(key) tryCatch({
   value <- session$getOutput(paste0("learn-", key))
   if (is.list(value)) value$html else value
 }, shiny.silent.error = function(e)conditionMessage(e))
 contains <- function(key, term) {
   val <- show_output(key)
   if(!grepl(term, val, fixed=TRUE)) stop("Missing ", term, " from ", key, " got ", substr(val, 1, 500))
 }
 report(session,"learn")
 contains("context","7 retained")
 contains("contamination","peaks at 5%")
 contains("amy_story","0.6 expected red counts")
 contains("amy_status","10 pencils for normalization (2 red, 1 orange)")
 contains("amy_current","10 pencils")
 contains("amy_story","Tick the Amy checkbox")
 session$setInputs(`learn-amy`=TRUE, `learn-owned_orange`=4)
 contains("amy_status","8 pencils for normalization (1 red, 0 orange)")
 contains("amy_current","8 pencils")
 contains("amy_story","8 total / 1 red")
 contains("amy_story","12% came from the floor")
 session$setInputs(`learn-amy`=FALSE, `learn-owned_orange`=0)
 contains("amy_current","10 pencils")
 contains("amy_story","Tick the Amy checkbox")
 session$setInputs(`learn-dbl_b`="Joe", `learn-guess`=TRUE, `learn-guess_min`=4)
 contains("doublet","same proportions")
 contains("mad_steps","[ln(1 + 9) + ln(1 + 10)] / 2")
 contains("mad_steps",sprintf("%.6f",mean(log1p(c(9, 10)))))
 report(session,"learn")
 session$setInputs(`learn-soup_range`=c(100,150))
 contains("soup_practice","No background droplets selected")
 report(session,"learn")
 session$setInputs(`learn-guess_min`=50)
 contains("context","No bags reach")
 report(session, "learn", guarded = candidate_outputs,
        reason = "No bags reach this minimum. Lower the count cutoff or turn off the guess rule.")
 session$setInputs(`learn-guess_min`=25, `learn-target_rule`="median")
 contains("context","1 retained")
 contains("amy_current","Amy is excluded")
 report(session,"learn")
 session$setInputs(`learn-ov_bag`="Tess",`learn-ov_keep`="FALSE",`learn-ov_reason`="test",`learn-ov_apply`=1L)
 contains("context","0 retained")
 contains("review_steps","Set Tess aside")
 contains("log1p_story","No bags remain for expression")
 report(session, "learn", guarded = expression_outputs,
        reason = "No bags remain for expression analysis. Review exclusions or reset the decisions.")
 session$setInputs(`learn-ov_clear`=1L, `learn-guess`=FALSE)
 contains("context","7 retained")
 report(session,"learn")
 session$setInputs(`learn-amy`=TRUE,`learn-gene`="G04",`learn-bag`="Amy",`learn-target_rule`="fixed")
 contains("log1p_story","normalization total to 8. QC still uses the original 10 counts")
 contains("log1p_story","ln(1 + 60 x 1 / 8) = 2.1401")
 report(session,"learn")
 cat("All Learn regressions passed.\n")
})
source(file.path(root,"R","mod_learn.R"))
tag <- as.character(pick_link("explore-pick", 'A" <example> & \' name'))
stopifnot(grepl('this.dataset.value',tag, fixed=TRUE),
          grepl('&quot;',tag,fixed=TRUE),
          !grepl('<example>',tag,fixed=TRUE))
cat("HTML encoding passed.\n")
