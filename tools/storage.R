# Local maintenance only. Run from the project directory with all sessions stopped.
# Use base R so cleanup always works without the packages it is removing.
for (file in c("setup_plan", "setup_macos", "setup_demos", "setup_storage"))
  source(file.path("R", paste0(file, ".R")))
tryCatch(pl_storage_command(commandArgs(trailingOnly = TRUE)), error = function(e) {
  message(conditionMessage(e))
  quit(save = "no", status = 1L)
})
