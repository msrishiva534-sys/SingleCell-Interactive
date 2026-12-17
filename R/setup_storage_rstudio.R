# Use macOS dialogs before loading any add-on packages, including Shiny.
# Keep executable AppleScript constant. Display strings are arguments, never code.
pl_source_script <- 'on run argv
  set actionName to item 1 of argv
  set detail to item 2 of argv
  set caption to "SingleCell Interactive"
  activate
  try
    if actionName is "launch" then
      return button returned of (display dialog detail with title caption buttons {"Cancel", "Manage Storage", "Open App"} default button "Open App" cancel button "Cancel")
    else if actionName is "select" then
      set picked to choose from list (items 3 thru -1 of argv) with title "Manage Storage" with prompt detail OK button name "Preview Removal" without multiple selections allowed
      if picked is false then return "Cancel"
      return item 1 of picked
    else if actionName is "confirm" then
      return button returned of (display dialog detail with title "Uninstall R packages" buttons {"Cancel", "Remove Permanently"} default button "Cancel" cancel button "Cancel" with icon caution)
    else
      return button returned of (display dialog detail with title caption buttons {"OK"} default button "OK")
    end if
  on error number -128
    return "Cancel"
  end try
end run'

pl_source_dialog <- function(action, message, choices = NULL) {
  args <- c("-e", shQuote(pl_source_script), shQuote(c(action, message, unname(choices))))
  answer <- system2("/usr/bin/osascript", args, stdout = TRUE)
  if (!is.null(attr(answer,"status")) || length(answer) != 1L)
    stop("The storage dialog could not open. No further action was taken.")
  # Convert the selected display label back into a fixed category, never a path.
  if (action == "select") return(names(choices)[match(answer,choices)])
  answer
}

# Only an explicit Open App continues into installation. Every storage path exits.
pl_source_launch <- function(project, ask = pl_source_dialog) {
  answer <- ask("launch", paste("Open the app to check and prepare Basic packages.",
    "Manage Storage reviews private R packages without installing anything.", sep="\n\n"))
  if (!identical(answer,"Manage Storage")) return(identical(answer,"Open App"))
  root <- pl_setup_root()
  finish <- function(text) {
    ask("info",text)
    FALSE
  }
  if (!dir.exists(root)) return(finish("No private installation was found."))
  if (!pl_storage_root_allowed(root)) stop("This storage location is protected.")
  # Populate the catalog from the launcher location even when RStudio opened elsewhere.
  pl_storage_catalog(project)
  message("Checking package records and file checksums. This may take a minute.")
  items <- pl_storage_inventory(root,c("basic","extra"))
  # Basic also contains a setup record. This interface only uninstalls packages.
  items <- items[startsWith(items$id,"pkg:"), , drop=FALSE]
  eligible <- items[items$removable, , drop=FALSE]
  protected <- sum(!items$removable)
  safety <- "Original R libraries, source files, datasets, models and references are excluded."
  if (!nrow(eligible)) return(finish(paste(
    "No verified private R packages to remove.",
    sprintf("%d private packages protected.", protected), safety, sep="\n\n")))
  # Offer separate categories when both exist. No category is preselected.
  sets <- split(eligible, eligible$group)
  if (length(sets)>1L) sets$all <- eligible
  labels <- c(basic="Basic",extra="Optional",all="All private R packages")
  choices <- vapply(names(sets),function(key) {
    group <- sets[[key]]
    sprintf("%s · %d removable · %.1f MB", labels[[key]], nrow(group), sum(group$bytes)/1e6)
  },character(1))
  selected <- ask("select", paste(safety,
    sprintf("%d private packages protected. Choose what to uninstall.",protected),sep="\n"),choices)
  if (!is.character(selected) || length(selected)!=1L || !selected %in% names(sets)) return(FALSE)
  group <- sets[[selected]]
  # Preview and confirm through the same receipt checks used after a source session.
  plan <- pl_storage_source_preview(root, unique(group$group), items=group)
  request <- list(singlecell_storage = TRUE, preview = plan)
  confirm <- function(lines) identical(ask("confirm", paste(lines, collapse="\n")), "Remove Permanently")
  outcome <- pl_storage_source_finish(root, request, dialog=confirm)
  if (is.character(outcome)) return(finish(outcome))
  FALSE
}
