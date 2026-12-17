# Storage receipts are created only for newly installed items. A matching name,
# package version, checksum or pre-existing completion marker never proves ownership.
pl_storage_hash <- function(text) {
  tools::sha256sum(bytes = charToRaw(enc2utf8(paste(text, collapse = "\n"))))
}

# Limit destructive operations to this Mac user's standard runtime. In particular,
# a shell override, a symlink to a lab share or another R series is never a target.
pl_storage_root_allowed <- function(root) {
  if (!pl_mac_supported() || !identical(root, pl_setup_root()) ||
      any(nzchar(Sys.getenv(c("PENCIL_SETUP_HOME", "PENCIL_RUNTIME"))))) return(FALSE)
  home <- path.expand("~")
  suffix <- file.path("Library/Application Support", c("PencilLab", "SingleCellInteractive"),
                      "runtime-r4.6-arm64")
  root %in% file.path(home, suffix) && dir.exists(root) &&
    normalizePath(root, mustWork = FALSE) %in% file.path(normalizePath(home), suffix) &&
    !nzchar(Sys.readlink(root))
}

pl_storage_labels <- c(basic = "Basic R packages + setup record", extra = "Optional R packages",
                       references = "SingleR references", models = "CellTypist models",
                       python = "Private Python and CellTypist", demos = "Public example datasets")

# Derive every target from shipped code and the package lock. Neither the browser,
# receipts nor command line supply paths. Never enumerate uploads or exported work.
pl_storage_catalog <- local({
  cache <- NULL
  function(project = getOption("pencil.project", ".")) {
    if (!is.null(cache)) return(cache)
    db <- read.delim(file.path(project, "tools", "macos-arm64-r46.tsv"), colClasses = "character")
    stopifnot(all(grepl("^[A-Za-z][A-Za-z0-9.]*$", db$package)), !anyDuplicated(db$package))
    core <- names(pl_mac_plan(pl_setup_core(), project, installed = character())$expected)
    refs <- c("MonacoImmuneData", "HumanPrimaryCellAtlasData")
    models <- c("Immune_All_High", "Immune_All_Low")
    demos <- pl_demo_catalog()
    entry <- function(id, group, relative) data.frame(id, group, relative, stringsAsFactors = FALSE)
    catalog <- rbind(
      entry(paste0("pkg:", db$package), ifelse(db$package %in% core, "basic", "extra"),
            file.path("macos-arm64-r46", db$package)),
      entry(paste0("demo:", names(demos)), "demos",
            file.path("data", vapply(demos, function(d) d$file, character(1)))),
      entry(paste0("ref:", refs), "references", file.path("references", paste0(refs, ".rds"))),
      entry(paste0("genes:", refs), "references", file.path("references", paste0(refs, ".rds.genes.txt"))),
      entry(paste0("model:", models), "models", file.path("models", paste0(models, ".pkl"))),
      entry("python:runtime", "python", "references/cpython-3.12.16-arm64"),
      entry("python:venv", "python", "references/celltypist-venv"),
      entry("ref:cache", "references", "gypsum"),
      entry("setup:marker", "basic", "setup-v1.txt"))
    stopifnot(!anyDuplicated(catalog$id), !anyDuplicated(catalog$relative),
              all(grepl("^[A-Za-z0-9._-]+(/[A-Za-z0-9._-]+)?$", catalog$relative)),
              !any(grepl("(^|/)[.]{1,2}(/|$)", catalog$relative)))
    rownames(catalog) <- catalog$id
    cache <<- catalog
    catalog
  }
})

# The receipt contains one digest, never executable code or a deletion list.
pl_storage_receipt <- function(root, id) {
  file.path(root, ".sci-ownership-v1", paste0(pl_storage_hash(id), ".sha256"))
}

pl_storage_path <- function(root, id) {
  catalog <- pl_storage_catalog()
  if (!is.character(id) || length(id) != 1L || !id %in% catalog$id)
    stop("Unknown storage item.")
  file.path(root, catalog[id, "relative"])
}

# The catalog has at most one parent below root. Also check for dangling links.
pl_storage_safe <- function(root, path) {
  links <- Sys.readlink(c(root, dirname(path), path))
  !any(!is.na(links) & nzchar(links))
}

# Use macOS lstat metadata and SHA-256 of regular files. Include hidden files,
# inode and creation time to detect even a byte-identical replacement. Do not
# follow Python's interpreter symlinks: only the link text belongs to the app.
pl_storage_snapshot <- function(path, id, hash = TRUE) {
  # BSD find's physical traversal excludes linked trees. stat runs in batches.
  args <- c("-s", "-P", shQuote(path), "-exec", "/usr/bin/stat", "-f",
            shQuote("%d:%i:%B:%p:%l:%z%t%N"), shQuote("{}"), "+")
  lines <- system2("/usr/bin/find", args, stdout = TRUE, stderr = TRUE)
  if (!length(lines) || !is.null(attr(lines, "status")) ||
      any(!grepl("^([0-9]+:){5}[0-9]+\t[^\t\r\n]+$", lines))) stop("Unrecognized entry.")
  parts <- strsplit(sub("\t.*$", "", lines), ":", fixed = TRUE)
  field <- function(i) vapply(parts, "[[", character(1), i)
  paths <- sub("^[^\t]+\t", "", lines)
  if (any(grepl("(^|/)[.]{1,2}(/|$)", paths)) || paths[1] != path || any(!startsWith(paths[-1], paste0(path, "/"))) ||
      anyDuplicated(paths) || any(field(1) != field(1)[1])) stop("Unexpected path.")
  modes <- field(4)
  files <- startsWith(modes, "10")
  dirs <- startsWith(modes, "4")
  links <- startsWith(modes, "12")
  bytes <- sum(as.numeric(field(6)[files]))
  if (!hash) return(list(bytes = bytes))
  if (!all(files | dirs | links) || links[1] || any(field(5)[files] != "1") ||
      (any(links) && !startsWith(id, "python:"))) stop("Linked or special file.")
  # Compute paths relative to the item, so a same-volume staging rename preserves identity.
  relative <- substring(paths, nchar(path) + 1L)
  contents <- rep("", length(paths))
  if (any(files)) contents[files] <- unname(tools::sha256sum(paths[files]))
  if (any(links)) contents[links] <- Sys.readlink(paths[links])
  if (anyNA(contents) || any(grepl("[\t\r\n]", contents))) stop("Unreadable file.")
  records <- paste(sub("\t.*$", "", lines), relative, contents, sep = "\t")
  list(bytes = bytes, digest = pl_storage_hash(c(id, records[order(relative, method = "radix")])), paths = paths, dirs = dirs)
}

# Capture absence immediately before the installer writes the resource. Treat
# custom destinations, old unrecorded installations and incomplete writes as protected.
pl_storage_before <- function(root, id, path = pl_storage_path(root, id)) {
  if (!pl_storage_root_allowed(root) || !identical(path, pl_storage_path(root, id)) ||
      !pl_storage_safe(root, path) || file.exists(path)) return(NULL)
  list(root = root, id = id, path = path)
}

# Seal the never-published staging copy before its atomic rename or hard link.
# The digest includes inode identity, but not the name of the staging folder.
# Never fall back to trusting files that appeared later in the live directory.
pl_storage_seal <- function(path, id) {
  tryCatch(pl_storage_snapshot(path, id)$digest, error = function(e) NA_character_)
}

pl_storage_record <- function(root, id, before, sealed = NULL) {
  if (is.null(before)) return(invisible(FALSE))
  # Receipt errors must not invalidate the installed tools or authorize guessing.
  ok <- tryCatch({
    path <- pl_storage_path(root, id)
    receipt <- pl_storage_receipt(root, id)
    if (!identical(before, list(root = root, id = id, path = path)) ||
        !pl_storage_root_allowed(root) || !pl_storage_safe(root, path) ||
        !pl_storage_safe(root, receipt) || file.exists(receipt)) return(invisible(FALSE))
    # An in-place Python environment has no relocatable staging directory.
    if (is.null(sealed)) sealed <- pl_storage_seal(path, id)
    if (!isTRUE(grepl("^[a-f0-9]{64}$", sealed)) || is.na(sealed)) return(invisible(FALSE))
    dir.create(dirname(receipt), mode = "0700", showWarnings = FALSE)
    tmp <- tempfile("receipt-", tmpdir = dirname(receipt))
    on.exit(unlink(tmp, expand = FALSE))
    writeLines(sealed, tmp)
    file.link(tmp, receipt)
  }, error = function(e) FALSE)
  invisible(ok)
}

# An unchanged item needs both its original receipt and a fresh matching snapshot.
pl_storage_read <- function(root, id, path, receipt) {
  if (!pl_storage_safe(root, path) || !pl_storage_safe(root, receipt) ||
      !file.exists(path) || !isTRUE(file.size(receipt) == 65L)) return(NULL)
  expected <- readLines(receipt, warn = FALSE, n = 1L)
  if (length(expected) != 1L || !grepl("^[a-f0-9]{64}$", expected)) return(NULL)
  snapshot <- pl_storage_snapshot(path, id)
  if (identical(snapshot$digest, expected)) snapshot else NULL
}


# Use the same proof for a preview from the desktop, RStudio or command line.
pl_storage_token <- function(root, ids, digests) {
  pl_storage_hash(c(normalizePath(root), ids, digests))
}

# Bind a preview to this root, exact selection and current bytes. No modifications here.
pl_storage_proof <- function(root, ids) {
  if (!pl_storage_root_allowed(root) || !is.character(ids) || !length(ids) ||
      anyNA(ids) || anyDuplicated(ids) || !all(ids %in% pl_storage_catalog()$id))
    stop("Select known items in the normal app storage folder.")
  entries <- lapply(ids, function(id) {
    path <- pl_storage_path(root, id)
    receipt <- pl_storage_receipt(root, id)
    item <- pl_storage_read(root, id, path, receipt)
    if (is.null(item)) stop("Untracked or changed item. Nothing removed. Review storage again.")
    list(id = id, path = path, receipt = receipt, digest = item$digest)
  })
  list(entries = entries, token = pl_storage_token(root, ids,
                                            vapply(entries, "[[", character(1), "digest")))
}

pl_storage_preview <- function(root, ids) pl_storage_proof(root, ids)$token

# Use rmdir only on empty directories. Never issue a recursive removal on a runtime folder.
pl_storage_rmdir <- function(paths) {
  if (length(paths)) {
    # Remove children before parents. A new or unrecognized entry keeps its directory alive.
    paths <- paths[order(nchar(paths), decreasing = TRUE)]
    for (batch in split(paths, ceiling(seq_along(paths) / 64)))
      system2("/bin/rmdir", shQuote(batch), stdout = FALSE, stderr = FALSE)
  }
}

# Called from a stopped launcher or explicit terminal session, never from a web request.
pl_storage_remove <- function(root, ids, token) {
  if (!pl_storage_root_allowed(root) || !is.character(token) || length(token) != 1L ||
      !isTRUE(grepl("^[a-f0-9]{64}$", token))) stop("A fresh confirmation is required.")
  # Refuse existing locks here. A later ordinary setup can recover our own PID
  # if an interruption prevents release.
  release <- pl_setup_acquire(root, recover = FALSE)
  on.exit(release())
  proof <- pl_storage_proof(root, ids)
  if (!identical(proof$token, token)) stop("Selection changed. Review storage again.")
  stage <- tempfile(".removal-", tmpdir = root)
  if (!dir.create(stage, mode = "0700")) stop("Cannot prepare private staging.")
  destinations <- file.path(stage, as.character(seq_along(ids)))
  moved <- integer()
  # Until every item is rechecked, roll back any partial move. Never overwrite a new file.
  on.exit({
    for (i in rev(moved)) {
      dest <- proof$entries[[i]]$path
      if (file.exists(destinations[i]) && !file.exists(dest) && pl_storage_safe(root, dest))
        file.rename(destinations[i], dest)
    }
    pl_storage_rmdir(stage)
    if (dir.exists(stage)) warning("Some files were retained for inspection at ", stage)
  }, add = TRUE, after = FALSE)
  snapshots <- lapply(seq_along(ids), function(i) {
    item <- proof$entries[[i]]
    if (!pl_storage_safe(root, item$path) || !file.rename(item$path, destinations[i]))
      stop("Could not stage an item. Check permissions.")
    moved <<- c(moved, i)
    snap <- pl_storage_snapshot(destinations[i], item$id)
    if (!identical(snap$digest, item$digest)) stop("Contents changed during confirmation.")
    snap
  })
  # Only remove explicitly enumerated regular files and link entries. No glob expansion.
  for (i in seq_along(ids)) {
    item <- proof$entries[[i]]
    snap <- snapshots[[i]]
    files <- snap$paths[!snap$dirs]
    if (length(files) && !all(file.remove(files))) stop("Removal incomplete. Inspect storage.")
    pl_storage_rmdir(snap$paths[snap$dirs])
    if (file.exists(destinations[i])) stop("An unexpected file was preserved.")
    if (pl_storage_safe(root, item$receipt) &&
        identical(readLines(item$receipt, warn = FALSE), item$digest)) file.remove(item$receipt)
  }
  pl_storage_rmdir(file.path(root, ".sci-ownership-v1"))
  invisible(length(ids))
}


# Review only the named resources known to Setup. A missing receipt, a changed
# directory or a link is a reason to keep the whole item, never to guess ownership.
pl_storage_inventory <- function(root = pl_setup_root(), groups = names(pl_storage_labels)) {
  catalog <- pl_storage_catalog()
  empty <- data.frame(id = character(), group = character(), bytes = numeric(),
                      removable = logical(), digest = character())
  if (!pl_storage_root_allowed(root)) return(empty)
  rows <- lapply(catalog$id[catalog$group %in% groups], function(id) {
    path <- pl_storage_path(root, id)
    # Keep a linked environment visible as protected without reading its target.
    if (!pl_storage_safe(root, path))
      return(data.frame(id, group = catalog[id, "group"], bytes = 0, removable = FALSE, digest = ""))
    if (!file.exists(path)) return(NULL)
    snap <- tryCatch(suppressWarnings(pl_storage_read(root, id, path, pl_storage_receipt(root, id))),
                     error = function(e) NULL)
    size <- if (!is.null(snap)) snap$bytes else
      tryCatch(suppressWarnings(pl_storage_snapshot(path, id, hash = FALSE)$bytes), error = function(e) 0)
    data.frame(id, group = catalog[id, "group"], bytes = size, removable = !is.null(snap),
               digest = if (is.null(snap)) "" else snap$digest)
  })
  items <- do.call(rbind, c(list(empty), rows))
  # A protected virtual environment might still depend on the private interpreter.
  python <- items$group == "python"
  if (any(!items$removable[python])) items$removable[python] <- FALSE
  items
}

# Keep list output compact. The native menu gets only counts, labels and logical sizes.
pl_storage_summary <- function(items) {
  lapply(unique(items$group), function(group) {
    selected <- items[items$group == group, ]
    list(group = group, label = unname(pl_storage_labels[group]), bytes = sum(selected$bytes),
         removable = sum(selected$removable), protected = sum(!selected$removable))
  })
}

# Accept category names only. Bind the confirmation to this choice, the protected
# counts and each selected fingerprint. The removal routine checks again under lock.
pl_storage_command <- function(args) {
  root <- pl_setup_root()
  if (!identical(args, "--list") && !(length(args) %in% 2:3 &&
      args[1] == c("--preview", "--remove")[length(args) - 1L]))
    stop("Use --list, --preview categories or --remove categories confirmation.")
  if (!pl_mac_supported() || any(nzchar(Sys.getenv(c("PENCIL_SETUP_HOME", "PENCIL_RUNTIME")))) ||
      (dir.exists(root) && !pl_storage_root_allowed(root)))
    stop("Only the default local Apple silicon R 4.6 storage can be managed. Other locations are protected.")
  if (identical(args, "--list")) {
    for (row in pl_storage_summary(pl_storage_inventory(root)))
      cat(sprintf("%s\t%s\t%.0f\t%d\t%d\n", row$group, row$label, row$bytes, row$removable, row$protected))
    return(invisible(NULL))
  }
  groups <- strsplit(args[2], ",", fixed = TRUE)[[1]]
  if (!length(groups) || anyDuplicated(groups) || !identical(paste(groups, collapse = ","), args[2]) ||
      !all(groups %in% names(pl_storage_labels))) stop("Select listed categories only.")
  items <- pl_storage_inventory(root, groups)
  chosen <- items[items$removable, ]
  if (!all(groups %in% chosen$group)) stop("No eligible items in one or more categories. Review again.")
  # One token describes the inner transaction. The outer token also binds the UI categories.
  proof <- pl_storage_token(root, chosen$id, chosen$digest)
  confirmation <- pl_storage_hash(c(args[2], proof, items$id, as.character(items$bytes)))
  if (args[1] == "--preview") {
    cat(confirmation, "\n", sep = "")
    for (row in pl_storage_summary(items))
      cat(sprintf("%s · %d removable, %d protected\n", row$label, row$removable, row$protected))
    cat(sprintf("Permanently remove %d items (%.1f MB of files). Shared disk blocks can reduce the space freed.\n",
                nrow(chosen), sum(chosen$bytes) / 1e6))
    if ("basic" %in% groups) cat("Reopening the app may reinstall Basic packages.\n")
    return(invisible(NULL))
  }
  if (!identical(confirmation, args[3])) stop("Confirmation expired or selection changed. Review again.")
  count <- pl_storage_remove(root, chosen$id, proof)
  cat(sprintf("Removed %d items. Kept %d protected items in these categories.\n",
              count, sum(!items$removable)))
  invisible(NULL)
}

# A previous run can leave private packages loaded even after Esc stops Shiny.
pl_source_in_use <- function(paths) {
  loaded <- vapply(setdiff(loadedNamespaces(),"base"), function(pkg)
    getNamespaceInfo(pkg,"path"), character(1))
  any(normalizePath(loaded, mustWork=FALSE) %in% normalizePath(paths, mustWork=FALSE))
}

# Only app-owned R packages enter a source uninstall. Exclude the setup marker
# even though the CLI and the Mac app count it in the Basic storage category.
pl_storage_source_preview <- function(root, groups=NULL, uninstall=FALSE, items=NULL) {
  if (!pl_storage_root_allowed(root)) stop("This installation is protected.")
  if (isTRUE(uninstall)) groups <- c("basic", "extra")
  if (!is.character(groups) || !length(groups) || anyNA(groups) ||
      anyDuplicated(groups) || !all(groups %in% c("basic","extra")))
    stop("Select Basic or Optional R packages.")
  # Keep the original inventory digests when previewing a selection in the UI.
  if (is.null(items)) items <- pl_storage_inventory(root,groups)
  keep <- items$removable & items$group %in% groups & startsWith(items$id,"pkg:")
  chosen <- items[keep, , drop=FALSE]
  if (!nrow(chosen)) stop("No verified app-installed R packages to remove.")
  labels <- c(basic="Basic", extra="Optional")
  summary <- c(sprintf("Uninstall %d private R package copies (%.1f MB of files)?",
                       nrow(chosen), sum(chosen$bytes)/1e6),
               paste(labels[unique(chosen$group)],collapse=" and "),
               if ("basic" %in% chosen$group) "Open App will install missing Basic packages again.",
               "Shared disk blocks can reduce the space freed. Removal cannot be undone.")
  list(mode="uninstall", ids=chosen$id, summary=paste(summary,collapse="\n"),
       token=pl_storage_token(root,chosen$id,chosen$digest))
}

pl_storage_native_dialog <- function(lines, confirm = TRUE) {
  action <- if (confirm) "confirm" else "info"
  answer <- pl_source_dialog(action, paste(lines,collapse="\n"))
  identical(answer, if (confirm) "Remove Permanently" else "OK")
}

pl_storage_source_finish <- function(root, request, dialog = pl_storage_native_dialog) {
  if (!is.list(request) || !isTRUE(request$singlecell_storage) ||
      !is.list(request$preview)) return(invisible(NULL))
  plan <- request$preview
  if (!pl_storage_root_allowed(root)) stop("This installation is protected.")
  # Reject any non-package mode before a confirmation prompt can appear.
  if (!identical(plan$mode,"uninstall") || !is.character(plan$ids) ||
      !length(plan$ids) || anyNA(plan$ids) || !all(startsWith(plan$ids,"pkg:")))
    stop("Only verified private packages can be uninstalled.")
  paths <- vapply(plan$ids, function(id) pl_storage_path(root,id), character(1))
  if (pl_source_in_use(paths)) return(paste(
    "Private packages are still loaded. Save your work and choose Session → Restart R.",
    "Then source run.R and choose Manage Storage."))
  if (!isTRUE(dialog(c(plan$summary, "",
      "Your original R libraries, personal files and source project are excluded.",
      "Close any other sessions using this installation before confirming."))))
    return(invisible(FALSE))
  # The shared remover takes the installer lock, checks every receipt again and stages the exact files.
  count <- pl_storage_remove(root, plan$ids, plan$token)
  sprintf("Removed %d verified private R packages. Your original libraries and research files were kept.", count)
}
