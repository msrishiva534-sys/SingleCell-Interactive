# Cell typing: registry, compatibility, joins, marker review and decisions.
# Predictions are stored exactly as each method returned them. Nothing here
# averages unlike scores, chooses a winner or treats agreement as accuracy.

# ---- Method and reference registry ------------------------------------------

pl_methods <- function() list(
  markers = list(label = "Marker review (manual)", engine = "manual", kind = "manual",
    use = "I know the tissue and want to check the biology.",
    input = "Original counts for detection, log1p at 10,000 per cell over all RNA genes for means.",
    failure = "Shared or ambient markers can mislead. A zero may be missed sampling. Each label needs a written reason.",
    needs = character()),
  singler = list(label = "SingleR", engine = "SingleR", kind = "correlation",
    use = "I have labeled expression profiles and want a rank-based comparison.",
    input = "Counts → scuttle::logNormCounts (library-size factors, log2) over all measured genes. Gene symbols matched to the reference.",
    failure = "Related types share ranks. A population missing from the reference still receives the nearest label.",
    needs = c("SingleR", "scuttle", "SingleCellExperiment")),
  celltypist = list(label = "CellTypist", engine = "CellTypist", kind = "classifier",
    use = "I want a ready-made classifier for a covered tissue.",
    input = "Counts → log1p at 10,000 per cell over all measured genes, then the model's own scaling. Gene symbols matched to the model.",
    failure = "A cell type absent from training can still receive a confident label.",
    needs = character()))

# Each reference names its source, coverage and limits before Run is offered.
pl_references <- function() list(
  monaco_main = list(method = "singler", label = "MonacoImmuneData · main labels", granularity = "broad",
    loader = "MonacoImmuneData", column = "label.main", species = "Homo sapiens", tissue = "Peripheral blood (sorted immune populations)",
    platform = "Bulk RNA-seq of 29 sorted immune subsets, 114 samples", release = "celldex 2024-02-26",
    citation = "Monaco et al. 2019, Cell Reports, doi:10.1016/j.celrep.2019.01.041", licence = "celldex data, see docs/SOURCES.md",
    missing = c("Platelets/megakaryocytes", "Erythrocytes", "Any non-immune cell", "Proliferating states")),
  monaco_fine = list(method = "singler", label = "MonacoImmuneData · fine labels", granularity = "fine",
    loader = "MonacoImmuneData", column = "label.fine", species = "Homo sapiens", tissue = "Peripheral blood (sorted immune populations)",
    platform = "Bulk RNA-seq of 29 sorted immune subsets, 114 samples", release = "celldex 2024-02-26",
    citation = "Monaco et al. 2019, Cell Reports, doi:10.1016/j.celrep.2019.01.041", licence = "celldex data, see docs/SOURCES.md",
    missing = c("Platelets/megakaryocytes", "Erythrocytes", "Any non-immune cell")),
  hpca_main = list(method = "singler", label = "HumanPrimaryCellAtlasData · main labels", granularity = "broad",
    loader = "HumanPrimaryCellAtlasData", column = "label.main", species = "Homo sapiens", tissue = "Many primary cell types, mostly cultured",
    platform = "Microarray, 713 samples", release = "celldex 2024-02-26",
    citation = "Mabbott et al. 2013, BMC Genomics, doi:10.1186/1471-2164-14-632", licence = "celldex data, see docs/SOURCES.md",
    missing = c("Fine immune subsets", "Tissue-resident states")),
  immune_high = list(method = "celltypist", label = "CellTypist Immune_All_High v2", granularity = "broad",
    file = "Immune_All_High.pkl", sha256 = "a715fec36c2c421f7c4e31cf4cb4bea883eedab7fd7b20a4b76f091c22660448",
    url = "https://celltypist.cog.sanger.ac.uk/models/Pan_Immune_CellTypist/v2/Immune_All_High.pkl",
    species = "Homo sapiens", tissue = "Immune cells from 20 tissues of 18 studies", platform = "scRNA-seq, logistic regression",
    release = "v2, 2022-07-16", citation = "Domínguez Conde et al. 2022, Science, doi:10.1126/science.abl5197",
    licence = "Model weights are downloaded by the user. Not redistributed with SingleCell Interactive.",
    missing = c("Non-immune cells (epithelium, stroma, neurons)", "Malignant states")),
  immune_low = list(method = "celltypist", label = "CellTypist Immune_All_Low v2", granularity = "fine",
    file = "Immune_All_Low.pkl", sha256 = "290874d35dac039d4c9218c343fde4aac1077709b72a331ce7266f6828c36502",
    url = "https://celltypist.cog.sanger.ac.uk/models/Pan_Immune_CellTypist/v2/Immune_All_Low.pkl",
    species = "Homo sapiens", tissue = "Immune cells from 20 tissues of 18 studies", platform = "scRNA-seq, logistic regression",
    release = "v2, 2022-07-16", citation = "Domínguez Conde et al. 2022, Science, doi:10.1126/science.abl5197",
    licence = "Model weights are downloaded by the user. Not redistributed with SingleCell Interactive.",
    missing = c("Non-immune cells", "Rare subtypes with little training data", "Malignant states")),
  local_ref = list(method = "singler", label = "Trusted local labeled reference (plain-text TSV)", granularity = "as supplied",
    loader = "local", species = "Declared by you", tissue = "Declared by you", platform = "Declared by you",
    release = "Your file and its checksum", citation = "Your source", licence = "Your responsibility",
    missing = c("Unknown until you list the labels")))

# Where optional files live. Nothing is downloaded during ordinary navigation.
pl_cache_dir <- function() {
  d <- Sys.getenv("PENCIL_CACHE")
  if (!nzchar(d)) d <- file.path(tools::R_user_dir("PencilLab", "cache"))
  d
}
pl_celltypist_python <- function() {
  p <- Sys.getenv("PENCIL_CELLTYPIST_PYTHON")
  if (nzchar(p) && file.exists(p)) return(p)
  for (cand in c(file.path(pl_cache_dir(), "celltypist-venv", "Scripts", "python.exe"),
                 file.path(pl_cache_dir(), "celltypist-venv", "bin", "python"))) if (file.exists(cand)) return(cand)
  ""
}
pl_celltypist_model_dir <- function() {
  d <- Sys.getenv("PENCIL_CELLTYPIST_MODELS")
  if (nzchar(d)) return(d)
  file.path(Sys.getenv("USERPROFILE", path.expand("~")), ".celltypist", "data", "models")
}

pl_sha256 <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  digest::digest(file = path, algo = "sha256")
}

# Report what is available and why not, without loading anything heavy.
pl_backend_status <- function(ref_id) {
  r <- pl_references()[[ref_id]]
  m <- pl_methods()[[r$method]]
  missing_pkgs <- m$needs[!vapply(m$needs, function(p) nzchar(system.file(package = p)), logical(1))]
  if (length(missing_pkgs))
    return(list(ok = FALSE, reason = paste("Missing R packages:", paste(missing_pkgs, collapse = ", ")),
                action = "Run tools/setup_annotation.R once with internet access, then restart the app."))
  if (r$method == "celltypist") {
    py <- pl_celltypist_python()
    if (!nzchar(py)) return(list(ok = FALSE, reason = "No CellTypist Python environment found.",
      action = "Run tools/setup_annotation.R, or set PENCIL_CELLTYPIST_PYTHON to a Python with celltypist installed."))
    path <- file.path(pl_celltypist_model_dir(), r$file)
    if (!file.exists(path)) return(list(ok = FALSE, reason = paste("Model file not found:", path),
      action = paste("Download", r$file, "with tools/setup_annotation.R. It is not shipped with the app.")))
    h <- pl_sha256(path)
    if (!identical(h, r$sha256)) return(list(ok = FALSE, reason = sprintf("Checksum mismatch for %s (found %s).", r$file, substr(h, 1, 12)),
      action = "Replace the file with the verified release. The app will not load an unverified model."))
    return(list(ok = TRUE, reason = "Python environment and verified model found.", path = path, python = py))
  }
  if (identical(r$loader, "local")) return(list(ok = TRUE, reason = "Choose a trusted plain-text reference (expression and labels) below."))
  if (!nzchar(system.file(package = "celldex")))
    return(list(ok = FALSE, reason = "celldex is not installed.", action = "Run tools/setup_annotation.R."))
  cached <- file.path(pl_cache_dir(), paste0(r$loader, ".rds"))
  if (!file.exists(cached)) return(list(ok = FALSE, reason = "Reference not cached for offline use.",
    action = "Run tools/setup_annotation.R once with internet access. Run never downloads by itself."))
  list(ok = TRUE, reason = "Cached reference found.", path = cached)
}

# ---- Gene matching ------------------------------------------------------------

# Map measured features to the symbols a reference uses. Duplicate symbols are
# reported and only the first stable ID is used. No other conversion is made.
pl_symbol_layer <- function(counts, features) {
  ids <- rownames(counts)
  f <- features[match(ids, features$feature_id), , drop = FALSE]
  sym <- ifelse(is.na(f$name) | !nzchar(f$name), ids, f$name)
  dup <- duplicated(sym) | duplicated(sym, fromLast = TRUE)
  keep <- !duplicated(sym)
  m <- counts[keep, , drop = FALSE]
  rownames(m) <- sym[keep]
  list(counts = m, symbols = sym[keep], ids = ids[keep], duplicated = unique(sym[dup]),
       dropped_ids = ids[!keep])
}

# Overlap as two ratios. Decisive markers are listed by name. No universal cutoff.
pl_gene_overlap <- function(measured, model, decisive = character()) {
  measured <- unique(measured); model <- unique(model)
  hit <- intersect(model, measured)
  list(matched = length(hit), model = length(model), measured = length(measured),
       of_model = if (length(model)) length(hit) / length(model) else NA_real_,
       of_measured = if (length(measured)) length(hit) / length(measured) else NA_real_,
       lost = setdiff(model, measured), missing_decisive = setdiff(decisive, measured))
}

PL_DECISIVE <- c("CD3E", "CD3D", "CD4", "CD8A", "MS4A1", "CD79A", "CD14", "LYZ", "FCGR3A", "NKG7", "GNLY",
                 "PPBP", "HBB", "IL7R", "CCR7", "FCER1A", "CLEC4C", "MKI67")

# Block known incompatibilities before any model loads.
pl_compatibility <- function(ref_id, species, measured_symbols, model_symbols = NULL) {
  r <- pl_references()[[ref_id]]
  problems <- character(); notes <- character()
  if (!identical(r$species, "Declared by you") && !identical(species, r$species))
    problems <- c(problems, sprintf("The reference is %s. You declared %s.", r$species, species))
  human_like <- mean(grepl("^[A-Z0-9-]+$", utils::head(measured_symbols, 2000)))
  if (identical(r$species, "Homo sapiens") && human_like < 0.5)
    notes <- c(notes, sprintf("Only %.0f%% of gene names look like human symbols. Check species and ID type.", 100 * human_like))
  ov <- if (!is.null(model_symbols)) pl_gene_overlap(measured_symbols, model_symbols, PL_DECISIVE)
  if (!is.null(ov) && ov$matched == 0) problems <- c(problems, "No measured gene matches the reference. Run is blocked.")
  list(ok = !length(problems), problems = problems, notes = notes, overlap = ov)
}

# ---- Joins and states ---------------------------------------------------------

PL_STATES <- c("called", "unknown", "missing")

# Join a result to the frozen cell list by capture + barcode. Fail on duplicates.
pl_join_labels <- function(cells, result, label_col = "label") {
  key <- c("capture", "barcode")
  if (anyDuplicated(cells[key])) stop("The frozen cell list has duplicate capture + barcode keys.")
  if (anyDuplicated(result[key])) {
    d <- result[duplicated(result[key]), key][1, ]
    stop(sprintf("Duplicate prediction key %s / %s. Each cell may appear once.", d$capture, d$barcode))
  }
  m <- match(paste(cells$capture, cells$barcode, sep = "\r"), paste(result$capture, result$barcode, sep = "\r"))
  label <- result[[label_col]][m]
  state <- ifelse(is.na(m), "missing", ifelse(is.na(label) | label %in% c("Unknown", "unknown", ""), "unknown", "called"))
  out <- data.frame(cells[key], label = ifelse(state == "called", label, NA_character_), state = state, stringsAsFactors = FALSE)
  extra <- setdiff(paste(result$capture, result$barcode, sep = "\r"), paste(cells$capture, cells$barcode, sep = "\r"))
  attr(out, "unmatched") <- length(extra)
  out
}

# Two runs on the same frozen cells. Agreement counts only cells both models called.
pl_compare_labels <- function(a, b, map_a = NULL, map_b = NULL) {
  stopifnot(identical(a$capture, b$capture), identical(a$barcode, b$barcode))
  la <- if (is.null(map_a)) a$label else unname(map_a[a$label])
  lb <- if (is.null(map_b)) b$label else unname(map_b[b$label])
  both <- a$state == "called" & b$state == "called"
  mapped <- both & !is.na(la) & !is.na(lb)
  agree <- mapped & la == lb
  list(n = nrow(a), called_a = sum(a$state == "called"), called_b = sum(b$state == "called"),
       both = sum(both), mapped = sum(mapped), agree = sum(agree), disagree = sum(mapped & !agree),
       unmapped = sum(both & !mapped), only_a = sum(a$state == "called" & b$state != "called"),
       only_b = sum(b$state == "called" & a$state != "called"),
       status = ifelse(!both, ifelse(a$state == "called", "Only A called", ifelse(b$state == "called", "Only B called", "Neither called")),
                       ifelse(!mapped, "No mapping", ifelse(agree, "Agree", "Disagree"))),
       coarse_a = la, coarse_b = lb)
}

# ---- Marker review -------------------------------------------------------------

# Default PBMC panel. Positive and exclusion markers are both user-editable.
pl_default_panels <- function() data.frame(
  type = c("T cell", "CD4 T cell", "CD8 T cell", "NK cell", "B cell", "Plasma cell", "Classical monocyte",
           "Non-classical monocyte", "Dendritic cell (cDC)", "Plasmacytoid DC", "Platelet", "Erythrocyte", "Cycling (state)"),
  positive = c("CD3E, CD3D, TRAC", "CD3E, CD4, IL7R", "CD3E, CD8A, CD8B", "NKG7, GNLY, KLRD1", "MS4A1, CD79A, CD79B",
               "JCHAIN, MZB1, IGHG1", "CD14, LYZ, S100A8", "FCGR3A, MS4A7", "FCER1A, CD1C, CLEC10A", "CLEC4C, LILRA4, IL3RA",
               "PPBP, PF4", "HBB, HBA1", "MKI67, TOP2A"),
  exclude = c("MS4A1, CD14", "CD8A, MS4A1", "CD4, MS4A1", "CD3E, MS4A1", "CD3E, CD14", "CD3E, MS4A1", "CD3E, MS4A1",
              "CD3E, CD14", "CD3E, MS4A1", "CD3E, CD14", "", "", ""),
  stringsAsFactors = FALSE)

pl_parse_genes <- function(x) {
  g <- trimws(unlist(strsplit(pl_or(x, ""), "[,;\\s]+", perl = TRUE)))
  unique(g[nzchar(g)])
}

# Summarize a panel over a group: detection = cells with count > 0 / all cells.
pl_panel_evidence <- function(counts, logged, symbols, cells, panel) {
  rows <- lapply(seq_len(nrow(panel)), function(i) {
    pos <- pl_parse_genes(panel$positive[i]); neg <- pl_parse_genes(panel$exclude[i])
    one <- function(genes, role) {
      if (!length(genes)) return(NULL)
      id <- symbols[genes]
      data.frame(type = panel$type[i], role = role, gene = genes, measured = !is.na(id),
        detected = vapply(id, function(k) if (is.na(k)) NA_real_ else sum(counts[k, cells] > 0), numeric(1)),
        cells = length(cells),
        mean_log = vapply(id, function(k) if (is.na(k)) NA_real_ else sum(logged[k, cells]) / length(cells), numeric(1)),
        stringsAsFactors = FALSE)
    }
    rbind(one(pos, "positive"), one(neg, "exclusion"))
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) return(NULL)
  out$fraction <- out$detected / out$cells
  rownames(out) <- NULL
  out
}

# ---- Reviewed labels -----------------------------------------------------------

pl_empty_review <- function(cells) {
  data.frame(capture = cells$capture, barcode = cells$barcode, label = NA_character_, status = "unreviewed",
             state = NA_character_, reason = NA_character_, source = NA_character_, reviewer = NA_character_,
             time = NA_character_, stringsAsFactors = FALSE)
}

# Apply one edit to a set of cells, keeping listed exceptions untouched.
# Returns the new table and the exact rows that changed, for preview and undo.
pl_review_edit <- function(review, barcodes, status, label = NA_character_, reason, source,
                           reviewer = Sys.info()[["user"]], exceptions = character(), state = NULL, capture = NULL) {
  if (!status %in% c("accepted", "broadened", "rejected", "unresolved", "edited", "unreviewed"))
    stop("Unknown review status.")
  if (status != "unreviewed" && !nzchar(trimws(pl_or(reason, "")))) stop("Record a reason for this decision.")
  # Barcodes repeat across captures. Without a capture, they must be unique here.
  if (is.null(capture)) {
    if (anyDuplicated(review$barcode)) stop("Barcodes repeat across captures. Name the capture for this edit.")
    key <- review$barcode
    target <- setdiff(barcodes, exceptions)
  } else {
    key <- paste(review$capture, review$barcode, sep = "\r")
    target <- setdiff(paste(capture, barcodes, sep = "\r"), paste(capture, exceptions, sep = "\r"))
  }
  i <- which(key %in% target)
  before <- review[i, , drop = FALSE]
  after <- before
  after$status <- status
  # A named vector gives each cell its own label, for example each cell's own model call.
  lab <- if (length(label) > 1L || !is.null(names(label))) unname(label[if (is.null(capture)) after$barcode else paste(after$capture, after$barcode, sep = "\r")])
         else rep(label, nrow(after))
  if (status %in% c("accepted", "broadened", "edited")) {
    bad <- is.na(lab) | !nzchar(lab)
    if (any(bad)) {
      if (all(bad)) stop("Accepting, broadening or editing needs a label.")
      i <- i[!bad]; before <- before[!bad, , drop = FALSE]; after <- after[!bad, , drop = FALSE]; lab <- lab[!bad]
    }
  }
  after$label <- if (status %in% c("rejected", "unresolved", "unreviewed")) NA_character_ else lab
  if (!is.null(state)) after$state <- state
  after$reason <- if (status == "unreviewed") NA_character_ else reason
  after$source <- source
  after$reviewer <- reviewer
  after$time <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  changed <- !(before$status == after$status & identical_na(before$label, after$label) & identical_na(before$state, after$state))
  review[i, ] <- after
  list(review = review, rows = i, before = before, after = after, changed = sum(changed),
       skipped = intersect(barcodes, exceptions), keys = key[i])
}
identical_na <- function(a, b) (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)

pl_review_undo <- function(review, edit) {
  review[edit$rows, ] <- edit$before
  review
}

# A new prediction never overwrites a human decision. Flag where they disagree.
pl_review_conflicts <- function(review, joined, map = NULL) {
  stopifnot(identical(review$barcode, joined$barcode))
  lab <- if (is.null(map)) joined$label else unname(map[joined$label])
  reviewed <- review$status %in% c("accepted", "broadened", "edited")
  which(reviewed & joined$state == "called" & !is.na(lab) & lab != review$label)
}

# Majority-vote preview for a CellTypist run is computed by CellTypist itself.
# This helper only summarizes which cells changed between two runs.
pl_changed_calls <- function(a, b) {
  stopifnot(identical(a$barcode, b$barcode))
  which(!identical_na(a$label, b$label) | a$state != b$state)
}
