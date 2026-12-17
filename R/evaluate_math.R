# Evaluation against independent labels (acceptance D05, D07). Only used when a
# dataset carries labels that did not come from an expression model, such as
# FACS sorts. Without such labels the app reports agreement only.

# Per-class precision and recall through an explicit, user-visible mapping from
# predicted labels to the truth vocabulary. Unmapped predictions count as
# "No mapping", never as errors of a specific class.
pl_evaluate <- function(truth, predicted, map, unknown = c("Unknown", NA)) {
  stopifnot(length(truth) == length(predicted))
  called <- !(predicted %in% unknown | is.na(predicted))
  mapped <- ifelse(called, unname(map[predicted]), NA_character_)
  status <- ifelse(!called, "Rejected", ifelse(is.na(mapped), "No mapping", ifelse(mapped == truth, "Correct", "Wrong")))
  classes <- sort(unique(truth))
  per <- do.call(rbind, lapply(classes, function(k) {
    tp <- sum(truth == k & mapped %in% k)
    pred_k <- sum(mapped %in% k)
    n_k <- sum(truth == k)
    data.frame(class = k, cells = n_k, called = sum(truth == k & called), predicted_as = pred_k, correct = tp,
               precision = if (pred_k) tp / pred_k else NA_real_, recall = tp / n_k,
               rejected = sum(truth == k & !called), unmapped = sum(truth == k & called & is.na(mapped)),
               stringsAsFactors = FALSE)
  }))
  list(per_class = per, status = status, confusion = table(truth = truth, predicted = ifelse(called, predicted, "Unknown")),
       coverage = mean(called), rejection = mean(!called), accuracy_called_mapped = sum(status == "Correct") / sum(status %in% c("Correct", "Wrong")))
}

# D05: what a held-out type becomes. Reports where cells of the absent type go
# and the score distribution of those forced matches next to the present types.
pl_holdout_report <- function(truth, predicted, held_out, score = NULL) {
  q <- truth == held_out
  tab <- sort(table(ifelse(is.na(predicted[q]), "Unknown", predicted[q])), decreasing = TRUE)
  out <- list(held_out = held_out, cells = sum(q), destinations = tab,
              rejected = sum(is.na(predicted[q]) | predicted[q] %in% "Unknown"))
  if (!is.null(score)) out$score <- rbind(held_out = stats::quantile(score[q], c(.1, .5, .9), na.rm = TRUE),
                                          present = stats::quantile(score[!q], c(.1, .5, .9), na.rm = TRUE))
  out
}
