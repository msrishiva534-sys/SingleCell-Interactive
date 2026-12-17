# Explain why the same PC distance can have different weights in the two directions.
pl_directed_lesson <- function(m, g) {
  tagList(
    p("Nearest listed distance ", pl_sig(m$nearest), ". With local connectivity 1, uwot uses the first ",
      "positive neighbor distance for ρ when available. Here ρ = ", pl_full(m$rho), " and σ = ", pl_full(m$sigma), "."),
    p("The scale search targets log₂(", g$k, " + 1) = ", pl_sig(m$target_sum), ". The fitted sum is ",
      pl_sig(m$weight_sum), ". ", m$min_sum, " listed distances are at or below ρ and each contributes 1.",
      if (m$min_sum > m$target_sum) " That minimum already exceeds the target. No scale can reach it."),
    p("Before checking the neighbor list, exp[−max(0, ", pl_sig(m$distance), " − ", pl_sig(m$rho),
      ") / ", pl_sig(m$sigma), "] = ", pl_full(m$kernel), "."),
    p(strong("Directed weight "), pl_full(m$directed),
      if (m$in_list) " because the partner is listed." else " because this pair falls outside the top k.",
      " Equal distances use the original cell order. Reverse weight (", m$b, " → ", m$a, ") = ",
      pl_full(m$reverse), if (m$reverse_in_list) " from the other cell’s scale and list." else " because the reverse pair is outside its list."))
}

# Show the actual graph PC cutoff, even when the user has edited the next build's controls.
pl_graph_scree <- function(fit, n) {
  share <- 100 * fit$variance / fit$total_variance             # Keep the variance of unfitted directions in the denominator.
  pc <- seq_along(share)
  old <- par(mar = c(4, 4.5, 1, 1))
  on.exit(par(old))
  plot(pc, share, type = "h", lwd = 3, col = ifelse(pc <= n, "#127467", "#9baebf"),
       ylim = c(0, max(share) * 1.05), xlim = c(0.5, length(pc) + 0.5), xaxt = "n",
       ylab = "Total variance (%)", xlab = "Principal component")
  ticks <- pretty(pc, n = 9)
  axis(1, at = if (length(pc) < 10) pc else ticks[ticks >= 1 & ticks <= length(pc)])
  points(pc, share, pch = 16, col = ifelse(pc <= n, "#127467", "#9baebf"))
  abline(v = n + 0.5, lty = 2, col = "#99461d")                 # Mark the boundary after the final included PC.
}

# A selected pair links the original graph to a fitted layout. No optimizer runs in this view.
pl_map_lesson <- function(g, u, m, x) {
  y <- u$coords
  left <- y[m$a, ]
  right <- y[m$b, ]
  gaps <- sprintf("(%s − %s)²", pl_sig(left), pl_sig(right))
  gained <- setdiff(x$map, x$graph$neighbor)                    # Show the IDs behind both sides of the overlap.
  missing <- setdiff(x$graph$neighbor, x$map)
  display <- function(ids) if (length(ids)) paste(ids, collapse = ", ") else "none"
  tagList(
    p(strong(m$a), " at (", paste(pl_sig(left), collapse = ", "), ") and ", strong(m$b),
      " at (", paste(pl_sig(right), collapse = ", "), "). All ", u$dims, " fitted axes enter the calculation."),
    p("Map distance = √[", paste(gaps, collapse = " + "), "] = ", pl_full(m$map_distance),
      ". Map rank ", m$map_rank, " of ", m$others, ". Graph rank ", m$rank, " with ", g$settings$npcs,
      " PCs and ", g$metric, " distance ", pl_sig(m$distance), "."),
    p("A neighbor is shared when both ranks are at most ", g$k, ". This cell keeps ", x$shared, " / ", g$k,
      ". Map-only neighbors · ", display(gained), ". Graph-only neighbors · ", display(missing), "."),
    p("The saved symmetric graph weight is ", pl_sig(m$graph), ". Layout pruning compares this with ",
      pl_sig(max(g$G@x)), " / ", u$settings$n_epochs, " = ", pl_sig(u$prune_cut), ". ",
      if (m$graph == 0) "This pair had no graph edge." else if (m$pruned) "This edge was left out of the layout."
        else "This edge survived pruning."),
    p(strong("Map affinity "), "q = 1 / (1 + a × d^(2b)) = 1 / (1 + ", pl_sig(u$ab[1]), " × ",
      pl_sig(m$map_distance), "^(2 × ", pl_sig(u$ab[2]), ")) = ", pl_full(m$affinity), "."),
    p("A smaller map distance gives a larger affinity. The curve parameters a and b depend on min_dist and spread. ",
      "UMAP samples attractive and repulsive updates across many pairs. This fitted pair alone cannot measure the ",
      "optimization loss, identify a cell type or establish a biological distance."),
    p("R/pair_lesson.R · pl_pair_lesson · uwot ", u$versions[["uwot"]], ". Values above use the saved fit before rounding."))
}

# Count stored weights in the reverse direction for every directed list entry.
pl_reverse_note <- function(g) {
  source <- rep(seq_along(g$ids), g$k)                       # The neighbor matrix is read column by column.
  reverse <- g$W[cbind(as.vector(g$idx), source)]            # Look up neighbor → source, swapping the two IDs.
  paste(fmt(sum(reverse == 0)), "have zero reverse weight. The reverse list can omit the cell, or a tiny weight can round to zero.")
}

# Dividing each vector by its length removes the units before cosine distance is calculated.
pl_distance_axis <- function(metric) {
  if (metric == "cosine") "Cosine distance (unitless)" else "Euclidean distance in PC units"
}
