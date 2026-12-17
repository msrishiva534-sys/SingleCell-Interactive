# Compare two runs: did the population change, the numbers, or both?
#
# Membership is compared first. A removed barcode is different from a retained
# barcode whose value is zero. Values are compared only on the shared set.

compare_runs <- function(a, b, tol = 1e-12) {
  shared <- intersect(names(a), names(b))
  changed <- shared[abs(a[shared] - b[shared]) > tol]
  list(shared = shared,
       added = setdiff(names(b), names(a)),
       removed = setdiff(names(a), names(b)),
       changed = changed)
}
