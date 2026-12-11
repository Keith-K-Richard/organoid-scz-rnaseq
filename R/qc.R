# Library quality control.
#
# Organoid libraries can differ in depth by three orders of magnitude. When
# that happens, the median-of-ratios size factors get pulled around by a
# handful of genes, and a "drug effect" can turn out to be a depth effect.
# So the first job is to look at depth and detection before fitting anything.

library_qc <- function(counts, samples, low_depth = 10000) {
  depth <- colSums(counts)
  detected <- colSums(counts > 0)
  data.frame(
    sample          = colnames(counts),
    group           = samples$group,
    assigned_counts = as.numeric(depth),
    genes_detected  = as.integer(detected),
    pct_zero        = round(100 * (1 - detected / nrow(counts)), 2),
    below_threshold = depth < low_depth,
    stringsAsFactors = FALSE
  )
}

group_depth_summary <- function(qc) {
  split_depth <- split(qc$assigned_counts, qc$group)
  out <- data.frame(
    group  = names(split_depth),
    n      = vapply(split_depth, length, integer(1)),
    min    = vapply(split_depth, min, numeric(1)),
    median = vapply(split_depth, stats::median, numeric(1)),
    max    = vapply(split_depth, max, numeric(1)),
    row.names = NULL
  )
  out[order(out$group), ]
}

#' Counts of genes seen in every library, in at least one, and in none.
#' "Detected everywhere" is the number I check first: if it is tiny, the
#' size factors rest on very few genes and the rest of the analysis is fragile.
detection_summary <- function(counts) {
  nz <- counts > 0
  c(genes_total             = nrow(counts),
    detected_in_all         = sum(rowSums(nz) == ncol(counts)),
    detected_in_any         = sum(rowSums(nz) > 0),
    detected_in_none        = sum(rowSums(nz) == 0))
}

#' Number of libraries with a nonzero count, per gene and group.
#' Used later to check whether a significant gene has any reads at all in
#' the groups it is being compared across.
nonzero_by_group <- function(counts, groups) {
  groups <- factor(groups)
  out <- vapply(levels(groups), function(g) {
    rowSums(counts[, groups == g, drop = FALSE] > 0)
  }, numeric(nrow(counts)))
  if (is.null(dim(out))) out <- matrix(out, nrow = 1,
                                       dimnames = list(NULL, levels(groups)))
  rownames(out) <- rownames(counts)
  out
}
