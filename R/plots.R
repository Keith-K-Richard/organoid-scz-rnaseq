# Figures. Each one answers a specific question about the data, noted above
# the function, so the plots are things to check rather than decoration.

GROUP_ORDER <- c("CONT_S", "CONT_KT", "CONT_HD", "CONT_GD",
                 "SCZ_S", "SCZ_KT", "SCZ_HD", "SCZ_GD")

order_groups <- function(g) {
  lv <- c(intersect(GROUP_ORDER, unique(g)), setdiff(sort(unique(g)), GROUP_ORDER))
  factor(g, levels = lv)
}

# Is depth balanced across groups, or is one treatment sitting much lower?
plot_library_depth <- function(qc, low_depth = 10000) {
  qc$group <- order_groups(qc$group)
  ggplot2::ggplot(qc, ggplot2::aes(group, assigned_counts)) +
    ggplot2::geom_hline(yintercept = low_depth, linetype = "dashed",
                        colour = "grey45") +
    ggplot2::geom_jitter(ggplot2::aes(colour = below_threshold),
                         width = 0.15, height = 0, size = 2.2) +
    ggplot2::scale_y_log10(labels = scales_comma) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "#2b6a99",
                                            `TRUE` = "#c2452d"),
                                 name = "Below cutoff") +
    ggplot2::labs(x = NULL, y = "Assigned counts (log scale)",
                  title = "Library depth by group",
                  subtitle = sprintf("Dashed line: %s counts",
                                     format(low_depth, big.mark = ","))) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
}

# Do samples separate by line and drug, or by depth? If PC1 tracks
# log depth, normalisation has not removed the depth effect.
plot_pca <- function(dds, qc, ntop = 500) {
  vsd <- if (ncol(dds) >= 30 && nrow(dds) >= 1000) {
    DESeq2::vst(dds, blind = TRUE)
  } else {
    DESeq2::varianceStabilizingTransformation(dds, blind = TRUE)
  }
  mat <- SummarizedExperiment::assay(vsd)
  rv <- matrixStats::rowVars(mat)
  top <- order(rv, decreasing = TRUE)[seq_len(min(ntop, length(rv)))]
  pc <- stats::prcomp(t(mat[top, ]))
  pct <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)

  df <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2],
                   sample = colnames(dds),
                   diagnosis = dds$diagnosis,
                   treatment = dds$treatment)
  df$log_depth <- log10(qc$assigned_counts[match(df$sample, qc$sample)])
  depth_r <- stats::cor(df$PC1, df$log_depth)

  ggplot2::ggplot(df, ggplot2::aes(PC1, PC2, colour = treatment,
                                   shape = diagnosis)) +
    ggplot2::geom_point(size = 2.8) +
    ggplot2::labs(x = sprintf("PC1 (%s%%)", pct[1]),
                  y = sprintf("PC2 (%s%%)", pct[2]),
                  title = "PCA of variance-stabilised counts",
                  subtitle = sprintf("Correlation of PC1 with log10 depth: %.2f",
                                     depth_r)) +
    ggplot2::theme_bw(base_size = 11)
}

# Where is each significant gene coming from? Points coloured by whether
# an involved group has no reads at all.
plot_volcano <- function(res, support = NULL, alpha = 0.05, title = "") {
  df <- res[!is.na(res$padj), ]
  df$neglog10 <- -log10(pmax(df$padj, 1e-300))
  df$status <- ifelse(df$padj < alpha, "FDR significant", "Not significant")
  if (!is.null(support)) {
    zero <- support$gene_id[support$rests_on_zero_group]
    df$status[df$gene_id %in% zero] <- "Significant, zero group"
  }
  ggplot2::ggplot(df, ggplot2::aes(log2FoldChange, neglog10, colour = status)) +
    ggplot2::geom_point(size = 0.9, alpha = 0.7) +
    ggplot2::geom_hline(yintercept = -log10(alpha), linetype = "dashed",
                        colour = "grey45") +
    ggplot2::scale_colour_manual(values = c(
      "Not significant" = "grey70",
      "FDR significant" = "#2b6a99",
      "Significant, zero group" = "#c2452d"), name = NULL) +
    ggplot2::labs(x = "log2 fold change", y = "-log10 adjusted p",
                  title = title) +
    ggplot2::theme_bw(base_size = 11)
}

scales_comma <- function(x) format(x, big.mark = ",", scientific = FALSE,
                                   trim = TRUE)

save_plot <- function(p, path, width = 7, height = 4.5) {
  ggplot2::ggsave(path, p, width = width, height = height, dpi = 150)
}

save_dispersion_plot <- function(dds, path) {
  grDevices::png(path, width = 1000, height = 750, res = 150)
  on.exit(grDevices::dev.off())
  DESeq2::plotDispEsts(dds, main = "Dispersion estimates")
}
