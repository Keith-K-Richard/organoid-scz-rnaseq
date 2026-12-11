# Differential expression with DESeq2.
#
# One model, all groups, design ~ group with CONT_S (healthy line, saline)
# as the reference. I fit everything together rather than one model per
# comparison, because the pooled fit estimates dispersion from all 40
# libraries instead of 10, which matters a lot when replicates are noisy.
#
# Every comparison is then written as a linear combination of group means.
# That keeps the drug by diagnosis interactions in the same framework as the
# simple contrasts, and makes it obvious what each one is actually testing.

#' Build the standard set of contrasts for this experiment.
#'
#' Each contrast is a list with `plus` and `minus` groups. A simple A vs B
#' contrast is plus = A, minus = B. The interaction asks whether the drug
#' moves the SCZ line differently from how it moves the healthy line:
#'   (SCZ_X - SCZ_S) - (CONT_X - CONT_S)
default_contrasts <- function(drugs = c("KT", "HD", "GD")) {
  cs <- list(
    SCZ_S_vs_CONT_S = list(plus = "SCZ_S", minus = "CONT_S")
  )
  for (d in drugs) {
    cs[[paste0("SCZ_", d, "_vs_SCZ_S")]] <-
      list(plus = paste0("SCZ_", d), minus = "SCZ_S")
  }
  for (d in drugs) {
    cs[[paste0("SCZ_", d, "_vs_CONT_", d)]] <-
      list(plus = paste0("SCZ_", d), minus = paste0("CONT_", d))
  }
  for (d in drugs) {
    cs[[paste0("interaction_", d)]] <-
      list(plus  = c(paste0("SCZ_", d), "CONT_S"),
           minus = c("SCZ_S", paste0("CONT_", d)))
  }
  cs
}

contrast_groups <- function(contrast) unique(c(contrast$plus, contrast$minus))

#' Turn a plus/minus group spec into a numeric vector over resultsNames(dds).
#'
#' With a reference level, the reference group has no coefficient of its own
#' (its mean is the intercept), so it simply drops out of the vector. The
#' intercept itself always cancels because plus and minus have equal length.
contrast_vector <- function(contrast, result_names, reference) {
  stopifnot(length(contrast$plus) == length(contrast$minus))
  v <- setNames(numeric(length(result_names)), result_names)
  coef_name <- function(g) paste0("group_", g, "_vs_", reference)

  for (g in contrast$plus) {
    if (g == reference) next
    if (!coef_name(g) %in% result_names) {
      stop("No coefficient for group ", g, call. = FALSE)
    }
    v[coef_name(g)] <- v[coef_name(g)] + 1
  }
  for (g in contrast$minus) {
    if (g == reference) next
    if (!coef_name(g) %in% result_names) {
      stop("No coefficient for group ", g, call. = FALSE)
    }
    v[coef_name(g)] <- v[coef_name(g)] - 1
  }
  v
}

#' Fit the model. Defaults are left alone on purpose: median-of-ratios size
#' factors, parametric dispersion trend, Wald tests, default Cook's handling.
#' Any change from these should be a deliberate, reported choice.
fit_deseq <- function(counts, samples, reference = "CONT_S", quiet = TRUE) {
  if (!reference %in% samples$group) {
    stop("Reference group ", reference, " is not in the data.", call. = FALSE)
  }
  coldata <- samples
  rownames(coldata) <- coldata$sample
  coldata$group <- stats::relevel(factor(coldata$group), ref = reference)

  dds <- DESeq2::DESeqDataSetFromMatrix(countData = counts,
                                        colData   = coldata,
                                        design    = ~ group)
  DESeq2::DESeq(dds, quiet = quiet)
}

#' Pull results for every contrast that the fitted data can support.
#'
#' Returns a named list of data frames, one per contrast. Contrasts whose
#' groups are missing (for example after dropping shallow libraries) are
#' skipped with a message rather than failing the whole run.
run_contrasts <- function(dds, contrasts, alpha = 0.05,
                          reference = "CONT_S") {
  rn <- DESeq2::resultsNames(dds)
  present <- levels(dds$group)
  out <- list()

  for (nm in names(contrasts)) {
    cs <- contrasts[[nm]]
    missing <- setdiff(contrast_groups(cs), present)
    if (length(missing) > 0) {
      message("Skipping ", nm, ": no samples left in ",
              paste(missing, collapse = ", "))
      next
    }
    v <- contrast_vector(cs, rn, reference)
    res <- DESeq2::results(dds, contrast = v, alpha = alpha)
    df <- as.data.frame(res)
    df$gene_id <- rownames(df)
    out[[nm]] <- df
  }
  out
}

#' One summary row per contrast.
#' genes_tested excludes genes dropped by independent filtering or Cook's
#' outlier handling, because those never had a chance to be significant.
summarise_contrast <- function(res, alpha = 0.05, lfc = 1) {
  tested <- !is.na(res$padj)
  data.frame(
    genes_tested        = sum(tested),
    nominal_p05_absLFC1 = sum(!is.na(res$pvalue) & res$pvalue <= 0.05 &
                                abs(res$log2FoldChange) >= lfc, na.rm = TRUE),
    padj_lt_alpha       = sum(tested & res$padj < alpha),
    min_padj            = if (any(tested)) min(res$padj, na.rm = TRUE) else NA
  )
}

#' The check I care most about with sparse organoid data.
#'
#' For each significant gene, how many libraries in each involved group
#' actually have reads? A large fold change against a group where every
#' library is zero is a detection difference, not a measured shift in
#' expression, and it should not be read as a drug effect.
annotate_hit_support <- function(res, contrast, counts, groups,
                                 alpha = 0.05, annotation = NULL) {
  hits <- res[!is.na(res$padj) & res$padj < alpha, , drop = FALSE]
  if (nrow(hits) == 0) return(NULL)

  involved <- contrast_groups(contrast)
  nz <- nonzero_by_group(counts[hits$gene_id, , drop = FALSE], groups)
  nz <- nz[, involved, drop = FALSE]
  n_per_group <- table(groups)[involved]

  # One text column ("SCZ_KT 5/5; SCZ_S 0/5") so contrasts with two groups
  # and interactions with four can share a single table.
  support_text <- apply(nz, 1, function(x) {
    paste(sprintf("%s %d/%d", involved, as.integer(x), n_per_group),
          collapse = "; ")
  })

  out <- data.frame(
    gene_id  = hits$gene_id,
    symbol   = label_genes(hits$gene_id, annotation),
    baseMean = round(hits$baseMean, 3),
    log2FC   = round(hits$log2FoldChange, 4),
    padj     = signif(hits$padj, 4),
    nonzero_libraries = support_text,
    min_nonzero = apply(nz, 1, min),
    stringsAsFactors = FALSE
  )
  out$rests_on_zero_group <- out$min_nonzero == 0
  out[order(out$padj), ]
}

#' Asymptotic dispersion from the parametric trend: dispersion ~ a1/mu + a0.
#' a0 is what replicate variability settles to for well expressed genes.
#' sqrt(a0) is roughly the biological coefficient of variation.
asymptotic_dispersion <- function(dds) {
  fn <- DESeq2::dispersionFunction(dds)
  coefs <- attr(fn, "coefficients")
  if (is.null(coefs)) return(NA_real_)
  unname(coefs["asymptDisp"])
}
