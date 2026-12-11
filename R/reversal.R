# Ranking compounds by how much they reverse the disease signature.
#
# The study question is which drug best pushes the SCZ line back toward the
# healthy line. That needs two things, in order:
#   1. A disease signature: genes that differ between SCZ_S and CONT_S.
#   2. For each drug, evidence that it moves those genes the opposite way
#      in the SCZ line, more than it moves them in the healthy line.
#
# If step 1 comes back empty, there is nothing to reverse, and the honest
# output is "no ranking", not a ranking built on noise. The functions below
# return that explicitly instead of producing a table of zeros that looks
# like a result.

#' Disease signature from the saline comparison.
#' Genes resting on an all-zero group are left out by default, because a
#' gene that is simply undetected in one line is not a regulated signature.
disease_signature <- function(res_disease, support = NULL, alpha = 0.05,
                              drop_zero_support = TRUE) {
  sig <- res_disease[!is.na(res_disease$padj) & res_disease$padj < alpha,
                     c("gene_id", "log2FoldChange", "padj")]
  names(sig) <- c("gene_id", "disease_log2FC", "disease_padj")

  if (drop_zero_support && !is.null(support) && nrow(sig) > 0) {
    weak <- support$gene_id[support$rests_on_zero_group]
    if (length(weak) > 0) {
      message("Signature: dropping ", length(intersect(weak, sig$gene_id)),
              " gene(s) that rest on an all-zero group")
    }
    sig <- sig[!sig$gene_id %in% weak, , drop = FALSE]
  }
  sig
}

#' Strict score: signature genes whose drug by diagnosis interaction is
#' significant and opposite in sign to the disease change.
strict_reversal <- function(signature, res_interaction, alpha = 0.05) {
  if (nrow(signature) == 0) return(list(n = 0L, genes = signature[0, ]))
  m <- merge(signature,
             res_interaction[, c("gene_id", "log2FoldChange", "padj")],
             by = "gene_id")
  names(m)[names(m) == "log2FoldChange"] <- "interaction_log2FC"
  names(m)[names(m) == "padj"] <- "interaction_padj"
  rev <- m[!is.na(m$interaction_padj) & m$interaction_padj < alpha &
             sign(m$interaction_log2FC) == -sign(m$disease_log2FC), ]
  list(n = nrow(rev), genes = rev)
}

#' Graded score: how much of the disease difference is still there when both
#' lines get the drug?
#'
#' The obvious approach, correlating the disease fold change (SCZ_S vs CONT_S)
#' with the drug fold change in the SCZ line (SCZ_X vs SCZ_S), is biased.
#' Both comparisons contain SCZ_S, once with each sign, so random noise in
#' the SCZ_S replicates alone makes them anti-correlated and every drug,
#' including an inert one, looks like it reverses the signature. I hit this
#' on simulated data where an inert drug scored rho = 0.69, p = 1e-4.
#'
#' Instead, regress the drug-matched line difference (SCZ_X vs CONT_X) on the
#' saline line difference (SCZ_S vs CONT_S) through the origin. The two use
#' four separate groups, so they share no noise. The slope is the fraction
#' of the disease difference that persists under the drug:
#'   ~1 means no rescue, 0 means full rescue, < 0 means overcorrection.
#'
#' Caveat: if the genes were picked because they were significant in the
#' saline comparison, their saline fold changes are inflated (winner's
#' curse), so every slope sits below 1 even for an inert drug. Compare drugs
#' with each other, not with 1, or use an external gene set.
graded_reversal <- function(res_disease, res_pair, gene_ids, min_genes = 10) {
  d <- res_disease[res_disease$gene_id %in% gene_ids,
                   c("gene_id", "log2FoldChange")]
  x <- res_pair[res_pair$gene_id %in% gene_ids,
                c("gene_id", "log2FoldChange")]
  m <- merge(d, x, by = "gene_id", suffixes = c("_disease", "_pair"))
  m <- m[stats::complete.cases(m), ]

  empty <- data.frame(n_genes = nrow(m), persistence = NA_real_,
                      ci_low = NA_real_, ci_high = NA_real_)
  if (nrow(m) < min_genes) return(empty)

  fit <- stats::lm(log2FoldChange_pair ~ 0 + log2FoldChange_disease, data = m)
  ci <- stats::confint(fit)[1, ]
  data.frame(n_genes = nrow(m),
             persistence = round(unname(stats::coef(fit)[1]), 4),
             ci_low = round(unname(ci[1]), 4),
             ci_high = round(unname(ci[2]), 4))
}

#' Read a one-column gene list (Ensembl IDs or symbols). This is where a
#' curated schizophrenia set, such as PGC prioritised genes, gets plugged in.
#' Nothing is bundled with the repo; the source and version are the user's
#' call and should be cited in the report.
read_gene_set <- function(path, annotation = NULL) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) return(NULL)
  ids <- trimws(readLines(path, warn = FALSE))
  ids <- ids[nzchar(ids) & !startsWith(ids, "#")]
  if (!is.null(annotation)) {
    by_symbol <- annotation$gene_id[match(ids, annotation$symbol)]
    ids <- ifelse(is.na(by_symbol), ids, by_symbol)
  }
  unique(ids)
}

#' Put it together for every drug.
rank_compounds <- function(results, signature, drugs, gene_set = NULL,
                           alpha = 0.05) {
  rows <- lapply(drugs, function(d) {
    inter <- results[[paste0("interaction_", d)]]
    pair <- results[[paste0("SCZ_", d, "_vs_CONT_", d)]]
    if (is.null(inter) || is.null(pair)) return(NULL)

    strict <- strict_reversal(signature, inter, alpha)
    g_sig <- graded_reversal(results$SCZ_S_vs_CONT_S, pair, signature$gene_id)
    row <- data.frame(drug = d,
                      signature_size = nrow(signature),
                      strict_reversed = strict$n,
                      sig_n_genes = g_sig$n_genes,
                      sig_persistence = g_sig$persistence,
                      sig_ci_low = g_sig$ci_low,
                      sig_ci_high = g_sig$ci_high)
    if (!is.null(gene_set)) {
      g <- graded_reversal(results$SCZ_S_vs_CONT_S, pair, gene_set)
      row$set_n_genes <- g$n_genes
      row$set_persistence <- g$persistence
      row$set_ci_low <- g$ci_low
      row$set_ci_high <- g$ci_high
    }
    row
  })
  do.call(rbind, rows)
}

#' Plain-language verdict. Kept deliberately conservative.
ranking_verdict <- function(ranking) {
  if (is.null(ranking) || nrow(ranking) == 0) {
    return("No drug contrasts could be computed.")
  }
  if (all(ranking$signature_size == 0)) {
    return(paste(
      "No disease signature: SCZ_S and CONT_S show no genes at the chosen",
      "FDR with support in both lines. With nothing to reverse, these data",
      "cannot rank the compounds. Check library depth before drawing any",
      "conclusion about the drugs."))
  }
  if (all(ranking$strict_reversed == 0)) {
    return(paste(
      "A disease signature exists, but no drug reverses any signature gene",
      "with a significant interaction. Treat the graded scores as",
      "exploratory only."))
  }
  best <- ranking[order(-ranking$strict_reversed,
                        ranking$sig_persistence), ][1, ]
  sprintf(paste("%s reverses the most signature genes (%d of %d) with a",
                "significant drug by diagnosis interaction. Confirm in an",
                "independent batch before treating this as a lead."),
          best$drug, best$strict_reversed, best$signature_size)
}
