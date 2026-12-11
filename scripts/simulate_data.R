#!/usr/bin/env Rscript
# Make a synthetic dataset with the same shape as the real experiment, so the
# pipeline can be run and tested without sharing unpublished lab data.
#
# What is built in, on purpose:
#   * Two regions (A_ and C_), two lines (CONT, SCZ), four treatments, five
#     replicates each, so 80 libraries.
#   * Library depth spread over about three orders of magnitude, like the
#     real organoid libraries, with a few under 10,000 counts.
#   * A planted disease signature (SCZ vs CONT) in 150 genes.
#   * Drug effects of known size: HD reverses 60% of the signature strongly,
#     KT reverses 30% weakly, GD does nothing. So the "right answer" is known
#     and the tests can check the pipeline recovers it.
#
#   Rscript scripts/simulate_data.R [outdir] [n_genes]

args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args) >= 1) args[1] else "data/example"
n_genes <- if (length(args) >= 2) as.integer(args[2]) else 4000
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
set.seed(20261210)

regions <- c("A", "C")
lines <- c("CONT", "SCZ")
drugs <- c("S", "KT", "HD", "GD")
reps <- 1:5

design <- expand.grid(rep = reps, drug = drugs, line = lines, region = regions,
                      stringsAsFactors = FALSE)
design$sample <- with(design, paste(region, line, drug, rep, sep = "_"))
n_lib <- nrow(design)

gene_id <- sprintf("ENSG%011d", seq_len(n_genes))

# Baseline expression: a long right tail, plus a region shift for a subset.
base_mu <- exp(stats::rnorm(n_genes, mean = 1.5, sd = 1.8))
region_shift <- ifelse(stats::runif(n_genes) < 0.2,
                       stats::rnorm(n_genes, 0, 1.5), 0)

# Disease signature, shared by both regions.
sig_idx <- sample(which(base_mu > 3), 150)
disease_lfc <- numeric(n_genes)
disease_lfc[sig_idx] <- sample(c(-1, 1), 150, replace = TRUE) *
  stats::runif(150, 1.2, 2.5)

# Drug effects in the SCZ line, as a fraction of the signature reversed.
reversal_frac <- c(S = 0, KT = 0.3, HD = 0.6, GD = 0)
reversal_size <- c(S = 0, KT = 0.5, HD = 0.9, GD = 0)
drug_lfc <- matrix(0, n_genes, length(drugs), dimnames = list(NULL, drugs))
for (d in drugs) {
  k <- round(reversal_frac[d] * length(sig_idx))
  if (k == 0) next
  idx <- sig_idx[seq_len(k)]
  drug_lfc[idx, d] <- -reversal_size[d] * disease_lfc[idx]
}
# A general drug response present in both lines, so the interaction
# contrast has something to subtract out.
shared <- sample(setdiff(seq_len(n_genes), sig_idx), 80)
for (d in c("KT", "HD", "GD")) {
  drug_lfc[shared, d] <- drug_lfc[shared, d] + stats::rnorm(80, 0, 0.8)
}

# Depth: log-uniform from about 3,000 to 3 million assigned counts.
lib_size <- round(10^stats::runif(n_lib, 3.5, 6.5))
dispersion <- 0.15 + 2 / sqrt(base_mu)

counts <- matrix(0L, n_genes, n_lib, dimnames = list(gene_id, design$sample))
for (j in seq_len(n_lib)) {
  lfc <- (design$region[j] == "C") * region_shift +
    (design$line[j] == "SCZ") * disease_lfc +
    drug_lfc[, design$drug[j]] * ifelse(design$line[j] == "SCZ", 1, 0.15)
  mu <- base_mu * 2^lfc
  mu <- mu / sum(mu) * lib_size[j]
  counts[, j] <- stats::rnbinom(n_genes, mu = mu, size = 1 / dispersion)
}

utils::write.csv(data.frame(gene_id = gene_id, counts, check.names = FALSE),
                 file.path(outdir, "counts.csv"), row.names = FALSE)

samples <- data.frame(sample = design$sample,
                      diagnosis = design$line,
                      treatment = design$drug,
                      replicate = design$rep,
                      group = paste(design$line, design$drug, sep = "_"),
                      assigned_reads = colSums(counts))
utils::write.csv(samples, file.path(outdir, "samples.csv"), row.names = FALSE)

annotation <- data.frame(gene_id = gene_id,
                         symbol = sprintf("SIM%04d", seq_len(n_genes)))
utils::write.csv(annotation, file.path(outdir, "gene_annotation.csv"),
                 row.names = FALSE)

# The ground truth, so a reader can see what the pipeline should find.
truth <- data.frame(gene_id = gene_id[sig_idx],
                    disease_log2FC = round(disease_lfc[sig_idx], 3),
                    HD_reverses = drug_lfc[sig_idx, "HD"] != 0,
                    KT_reverses = drug_lfc[sig_idx, "KT"] != 0)
utils::write.csv(truth, file.path(outdir, "truth_signature.csv"),
                 row.names = FALSE)

cat(sprintf("Wrote %d genes x %d libraries to %s\n", n_genes, n_lib, outdir))
