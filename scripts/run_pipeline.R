#!/usr/bin/env Rscript
# Run the full analysis for one region.
#
#   Rscript scripts/run_pipeline.R                      # uses config/config.yaml
#   Rscript scripts/run_pipeline.R path/to/config.yaml
#   Rscript scripts/run_pipeline.R config.yaml cerebral # override the region
#
# Writes tables, figures, a run log and sessionInfo into <outdir>/<region>/.

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
cfg_path <- if (length(args) >= 1) args[1] else "config/config.yaml"
cfg <- yaml::read_yaml(cfg_path)
if (length(args) >= 2) cfg$region <- args[2]

for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
set.seed(cfg$seed)

outdir <- file.path(cfg$outdir, cfg$region)
dir.create(file.path(outdir, "figures"), recursive = TRUE, showWarnings = FALSE)
log_path <- file.path(outdir, "run_log.txt")
log_con <- file(log_path, open = "wt")
say <- function(...) {
  line <- paste0(...)
  cat(line, "\n")
  writeLines(line, log_con)
}
write_out <- function(df, name) {
  utils::write.csv(df, file.path(outdir, name), row.names = FALSE)
}

say("Organoid SCZ RNA-seq pipeline, region: ", cfg$region)
say("Started: ", format(Sys.time(), "%Y-%m-%d %H:%M"))

# 1. Inputs ---------------------------------------------------------------
counts_all <- read_counts(cfg$counts)
samples_all <- read_samples(cfg$samples, colnames(counts_all))
sub <- subset_region(counts_all, samples_all, cfg$region)
counts <- sub$counts
samples <- sub$samples
annotation <- read_annotation(cfg$annotation)
gene_set <- read_gene_set(cfg$gene_set, annotation)

say(sprintf("Matrix: %d genes x %d libraries", nrow(counts), ncol(counts)))
say("Libraries per group: ",
    paste(names(table(samples$group)), table(samples$group),
          sep = "=", collapse = ", "))
if (!is.null(gene_set)) say("External gene set: ", length(gene_set), " genes")

# 2. QC -----------------------------------------------------------------
qc <- library_qc(counts, samples, cfg$low_depth)
write_out(qc, "library_qc.csv")
write_out(group_depth_summary(qc), "group_depth.csv")
det <- detection_summary(counts)

say(sprintf("Depth: min %s, median %s, max %s (%.0f fold spread)",
            scales_comma(min(qc$assigned_counts)),
            scales_comma(stats::median(qc$assigned_counts)),
            scales_comma(max(qc$assigned_counts)),
            max(qc$assigned_counts) / min(qc$assigned_counts)))
say(sprintf("Libraries below %s: %d (%s)", scales_comma(cfg$low_depth),
            sum(qc$below_threshold),
            paste(qc$sample[qc$below_threshold], collapse = ", ")))
say(sprintf("Genes detected in all libraries: %d; in any: %d",
            det["detected_in_all"], det["detected_in_any"]))

save_plot(plot_library_depth(qc, cfg$low_depth),
          file.path(outdir, "figures", "library_depth.png"))

# 3. Model fits: all libraries, then the depth sensitivity refit ----------
contrasts <- default_contrasts(cfg$drugs)

analyse <- function(label, keep) {
  say("")
  say("== Fit: ", label, " (", sum(keep), " libraries) ==")
  cts <- counts[, keep, drop = FALSE]
  smp <- samples[keep, , drop = FALSE]
  cts <- cts[rowSums(cts) > 0, , drop = FALSE]   # all-zero rows carry no information

  dds <- fit_deseq(cts, smp, cfg$reference)
  sf <- DESeq2::sizeFactors(dds)
  say(sprintf("Size factors %.3f to %.3f; asymptotic dispersion %.3f",
              min(sf), max(sf), asymptotic_dispersion(dds)))

  res <- run_contrasts(dds, contrasts, cfg$alpha, cfg$reference)

  summary_rows <- list()
  hit_rows <- list()
  for (nm in names(res)) {
    s <- summarise_contrast(res[[nm]], cfg$alpha, cfg$lfc_report)
    summary_rows[[nm]] <- cbind(analysis = label, contrast = nm, s)
    sup <- annotate_hit_support(res[[nm]], contrasts[[nm]], cts, smp$group,
                                cfg$alpha, annotation)
    if (!is.null(sup)) {
      hit_rows[[nm]] <- cbind(analysis = label, contrast = nm, sup)
      n_zero <- sum(sup$rests_on_zero_group)
    } else {
      n_zero <- 0
    }
    say(sprintf("  %-22s tested %6d  padj<%.2f %4d  (on a zero group: %d)",
                nm, s$genes_tested, cfg$alpha, s$padj_lt_alpha, n_zero))
  }
  list(dds = dds, res = res, counts = cts, samples = smp,
       summary = do.call(rbind, summary_rows),
       hits = if (length(hit_rows)) do.call(rbind, hit_rows) else NULL)
}

primary <- analyse("all_libraries", rep(TRUE, ncol(counts)))
sensitivity <- analyse(paste0("depth_ge_", cfg$low_depth), !qc$below_threshold)

save_dispersion_plot(primary$dds, file.path(outdir, "figures", "dispersion.png"))
save_plot(plot_pca(primary$dds, qc), file.path(outdir, "figures", "pca.png"),
          width = 6.5)

write_out(rbind(primary$summary, sensitivity$summary), "de_summary.csv")
hits <- rbind(primary$hits, sensitivity$hits)
if (!is.null(hits)) {
  write_out(hits, "fdr_hits.csv")
} else {
  write_out(data.frame(note = "No genes passed FDR in any contrast"),
            "fdr_hits.csv")
}

for (nm in names(primary$res)) {
  sup <- if (!is.null(primary$hits)) {
    primary$hits[primary$hits$contrast == nm, ]
  } else NULL
  save_plot(plot_volcano(primary$res[[nm]], sup, cfg$alpha, nm),
            file.path(outdir, "figures", paste0("volcano_", nm, ".png")),
            width = 6.5)
}

# 4. Signature and compound ranking -------------------------------------
say("")
say("== Disease signature and compound ranking ==")
disease_support <- if (!is.null(primary$hits)) {
  primary$hits[primary$hits$contrast == "SCZ_S_vs_CONT_S", ]
} else NULL
signature <- disease_signature(primary$res$SCZ_S_vs_CONT_S, disease_support,
                               cfg$alpha)
say("Signature genes (padj < ", cfg$alpha, ", supported in both lines): ",
    nrow(signature))

ranking <- rank_compounds(primary$res, signature, cfg$drugs, gene_set,
                          cfg$alpha)
write_out(ranking, "compound_ranking.csv")
verdict <- ranking_verdict(ranking)
say("Verdict: ", verdict)

# 5. Provenance ---------------------------------------------------------
writeLines(utils::capture.output(utils::sessionInfo()),
           file.path(outdir, "sessionInfo.txt"))
say("")
say("Finished: ", format(Sys.time(), "%Y-%m-%d %H:%M"))
close(log_con)
