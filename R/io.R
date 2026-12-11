# Reading and validating inputs.
#
# Everything downstream assumes three things are true: the counts are raw
# integers, every column has a matching row in the sample sheet, and the
# sample names follow the lab convention. If any of these fail I would rather
# stop here with a clear message than get a model that quietly fits the wrong
# design.

SAMPLE_PATTERN <- "^([AC])_(CONT|SCZ)_(S|KT|HD|GD)_([0-9]+)$"

REGION_LABELS <- c(A = "autonomic", C = "cerebral")
TREATMENT_LABELS <- c(S = "saline", KT = "ketamine", HD = "HD", GD = "GD")

#' Split sample names like "A_SCZ_KT_3" into their parts.
#'
#' Returns a data frame with region, diagnosis, treatment, replicate and
#' group (diagnosis_treatment, which is what the model is fit on).
parse_sample_names <- function(sample_names) {
  bad <- sample_names[!grepl(SAMPLE_PATTERN, sample_names)]
  if (length(bad) > 0) {
    stop("These sample names do not follow REGION_LINE_DRUG_REP ",
         "(e.g. A_CONT_S_1): ", paste(head(bad, 10), collapse = ", "),
         call. = FALSE)
  }

  parts <- regmatches(sample_names, regexec(SAMPLE_PATTERN, sample_names))
  parts <- do.call(rbind, parts)

  out <- data.frame(
    sample    = parts[, 1],
    region    = unname(REGION_LABELS[parts[, 2]]),
    diagnosis = parts[, 3],
    treatment = parts[, 4],
    replicate = as.integer(parts[, 5]),
    stringsAsFactors = FALSE
  )
  out$group <- paste(out$diagnosis, out$treatment, sep = "_")
  out
}

#' Read a counts table with genes in rows and samples in columns.
#'
#' The first column must hold the gene IDs. Anything that is not a
#' non-negative whole number is rejected, because DESeq2 models counts and a
#' TPM or normalised matrix passed in by mistake will still "run".
read_counts <- function(path) {
  raw <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (ncol(raw) < 3) stop("Counts file has fewer than two sample columns.",
                          call. = FALSE)

  gene_ids <- raw[[1]]
  if (anyDuplicated(gene_ids)) {
    stop("Duplicated gene IDs in counts: ",
         paste(head(unique(gene_ids[duplicated(gene_ids)]), 5), collapse = ", "),
         call. = FALSE)
  }

  m <- as.matrix(raw[, -1, drop = FALSE])
  if (!is.numeric(m)) stop("Counts contain non-numeric values.", call. = FALSE)
  if (anyNA(m)) stop("Counts contain missing values.", call. = FALSE)
  if (any(m < 0)) stop("Counts contain negative values.", call. = FALSE)
  if (any(m != round(m))) {
    stop("Counts are not whole numbers. This looks like TPM or normalised ",
         "data; DESeq2 needs raw counts.", call. = FALSE)
  }

  storage.mode(m) <- "integer"
  rownames(m) <- gene_ids
  m
}

#' Read the sample sheet, or build one from the column names if there is none.
read_samples <- function(path = NULL, count_columns) {
  derived <- parse_sample_names(count_columns)
  if (is.null(path) || !file.exists(path)) return(derived)

  sheet <- utils::read.csv(path, stringsAsFactors = FALSE)
  if (!"sample" %in% names(sheet)) {
    stop("Sample sheet needs a 'sample' column.", call. = FALSE)
  }

  # The sheet is allowed to carry extra columns (batch, assigned_reads, dates)
  # but its core labels have to agree with what the names say.
  sheet <- sheet[match(count_columns, sheet$sample), , drop = FALSE]
  if (anyNA(sheet$sample)) {
    missing <- count_columns[is.na(sheet$sample)]
    stop("Samples in counts but not in the sheet: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  for (col in intersect(c("diagnosis", "treatment", "group"), names(sheet))) {
    clash <- sheet[[col]] != derived[[col]]
    if (any(clash)) {
      stop("Sample sheet column '", col, "' disagrees with the sample names ",
           "for: ", paste(sheet$sample[clash], collapse = ", "), call. = FALSE)
    }
  }
  extra <- setdiff(names(sheet), names(derived))
  cbind(derived, sheet[, extra, drop = FALSE])
}

#' Keep one tissue region. Autonomic and cerebral organoids are analysed
#' separately on purpose: their baseline expression differs so much that a
#' joint model would spend most of its variance on region.
subset_region <- function(counts, samples, region) {
  keep <- samples$region == region
  if (!any(keep)) stop("No samples for region '", region, "'.", call. = FALSE)
  list(counts = counts[, keep, drop = FALSE],
       samples = samples[keep, , drop = FALSE])
}

#' Map Ensembl IDs to symbols. Unmapped IDs keep the ID so nothing is lost.
read_annotation <- function(path) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  ann <- utils::read.csv(path, stringsAsFactors = FALSE)
  names(ann)[1:2] <- c("gene_id", "symbol")
  ann[!duplicated(ann$gene_id), c("gene_id", "symbol")]
}

label_genes <- function(gene_ids, annotation) {
  if (is.null(annotation)) return(gene_ids)
  sym <- annotation$symbol[match(gene_ids, annotation$gene_id)]
  ifelse(is.na(sym) | sym == "", gene_ids, sym)
}
