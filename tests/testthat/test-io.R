test_that("sample names split into their parts", {
  s <- parse_sample_names(c("A_CONT_S_1", "C_SCZ_HD_12"))
  expect_equal(s$region, c("autonomic", "cerebral"))
  expect_equal(s$diagnosis, c("CONT", "SCZ"))
  expect_equal(s$treatment, c("S", "HD"))
  expect_equal(s$replicate, c(1L, 12L))
  expect_equal(s$group, c("CONT_S", "SCZ_HD"))
})

test_that("bad sample names are rejected with the offending names", {
  expect_error(parse_sample_names(c("A_CONT_S_1", "A_CTRL_S_2")), "A_CTRL_S_2")
  expect_error(parse_sample_names("A-CONT-S-1"), "REGION_LINE_DRUG_REP")
})

test_that("non-integer counts are refused", {
  f <- tempfile(fileext = ".csv")
  write.csv(data.frame(gene_id = c("g1", "g2"),
                       A_CONT_S_1 = c(1.5, 2), A_CONT_S_2 = c(3, 4)),
            f, row.names = FALSE)
  expect_error(read_counts(f), "TPM")
})

test_that("negative counts and duplicated genes are refused", {
  f <- tempfile(fileext = ".csv")
  write.csv(data.frame(gene_id = c("g1", "g2"),
                       A_CONT_S_1 = c(-1, 2), A_CONT_S_2 = c(3, 4)),
            f, row.names = FALSE)
  expect_error(read_counts(f), "negative")

  write.csv(data.frame(gene_id = c("g1", "g1"),
                       A_CONT_S_1 = c(1, 2), A_CONT_S_2 = c(3, 4)),
            f, row.names = FALSE)
  expect_error(read_counts(f), "Duplicated")
})

test_that("a sample sheet that contradicts the names stops the run", {
  f <- tempfile(fileext = ".csv")
  write.csv(data.frame(sample = c("A_CONT_S_1", "A_SCZ_S_1"),
                       treatment = c("S", "KT")),
            f, row.names = FALSE)
  expect_error(read_samples(f, c("A_CONT_S_1", "A_SCZ_S_1")), "disagrees")
})

test_that("sample sheet rows are reordered to match the counts", {
  f <- tempfile(fileext = ".csv")
  write.csv(data.frame(sample = c("A_SCZ_S_1", "A_CONT_S_1"),
                       batch = c("b2", "b1")),
            f, row.names = FALSE)
  s <- read_samples(f, c("A_CONT_S_1", "A_SCZ_S_1"))
  expect_equal(s$batch, c("b1", "b2"))
})

test_that("unmapped genes keep their ID as the label", {
  ann <- data.frame(gene_id = "g1", symbol = "ABC")
  expect_equal(label_genes(c("g1", "g2"), ann), c("ABC", "g2"))
})
