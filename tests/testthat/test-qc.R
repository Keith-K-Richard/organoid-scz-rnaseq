counts <- matrix(c(0, 5, 10,
                   0, 0, 20,
                   1, 1, 1,
                   0, 0, 0), nrow = 4, byrow = TRUE,
                 dimnames = list(paste0("g", 1:4),
                                 c("A_CONT_S_1", "A_CONT_S_2", "A_SCZ_S_1")))
samples <- parse_sample_names(colnames(counts))

test_that("library QC sums depth and flags shallow libraries", {
  qc <- library_qc(counts, samples, low_depth = 10)
  expect_equal(qc$assigned_counts, c(1, 6, 31))
  expect_equal(qc$below_threshold, c(TRUE, TRUE, FALSE))
  expect_equal(qc$genes_detected, c(1L, 2L, 3L))
})

test_that("detection summary counts genes seen everywhere and nowhere", {
  d <- detection_summary(counts)
  expect_equal(unname(d["detected_in_all"]), 1)
  expect_equal(unname(d["detected_in_none"]), 1)
})

test_that("nonzero counts are tallied per group", {
  nz <- nonzero_by_group(counts, samples$group)
  expect_equal(unname(nz["g1", "CONT_S"]), 1)
  expect_equal(unname(nz["g2", "CONT_S"]), 0)
  expect_equal(unname(nz["g2", "SCZ_S"]), 1)
})
