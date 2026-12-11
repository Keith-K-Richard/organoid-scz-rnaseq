make_res <- function(ids, lfc, padj = rep(0.5, length(ids))) {
  data.frame(gene_id = ids, log2FoldChange = lfc, padj = padj,
             stringsAsFactors = FALSE)
}

test_that("strict reversal counts only significant, opposite-sign genes", {
  sig <- data.frame(gene_id = c("a", "b", "c"),
                    disease_log2FC = c(2, -2, 2), disease_padj = 0.01)
  inter <- make_res(c("a", "b", "c"), c(-1, 1, 1), c(0.01, 0.01, 0.01))
  expect_equal(strict_reversal(sig, inter)$n, 2)       # c goes the same way

  inter$padj[1] <- 0.2
  expect_equal(strict_reversal(sig, inter)$n, 1)       # a no longer significant
})

test_that("persistence is ~1 when the drug changes nothing and ~0 at full rescue", {
  set.seed(1)
  ids <- paste0("g", 1:200)
  dis <- rnorm(200, 0, 2)
  same <- graded_reversal(make_res(ids, dis),
                          make_res(ids, dis + rnorm(200, 0, 0.01)), ids)
  rescued <- graded_reversal(make_res(ids, dis), make_res(ids, rnorm(200, 0, 0.1)), ids)
  expect_equal(same$persistence, 1, tolerance = 0.01)
  expect_lt(abs(rescued$persistence), 0.05)
})

test_that("persistence does not invent rescue from shared-group noise", {
  # Regression test for the bias that motivated the score. Simulate an inert
  # drug: four independent noisy group means, no true effect anywhere.
  set.seed(42)
  n <- 2000
  truth <- rnorm(n, 0, 1)
  CONT_S <- rnorm(n, 0, 0.5); SCZ_S <- truth + rnorm(n, 0, 0.5)
  CONT_X <- rnorm(n, 0, 0.5); SCZ_X <- truth + rnorm(n, 0, 0.5)
  ids <- paste0("g", seq_len(n))

  disease <- make_res(ids, SCZ_S - CONT_S)
  # The old, biased score: correlation with SCZ_X - SCZ_S.
  naive <- -cor(SCZ_S - CONT_S, SCZ_X - SCZ_S, method = "spearman")
  expect_gt(naive, 0.3)   # inert drug looks like it reverses

  pair <- make_res(ids, SCZ_X - CONT_X)
  g <- graded_reversal(disease, pair, ids)
  # No selection here, so the slope is the reliability ratio var(t)/var(obs),
  # 1 / 1.5. What matters: it is not pulled toward 0 by shared noise.
  expect_equal(g$persistence, 1 / 1.5, tolerance = 0.06)
})

test_that("too few genes gives NA, not a fake number", {
  g <- graded_reversal(make_res("a", 1), make_res("a", 1), "a")
  expect_true(is.na(g$persistence))
})

test_that("an empty signature produces the no-ranking verdict", {
  ranking <- data.frame(drug = c("KT", "HD"), signature_size = 0,
                        strict_reversed = 0, sig_persistence = NA)
  expect_match(ranking_verdict(ranking), "cannot rank")
})

test_that("genes resting on an all-zero group are kept out of the signature", {
  res <- make_res(c("a", "b"), c(3, -3), c(0.001, 0.001))
  support <- data.frame(gene_id = c("a", "b"),
                        rests_on_zero_group = c(TRUE, FALSE))
  sig <- suppressMessages(disease_signature(res, support))
  expect_equal(sig$gene_id, "b")
})
