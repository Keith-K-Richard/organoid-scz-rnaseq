rn <- c("Intercept", "group_CONT_GD_vs_CONT_S", "group_CONT_KT_vs_CONT_S",
        "group_SCZ_KT_vs_CONT_S", "group_SCZ_S_vs_CONT_S")

test_that("a simple contrast against the reference is one coefficient", {
  v <- contrast_vector(list(plus = "SCZ_S", minus = "CONT_S"), rn, "CONT_S")
  expect_equal(unname(v), c(0, 0, 0, 0, 1))
})

test_that("a contrast between two non-reference groups is +1 / -1", {
  v <- contrast_vector(list(plus = "SCZ_KT", minus = "SCZ_S"), rn, "CONT_S")
  expect_equal(v[["group_SCZ_KT_vs_CONT_S"]], 1)
  expect_equal(v[["group_SCZ_S_vs_CONT_S"]], -1)
  expect_equal(sum(abs(v)), 2)
})

test_that("the interaction is (SCZ_X - SCZ_S) - (CONT_X - CONT_S)", {
  cs <- default_contrasts("KT")$interaction_KT
  v <- contrast_vector(cs, rn, "CONT_S")
  expect_equal(v[["group_SCZ_KT_vs_CONT_S"]], 1)
  expect_equal(v[["group_SCZ_S_vs_CONT_S"]], -1)
  expect_equal(v[["group_CONT_KT_vs_CONT_S"]], -1)
  expect_equal(v[["Intercept"]], 0)
})

test_that("asking for a group with no coefficient is an error", {
  expect_error(contrast_vector(list(plus = "SCZ_HD", minus = "SCZ_S"),
                               rn, "CONT_S"), "SCZ_HD")
})

test_that("default contrasts cover saline, within-line, paired and interaction", {
  cs <- default_contrasts(c("KT", "HD", "GD"))
  expect_length(cs, 10)
  expect_true(all(c("SCZ_S_vs_CONT_S", "SCZ_GD_vs_CONT_GD",
                    "interaction_HD") %in% names(cs)))
})
