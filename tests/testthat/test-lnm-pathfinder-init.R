test_that("default LNM covariance prior means are zero", {
  priors <- sccomp2_default_priors(A = 2L, B = 3L, C = 2L, M = 5L)
  expect_equal(priors$prior_diagV_norm_mean, matrix(0, nrow = 2L, ncol = 3L))
  expect_equal(priors$prior_ltriV_norm_mean, matrix(0, nrow = 2L, ncol = 6L))
})

test_that("LNM pathfinder init function zeros only the log-V raw matrices", {
  init_fn <- sccomp2_lnm_pathfinder_init(list(C = 2L, M = 5L))
  expect_true(is.function(init_fn))
  expect_equal(length(formals(init_fn)), 0L)

  start <- init_fn()
  expect_named(start, c("diag_tV_raw", "offdiag_tV_raw"))
  expect_equal(start$diag_tV_raw, matrix(0, nrow = 2L, ncol = 3L))
  expect_equal(start$offdiag_tV_raw, matrix(0, nrow = 2L, ncol = 6L))
  expect_false("beta_raw" %in% names(start))
  expect_false("alpha_shift_raw" %in% names(start))
})

test_that("LNM pathfinder init matches Stan Cholesky_df for M = 3", {
  start <- sccomp2_lnm_pathfinder_init(list(C = 1L, M = 3L))()
  expect_equal(start$diag_tV_raw, matrix(0, nrow = 1L, ncol = 1L))
  expect_equal(start$offdiag_tV_raw, matrix(0, nrow = 1L, ncol = 1L))
})

test_that("vb_iterative passes the LNM pathfinder init function", {
  body_text <- paste(deparse(body(vb_iterative)), collapse = "\n")
  expect_true(grepl("sccomp2_lnm_pathfinder_init", body_text, fixed = TRUE))
  expect_true(grepl("glm_logistic_normal_multinomial", body_text, fixed = TRUE))
  expect_true(grepl("init = pathfinder_init", body_text, fixed = TRUE))
  expect_false(grepl("unvectorized_matrix_exp_spd", body_text, fixed = TRUE))
})
