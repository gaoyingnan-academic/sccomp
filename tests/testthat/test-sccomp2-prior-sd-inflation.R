test_that("sccomp2_check_prior_sd_inflation rejects non-positive values", {
  expect_null(sccomp2_check_prior_sd_inflation(1, 2, 3))
  expect_error(sccomp2_check_prior_sd_inflation(0, 1, 1), "prior_sd_inflation_scale")
  expect_error(sccomp2_check_prior_sd_inflation(1, -1, 1), "prior_sd_inflation_composition")
  expect_error(sccomp2_check_prior_sd_inflation(1, 1, 0), "prior_sd_inflation_covariance")
  expect_error(sccomp2_check_prior_sd_inflation(c(1, 2), 1, 1), "prior_sd_inflation_scale")
  expect_error(sccomp2_check_prior_sd_inflation(NA_real_, 1, 1), "prior_sd_inflation_scale")
})

test_that("sccomp2_make_prior_from_fit inflates A, B, and C SDs", {
  mk_summary <- function(means, sds) {
    data.frame(mean = means, sd = sds, stringsAsFactors = FALSE)
  }

  # A=1, B=2, C=1, M=4 → beta has B*(M-1)=6, diag has C*(M-2)=2, ltri has C*3=3
  tables <- list(
    alpha_shift = mk_summary(means = 0.5, sds = 0.1),
    beta = mk_summary(means = seq_len(6) / 10, sds = rep(0.2, 6)),
    diag_tV_raw_scaled = mk_summary(means = c(1, 2), sds = c(0.3, 0.4)),
    offdiag_tV = mk_summary(means = c(0.1, 0.2, 0.3), sds = rep(0.5, 3))
  )
  mock_fit <- list(summary = function(variable) tables[[variable]])
  stan_input <- list(B = 2L, C = 1L)

  priors <- sccomp2_make_prior_from_fit(
    mock_fit,
    stan_input,
    prior_sd_inflation_scale = 4,
    prior_sd_inflation_composition = 3,
    prior_sd_inflation_covariance = 2
  )

  # Means unchanged (centres stay at proportion posterior means)
  expect_equal(priors$prior_scale_norm_mean, 0.5)
  expect_equal(as.vector(priors$prior_mean_norm_mean), seq_len(6) / 10)
  expect_equal(as.vector(priors$prior_diagV_norm_mean), c(1, 2))
  expect_equal(as.vector(priors$prior_ltriV_norm_mean), c(0.1, 0.2, 0.3))

  # A (scale) inflated ×4
  expect_equal(priors$prior_scale_norm_sd, 0.1 * 4)

  # B composition inflated ×3
  expect_equal(as.vector(priors$prior_mean_norm_sd), rep(0.2 * 3, 6))

  # C covariance inflated ×2 for diag and lower-tri
  expect_equal(as.vector(priors$prior_diagV_norm_sd), c(0.3, 0.4) * 2)
  expect_equal(as.vector(priors$prior_ltriV_norm_sd), rep(0.5 * 2, 3))
})

test_that("sccomp2_make_prior_from_fit defaults inflate by 2", {
  mk_summary <- function(means, sds) {
    data.frame(mean = means, sd = sds, stringsAsFactors = FALSE)
  }
  tables <- list(
    alpha_shift = mk_summary(means = 1, sds = 0.25),
    beta = mk_summary(means = 0, sds = 0.5),
    diag_tV_raw_scaled = mk_summary(means = 0, sds = 0.1),
    offdiag_tV = mk_summary(means = numeric(0), sds = numeric(0))
  )
  mock_fit <- list(summary = function(variable) tables[[variable]])
  stan_input <- list(B = 1L, C = 1L)

  priors <- sccomp2_make_prior_from_fit(mock_fit, stan_input)
  expect_equal(priors$prior_scale_norm_sd, 0.25 * 2)
  expect_equal(as.vector(priors$prior_mean_norm_sd), 0.5 * 2)
  expect_equal(as.vector(priors$prior_diagV_norm_sd), 0.1 * 2)
})
