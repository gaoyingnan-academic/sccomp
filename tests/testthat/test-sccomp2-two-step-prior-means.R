test_that("sccomp2_make_prior_from_fit returns means only (no SDs)", {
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

  priors <- sccomp2_make_prior_from_fit(mock_fit, stan_input)

  expect_identical(
    sort(names(priors)),
    sort(c(
      "prior_scale_norm_mean",
      "prior_mean_norm_mean",
      "prior_diagV_norm_mean",
      "prior_ltriV_norm_mean"
    ))
  )
  expect_false(any(grepl("_sd$", names(priors))))

  # Means taken from proportion posterior
  expect_equal(priors$prior_scale_norm_mean, 0.5)
  expect_equal(as.vector(priors$prior_mean_norm_mean), seq_len(6) / 10)
  expect_equal(dim(priors$prior_mean_norm_mean), c(2L, 3L))
  expect_equal(as.vector(priors$prior_diagV_norm_mean), c(1, 2))
  expect_equal(as.vector(priors$prior_ltriV_norm_mean), c(0.1, 0.2, 0.3))
})

test_that("two-step warm-start overwrites means only; default SDs stay", {
  mk_summary <- function(means, sds) {
    data.frame(mean = means, sd = sds, stringsAsFactors = FALSE)
  }
  tables <- list(
    alpha_shift = mk_summary(means = 1.25, sds = 99),
    beta = mk_summary(means = c(-0.4, 0.6), sds = c(88, 77)),
    diag_tV_raw_scaled = mk_summary(means = 2.5, sds = 66),
    offdiag_tV = mk_summary(means = numeric(0), sds = numeric(0))
  )
  mock_fit <- list(summary = function(variable) tables[[variable]])

  # Simulate model_input after sccomp2_default_priors (A=B=C=1, M=3)
  data_for_model <- sccomp2_default_priors(A = 1L, B = 1L, C = 1L, M = 3L)
  sd_before <- list(
    prior_scale_norm_sd = data_for_model$prior_scale_norm_sd,
    prior_mean_norm_sd = data_for_model$prior_mean_norm_sd,
    prior_diagV_norm_sd = data_for_model$prior_diagV_norm_sd,
    prior_ltriV_norm_sd = data_for_model$prior_ltriV_norm_sd
  )

  warm_priors <- sccomp2_make_prior_from_fit(mock_fit, list(B = 1L, C = 1L))
  data_for_model[names(warm_priors)] <- warm_priors

  expect_equal(data_for_model$prior_scale_norm_mean, 1.25)
  expect_equal(as.vector(data_for_model$prior_mean_norm_mean), c(-0.4, 0.6))
  expect_equal(as.vector(data_for_model$prior_diagV_norm_mean), 2.5)

  # Weakly informative SD defaults (3) must not be overwritten by posterior SDs
  expect_equal(data_for_model$prior_scale_norm_sd, sd_before$prior_scale_norm_sd)
  expect_equal(data_for_model$prior_mean_norm_sd, sd_before$prior_mean_norm_sd)
  expect_equal(data_for_model$prior_diagV_norm_sd, sd_before$prior_diagV_norm_sd)
  expect_equal(data_for_model$prior_ltriV_norm_sd, sd_before$prior_ltriV_norm_sd)
  expect_equal(data_for_model$prior_scale_norm_sd, 3)
  expect_equal(as.vector(data_for_model$prior_mean_norm_sd), rep(3, 2))
})

test_that("user prior SD overrides survive means-only warm-start merge", {
  mk_summary <- function(means, sds) {
    data.frame(mean = means, sd = sds, stringsAsFactors = FALSE)
  }
  tables <- list(
    alpha_shift = mk_summary(means = 0, sds = 100),
    beta = mk_summary(means = 0, sds = 100),
    diag_tV_raw_scaled = mk_summary(means = 0, sds = 100),
    offdiag_tV = mk_summary(means = numeric(0), sds = numeric(0))
  )
  mock_fit <- list(summary = function(variable) tables[[variable]])

  data_for_model <- sccomp2_default_priors(A = 1L, B = 1L, C = 1L, M = 3L)
  data_for_model$prior_scale_norm_sd <- 1.5
  data_for_model$prior_mean_norm_sd <- matrix(0.75, nrow = 1L, ncol = 2L)
  data_for_model$prior_diagV_norm_sd <- matrix(2.25, nrow = 1L, ncol = 1L)

  warm_priors <- sccomp2_make_prior_from_fit(mock_fit, list(B = 1L, C = 1L))
  data_for_model[names(warm_priors)] <- warm_priors

  expect_equal(data_for_model$prior_scale_norm_sd, 1.5)
  expect_equal(as.vector(data_for_model$prior_mean_norm_sd), rep(0.75, 2))
  expect_equal(as.vector(data_for_model$prior_diagV_norm_sd), 2.25)
})
