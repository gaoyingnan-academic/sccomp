mk_summary <- function(means, sds = NULL) {
  if (is.null(sds)) sds <- rep(0, length(means))
  data.frame(mean = means, sd = sds, stringsAsFactors = FALSE)
}

mock_proportion_fit <- function(tables) {
  list(summary = function(variable) tables[[variable]])
}

count_input_defaults <- function(A = 1L, B = 1L, C = 1L, M = 3L,
                                 ncol_XBR = c(0L, 0L),
                                 how_many_factors_in_XBR = c(0L, 0L)) {
  priors <- sccomp2_default_priors(A = A, B = B, C = C, M = M)
  c(
    list(
      A = A, B = B, C = C, M = M,
      ncol_XBR = as.integer(ncol_XBR),
      how_many_factors_in_XBR = as.integer(how_many_factors_in_XBR)
    ),
    priors
  )
}

test_that("sccomp2_estimate two_step_warmstart defaults to prior", {
  expect_identical(
    eval(formals(sccomp2_estimate)$two_step_warmstart)[[1]],
    "prior"
  )
  expect_identical(
    eval(formals(sccomp2_estimate)$two_step_warmstart),
    c("prior", "init")
  )
})

test_that("init warm-start maps the same first moments onto raw Stan parameters", {
  # A=1, B=2, C=1, M=4 → beta 2x3, diag 1x2, ltri 1x3; default prior mean 0, sd 3
  tables <- list(
    alpha_shift = mk_summary(0.6),
    beta = mk_summary(seq_len(6) / 10),
    diag_tV_raw_scaled = mk_summary(c(1.2, -0.9)),
    offdiag_tV = mk_summary(c(0.3, -0.6, 0.9))
  )
  fit <- mock_proportion_fit(tables)
  count_input <- count_input_defaults(A = 1L, B = 2L, C = 1L, M = 4L)
  mean_before <- count_input$prior_mean_norm_mean
  sd_before <- count_input$prior_mean_norm_sd

  init <- sccomp2_make_init_from_fit(fit, count_input)

  expect_equal(init$alpha_shift_raw, 0.6 / 3)
  expect_equal(as.vector(init$beta_raw), (seq_len(6) / 10) / 3)
  expect_equal(dim(init$beta_raw), c(2L, 3L))
  expect_equal(as.vector(init$diag_tV_raw), c(1.2, -0.9) / 3)
  expect_equal(dim(init$diag_tV_raw), c(1L, 2L))
  expect_equal(as.vector(init$offdiag_tV_raw), c(0.3, -0.6, 0.9) / 3)
  expect_equal(dim(init$offdiag_tV_raw), c(1L, 3L))

  # Count-step priors are not mutated
  expect_equal(count_input$prior_mean_norm_mean, mean_before)
  expect_equal(count_input$prior_mean_norm_sd, sd_before)
  expect_equal(count_input$prior_scale_norm_mean, 0)
  expect_false(any(grepl("^prior_", names(init))))
  expect_false(any(c("alpha_shift", "beta", "diag_tV_raw_scaled", "offdiag_tV") %in% names(init)))
})

test_that("init conversion uses count-step prior means and SDs", {
  tables <- list(
    alpha_shift = mk_summary(1.5),
    beta = mk_summary(c(-0.4, 0.8)),
    diag_tV_raw_scaled = mk_summary(2.0),
    offdiag_tV = mk_summary(0.5)
  )
  fit <- mock_proportion_fit(tables)
  count_input <- count_input_defaults(A = 1L, B = 1L, C = 1L, M = 3L)
  count_input$prior_scale_norm_mean <- 0.3
  count_input$prior_scale_norm_sd <- 1.2
  count_input$prior_mean_norm_mean <- matrix(c(0.1, -0.2), nrow = 1L, ncol = 2L)
  count_input$prior_mean_norm_sd <- matrix(c(2, 4), nrow = 1L, ncol = 2L)
  count_input$prior_diagV_norm_mean <- matrix(0.5, nrow = 1L, ncol = 1L)
  count_input$prior_diagV_norm_sd <- matrix(0.5, nrow = 1L, ncol = 1L)
  count_input$prior_ltriV_norm_mean <- matrix(-0.1, nrow = 1L, ncol = 1L)
  count_input$prior_ltriV_norm_sd <- matrix(2, nrow = 1L, ncol = 1L)

  init <- sccomp2_make_init_from_fit(fit, count_input)

  expect_equal(init$alpha_shift_raw, (1.5 - 0.3) / 1.2)
  expect_equal(as.vector(init$beta_raw), c((-0.4 - 0.1) / 2, (0.8 - (-0.2)) / 4))
  expect_equal(as.vector(init$diag_tV_raw), (2.0 - 0.5) / 0.5)
  expect_equal(as.vector(init$offdiag_tV_raw), (0.5 - (-0.1)) / 2)

  # Reconstruct transformed locations from the non-centred map
  expect_equal(
    init$alpha_shift_raw * count_input$prior_scale_norm_sd + count_input$prior_scale_norm_mean,
    1.5
  )
  expect_equal(
    as.vector(init$beta_raw * count_input$prior_mean_norm_sd + count_input$prior_mean_norm_mean),
    c(-0.4, 0.8)
  )
})

test_that("init warm-start leaves prior means at defaults (unlike prior mode)", {
  tables <- list(
    alpha_shift = mk_summary(1.25),
    beta = mk_summary(c(-0.4, 0.6)),
    diag_tV_raw_scaled = mk_summary(2.5),
    offdiag_tV = mk_summary(0.2)
  )
  fit <- mock_proportion_fit(tables)
  data_for_model <- count_input_defaults(A = 1L, B = 1L, C = 1L, M = 3L)

  # prior mode (current default): overwrite prior means only
  prior_mode <- data_for_model
  warm_priors <- sccomp2_make_prior_from_fit(fit, list(B = 1L, C = 1L))
  prior_mode[names(warm_priors)] <- warm_priors
  expect_equal(prior_mode$prior_scale_norm_mean, 1.25)
  expect_equal(as.vector(prior_mode$prior_mean_norm_mean), c(-0.4, 0.6))

  # init mode: prior means/SDs stay at defaults; inits carry the moments
  init_mode <- data_for_model
  init <- sccomp2_make_init_from_fit(fit, init_mode)
  expect_equal(init_mode$prior_scale_norm_mean, 0)
  expect_equal(as.vector(init_mode$prior_mean_norm_mean), c(0, 0))
  expect_equal(init_mode$prior_scale_norm_sd, 3)
  expect_equal(as.vector(init_mode$prior_mean_norm_sd), c(3, 3))
  expect_equal(init$alpha_shift_raw, 1.25 / 3)
  expect_equal(as.vector(init$beta_raw), c(-0.4, 0.6) / 3)
})

test_that("composition RE inits match constrained init=0 when RE is present", {
  tables <- list(
    alpha_shift = mk_summary(0),
    beta = mk_summary(c(0, 0)),
    diag_tV_raw_scaled = mk_summary(0),
    offdiag_tV = mk_summary(0)
  )
  fit <- mock_proportion_fit(tables)
  count_input <- count_input_defaults(
    A = 1L, B = 1L, C = 1L, M = 3L,
    ncol_XBR = c(2L, 1L),
    how_many_factors_in_XBR = c(1L, 2L)
  )

  init <- sccomp2_make_init_from_fit(fit, count_input)

  expect_equal(init$beta_random_raw, matrix(0, nrow = 2L, ncol = 2L))
  expect_equal(init$beta_random_sigma_mu, c(0, 0))
  expect_equal(init$beta_random_sigma_sigma, c(0, 0))
  expect_equal(init$beta_random_sigma_raw, matrix(0, nrow = 2L, ncol = 1L))
  expect_equal(dim(init$sigma_correlation_factor_B), c(2L, 1L, 1L))
  expect_equal(init$sigma_correlation_factor_B[1, , , drop = TRUE], 1)
  expect_equal(init$sigma_correlation_factor_B[2, , , drop = TRUE], 1)

  expect_equal(init$beta_random_raw_2, matrix(0, nrow = 1L, ncol = 2L))
  expect_equal(dim(init$sigma_correlation_factor_B_2), c(2L, 2L, 2L))
  expect_equal(init$sigma_correlation_factor_B_2[1, , ], diag(2))
  expect_equal(init$sigma_correlation_factor_B_2[2, , ], diag(2))
})

test_that("no-RE models omit random-effect init fields", {
  tables <- list(
    alpha_shift = mk_summary(0),
    beta = mk_summary(c(0, 0)),
    diag_tV_raw_scaled = mk_summary(0),
    offdiag_tV = mk_summary(0)
  )
  fit <- mock_proportion_fit(tables)
  init <- sccomp2_make_init_from_fit(fit, count_input_defaults())
  expect_false(any(grepl("random", names(init))))
  expect_false("sigma_correlation_factor_B" %in% names(init))
})

test_that("named init lists are wrapped for cmdstanr", {
  wrapped <- sccomp2_cmdstan_init(list(alpha_shift_raw = 0.2, beta_raw = matrix(0, 1, 2)))
  expect_true(is.function(wrapped))
  expect_equal(wrapped()$alpha_shift_raw, 0.2)
  expect_identical(sccomp2_cmdstan_init(0), 0)
})

test_that("non-positive count-step prior SD cannot be inverted for init", {
  tables <- list(
    alpha_shift = mk_summary(1),
    beta = mk_summary(c(0, 0)),
    diag_tV_raw_scaled = mk_summary(0),
    offdiag_tV = mk_summary(0)
  )
  fit <- mock_proportion_fit(tables)
  count_input <- count_input_defaults()
  count_input$prior_scale_norm_sd <- 0
  expect_error(
    sccomp2_make_init_from_fit(fit, count_input),
    "prior SD for A variability"
  )
})
