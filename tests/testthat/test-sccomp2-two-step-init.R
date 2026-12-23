mk_summary <- function(means, sds = NULL) {
  if (is.null(sds)) sds <- rep(0, length(means))
  data.frame(mean = means, sd = sds, stringsAsFactors = FALSE)
}

mock_proportion_fit <- function(tables) {
  list(summary = function(variable) tables[[variable]])
}

count_input_defaults <- function(A = 1L, B = 1L, C = 1L, M = 3L) {
  priors <- sccomp2_default_priors(A = A, B = B, C = C, M = M)
  c(list(A = A, B = B, C = C, M = M), priors)
}

init_warmstart_block <- function() {
  src_lines <- deparse(body(sccomp2_estimate))
  init_if <- grep('identical(two_step_warmstart, "init")', src_lines, fixed = TRUE)
  expect_length(init_if, 1L)
  else_line <- grep("^\\s*else \\{$", src_lines)
  else_line <- else_line[else_line > init_if][[1]]
  src_lines[seq.int(init_if, else_line - 1L)]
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

test_that("init warm-start passes the proportion fit object to the count step", {
  estimate_src <- paste(deparse(body(sccomp2_estimate)), collapse = "\n")
  expect_match(estimate_src, "count_init <- fit_init", fixed = TRUE)
  expect_false(grepl("sccomp2_make_init_from_fit", estimate_src, fixed = TRUE))
  expect_false(exists("sccomp2_make_init_from_fit", mode = "function", inherits = TRUE))
  expect_false(exists("sccomp2_cmdstan_init", mode = "function", inherits = TRUE))
  expect_false(exists("sccomp2_raw_from_location", mode = "function", inherits = TRUE))

  fit_src <- paste(deparse(body(sccomp2_fit_model)), collapse = "\n")
  expect_match(fit_src, "init = init", fixed = TRUE)
  expect_false(grepl("sccomp2_cmdstan_init", fit_src, fixed = TRUE))
  expect_identical(formals(sccomp2_fit_model)$init, 0)
})

test_that("LNM draw-file cleanup removes an empty draws directory", {
  estimate_src <- paste(deparse(body(sccomp2_estimate)), collapse = "\n")
  expect_true(grepl("remove_draw_directory_if_empty", estimate_src, fixed = TRUE))
  expect_true(grepl("cleanup_failed_portable_draws", estimate_src, fixed = TRUE))
})

test_that("init warm-start leaves prior means and SDs unchanged", {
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
  expect_equal(prior_mode$prior_scale_norm_sd, 3)
  expect_equal(as.vector(prior_mode$prior_mean_norm_sd), c(3, 3))

  # init mode: the count step uses the proportion fit; priors stay at defaults
  init_block <- init_warmstart_block()
  expect_true(any(grepl("count_init <- fit_init", init_block, fixed = TRUE)))
  expect_false(any(grepl("sccomp2_make_prior_from_fit", init_block, fixed = TRUE)))
  expect_false(any(grepl("data_for_model[", init_block, fixed = TRUE)))

  init_mode <- data_for_model
  expect_equal(init_mode$prior_scale_norm_mean, 0)
  expect_equal(as.vector(init_mode$prior_mean_norm_mean), c(0, 0))
  expect_equal(init_mode$prior_scale_norm_sd, 3)
  expect_equal(as.vector(init_mode$prior_mean_norm_sd), c(3, 3))
  expect_equal(init_mode$prior_diagV_norm_sd[1, 1], 3)
  expect_equal(init_mode$prior_ltriV_norm_sd[1, 1], 3)
})
