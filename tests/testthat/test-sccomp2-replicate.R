test_that("sccomp2_parse_generated_quantities parses sim_y draws_df", {
  skip_if_not_installed("posterior")

  # 2 draws × N=2 × M=3 counts
  gq <- data.frame(
    .chain = c(1L, 1L),
    .iteration = c(1L, 2L),
    .draw = c(1L, 2L),
    `sim_y[1,1]` = c(10, 20),
    `sim_y[1,2]` = c(30, 10),
    `sim_y[1,3]` = c(60, 70),
    `sim_y[2,1]` = c(5, 15),
    `sim_y[2,2]` = c(15, 25),
    `sim_y[2,3]` = c(80, 60),
    check.names = FALSE
  )
  gq <- posterior::as_draws_df(gq)

  parsed <- sccomp:::sccomp2_parse_generated_quantities(gq, is_proportion = FALSE)
  expect_equal(nrow(parsed), 2L * 2L * 3L)
  expect_true(all(c("M", "N", "generated_proportions", "generated_counts", "replicate") %in% names(parsed)))
  expect_true(is.integer(parsed$generated_counts))

  # Draw 1, sample 1: counts 10,30,60 → props 0.1, 0.3, 0.6
  d1n1 <- parsed[parsed$replicate == 1L & parsed$N == 1L, ]
  expect_equal(sort(d1n1$M), 1:3)
  expect_equal(
    d1n1$generated_proportions[order(d1n1$M)],
    c(0.1, 0.3, 0.6)
  )
  expect_equal(sum(d1n1$generated_proportions), 1)
})

test_that("sccomp2_parse_generated_quantities soft-maxes sim_mu for proportions", {
  skip_if_not_installed("posterior")

  logits <- c(0, 1, 2)
  gq <- data.frame(
    .chain = 1L,
    .iteration = 1L,
    .draw = 1L,
    `sim_mu[1,1]` = logits[1],
    `sim_mu[1,2]` = logits[2],
    `sim_mu[1,3]` = logits[3],
    check.names = FALSE
  )
  gq <- posterior::as_draws_df(gq)

  parsed <- sccomp:::sccomp2_parse_generated_quantities(gq, is_proportion = TRUE)
  expect_equal(nrow(parsed), 3L)
  expect_true(all(is.na(parsed$generated_counts)))

  e <- exp(logits - max(logits))
  expect_equal(
    parsed$generated_proportions[order(parsed$M)],
    e / sum(e),
    tolerance = 1e-10
  )
})

test_that("sccomp2_parse_generated_quantities errors without GOF columns", {
  skip_if_not_installed("posterior")
  gq <- posterior::as_draws_df(data.frame(
    .chain = 1L, .iteration = 1L, .draw = 1L, other = 1
  ))
  expect_error(
    sccomp:::sccomp2_parse_generated_quantities(gq, is_proportion = FALSE),
    "sim_y"
  )
})

test_that("sccomp2_replicate rejects non-matching formulas and wrong class", {
  mock <- tibble::tibble()
  attr(mock, "noise_model") <- "logistic_normal_multinomial"
  attr(mock, "formula_composition") <- ~ type
  attr(mock, "formula_variability") <- ~ 1
  attr(mock, "formula_correlation") <- ~ 1
  class(mock) <- c("sccomp2_tbl", class(mock))

  expect_error(
    sccomp:::.sccomp2_check_fixed_replicate_formulas(mock, formula_composition = ~ 1),
    "fitted design only"
  )
  expect_silent(
    sccomp:::.sccomp2_check_fixed_replicate_formulas(mock, formula_composition = ~ type)
  )
  expect_silent(sccomp:::.sccomp2_check_fixed_replicate_formulas(mock))

  expect_error(sccomp2_replicate(data.frame(a = 1)), "sccomp2_tbl")
})

test_that("sccomp2_replicate is exported with expected formals", {
  expect_true("sccomp2_replicate" %in% getNamespaceExports("sccomp"))
  fmls <- names(formals(sccomp2_replicate))
  expect_true(all(c(
    "fit",
    "formula_composition",
    "formula_variability",
    "formula_correlation",
    "number_of_draws",
    "mcmc_seed",
    "cores",
    "output_directory",
    "cache_stan_model"
  ) %in% fmls))
  expect_null(formals(sccomp2_replicate)$output_directory)
})

test_that("sccomp2_generate_quantities exists as the LNM GQ runner", {
  expect_true(is.function(sccomp:::sccomp2_generate_quantities))
  expect_true(is.function(sccomp:::sccomp2_replicate_data))
  fmls <- names(formals(sccomp:::sccomp2_generate_quantities))
  expect_true(all(c(
    "enable_gof",
    "enable_loo",
    "cores",
    "seed",
    "output_directory",
    "output_dir"
  ) %in% fmls))
  expect_true("output_directory" %in% names(formals(sccomp:::sccomp2_replicate_data)))
})

test_that(".sccomp2_resolve_output_directory creates dir and prefers output_directory", {
  tmp <- tempfile("sccomp2_gq_out_")
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  expect_null(sccomp:::.sccomp2_resolve_output_directory())
  expect_null(sccomp:::.sccomp2_resolve_output_directory(output_directory = NULL, output_dir = NULL))

  resolved <- sccomp:::.sccomp2_resolve_output_directory(output_directory = tmp)
  expect_identical(resolved, tmp)
  expect_true(dir.exists(tmp))

  same <- sccomp:::.sccomp2_resolve_output_directory(
    output_directory = tmp,
    output_dir = tmp
  )
  expect_identical(same, tmp)

  expect_error(
    sccomp:::.sccomp2_resolve_output_directory(
      output_directory = tmp,
      output_dir = file.path(tmp, "other")
    ),
    "both set but differ"
  )

  via_cmdstanr_name <- sccomp:::.sccomp2_resolve_output_directory(
    output_dir = file.path(tmp, "via_output_dir")
  )
  expect_true(dir.exists(via_cmdstanr_name))
})
