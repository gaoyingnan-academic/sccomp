test_that("sccomp_precompile is exported with the expected arguments and defaults", {
  expect_true("sccomp_precompile" %in% getNamespaceExports("sccomp"))
  fmls <- formals(sccomp_precompile)
  expect_true(all(c("cache_stan_model", "force") %in% names(fmls)))
  expect_equal(fmls$cache_stan_model, quote(sccomp_stan_models_cache_dir))
  expect_identical(fmls$force, FALSE)
})

test_that("sccomp_precompile compiles every model load_model() actually uses", {
  loaded <- c(
    "glm_multi_beta_binomial",
    "glm_multi_beta_binomial_generate_data",
    "glm_multi_beta_binomial_simulate_data",
    "glm_logistic_normal_multinomial",
    "glm_logistic_normal_multinomial_generated_quantities"
  )
  expect_identical(sccomp:::sccomp_stan_model_names(), loaded)
  expect_false(any(grepl("ILR", sccomp:::sccomp_stan_model_names(), fixed = TRUE)))
})

test_that("sccomp_precompile writes RDS caches under cache_stan_model/version", {
  captured <- list()
  checked <- FALSE
  local_mocked_bindings(
    check_and_install_cmdstanr = function() {
      checked <<- TRUE
      invisible(NULL)
    },
    load_model = function(name, cache_dir = NULL, force = FALSE, threads = 1) {
      captured[[length(captured) + 1L]] <<- list(
        name = name,
        cache_dir = cache_dir,
        force = isTRUE(force)
      )
      version_dir <- file.path(cache_dir, as.character(packageVersion("sccomp")))
      dir.create(version_dir, showWarnings = FALSE, recursive = TRUE)
      saveRDS(list(name = name), file.path(version_dir, paste0(name, ".rds")))
      invisible(NULL)
    }
  )

  cache <- tempfile("sccomp_precompile_cache_")
  on.exit(unlink(cache, recursive = TRUE), add = TRUE)

  out <- sccomp_precompile(cache_stan_model = cache, force = FALSE)
  expect_true(checked)
  expect_identical(out, cache)
  expect_equal(
    vapply(captured, `[[`, character(1), "name"),
    sccomp:::sccomp_stan_model_names()
  )
  expect_true(all(vapply(captured, function(x) identical(x$cache_dir, cache), logical(1))))
  expect_true(all(vapply(captured, function(x) identical(x$force, FALSE), logical(1))))

  version_dir <- file.path(cache, as.character(packageVersion("sccomp")))
  expected <- file.path(
    version_dir,
    paste0(sccomp:::sccomp_stan_model_names(), ".rds")
  )
  expect_true(all(file.exists(expected)))
  expect_false(dir.exists(file.path(cache, "glm_multi_beta_binomial.rds")))

  captured <- list()
  sccomp_precompile(cache_stan_model = cache, force = TRUE)
  expect_length(captured, length(sccomp:::sccomp_stan_model_names()))
  expect_true(all(vapply(captured, function(x) isTRUE(x$force), logical(1))))
})

test_that("sccomp_precompile rejects an empty cache directory", {
  local_mocked_bindings(
    check_and_install_cmdstanr = function() invisible(NULL)
  )
  expect_error(
    sccomp_precompile(cache_stan_model = ""),
    "cache_stan_model"
  )
})

test_that("sccomp_precompile writes real caches where estimate already reads them", {
  skip_if_not_installed("cmdstanr")
  skip_if_not(
    instantiate::stan_cmdstan_exists(),
    "CmdStan not found."
  )

  cache <- tempfile("sccomp_precompile_real_")
  on.exit(unlink(cache, recursive = TRUE), add = TRUE)

  sccomp_precompile(cache_stan_model = cache, force = FALSE)

  version_dir <- file.path(cache, as.character(packageVersion("sccomp")))
  models <- sccomp:::sccomp_stan_model_names()
  rds_files <- file.path(version_dir, paste0(models, ".rds"))
  expect_true(all(file.exists(rds_files)))

  first_mtime <- file.info(rds_files)$mtime
  Sys.sleep(1)
  sccomp_precompile(cache_stan_model = cache, force = FALSE)
  expect_equal(file.info(rds_files)$mtime, first_mtime)

  Sys.sleep(1)
  sccomp_precompile(cache_stan_model = cache, force = TRUE)
  expect_true(all(file.info(rds_files)$mtime > first_mtime))

  # load_model() with the same cache_stan_model directory should hit the RDS.
  reused <- sccomp:::load_model(
    "glm_multi_beta_binomial",
    cache_dir = cache,
    force = FALSE
  )
  expect_true(file.exists(reused$exe_file()))
  expect_identical(
    dirname(reused$stan_file()),
    dirname(reused$exe_file())
  )
})
