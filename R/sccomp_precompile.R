#' Precompile and cache sccomp Stan models
#'
#' Compiles the Stan models loaded by [sccomp_estimate()] and related
#' `sccomp_*` / `sccomp2_*` functions, then writes the CmdStan model cache
#' that those functions already read. Pass the same `cache_stan_model`
#' directory to later fits so they reuse the cached models.
#'
#' The compiled executable stays beside the installed Stan script, matching
#' current sccomp behaviour. RDS files are written to
#' `file.path(cache_stan_model, packageVersion("sccomp"), "<model>.rds")`.
#' Do not include the package version in `cache_stan_model`.
#'
#' Models compiled:
#' \itemize{
#'   \item \code{glm_multi_beta_binomial}
#'   \item \code{glm_multi_beta_binomial_generate_data}
#'   \item \code{glm_multi_beta_binomial_simulate_data}
#'   \item \code{glm_logistic_normal_multinomial}
#'   \item \code{glm_logistic_normal_multinomial_generated_quantities}
#' }
#' ILR Laplace Stan variants are not compiled; the package never loads them.
#'
#' @param cache_stan_model Cache directory for compiled Stan models.
#'   Default [sccomp_stan_models_cache_dir], the same default used by the
#'   fit functions. The package version subdirectory is added automatically.
#' @param force Logical. If `TRUE`, rebuild every model even when a current
#'   cache exists. If `FALSE` (default), reuse a current cache.
#'
#' @return Invisibly, `cache_stan_model`.
#'
#' @seealso [clear_stan_model_cache()], [sccomp_stan_models_cache_dir]
#'
#' @export
#'
#' @examples
#' print("cmdstanr is needed to run this example.")
#' \donttest{
#'   if (instantiate::stan_cmdstan_exists()) {
#'     cache <- tempfile("sccomp_models_")
#'     sccomp_precompile(cache_stan_model = cache)
#'   }
#' }
sccomp_precompile <- function(
    cache_stan_model = sccomp_stan_models_cache_dir,
    force = FALSE
) {
  check_and_install_cmdstanr()

  if (!is.character(cache_stan_model) || length(cache_stan_model) != 1L ||
      is.na(cache_stan_model) || !nzchar(cache_stan_model)) {
    stop(
      "sccomp says: `cache_stan_model` must be a non-empty character string.",
      call. = FALSE
    )
  }

  for (name in sccomp_stan_model_names()) {
    load_model(name, cache_dir = cache_stan_model, force = isTRUE(force))
  }

  invisible(cache_stan_model)
}

#' Stan model names loaded through load_model()
#'
#' ILR Laplace variants are omitted because the package never loads them.
#'
#' @keywords internal
#' @noRd
sccomp_stan_model_names <- function() {
  c(
    "glm_multi_beta_binomial",
    "glm_multi_beta_binomial_generate_data",
    "glm_multi_beta_binomial_simulate_data",
    "glm_logistic_normal_multinomial",
    "glm_logistic_normal_multinomial_generated_quantities"
  )
}
