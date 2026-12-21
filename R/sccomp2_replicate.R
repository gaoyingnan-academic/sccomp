#' sccomp2_replicate
#'
#' @description
#' Replicate counts (or proportions) from a fitted logistic-normal
#' multinomial model by running the companion generated-quantities
#' program on posterior draws.
#'
#' Unlike [sccomp_replicate()], LNM replication does **not** rebuild or
#' subset design matrices: the GQ Stan program shares the fit model's
#' data block, so this path uses the fitted design as-is and returns GQ
#' outcomes (`sim_y` / `sim_mu`) only. Parallelism uses the pseudo-chain
#' runner [sccomp2_generate_quantities()] (split only when
#' `cores > n_chains`; returns a remapped `draws_df`).
#'
#' @param fit An \code{sccomp2_tbl} from [sccomp2_estimate()].
#' @param formula_composition,formula_variability,formula_correlation
#'   Optional formulas. Must be \code{NULL} (default: use the fitted
#'   formulas) or identical to the formulas stored on \code{fit}. LNM GQ
#'   cannot freely re-fit a different design beyond what the companion
#'   program already embeds.
#' @param number_of_draws An integer. How many posterior draws to
#'   simulate from. Defaults to 1. Capped by the number of draws in the
#'   fit.
#' @param mcmc_seed An integer seed for generated quantities.
#'   Defaults to [sample_seed()].
#' @param cores Number of cores for pseudo-chain GQ parallelism. Passed
#'   to [sccomp2_generate_quantities()]. Pseudo-chains are created only
#'   when \code{cores > n_chains}.
#' @param output_directory Directory for Stan CSV outputs from generated
#'   quantities (and, when pseudo-chains split, fitted-params CSVs under
#'   \code{file.path(output_directory, "fitted_params")}). Same name and
#'   role as [sccomp2_estimate()]'s \code{output_directory}, so sampler and
#'   GQ can share one folder (e.g. for mid-run resume). Default
#'   \code{NULL} keeps prior behaviour (cmdstanr temporary directory).
#'   When set, the directory is created if missing and passed to cmdstanr
#'   as \code{output_dir}.
#' @param cache_stan_model Cache directory for compiled Stan models.
#'   Default \code{sccomp_stan_models_cache_dir}.
#'
#' @return A tibble with columns:
#' \itemize{
#'   \item \strong{cell_group} - Cell-group / taxon name.
#'   \item \strong{sample} - Sample identifier.
#'   \item \strong{generated_proportions} - Simulated proportions.
#'   \item \strong{generated_counts} - Simulated counts (integer; NA for
#'     proportion fits).
#'   \item \strong{replicate} - Draw / replicate index.
#' }
#'
#' @seealso [sccomp2_generate_quantities()], [sccomp_replicate()]
#'
#' @export
#'
#' @examples
#' print("cmdstanr is needed to run this example.")
#' \donttest{
#'   if (instantiate::stan_cmdstan_exists()) {
#'     data("counts_obj")
#'     if (dplyr::n_distinct(counts_obj$cell_group) >= 3) {
#'       estimate <- sccomp2_estimate(
#'         counts_obj,
#'         formula_composition = ~ type,
#'         formula_variability = ~ 1,
#'         formula_correlation = ~ 1,
#'         sample = "sample",
#'         cell_group = "cell_group",
#'         abundance = "count",
#'         cores = 1,
#'         mcmc_seed = 42,
#'         max_sampling_iterations = 500,
#'         verbose = FALSE
#'       )
#'       sccomp2_replicate(estimate, number_of_draws = 1, cores = 1, mcmc_seed = 42)
#'     }
#'   }
#' }
sccomp2_replicate <- function(fit,
                              formula_composition = NULL,
                              formula_variability = NULL,
                              formula_correlation = NULL,
                              number_of_draws = 1,
                              mcmc_seed = sample_seed(),
                              cores = parallel::detectCores(),
                              output_directory = NULL,
                              cache_stan_model = sccomp_stan_models_cache_dir) {
  check_and_install_cmdstanr()
  UseMethod("sccomp2_replicate", fit)
}

#' @export
sccomp2_replicate.sccomp2_tbl <- function(fit,
                                          formula_composition = NULL,
                                          formula_variability = NULL,
                                          formula_correlation = NULL,
                                          number_of_draws = 1,
                                          mcmc_seed = sample_seed(),
                                          cores = parallel::detectCores(),
                                          output_directory = NULL,
                                          cache_stan_model = sccomp_stan_models_cache_dir) {
  .sccomp2_check_fixed_replicate_formulas(
    fit,
    formula_composition = formula_composition,
    formula_variability = formula_variability,
    formula_correlation = formula_correlation
  )

  .sample <- attr(fit, ".sample")
  .cell_group <- attr(fit, ".cell_group")
  model_input <- attr(fit, "model_input")
  if (is.null(model_input)) {
    stop("sccomp2 says: fit has no 'model_input' attribute.")
  }

  sample_names <- model_input$sample_names
  cell_group_names <- model_input$cell_group_names
  if (is.null(sample_names) || is.null(cell_group_names)) {
    # Fallback to count_data if book-keeping fields were stripped
    count_data <- attr(fit, "count_data")
    if (is.null(sample_names) && !is.null(count_data)) {
      sample_names <- count_data |>
        dplyr::distinct(!!.sample) |>
        dplyr::pull(!!.sample) |>
        as.character()
    }
    if (is.null(cell_group_names) && !is.null(count_data)) {
      cell_group_names <- count_data |>
        dplyr::distinct(!!.cell_group) |>
        dplyr::pull(!!.cell_group) |>
        as.character()
    }
  }
  if (is.null(sample_names) || is.null(cell_group_names)) {
    stop("sccomp2 says: cannot resolve sample / cell_group names from the fit.")
  }

  gq_draws <- sccomp2_replicate_data(
    fit,
    number_of_draws = number_of_draws,
    mcmc_seed = mcmc_seed,
    cores = cores,
    output_directory = output_directory,
    cache_stan_model = cache_stan_model
  )

  parsed <- sccomp2_parse_generated_quantities(
    gq_draws,
    number_of_draws = number_of_draws,
    is_proportion = isTRUE(as.logical(model_input$is_proportion))
  )

  parsed |>
    tidyr::nest(data = -N) |>
    dplyr::arrange(N) |>
    dplyr::mutate(!!.sample := sample_names) |>
    tidyr::unnest(data) |>
    tidyr::nest(data = -M) |>
    dplyr::mutate(!!.cell_group := cell_group_names) |>
    tidyr::unnest(data) |>
    dplyr::select(-N, -M) |>
    dplyr::select(!!.cell_group, !!.sample, dplyr::everything())
}

#' @export
sccomp2_replicate.default <- function(fit, ...) {
  stop(
    "sccomp2 says: sccomp2_replicate() expects an sccomp2_tbl from sccomp2_estimate(); ",
    "got class ", paste(class(fit), collapse = ", "), "."
  )
}

#' Run LNM generated quantities for replication (fixed fitted design)
#'
#' Thin wrapper around [sccomp2_generate_quantities()] that enables GOF
#' simulation (`sim_y` / `sim_mu`), disables LOO, and optionally
#' subsamples posterior draws. Does not rebuild design matrices.
#'
#' @param .data An \code{sccomp2_tbl}.
#' @param number_of_draws Number of draws to use (capped by available).
#' @param mcmc_seed Seed for GQ.
#' @param cores Cores for pseudo-chain GQ.
#' @param output_directory Directory for Stan CSV outputs; \code{NULL}
#'   uses cmdstanr's temporary directory. See [sccomp2_replicate()].
#' @param cache_stan_model Stan model cache directory.
#' @return Remapped GQ \code{draws_df} from [sccomp2_generate_quantities()].
#' @keywords internal
#' @noRd
sccomp2_replicate_data <- function(.data,
                                   number_of_draws = 1,
                                   mcmc_seed = sample_seed(),
                                   cores = parallel::detectCores(),
                                   output_directory = NULL,
                                   cache_stan_model = sccomp_stan_models_cache_dir) {
  fit_obj <- attr(.data, "fit")
  if (is.null(fit_obj)) {
    stop("sccomp2 says: .data has no 'fit' attribute.")
  }

  model_input <- attr(.data, "model_input")
  if (is.null(model_input)) {
    stop("sccomp2 says: .data has no 'model_input' attribute.")
  }

  n_avail <- get_output_samples(fit_obj)
  number_of_draws <- as.integer(number_of_draws)
  if (length(number_of_draws) != 1L || is.na(number_of_draws) || number_of_draws < 1L) {
    stop("sccomp2 says: number_of_draws must be a positive integer.")
  }
  number_of_draws <- min(number_of_draws, as.integer(n_avail))

  draws_matrix <- fit_obj$draws(format = "matrix")
  if (number_of_draws > nrow(draws_matrix)) {
    number_of_draws <- nrow(draws_matrix)
  }
  # Subsample draws for GQ; treat as a single chain of draws for the
  # pseudo-chain planner (chain diagnostics for replicate draws are not
  # required — remapped draws_df is still returned). Draw selection follows
  # the global RNG (as in BB replicate_data); mcmc_seed is for GQ only.
  keep <- sample.int(nrow(draws_matrix), size = number_of_draws)
  draws_matrix <- draws_matrix[keep, , drop = FALSE]

  sccomp2_generate_quantities(
    .data = .data,
    data = model_input,
    fitted_params = draws_matrix,
    enable_loo = FALSE,
    enable_gof = TRUE,
    cores = cores,
    seed = mcmc_seed,
    output_directory = output_directory,
    cache_stan_model = cache_stan_model,
    n_chains = 1L
  )
}

#' Parse LNM GQ draws_df into replicate tibbles
#'
#' Maps \code{sim_y[N,M]} (counts) or \code{sim_mu[N,M]} (logits →
#' softmax proportions when \code{is_proportion}) into the same column
#' shape as [parse_generated_quantities()].
#'
#' @param gq_draws A \code{draws_df} (or compatible data frame) from
#'   [sccomp2_generate_quantities()].
#' @param number_of_draws Optional cap on \code{.draw} / replicate index.
#' @param is_proportion If \code{TRUE}, parse \code{sim_mu} via softmax
#'   and leave \code{generated_counts} as NA; otherwise parse
#'   \code{sim_y}.
#' @return Tibble with \code{M}, \code{N}, \code{generated_proportions},
#'   \code{generated_counts}, \code{replicate}.
#' @keywords internal
#' @noRd
sccomp2_parse_generated_quantities <- function(gq_draws,
                                               number_of_draws = NULL,
                                               is_proportion = FALSE) {
  gq_df <- .sccomp_as_draws_df(gq_draws)

  if (isTRUE(is_proportion)) {
    long <- .sccomp2_gq_matrix_to_long(gq_df, "sim_mu")
    long <- long |>
      dplyr::group_by(.draw, N) |>
      dplyr::mutate(
        generated_proportions = .sccomp2_softmax(.value),
        generated_counts = NA_integer_
      ) |>
      dplyr::ungroup()
  } else {
    long <- .sccomp2_gq_matrix_to_long(gq_df, "sim_y")
    long <- long |>
      dplyr::group_by(.draw, N) |>
      dplyr::mutate(
        generated_counts = as.integer(round(.value)),
        generated_proportions = generated_counts / pmax(1L, sum(generated_counts))
      ) |>
      dplyr::ungroup()
  }

  if (!is.null(number_of_draws)) {
    long <- long |> dplyr::filter(.draw <= as.integer(number_of_draws))
  }

  long |>
    dplyr::mutate(replicate = as.integer(.draw)) |>
    dplyr::select(M, N, generated_proportions, generated_counts, replicate)
}

#' Softmax of a numeric vector
#' @keywords internal
#' @noRd
.sccomp2_softmax <- function(x) {
  x <- as.numeric(x)
  x <- x - max(x, na.rm = TRUE)
  e <- exp(x)
  e / sum(e)
}

#' Pivot GQ matrix variables like \code{sim_y[1,2]} to long form
#' @keywords internal
#' @noRd
.sccomp2_gq_matrix_to_long <- function(gq_df, par) {
  meta <- c(".chain", ".iteration", ".draw")
  par_cols <- grep(
    paste0("^", par, "\\["),
    names(gq_df),
    value = TRUE
  )
  if (length(par_cols) == 0L) {
    stop(
      "sccomp2 says: GQ draws have no '", par, "[...]' columns. ",
      "Was enable_gof set for generated quantities?"
    )
  }

  long <- gq_df[, c(meta, par_cols), drop = FALSE] |>
    tidyr::pivot_longer(
      cols = tidyselect::all_of(par_cols),
      names_to = "parameter",
      values_to = ".value"
    )

  # CmdStan names: sim_y[N,M] or sim_mu[N,M]
  extracted <- tidyr::extract(
    long,
    col = "parameter",
    into = c("N", "M"),
    regex = paste0(par, "\\[([0-9]+),([0-9]+)\\]"),
    convert = TRUE,
    remove = TRUE
  )

  if (any(is.na(extracted$N) | is.na(extracted$M))) {
    stop("sccomp2 says: failed to parse '", par, "[N,M]' column names from GQ draws.")
  }

  extracted
}

#' Ensure optional replicate formulas match the fitted design
#' @keywords internal
#' @noRd
.sccomp2_check_fixed_replicate_formulas <- function(fit,
                                                    formula_composition = NULL,
                                                    formula_variability = NULL,
                                                    formula_correlation = NULL) {
  noise <- attr(fit, "noise_model")
  if (!is.null(noise) && !identical(noise, "logistic_normal_multinomial")) {
    stop(
      "sccomp2 says: sccomp2_replicate() is for logistic-normal multinomial fits; ",
      "got noise_model = ", noise, "."
    )
  }

  .sccomp2_assert_formula_fixed(
    formula_composition,
    attr(fit, "formula_composition"),
    "formula_composition"
  )
  .sccomp2_assert_formula_fixed(
    formula_variability,
    attr(fit, "formula_variability"),
    "formula_variability"
  )
  .sccomp2_assert_formula_fixed(
    formula_correlation,
    attr(fit, "formula_correlation"),
    "formula_correlation"
  )
  invisible(NULL)
}

#' @keywords internal
#' @noRd
.sccomp2_assert_formula_fixed <- function(requested, fitted, label) {
  if (is.null(requested)) {
    return(invisible(NULL))
  }
  if (is.null(fitted)) {
    stop("sccomp2 says: fit is missing attribute '", label, "'.")
  }
  req_chr <- paste(deparse(stats::as.formula(requested)), collapse = "")
  fit_chr <- paste(deparse(stats::as.formula(fitted)), collapse = "")
  if (!identical(req_chr, fit_chr)) {
    stop(
      "sccomp2 says: LNM replicate uses the fitted design only (GQ shares the ",
      "fit data block). ", label, " must be NULL or identical to the fitted formula.\n",
      "  requested: ", req_chr, "\n",
      "  fitted:    ", fit_chr
    )
  }
  invisible(NULL)
}
