#' Estimate composition with logistic-normal multinomial (LNM)
#'
#' Fits the `glm_logistic_normal_multinomial` Stan model. Unlike
#' [sccomp_estimate()] (beta-binomial only), this models residual
#' composition correlation via an ILR logistic-normal with three design
#' axes:
#' \itemize{
#'   \item \code{formula_variability} → A (variability / alpha-shift scale)
#'   \item \code{formula_composition} → B (composition mean); optional
#'     composition random effects \code{(1|group)} (max two groupings)
#'   \item \code{formula_correlation} → C (ILR log-VCoV structure)
#' }
#'
#' For count data, the default \strong{two-step} strategy (from the LNM
#' prototyping pipeline) first fits padded proportions, then uses the
#' proportion posterior \emph{means} as prior centres for the count
#' (Laplace-marginal) fit. Prior \emph{standard deviations} are never
#' taken from that posterior: they stay at the user's \code{prior}
#' overrides or the weakly informative defaults (SD = 3). Set
#' \code{two_step_warmstart = "init"} to pass those same first moments as
#' cmdstanr \code{init=} values for the count step instead of overwriting
#' prior means. RDS/qs2 persistence of fits is intentionally omitted.
#'
#' @param .data A data frame / tibble with sample, cell-group, abundance,
#'   and factor columns.
#' @param formula_composition Formula for the composition mean (B axis).
#'   May include up to two \code{(…|grouping)} random-effect terms.
#' @param formula_variability Formula for variability scaling (A axis).
#'   Random-effect terms are ignored.
#' @param formula_correlation Formula for residual correlation / VCoV
#'   (C axis). Random-effect terms are ignored.
#' @param sample Character name of the sample column.
#' @param cell_group Character name of the cell-group column.
#' @param abundance Character name of the abundance column (counts or
#'   proportions). Counts preferred.
#' @param cores Integer cores for Stan threads / chain parallelisation.
#' @param inference_method \code{"hmc"}, \code{"pathfinder"}, or
#'   \code{"variational"}. LNM count fits typically need \code{"hmc"}.
#' @param two_step Logical. If \code{TRUE} (default) and \code{abundance}
#'   is counts, run proportion warm-start then count fit. Only prior
#'   means are informed by the proportion posterior; prior SDs keep
#'   user / default weakly informative values.
#' @param two_step_warmstart Character. How the proportion-step posterior
#'   means warm-start the count step when \code{two_step} is \code{TRUE}.
#'   \code{"prior"} (default) copies those means into the count-step
#'   prior centres (current behaviour). \code{"init"} leaves prior means
#'   and SDs unchanged and passes the same first moments as cmdstanr
#'   \code{init=} values for the count fit. Ignored when \code{two_step}
#'   is \code{FALSE} or the abundance is proportions.
#' @param pad Numeric pad added to counts before normalising for the
#'   proportion warm-start (default \code{0.5}).
#' @param enable_loo Logical; request LOO quantities (GQ companion not
#'   run here — flag is passed into Stan data).
#' @param enable_gof Logical; enable in-model GOF simulation flags.
#' @param use_data Logical; if \code{FALSE}, fit prior-only.
#' @param precalculate_vcov Logical or \code{NULL}. If \code{NULL},
#'   choose based on unique C-design rows vs \code{N / cores}.
#' @param output_directory Directory for Stan draw files.
#' @param verbose Logical.
#' @param mcmc_seed Integer seed.
#' @param max_sampling_iterations Cap on posterior draws (HMC).
#' @param pass_fit Logical; attach Stan fit object(s) as attributes.
#' @param sig_figs Significant figures for Stan output.
#' @param cache_stan_model Stan model cache directory.
#' @param cleanup_draw_files Logical; delete draw CSVs after fitting.
#' @param prior Optional named list overriding default / warm-start
#'   priors (\code{prior_*_norm_mean/sd} fields) and optional Student-t
#'   toggles. With \code{two_step_warmstart = "prior"} (default), two-step
#'   warm-start only overwrites \code{prior_*_norm_mean}. With
#'   \code{two_step_warmstart = "init"}, prior means stay as supplied
#'   here or at the defaults. Any \code{prior_*_norm_sd} supplied here
#'   (or the weakly informative defaults) are kept for the count step
#'   in both modes.
#'   Student-t fields (defaults keep existing normal behaviour):
#'   \itemize{
#'     \item \code{use_student_t}: length-5 integer vector of 0/1 flags
#'       toggling raw-parameter priors from \code{std_normal()} to
#'       \code{student_t(nu, 0, 1)}. Slots:
#'       \code{[1]} A variability (\code{alpha_shift_raw});
#'       \code{[2]} B composition (\code{beta_raw});
#'       \code{[3]} C diag (\code{diag_tV_raw}; eigenvalue-related);
#'       \code{[4]} C offdiag (\code{offdiag_tV_raw});
#'       \code{[5]} RE factor-SD residual (\code{beta_random_sigma_raw(_2)}
#'       only). \code{beta_random_raw(_2)} stays Gaussian (non-centred
#'       MVN via Cholesky); \code{beta_random_sigma_mu/sigma} stay
#'       \code{std_normal}; LKJ corr factors are unchanged.
#'     \item \code{prior_student_nu}: length-5 positive vector of degrees
#'       of freedom for each slot (used only when the matching toggle is
#'       on; default \code{c(3,3,3,3,3)}).
#'   }
#'   Usually left \code{NULL}.
#' @param ... Passed to \code{cmdstanr} sample / VI helpers.
#'
#' @return A tibble of class \code{sccomp2_tbl} with attributes
#'   \code{fit}, \code{fit_init} (if two-step), \code{model_input},
#'   formulas, and column name quosures. Hypothesis-testing summaries
#'   for LNM are not yet wired through [sccomp_test()].
#'
#' @export
#'
#' @examples
#' print("cmdstanr is needed to run this example.")
#' \donttest{
#'   if (instantiate::stan_cmdstan_exists()) {
#'     data("counts_obj")
#'     # Requires >= 3 cell groups (LNM / ILR)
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
#'         inference_method = "hmc",
#'         two_step = TRUE
#'       )
#'     }
#'   }
#' }
sccomp2_estimate <- function(.data,
                             formula_composition = ~1,
                             formula_variability = ~1,
                             formula_correlation = ~1,
                             sample,
                             cell_group,
                             abundance,
                             cores = parallel::detectCores(),
                             inference_method = "hmc",
                             two_step = TRUE,
                             two_step_warmstart = c("prior", "init"),
                             pad = 0.5,
                             enable_loo = FALSE,
                             enable_gof = FALSE,
                             use_data = TRUE,
                             precalculate_vcov = NULL,
                             output_directory = "sccomp_draws_files",
                             verbose = TRUE,
                             mcmc_seed = sample_seed(),
                             max_sampling_iterations = 20000,
                             pass_fit = TRUE,
                             sig_figs = 9,
                             cache_stan_model = sccomp_stan_models_cache_dir,
                             cleanup_draw_files = TRUE,
                             prior = NULL,
                             ...) {
  check_and_install_cmdstanr()

  two_step_warmstart <- match.arg(two_step_warmstart)

  if (!is.data.frame(.data)) {
    stop("sccomp2 says: `.data` must be a data frame / tibble. ",
         "Convert Seurat / SCE metadata to a count table first.")
  }

  .sample <- as.symbol(sample)
  .cell_group <- as.symbol(cell_group)
  .count <- as.symbol(abundance)

  check_sample_consistency_of_factors(.data, formula_composition, sample, cell_group)
  check_if_columns_right_class(.data, !!.sample, !!.cell_group)

  abundance_vec <- .data |> dplyr::pull(!!.count)
  is_proportion <- !is.integer(abundance_vec) &&
    all(dplyr::between(abundance_vec, 0, 1))

  if (is.integer(abundance_vec)) {
    message("sccomp2 says: abundance is integer counts; LNM count likelihood will be used",
            if (two_step) " (after a proportion warm-start)." else ".")
  } else if (is_proportion) {
    message("sccomp2 says: abundance looks like proportions; fitting the proportion LNM path.")
    two_step <- FALSE
  } else {
    stop("sccomp2 says: `", abundance, "` must be integer counts or proportions in [0, 1].")
  }

  formula_cols <- unique(c(
    parse_formula(formula_composition),
    parse_formula(formula_variability),
    parse_formula(formula_correlation)
  ))
  check_columns_exist(
    .data,
    tidyselect::all_of(c(
      rlang::quo_name(.sample),
      rlang::quo_name(.cell_group),
      rlang::quo_name(.count),
      formula_cols
    ))
  )
  check_if_NAs_in_count(.data, !!.count)

  .data <- .data |> make_rectangular_data(!!.sample, !!.cell_group, !!.count, formula_composition)

  check_if_any_NA(.data, c(
    rlang::quo_name(.sample),
    rlang::quo_name(.cell_group),
    rlang::quo_name(.count),
    formula_cols
  ))

  random_effect_elements <- parse_formula_random_effect(formula_composition)
  if (nrow(random_effect_elements) > 2) {
    stop("sccomp2 says: at most two composition random-effect groupings are supported.")
  }
  if (inference_method == "variational" &&
      nrow(random_effect_elements) > 0 &&
      any(random_effect_elements$factor != "(Intercept)")) {
    stop("sccomp2 says: for non-intercept random effects use inference_method = \"hmc\".")
  }

  if (nrow(random_effect_elements) > 0) {
    .grouping_for_random_effect <- random_effect_elements |>
      dplyr::pull(grouping) |>
      unique()
  } else {
    .grouping_for_random_effect <- "random_effect"
    .data <- .data |> dplyr::mutate(!!rlang::sym(.grouping_for_random_effect) := "1")
  }

  # Union of covariates needed in the wide table
  formula_union <- sccomp2_formula_union(
    formula_composition, formula_variability, formula_correlation
  )

  data_spread <- .data |>
    data_to_spread(
      formula_union,
      !!.sample, !!.cell_group, !!.count,
      .grouping_for_random_effect
    ) |>
    check_if_sample_is_a_unique_identifier(!!.sample)

  data_for_model <- sccomp2_data_spread_to_model_input(
    data_spread = data_spread,
    formula_composition = formula_composition,
    formula_variability = formula_variability,
    formula_correlation = formula_correlation,
    .sample = !!.sample,
    random_effect_elements = random_effect_elements,
    approximate_posterior_inference = inference_method %in% c("variational", "pathfinder"),
    use_data = use_data,
    enable_loo = enable_loo,
    enable_gof = enable_gof,
    precalculate_vcov = precalculate_vcov,
    cores = cores,
    prior = prior
  )

  if (data_for_model$M < 3) {
    stop("sccomp2 says: LNM requires at least 3 cell groups (taxa); got M = ", data_for_model$M, ".")
  }

  message(sprintf(
    "sccomp2 says: design columns — A (variability): %s; B (composition): %s; C (correlation): %s",
    paste(colnames(data_for_model$XA), collapse = ", "),
    paste(colnames(data_for_model$XB), collapse = ", "),
    paste(colnames(data_for_model$XC), collapse = ", ")
  ))

  fit_init <- NULL
  count_init <- 0
  dir.create(output_directory, showWarnings = FALSE, recursive = TRUE)

  if (two_step && !data_for_model$is_proportion) {
    message("sccomp2 says: step 1/2 — proportion warm-start")
    data_prop <- sccomp2_as_proportion_input(data_for_model, pad = pad)
    fit_init <- sccomp2_fit_model(
      data_for_model = data_prop,
      cores = cores,
      inference_method = inference_method,
      verbose = verbose,
      output_directory = output_directory,
      seed = mcmc_seed,
      max_sampling_iterations = max_sampling_iterations,
      sig_figs = sig_figs,
      cache_stan_model = cache_stan_model,
      ...
    )
    if (identical(two_step_warmstart, "init")) {
      # Same first moments as the prior-mean path, mapped onto the raw
      # parameters Stan samples. Prior means/SDs stay at user / defaults.
      count_init <- sccomp2_make_init_from_fit(fit_init, data_for_model)
      message(
        "sccomp2 says: step 2/2 — count fit initialised from proportion ",
        "posterior means (prior means and SDs unchanged from user input / defaults)"
      )
    } else {
      # Means only: leave prior_*_norm_sd at user / weakly informative defaults
      warm_priors <- sccomp2_make_prior_from_fit(fit_init, data_prop)
      data_for_model[names(warm_priors)] <- warm_priors
      message(
        "sccomp2 says: step 2/2 — count fit with warm-start prior means ",
        "(prior SDs unchanged from user input / defaults)"
      )
    }
  } else {
    message("sccomp2 says: estimation")
  }

  fit <- sccomp2_fit_model(
    data_for_model = data_for_model,
    cores = cores,
    inference_method = inference_method,
    verbose = verbose,
    output_directory = output_directory,
    seed = mcmc_seed,
    max_sampling_iterations = max_sampling_iterations,
    sig_figs = sig_figs,
    cache_stan_model = cache_stan_model,
    init = count_init,
    ...
  )

  if (cleanup_draw_files && dir.exists(output_directory)) {
    files_deleted <- list.files(output_directory, pattern = "\\.csv$", full.names = TRUE)
    if (length(files_deleted) > 0) {
      file.remove(files_deleted)
      if (verbose) {
        message(sprintf(
          "sccomp2 says: auto-cleanup removed %d draw files from '%s'",
          length(files_deleted), output_directory
        ))
      }
    }
  }

  estimate_tibble <- tibble::tibble() |>
    add_attr(if (pass_fit) fit else NULL, "fit") |>
    add_attr(if (pass_fit) fit_init else NULL, "fit_init") |>
    add_attr(data_for_model, "model_input") |>
    add_attr(
      .data |> dplyr::select(
        !!.sample, !!.cell_group, !!.count,
        tidyselect::all_of(parse_formula(formula_composition)),
        tidyselect::all_of(parse_formula(formula_variability)),
        tidyselect::all_of(parse_formula(formula_correlation)),
        tidyselect::all_of(random_effect_elements |> dplyr::pull(grouping) |> unique())
      ),
      "count_data"
    ) |>
    add_attr(drop_environment(.sample), ".sample") |>
    add_attr(drop_environment(.cell_group), ".cell_group") |>
    add_attr(drop_environment(.count), ".count") |>
    add_attr(drop_environment(formula_composition), "formula_composition") |>
    add_attr(drop_environment(formula_variability), "formula_variability") |>
    add_attr(drop_environment(formula_correlation), "formula_correlation") |>
    add_attr(parse_formula(formula_composition), "factors") |>
    add_attr(inference_method, "inference_method") |>
    add_attr("logistic_normal_multinomial", "noise_model") |>
    add_attr(two_step, "two_step") |>
    add_attr(two_step_warmstart, "two_step_warmstart") |>
    add_class("sccomp2_tbl")

  estimate_tibble
}

# --- internal helpers -------------------------------------------------------

#' @keywords internal
#' @noRd
sccomp2_drop_re_from_formula <- function(formula) {
  formula |>
    as.character() |>
    stringr::str_remove_all("\\+ ?\\(.+\\|.+\\)") |>
    paste(collapse = "") |>
    stats::as.formula()
}

#' @keywords internal
#' @noRd
sccomp2_formula_union <- function(formula_composition,
                                  formula_variability,
                                  formula_correlation) {
  terms <- unique(c(
    parse_formula(formula_composition),
    parse_formula(formula_variability),
    parse_formula(formula_correlation)
  ))
  if (length(terms) == 0) {
    return(~1)
  }
  stats::as.formula(paste("~", paste(terms, collapse = " + ")))
}

#' Unique-row design + per-sample index (1-based).
#'
#' @keywords internal
#' @noRd
sccomp2_unique_design_map <- function(design) {
  design <- as.matrix(design)
  if (nrow(design) == 0) {
    return(list(unique = design, index = integer()))
  }
  row_keys <- apply(design, 1, function(r) paste(r, collapse = "\r"))
  # First occurrence order matches unique(design) on rows
  unique_keys <- unique(row_keys)
  unique_design <- design[match(unique_keys, row_keys), , drop = FALSE]
  index <- match(row_keys, unique_keys)
  list(unique = unique_design, index = as.integer(index))
}

#' Default LNM prior arrays (zero-mean, sd = 3), matching prototyping scripts.
#'
#' Also supplies Student-t toggles for raw-parameter priors (all off by
#' default so existing fits stay normal). Slot mapping for
#' \code{use_student_t} / \code{prior_student_nu}:
#' \enumerate{
#'   \item A variability — \code{alpha_shift_raw}
#'   \item B composition — \code{beta_raw}
#'   \item C diag — \code{diag_tV_raw}
#'   \item C offdiag — \code{offdiag_tV_raw}
#'   \item RE factor-SD residual — \code{beta_random_sigma_raw(_2)} only
#' }
#'
#' @keywords internal
#' @noRd
sccomp2_default_priors <- function(A, B, C, M) {
  cholesky_df <- ((M - 1L) * (M - 2L)) %/% 2L
  list(
    prior_scale_norm_mean = rep(0, A),
    prior_scale_norm_sd = rep(3, A),
    prior_mean_norm_mean = matrix(0, nrow = B, ncol = M - 1L),
    prior_mean_norm_sd = matrix(3, nrow = B, ncol = M - 1L),
    prior_diagV_norm_mean = matrix(0, nrow = C, ncol = M - 2L),
    prior_diagV_norm_sd = matrix(3, nrow = C, ncol = M - 2L),
    prior_ltriV_norm_mean = matrix(0, nrow = C, ncol = cholesky_df),
    prior_ltriV_norm_sd = matrix(3, nrow = C, ncol = cholesky_df),
    # 0 = std_normal(); 1 = student_t(nu, 0, 1) for the matching slot
    use_student_t = c(0L, 0L, 0L, 0L, 0L),
    # Unused when toggles are off; valid positive defaults for Stan bounds
    prior_student_nu = c(3, 3, 3, 3, 3)
  )
}

#' Coerce / validate LNM Student-t prior toggles in a prior list.
#'
#' Expects \code{use_student_t} (length 5, 0/1) and \code{prior_student_nu}
#' (length 5, positive). Slots: A, B, C diag, C offdiag, RE sigma_raw.
#'
#' @keywords internal
#' @noRd
sccomp2_normalise_student_t_priors <- function(priors) {
  use <- priors$use_student_t
  nu <- priors$prior_student_nu
  if (is.null(use) || is.null(nu)) {
    stop("sccomp2 says: priors must include `use_student_t` and `prior_student_nu`.")
  }
  if (!is.numeric(use) || length(use) != 5L || any(is.na(use)) ||
      any(!use %in% c(0, 1))) {
    stop(
      "sccomp2 says: `use_student_t` must be a length-5 vector of 0/1 ",
      "(slots: A, B, C diag, C offdiag, RE sigma_raw); got ",
      paste(deparse(use), collapse = " "), "."
    )
  }
  if (!is.numeric(nu) || length(nu) != 5L || any(!is.finite(nu)) || any(nu <= 0)) {
    stop(
      "sccomp2 says: `prior_student_nu` must be a length-5 vector of finite ",
      "numbers > 0 (df per A/B/C-diag/C-offdiag/RE-sigma slot); got ",
      paste(deparse(nu), collapse = " "), "."
    )
  }
  priors$use_student_t <- as.integer(use)
  priors$prior_student_nu <- as.numeric(nu)
  priors
}

#' Build warm-start prior means from a proportion-fit summary.
#'
#' Returns only \code{prior_*_norm_mean} fields (A scale, B composition,
#' C diag / lower-tri). Prior SDs are intentionally omitted so the count
#' step keeps user overrides or weakly informative defaults — never
#' inflated proportion-posterior SDs.
#'
#' @keywords internal
#' @noRd
sccomp2_make_prior_from_fit <- function(stan_fit, stan_input) {
  scale_summary <- stan_fit$summary("alpha_shift")
  mean_summary <- stan_fit$summary("beta")
  diag_V_summary <- stan_fit$summary("diag_tV_raw_scaled")
  ltri_V_summary <- stan_fit$summary("offdiag_tV")
  list(
    prior_scale_norm_mean = scale_summary$mean,
    prior_mean_norm_mean = matrix(mean_summary$mean, nrow = stan_input$B, byrow = FALSE),
    prior_diagV_norm_mean = matrix(diag_V_summary$mean, nrow = stan_input$C, byrow = FALSE),
    prior_ltriV_norm_mean = matrix(ltri_V_summary$mean, nrow = stan_input$C, byrow = FALSE)
  )
}

#' Invert the LNM non-centred prior map: raw = (location - prior_mean) / prior_sd.
#'
#' @keywords internal
#' @noRd
sccomp2_raw_from_location <- function(location, prior_mean, prior_sd, label) {
  location_num <- as.numeric(location)
  prior_mean_num <- as.numeric(prior_mean)
  prior_sd_num <- as.numeric(prior_sd)
  if (length(location_num) != length(prior_mean_num) ||
      length(location_num) != length(prior_sd_num)) {
    stop(
      "sccomp2 says: cannot initialise the count step from proportion ",
      "posterior means because ", label, " dimensions do not match the ",
      "count-step prior arrays."
    )
  }
  if (length(prior_sd_num) == 0L || any(!is.finite(prior_sd_num)) || any(prior_sd_num <= 0)) {
    stop(
      "sccomp2 says: cannot initialise the count step from proportion ",
      "posterior means when the count-step prior SD for ", label,
      " is not positive."
    )
  }
  raw <- (location_num - prior_mean_num) / prior_sd_num
  if (any(!is.finite(raw))) {
    stop(
      "sccomp2 says: proportion posterior means for ", label,
      " produced non-finite count-step init values."
    )
  }
  if (!is.null(dim(location))) {
    dim(raw) <- dim(location)
  }
  raw
}

#' Identity Cholesky factors for LKJ correlation inits (constrained scale).
#'
#' CmdStan \code{init = 0} starts unconstrained parameters at 0, which for
#' \code{cholesky_factor_corr} is the identity. Named-list inits are on the
#' constrained scale, so zeros are invalid.
#'
#' @keywords internal
#' @noRd
sccomp2_identity_chol_corr_array <- function(n_slices, K) {
  n_slices <- as.integer(n_slices)
  K <- as.integer(K)
  out <- array(0, dim = c(n_slices, K, K))
  if (n_slices > 0L && K > 0L) {
    ident <- diag(K)
    for (i in seq_len(n_slices)) {
      out[i, , ] <- ident
    }
  }
  out
}

#' Build cmdstanr init values from proportion-step posterior means.
#'
#' Uses the same first moments that \code{sccomp2_make_prior_from_fit()}
#' would copy into count-step prior centres (\code{alpha_shift},
#' \code{beta}, \code{diag_tV_raw_scaled}, \code{offdiag_tV}). Those are
#' transformed parameters, so the returned list inits the sampled raw
#' parameters by inverting the count-step non-centred map:
#' \code{raw = (moment - prior_mean) / prior_sd}. Remaining sampled
#' parameters are set to the constrained equivalent of the usual
#' \code{init = 0}.
#'
#' @keywords internal
#' @noRd
sccomp2_make_init_from_fit <- function(stan_fit, count_input) {
  moments <- sccomp2_make_prior_from_fit(stan_fit, count_input)

  alpha_loc <- moments$prior_scale_norm_mean
  beta_loc <- moments$prior_mean_norm_mean
  diag_loc <- moments$prior_diagV_norm_mean
  ltri_loc <- moments$prior_ltriV_norm_mean

  init <- list(
    alpha_shift_raw = as.numeric(sccomp2_raw_from_location(
      alpha_loc,
      count_input$prior_scale_norm_mean,
      count_input$prior_scale_norm_sd,
      "A variability (alpha_shift)"
    )),
    beta_raw = sccomp2_raw_from_location(
      beta_loc,
      count_input$prior_mean_norm_mean,
      count_input$prior_mean_norm_sd,
      "B composition (beta)"
    ),
    diag_tV_raw = sccomp2_raw_from_location(
      diag_loc,
      count_input$prior_diagV_norm_mean,
      count_input$prior_diagV_norm_sd,
      "C diagonal (diag_tV_raw_scaled)"
    ),
    offdiag_tV_raw = sccomp2_raw_from_location(
      ltri_loc,
      count_input$prior_ltriV_norm_mean,
      count_input$prior_ltriV_norm_sd,
      "C off-diagonal (offdiag_tV)"
    )
  )

  M <- as.integer(count_input$M)
  ncol_re <- as.integer(count_input$ncol_XBR)
  n_factors <- as.integer(count_input$how_many_factors_in_XBR)
  if (length(ncol_re) < 2L) ncol_re <- c(ncol_re, 0L)
  if (length(n_factors) < 2L) n_factors <- c(n_factors, 0L)

  # Zero-size RE declarations are left unset: CmdStan treats them as empty,
  # and R cannot reliably serialise 0-row containers in Stan's JSON shape.
  # Present RE blocks start at the constrained equivalent of init = 0.
  if (isTRUE(ncol_re[[1]] > 0L)) {
    init$beta_random_raw <- matrix(0, nrow = ncol_re[[1]], ncol = M - 1L)
    init$beta_random_sigma_mu <- c(0, 0)
    init$beta_random_sigma_sigma <- c(0, 0)
    init$beta_random_sigma_raw <- matrix(0, nrow = M - 1L, ncol = n_factors[[1]])
    init$sigma_correlation_factor_B <- sccomp2_identity_chol_corr_array(
      M - 1L, n_factors[[1]]
    )
  }
  if (isTRUE(ncol_re[[2]] > 0L)) {
    init$beta_random_raw_2 <- matrix(0, nrow = ncol_re[[2]], ncol = M - 1L)
    init$beta_random_sigma_raw_2 <- matrix(0, nrow = M - 1L, ncol = n_factors[[2]])
    init$sigma_correlation_factor_B_2 <- sccomp2_identity_chol_corr_array(
      M - 1L, n_factors[[2]]
    )
  }

  init
}

#' Wrap a named Stan init list for cmdstanr (list-of-lists or function).
#'
#' cmdstanr 1.0 rejects a single named list; a zero-argument function that
#' returns the list is applied to every chain.
#'
#' @keywords internal
#' @noRd
sccomp2_cmdstan_init <- function(init) {
  if (is.list(init) && !is.null(names(init)) && "alpha_shift_raw" %in% names(init)) {
    force(init)
    return(function() init)
  }
  init
}

#' Convert a count LNM data list to padded proportions (warm-start step).
#'
#' @keywords internal
#' @noRd
sccomp2_as_proportion_input <- function(data_for_model, pad = 0.5) {
  out <- data_for_model
  counts <- data_for_model$y
  prop <- counts + pad
  prop <- prop / rowSums(prop)
  out$is_proportion <- TRUE
  out$y <- counts[0, , drop = FALSE]
  out$y_proportion <- prop
  out
}

#' Canonical Helmert basis (ILR ↔ CLR), matching Stan `canonical_Helmert`.
#'
#' Same construction as `helmert_basis()` in the LNM prototyping examples
#' (`basis_and_permutation.R`) and `canonical_Helmert(M)` in
#' `inst/stan/LNM_under_ILR.stan`.
#'
#' @keywords internal
#' @noRd
sccomp2_helmert_basis <- function(M) {
  # M x (M-1): column i has i leading 1/sqrt(i*(i+1)), then -i/sqrt(...), then zeros
  sapply(seq_len(M - 1L), function(i) {
    denominator <- sqrt(i * (i + 1))
    c(rep(1 / denominator, i), -i / denominator, rep(0, M - 1L - i))
  })
}

#' Build empty / filled composition-RE blocks for LNM Stan.
#'
#' @keywords internal
#' @noRd
sccomp2_pack_composition_re <- function(data_spread,
                                        formula_composition,
                                        .sample,
                                        random_effect_elements) {
  .sample <- rlang::enquo(.sample)

  empty <- function() {
    list(
      ncol_XBR = c(0L, 0L),
      BRr = 0L,
      BRr2 = 0L,
      XBR = matrix(0, 0, 0),
      XBR2 = matrix(0, 0, 0),
      n_groups_B = c(0L, 0L),
      how_many_factors_in_XBR = c(0L, 0L),
      group_factor_indexes_XBR = matrix(integer(), 0, 0),
      group_factor_indexes_XBR2 = matrix(integer(), 0, 0),
      index_re1 = rep(1L, nrow(data_spread)),
      index_re2 = rep(1L, nrow(data_spread))
    )
  }

  if (nrow(random_effect_elements) == 0) {
    return(empty())
  }

  random_effect_grouping <- formula_composition |>
    formula_to_random_effect_formulae() |>
    dplyr::mutate(design = purrr::map2(
      formula, grouping,
      ~ get_random_effect_design3(data_spread, .x, .y, !!.sample)
    )) |>
    dplyr::mutate(design_matrix = purrr::map(
      design,
      ~ .x |>
        dplyr::select(!!.sample, group___label, value) |>
        tidyr::pivot_wider(names_from = group___label, values_from = value) |>
        dplyr::mutate(dplyr::across(tidyselect::everything(), ~ tidyr::replace_na(.x, 0)))
    ))

  pack_one <- function(design_matrix) {
    X_re <- design_matrix |>
      tibble::column_to_rownames(rlang::quo_name(.sample)) |>
      as.matrix()
    # Drop unseen (___NA) columns — predict path later
    keep <- !stringr::str_detect(colnames(X_re), "___NA$")
    X_re <- X_re[, keep, drop = FALSE]

    if (ncol(X_re) == 0) {
      return(list(
        ncol = 0L,
        unique = matrix(0, 0, 0),
        index = rep(1L, nrow(data_spread)),
        n_groups = 0L,
        how_many_factors = 0L,
        group_factor_indexes = matrix(integer(), 0, 0)
      ))
    }

    mapped <- sccomp2_unique_design_map(X_re)
    # Align unique-row order to sample order of data_spread
    sample_ids <- data_spread |> dplyr::pull(!!.sample) |> as.character()
    index <- mapped$index[match(sample_ids, rownames(X_re))]

    group_factor_indexes <- colnames(X_re) |>
      tibble::enframe(value = "parameter", name = "order") |>
      tidyr::separate(parameter, c("factor", "group"), "___", remove = FALSE) |>
      tidyr::complete(factor, group, fill = list(order = 0)) |>
      dplyr::select(-parameter) |>
      tidyr::pivot_wider(names_from = group, values_from = order) |>
      tibble::column_to_rownames("factor") |>
      as.matrix()

    list(
      ncol = ncol(X_re),
      unique = mapped$unique,
      index = as.integer(index),
      n_groups = ncol(group_factor_indexes),
      how_many_factors = nrow(group_factor_indexes),
      group_factor_indexes = group_factor_indexes
    )
  }

  re1 <- pack_one(random_effect_grouping$design_matrix[[1]])
  if (nrow(random_effect_grouping) > 1) {
    re2 <- pack_one(random_effect_grouping$design_matrix[[2]])
  } else {
    re2 <- list(
      ncol = 0L,
      unique = matrix(0, 0, 0),
      index = rep(1L, nrow(data_spread)),
      n_groups = 0L,
      how_many_factors = 0L,
      group_factor_indexes = matrix(integer(), 0, 0)
    )
  }

  list(
    ncol_XBR = c(as.integer(re1$ncol), as.integer(re2$ncol)),
    BRr = nrow(re1$unique),
    BRr2 = nrow(re2$unique),
    XBR = re1$unique,
    XBR2 = re2$unique,
    n_groups_B = c(as.integer(re1$n_groups), as.integer(re2$n_groups)),
    how_many_factors_in_XBR = c(
      as.integer(re1$how_many_factors),
      as.integer(re2$how_many_factors)
    ),
    group_factor_indexes_XBR = re1$group_factor_indexes,
    group_factor_indexes_XBR2 = re2$group_factor_indexes,
    index_re1 = re1$index,
    index_re2 = re2$index
  )
}

#' Pack wide count data into LNM Stan data list.
#'
#' @keywords internal
#' @noRd
#' @importFrom rlang enquo quo_name
#' @importFrom dplyr pull select mutate across everything
#' @importFrom tibble column_to_rownames
sccomp2_data_spread_to_model_input <- function(data_spread,
                                               formula_composition,
                                               formula_variability,
                                               formula_correlation,
                                               .sample,
                                               random_effect_elements,
                                               approximate_posterior_inference = FALSE,
                                               use_data = TRUE,
                                               enable_loo = FALSE,
                                               enable_gof = FALSE,
                                               precalculate_vcov = NULL,
                                               cores = 1,
                                               prior = NULL) {
  .sample <- rlang::enquo(.sample)

  .grouping_for_random_effect <- random_effect_elements |>
    dplyr::pull(grouping) |>
    unique()
  if (length(.grouping_for_random_effect) == 0) {
    .grouping_for_random_effect <- "random_effect"
  }

  formula_B <- sccomp2_drop_re_from_formula(formula_composition)
  formula_A <- sccomp2_drop_re_from_formula(formula_variability)
  formula_C <- sccomp2_drop_re_from_formula(formula_correlation)

  factor_names <- unique(c(
    parse_formula(formula_composition),
    parse_formula(formula_variability),
    parse_formula(formula_correlation)
  ))

  XB_full <- data_spread |> get_design_matrix(formula_B, !!.sample)
  XA_full <- data_spread |> get_design_matrix(formula_A, !!.sample)
  XC_full <- data_spread |> get_design_matrix(formula_C, !!.sample)

  map_A <- sccomp2_unique_design_map(XA_full)
  map_B <- sccomp2_unique_design_map(XB_full)
  map_C <- sccomp2_unique_design_map(XC_full)

  # Count / proportion matrix: drop factors, exposure, RE grouping cols; move sample to rownames
  y_mat <- data_spread |>
    dplyr::select(
      -tidyselect::any_of(factor_names),
      -tidyselect::any_of("exposure"),
      -tidyselect::any_of(.grouping_for_random_effect)
    ) |>
    tibble::column_to_rownames(rlang::quo_name(.sample)) |>
    as.matrix()

  # Align design maps to the same sample order as y_mat
  sample_ids <- rownames(y_mat)
  idx_A <- map_A$index[match(sample_ids, rownames(XA_full))]
  idx_B <- map_B$index[match(sample_ids, rownames(XB_full))]
  idx_C <- map_C$index[match(sample_ids, rownames(XC_full))]

  is_proportion <- all(dplyr::between(as.numeric(y_mat), 0, 1))
  if (is_proportion) {
    y <- y_mat[0, , drop = FALSE]
    y_proportion <- y_mat
  } else {
    y <- y_mat
    y_proportion <- y_mat[0, , drop = FALSE]
  }

  N <- nrow(y_mat)
  M <- ncol(y_mat)

  re <- sccomp2_pack_composition_re(
    data_spread = data_spread,
    formula_composition = formula_composition,
    .sample = !!.sample,
    random_effect_elements = random_effect_elements
  )
  # RE indices already matched to data_spread row order; re-align to y_mat
  spread_ids <- data_spread |> dplyr::pull(!!.sample) |> as.character()
  idx_re1 <- re$index_re1[match(sample_ids, spread_ids)]
  idx_re2 <- re$index_re2[match(sample_ids, spread_ids)]

  Xn_to_XQ <- cbind(
    as.integer(idx_A),
    as.integer(idx_B),
    as.integer(idx_C),
    as.integer(idx_re1),
    as.integer(idx_re2)
  )

  if (is.null(precalculate_vcov)) {
    precalculate_vcov <- nrow(map_C$unique) <= (N / max(cores, 1))
  }

  priors <- sccomp2_default_priors(
    A = ncol(map_A$unique),
    B = ncol(map_B$unique),
    C = ncol(map_C$unique),
    M = M
  )
  if (!is.null(prior)) {
    overlap <- intersect(names(prior), names(priors))
    priors[overlap] <- prior[overlap]
  }
  priors <- sccomp2_normalise_student_t_priors(priors)

  # Intercept column counts (same heuristic as BB for composition intercept)
  intercept_in_design <- ncol(XB_full) >= 1 &&
    length(unique(XB_full[, 1])) == 1 &&
    isTRUE(all.equal(as.numeric(unique(XB_full[, 1])), 1))

  composition_factors <- parse_formula(formula_B)
  A_intercept_columns <- 1L
  B_intercept_columns <- if (intercept_in_design || length(composition_factors) == 0) {
    1L
  } else {
    length(unique(data_spread[[composition_factors[1]]]))
  }
  C_intercept_columns <- 1L

  out <- list(
    is_proportion = is_proportion,
    N = N,
    M = M,
    y = y,
    y_proportion = y_proportion,
    A = ncol(map_A$unique),
    B = ncol(map_B$unique),
    C = ncol(map_C$unique),
    A_intercept_columns = as.integer(A_intercept_columns),
    B_intercept_columns = as.integer(B_intercept_columns),
    C_intercept_columns = as.integer(C_intercept_columns),
    Ar = nrow(map_A$unique),
    Br = nrow(map_B$unique),
    Cr = nrow(map_C$unique),
    XA = map_A$unique,
    XB = map_B$unique,
    XC = map_C$unique,
    Xn_to_XQ = Xn_to_XQ,
    is_vb = as.integer(approximate_posterior_inference),
    ncol_XBR = re$ncol_XBR,
    BRr = as.integer(re$BRr),
    BRr2 = as.integer(re$BRr2),
    XBR = re$XBR,
    XBR2 = re$XBR2,
    n_groups_B = re$n_groups_B,
    how_many_factors_in_XBR = re$how_many_factors_in_XBR,
    group_factor_indexes_XBR = re$group_factor_indexes_XBR,
    group_factor_indexes_XBR2 = re$group_factor_indexes_XBR2,
    precalculate_vcov = as.integer(precalculate_vcov),
    use_data = as.integer(use_data),
    grainsize = 1L,
    enable_loo = as.integer(enable_loo),
    enable_gof = as.integer(enable_gof),
    laplace_tol = sqrt(.Machine$double.eps),
    laplace_max_iter = as.integer(1e6),
    laplace_solver = 1L,
    taylor_K = 12L,
    taylor_s = 8L,
      use_external_basis = 0L,
      external_basis = sccomp2_helmert_basis(M),
    # Book-keeping for downstream summaries (not Stan data)
    cell_group_names = colnames(y_mat),
    sample_names = sample_ids
  )
  utils::modifyList(out, priors)
}

#' Fit LNM Stan model (inits + sample / VI).
#'
#' @keywords internal
#' @noRd
sccomp2_fit_model <- function(data_for_model,
                              cores = parallel::detectCores(),
                              inference_method = "hmc",
                              verbose = TRUE,
                              output_directory = "sccomp_draws_files",
                              seed = sample_seed(),
                              max_sampling_iterations = 20000,
                              sig_figs = 9,
                              cache_stan_model = sccomp_stan_models_cache_dir,
                              warmup_samples = 300,
                              output_samples = NULL,
                              chains = NULL,
                              init = 0,
                              ...) {
  draws_supporting_quantile <- 50
  if (is.null(output_samples)) {
    output_samples <- max(4000, draws_supporting_quantile / ((1 - 0.95) / 2))
    if (output_samples > max_sampling_iterations) {
      output_samples <- max_sampling_iterations
    }
  }

  if (is.null(chains)) {
    chains <- min(
      cores,
      find_optimal_number_of_chains(
        how_many_posterior_draws = output_samples,
        warmup = warmup_samples,
        parallelisation_start_penalty = 100
      )
    )
  }

  # Default init = 0 puts non-centred raw parameters at prior means
  # (targets_fit_LNM.R). Two-step init warm-start passes a named list instead.
  named_init <- is.list(init) && !is.null(names(init)) && "alpha_shift_raw" %in% names(init)
  init <- sccomp2_cmdstan_init(init)
  if (named_init) {
    # Zero-size RE declarations cannot be serialised reliably; they are empty
    # and CmdStan leaves them unset. Silence the partial-init message.
    old_warn_inits <- options(cmdstanr_warn_inits = FALSE)
    on.exit(options(old_warn_inits), add = TRUE)
  }

  dir.create(output_directory, showWarnings = FALSE, recursive = TRUE)
  mod <- load_model(
    "glm_logistic_normal_multinomial",
    threads = cores,
    cache_dir = cache_stan_model
  )

  if (data_for_model$is_proportion && min(data_for_model$y_proportion) == 0) {
    warning(
      "sccomp2 says: proportion values include 0. Converting 0s to the smallest positive proportion."
    )
    data_for_model$y_proportion[data_for_model$y_proportion == 0] <-
      min(data_for_model$y_proportion[data_for_model$y_proportion > 0])
  }

  # Drop book-keeping fields Stan does not know
  stan_data <- data_for_model
  stan_data$cell_group_names <- NULL
  stan_data$sample_names <- NULL

  if (inference_method == "hmc") {
    mod$sample(
      data = stan_data,
      chains = chains,
      parallel_chains = chains,
      threads_per_chain = ceiling(cores / chains),
      iter_warmup = warmup_samples,
      iter_sampling = as.integer(output_samples / chains),
      seed = seed,
      save_warmup = FALSE,
      init = init,
      output_dir = output_directory,
      show_messages = verbose,
      sig_figs = sig_figs,
      show_exceptions = verbose,
      ...
    )
  } else {
    vb_iterative(
      mod,
      model_name = "glm_logistic_normal_multinomial",
      output_samples = output_samples,
      iter = 10000,
      tol_rel_obj = 0.01,
      data = stan_data,
      refresh = ifelse(verbose, 1000, 0),
      seed = seed,
      output_dir = output_directory,
      init = init,
      inference_method = inference_method,
      cores = cores,
      psis_resample = FALSE,
      verbose = verbose,
      sig_figs = sig_figs,
      cache_stan_model = cache_stan_model,
      show_exceptions = FALSE,
      ...
    )
  }
}
