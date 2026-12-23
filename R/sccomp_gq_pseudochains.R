#' Pseudochain helpers for parallel generated quantities
#'
#' Standalone generated quantities in CmdStan parallelise over *chains*, not
#' over draws within a chain. These helpers split posterior draws into
#' pseudo-chains (one core / one thread each), run GQ, then map results back
#' to the original chain × iteration order so diagnostics that rely on chain
#' identity remain valid.
#'
#' Inspired by the technique in
#' <https://github.com/stan-dev/cmdstanr/issues/1073>, with explicit remainder
#' handling when the draw count is not divisible by the requested number of
#' pseudo-chains (chunk sizes differ by at most one; no draws are dropped).
#'
#' @name sccomp_gq_pseudochains
#' @keywords internal
NULL

# ---------------------------------------------------------------------------
# Split / map helpers
# ---------------------------------------------------------------------------

#' Chunk sizes for remainder-safe pseudo-chain splits
#'
#' Distributes \code{n_draws} across \code{n_pseudochains} so sizes differ by
#' at most one. Extra draws go to the first chunks. Zero-sized chunks are
#' dropped when \code{n_pseudochains > n_draws}.
#'
#' @param n_draws Total number of draws (all original chains combined).
#' @param n_pseudochains Desired number of pseudo-chains (typically
#'   available cores).
#' @return Integer vector of positive chunk sizes summing to \code{n_draws}.
#' @keywords internal
#' @noRd
sccomp_pseudochain_chunk_sizes <- function(n_draws, n_pseudochains) {
  n_draws <- as.integer(n_draws)
  n_pseudochains <- as.integer(n_pseudochains)
  if (length(n_draws) != 1L || is.na(n_draws) || n_draws < 1L) {
    stop("sccomp says: n_draws must be a positive integer.")
  }
  if (length(n_pseudochains) != 1L || is.na(n_pseudochains) || n_pseudochains < 1L) {
    stop("sccomp says: n_pseudochains must be a positive integer.")
  }

  n_pseudochains <- min(n_pseudochains, n_draws)
  base <- n_draws %/% n_pseudochains
  rem <- n_draws %% n_pseudochains
  sizes <- rep.int(base, n_pseudochains)
  if (rem > 0L) {
    sizes[seq_len(rem)] <- sizes[seq_len(rem)] + 1L
  }
  sizes
}

#' Build a draw → pseudo-chain index map
#'
#' Flattens draws in chain-major order (all iterations of chain 1, then chain
#' 2, …) and assigns contiguous blocks to pseudo-chains using
#' [sccomp_pseudochain_chunk_sizes()].
#'
#' @param draws A \code{posterior} draws object, a draws data frame with
#'   \code{.chain}/\code{.iteration}/\code{.draw}, a numeric matrix of draws
#'   (rows = draws), or a CmdStan fit with a \code{$draws()} method.
#' @param n_pseudochains Desired number of pseudo-chains.
#' @param n_chains When \code{draws} is a matrix without chain metadata,
#'   the number of original chains (rows must be chain-major). Default
#'   \code{1}.
#' @return A list with:
#'   \itemize{
#'     \item \code{mapping}: tibble of
#'       \code{.chain}, \code{.iteration}, \code{.draw},
#'       \code{pseudo_chain}, \code{pseudo_iteration}, \code{flat_index}
#'     \item \code{chunk_sizes}: integer vector of pseudo-chain lengths
#'     \item \code{n_pseudochains}, \code{n_original_chains},
#'       \code{n_draws}
#'   }
#' @keywords internal
#' @noRd
sccomp_plan_pseudochains <- function(draws,
                                     n_pseudochains,
                                     n_chains = 1L) {
  index <- .sccomp_draws_index(draws, n_chains = n_chains)
  n_draws <- nrow(index)
  chunk_sizes <- sccomp_pseudochain_chunk_sizes(n_draws, n_pseudochains)
  n_pseudo <- length(chunk_sizes)

  index$pseudo_chain <- rep.int(seq_len(n_pseudo), times = chunk_sizes)
  index$pseudo_iteration <- sequence(chunk_sizes)
  index$flat_index <- seq_len(n_draws)

  list(
    mapping = tibble::as_tibble(index),
    chunk_sizes = chunk_sizes,
    n_pseudochains = n_pseudo,
    n_original_chains = length(unique(index$.chain)),
    n_draws = n_draws
  )
}

#' Split draws into a pseudo-chain draws object and CSV paths
#'
#' @param draws See [sccomp_plan_pseudochains()].
#' @param plan Optional plan from [sccomp_plan_pseudochains()]; built if
#'   \code{NULL}.
#' @param n_pseudochains Used when \code{plan} is \code{NULL}.
#' @param n_chains Passed through when \code{draws} is a matrix.
#' @param output_dir Directory for fitted-params CSVs (temporary if
#'   \code{NULL}).
#' @param basename Basename prefix for CSV files.
#' @return A list with \code{plan}, \code{draws} (posterior draws_array,
#'   equal-padded when needed), \code{csv_files} (one path per
#'   pseudo-chain; lengths may differ), and \code{variables}.
#' @keywords internal
#' @noRd
sccomp_split_draws_to_pseudochains <- function(draws,
                                               plan = NULL,
                                               n_pseudochains = 1L,
                                               n_chains = 1L,
                                               output_dir = NULL,
                                               basename = "sccomp_pseudochain") {
  .sccomp_require_posterior()
  .sccomp_require_cmdstanr_draws_to_csv()

  if (is.null(plan)) {
    plan <- sccomp_plan_pseudochains(
      draws,
      n_pseudochains = n_pseudochains,
      n_chains = n_chains
    )
  }

  draw_matrix <- .sccomp_as_draw_matrix(draws)
  variables <- colnames(draw_matrix)
  if (is.null(variables)) {
    stop("sccomp says: draw matrix must have column names (Stan parameter names).")
  }

  if (is.null(output_dir)) {
    output_dir <- tempfile("sccomp_gq_pseudochains_")
  }
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  equal_sizes <- length(unique(plan$chunk_sizes)) == 1L
  csv_files <- character(plan$n_pseudochains)
  chunks <- vector("list", plan$n_pseudochains)
  for (k in seq_len(plan$n_pseudochains)) {
    rows <- plan$mapping$flat_index[plan$mapping$pseudo_chain == k]
    chunk <- draw_matrix[rows, , drop = FALSE]
    chunks[[k]] <- chunk
    # One CSV per pseudo-chain so unequal chunk sizes are allowed.
    chunk_draws <- posterior::as_draws_matrix(chunk)
    csv_files[[k]] <- cmdstanr::draws_to_csv(
      chunk_draws,
      dir = output_dir,
      basename = sprintf("%s-%d", basename, k)
    )[[1]]
  }

  # In-memory draws_array only when sizes match (no padding / no dropped draws).
  draws_array <- NULL
  if (equal_sizes) {
    n_iter <- plan$chunk_sizes[[1]]
    n_vars <- ncol(draw_matrix)
    arr <- array(NA_real_, dim = c(n_iter, plan$n_pseudochains, n_vars))
    dimnames(arr) <- list(
      iteration = NULL,
      chain = NULL,
      variable = variables
    )
    for (k in seq_len(plan$n_pseudochains)) {
      arr[, k, ] <- chunks[[k]]
    }
    draws_array <- posterior::as_draws_array(arr)
  }

  list(
    plan = plan,
    draws = draws_array,
    csv_files = csv_files,
    variables = variables,
    equal_sizes = equal_sizes
  )
}

#' Map GQ draws from pseudo-chains back to original chain order
#'
#' Restores \code{.chain}, \code{.iteration}, and \code{.draw} from the
#' split plan so chain-wise diagnostics align with the original fit.
#' Padded pseudo-iterations (only present when using the equal-length
#' in-memory array path) are dropped.
#'
#' @param gq_draws GQ output as a posterior draws object, draws data frame,
#'   or CmdStanGQ with \code{$draws()}.
#' @param plan Plan from [sccomp_plan_pseudochains()] /
#'   [sccomp_split_draws_to_pseudochains()].
#' @param format Return format: \code{"draws_df"} (default) or
#'   \code{"draws_array"}.
#' @return Draws reordered / relabelled to the original chain structure.
#' @keywords internal
#' @noRd
sccomp_map_gq_to_original_chains <- function(gq_draws,
                                             plan,
                                             format = c("draws_df", "draws_array")) {
  .sccomp_require_posterior()
  format <- match.arg(format)

  gq_df <- .sccomp_as_draws_df(gq_draws)
  mapping <- plan$mapping

  gq_df$pseudo_chain <- as.integer(gq_df$.chain)
  gq_df$pseudo_iteration <- as.integer(gq_df$.iteration)

  # Drop GQ chain meta; restore from the plan after join
  gq_vars <- setdiff(
    names(gq_df),
    c(".chain", ".iteration", ".draw", "pseudo_chain", "pseudo_iteration")
  )
  gq_slim <- gq_df[, c("pseudo_chain", "pseudo_iteration", gq_vars), drop = FALSE]

  # Keep only real (non-padded) pseudo-iterations
  key_map <- paste(mapping$pseudo_chain, mapping$pseudo_iteration)
  key_gq <- paste(gq_slim$pseudo_chain, gq_slim$pseudo_iteration)
  gq_slim <- gq_slim[key_gq %in% key_map, , drop = FALSE]

  map_slim <- mapping[, c(
    "pseudo_chain", "pseudo_iteration",
    ".chain", ".iteration", ".draw"
  ), drop = FALSE]

  merged <- merge(
    map_slim,
    gq_slim,
    by = c("pseudo_chain", "pseudo_iteration"),
    sort = FALSE
  )

  out <- merged[, c(".chain", ".iteration", ".draw", gq_vars), drop = FALSE]
  out <- out[order(out$.chain, out$.iteration, out$.draw), , drop = FALSE]
  rownames(out) <- NULL

  out_draws <- posterior::as_draws_df(out)
  if (format == "draws_array") {
    return(posterior::as_draws_array(out_draws))
  }
  out_draws
}

# ---------------------------------------------------------------------------
# Shared GQ runner
# ---------------------------------------------------------------------------

#' Run generated quantities on pseudo-chains then map back
#'
#' Splits \code{fitted_params} into \code{cores} pseudo-chains (by default),
#' runs \code{model$generate_quantities()} with
#' \code{parallel_chains = n_pseudochains} and \code{threads_per_chain = 1},
#' then returns GQ draws remapped to the original chain × iteration order.
#' Pseudo-chain bookkeeping is not exposed on the return value.
#'
#' Pass-through (no split) when \code{n_pseudochains <= n_chains} after
#' capping by \code{cores}; only split when \code{cores > n_chains}. On
#' pass-through, \code{parallel_chains} is
#' \code{min(n_chains, n_pseudochains)} so a 4-chain fit on 2 cores does not
#' oversubscribe. When chunk sizes are unequal, fitted-params CSV paths
#' (true lengths) are passed to CmdStan rather than a padded draws array.
#'
#' Not wired into existing BB \code{replicate_data} / predict / outlier
#' paths (those still use CmdStanGQ + \code{$draws}/\code{$summary}).
#'
#' @param model A compiled CmdStanModel (GQ / generate-data program).
#' @param fitted_params Draws or CmdStan fit (see
#'   [sccomp_plan_pseudochains()]).
#' @param data Stan data list.
#' @param cores Target number of pseudo-chains (default
#'   \code{parallel::detectCores()}).
#' @param n_pseudochains Override for the number of pseudo-chains; defaults
#'   to \code{cores}, then capped by \code{cores}.
#' @param n_chains Original chain count when \code{fitted_params} is a
#'   matrix.
#' @param seed,sig_figs Passed to \code{generate_quantities}.
#' @param output_dir Directory for Stan CSV outputs from
#'   \code{generate_quantities}. When \code{NULL} (default), cmdstanr uses
#'   a temporary directory. When set (e.g. from LNM
#'   \code{output_directory}), GQ CSVs are written there; if pseudo-chains
#'   split, fitted-params CSVs go under
#'   \code{file.path(output_dir, "fitted_params")}.
#' @param ... Additional arguments to \code{generate_quantities}.
#' @return A \code{draws_df} of GQ quantities in original chain order (no
#'   pseudo-chain attributes).
#' @keywords internal
#' @noRd
sccomp_generate_quantities_pseudochains <- function(model,
                                                    fitted_params,
                                                    data,
                                                    cores = parallel::detectCores(),
                                                    n_pseudochains = NULL,
                                                    n_chains = 1L,
                                                    seed = NULL,
                                                    output_dir = NULL,
                                                    sig_figs = NULL,
                                                    ...) {
  cores <- as.integer(cores)
  if (is.null(n_pseudochains)) {
    n_pseudochains <- cores
  }
  # Cap requested parallelism by available cores
  n_pseudochains <- min(as.integer(n_pseudochains), cores)

  # Resolve n_chains for matrix inputs; CmdStan fits / draws_* carry their own.
  if (is.matrix(fitted_params)) {
    n_chains_eff <- as.integer(n_chains)
  } else {
    n_chains_eff <- as.integer(.sccomp_infer_n_chains(fitted_params))
  }

  # Pass-through when we are not asking for more parallel units than chains.
  # Only split (extra pseudo-chains) when cores > n_chains.
  if (.sccomp_should_pass_through_pseudochains(n_pseudochains, n_chains_eff)) {
    gq <- sample_safe(
      model,
      generate_quantities_fx,
      fitted_params = fitted_params,
      data = data,
      seed = seed,
      output_dir = output_dir,
      sig_figs = sig_figs,
      # Cap when n_chains > cores (e.g. 4 chains, 2 cores → parallel_chains = 2)
      parallel_chains = min(n_chains_eff, n_pseudochains),
      threads_per_chain = 1L,
      ...
    )
    return(.sccomp_as_draws_df(gq))
  }

  plan <- sccomp_plan_pseudochains(
    fitted_params,
    n_pseudochains = n_pseudochains,
    n_chains = n_chains_eff
  )

  split <- sccomp_split_draws_to_pseudochains(
    fitted_params,
    plan = plan,
    n_chains = n_chains_eff,
    output_dir = if (is.null(output_dir)) NULL else file.path(output_dir, "fitted_params")
  )

  # Prefer equal-sized draws_array when possible; otherwise true-length CSVs.
  fitted_for_gq <- if (isTRUE(split$equal_sizes) && !is.null(split$draws)) {
    split$draws
  } else {
    split$csv_files
  }

  gq <- sample_safe(
    model,
    generate_quantities_fx,
    fitted_params = fitted_for_gq,
    data = data,
    seed = seed,
    output_dir = output_dir,
    sig_figs = sig_figs,
    parallel_chains = split$plan$n_pseudochains,
    threads_per_chain = 1L,
    ...
  )

  # Remapped draws_df only — no CmdStanGQ / plan / identity attrs.
  sccomp_map_gq_to_original_chains(gq, split$plan, format = "draws_df")
}

# ---------------------------------------------------------------------------
# BB GQ path (generate_data) and LNM counterpart
# ---------------------------------------------------------------------------

#' Beta-binomial generated quantities via pseudo-chains
#'
#' Loads \code{glm_multi_beta_binomial_generate_data} and runs standalone
#' generated quantities on draws from a beta-binomial \code{sccomp_estimate}
#' fit, parallelised across pseudo-chains.
#'
#' This is the low-level GQ runner underlying replicate / outlier workflows;
#' [replicate_data()] remains the higher-level prepare-and-call API.
#'
#' @param .data A \code{sccomp_tbl} from [sccomp_estimate()] (or a list with
#'   \code{fit} / CmdStan fit passed as \code{fitted_params}).
#' @param data Stan data list for the generate-data model. If \code{NULL}
#'   and \code{.data} carries \code{model_input}, that list is used as a
#'   starting point (callers that need \code{X_which} / exposure / etc.
#'   should pass a fully prepared list, e.g. from
#'   [prepare_replicate_data()]).
#' @param fitted_params Optional draws override; default
#'   \code{attr(.data, "fit")}.
#' @param cores,n_pseudochains,seed,output_dir,sig_figs,cache_stan_model,n_chains
#'   See [sccomp_generate_quantities_pseudochains()].
#' @param ... Passed to [sccomp_generate_quantities_pseudochains()].
#' @return See [sccomp_generate_quantities_pseudochains()].
#' @keywords internal
#' @noRd
sccomp_bb_generate_quantities <- function(.data = NULL,
                                          data = NULL,
                                          fitted_params = NULL,
                                          cores = parallel::detectCores(),
                                          n_pseudochains = NULL,
                                          seed = NULL,
                                          output_dir = NULL,
                                          sig_figs = NULL,
                                          cache_stan_model = sccomp_stan_models_cache_dir,
                                          n_chains = NULL,
                                          ...) {
  check_and_install_cmdstanr()

  if (is.null(fitted_params)) {
    if (is.null(.data)) {
      stop("sccomp says: provide .data or fitted_params for BB GQ.")
    }
    fitted_params <- attr(.data, "fit")
    if (is.null(fitted_params)) {
      stop("sccomp says: .data has no 'fit' attribute.")
    }
  }

  if (is.null(data)) {
    if (is.null(.data)) {
      stop("sccomp says: provide data= for BB generate-data GQ.")
    }
    data <- attr(.data, "model_input")
    if (is.null(data)) {
      stop("sccomp says: .data has no 'model_input'; pass data= explicitly.")
    }
  }

  if (is.null(n_chains)) {
    n_chains <- .sccomp_infer_n_chains(fitted_params)
  }

  mod <- load_model(
    "glm_multi_beta_binomial_generate_data",
    threads = 1L,
    cache_dir = cache_stan_model
  )

  sccomp_generate_quantities_pseudochains(
    model = mod,
    fitted_params = fitted_params,
    data = data,
    cores = cores,
    n_pseudochains = n_pseudochains,
    n_chains = n_chains,
    seed = seed,
    output_dir = output_dir,
    sig_figs = sig_figs,
    ...
  )
}

#' Logistic-normal multinomial generated quantities via pseudo-chains
#'
#' Central LNM GQ runner (counterpart to [sccomp_bb_generate_quantities()]).
#' Loads \code{glm_logistic_normal_multinomial_generated_quantities}
#' (companion program with empty \code{model{}} and LOO/GOF GQ) and runs
#' standalone generated quantities on draws from [sccomp2_estimate()].
#' Consumed by [sccomp2_replicate()] for posterior predictive replicates.
#'
#' The LNM GQ program shares the fit model's data block (unique-row
#' \code{XA}/\code{XB}/\code{XC}, \code{Xn_to_XQ}, composition RE, no
#' BB-style \code{X_which} / exposure override; counts use \code{ysum}).
#' Returns a remapped \code{draws_df} only (pseudo-chains only when
#' \code{cores > n_chains}).
#'
#' @param .data A \code{sccomp2_tbl} from [sccomp2_estimate()].
#' @param data Stan data list; default \code{attr(.data, "model_input")}.
#'   The list passed to Stan is subset to names the GQ model declares;
#'   bookkeeping fields stay on the stored \code{model_input}.
#' @param fitted_params Optional draws override; default
#'   \code{attr(.data, "fit")}.
#' @param enable_loo,enable_gof If not \code{NULL}, override the
#'   corresponding flags in \code{data} before GQ.
#' @param cores,n_pseudochains,seed,sig_figs,cache_stan_model,n_chains
#'   See [sccomp_generate_quantities_pseudochains()].
#' @param output_directory Preferred user-facing directory for Stan CSV
#'   outputs (same name as [sccomp2_estimate()] /
#'   [sccomp2_replicate()]). When set, creates the directory if needed
#'   and passes it to cmdstanr as \code{output_dir}. Default \code{NULL}
#'   keeps cmdstanr's temporary directory.
#' @param output_dir CmdStanR name for the same directory. Used when
#'   \code{output_directory} is \code{NULL}; if both are set they must
#'   agree.
#' @param ... Passed to [sccomp_generate_quantities_pseudochains()].
#' @return See [sccomp_generate_quantities_pseudochains()].
#' @seealso [sccomp2_replicate()]
#' @keywords internal
#' @noRd
sccomp2_generate_quantities <- function(.data = NULL,
                                        data = NULL,
                                        fitted_params = NULL,
                                        enable_loo = NULL,
                                        enable_gof = NULL,
                                        cores = parallel::detectCores(),
                                        n_pseudochains = NULL,
                                        seed = NULL,
                                        output_directory = NULL,
                                        output_dir = NULL,
                                        sig_figs = NULL,
                                        cache_stan_model = sccomp_stan_models_cache_dir,
                                        n_chains = NULL,
                                        ...) {
  check_and_install_cmdstanr()

  if (is.null(fitted_params)) {
    if (is.null(.data)) {
      stop("sccomp says: provide .data or fitted_params for LNM GQ.")
    }
    fitted_params <- attr(.data, "fit")
    if (is.null(fitted_params)) {
      stop("sccomp says: .data has no 'fit' attribute.")
    }
  }

  if (is.null(data)) {
    if (is.null(.data)) {
      stop("sccomp says: provide data= for LNM GQ.")
    }
    data <- attr(.data, "model_input")
    if (is.null(data)) {
      stop("sccomp says: .data has no 'model_input'; pass data= explicitly.")
    }
  }

  data <- as.list(data)

  if (!is.null(enable_loo)) {
    data$enable_loo <- as.integer(enable_loo)
  }
  if (!is.null(enable_gof)) {
    data$enable_gof <- as.integer(enable_gof)
  }

  if (is.null(n_chains)) {
    n_chains <- .sccomp_infer_n_chains(fitted_params)
  }

  output_dir <- .sccomp2_resolve_output_directory(
    output_directory = output_directory,
    output_dir = output_dir
  )

  mod <- load_model(
    "glm_logistic_normal_multinomial_generated_quantities",
    threads = 1L,
    cache_dir = cache_stan_model
  )

  # Subset after flag overrides. Keep cell_group_names / sample_names on
  # the stored model_input; drop them only on the list passed to Stan.
  data <- data[names(mod$variables()$data)]

  sccomp_generate_quantities_pseudochains(
    model = mod,
    fitted_params = fitted_params,
    data = data,
    cores = cores,
    n_pseudochains = n_pseudochains,
    n_chains = n_chains,
    seed = seed,
    output_dir = output_dir,
    sig_figs = sig_figs,
    ...
  )
}

#' Resolve LNM \code{output_directory} / \code{output_dir} for cmdstanr
#'
#' Prefers the user-facing \code{output_directory} (matches
#' [sccomp2_estimate()]) when set. Creates the directory when non-NULL.
#' Default \code{NULL} leaves cmdstanr on its temporary directory.
#'
#' @keywords internal
#' @noRd
.sccomp2_resolve_output_directory <- function(output_directory = NULL,
                                              output_dir = NULL) {
  if (!is.null(output_directory) && !is.null(output_dir) &&
      !identical(as.character(output_directory), as.character(output_dir))) {
    stop(
      "sccomp2 says: output_directory and output_dir both set but differ (",
      output_directory, " vs ", output_dir, "). Pass only one, or the same path."
    )
  }
  resolved <- if (!is.null(output_directory)) output_directory else output_dir
  if (is.null(resolved)) {
    return(NULL)
  }
  if (!is.character(resolved) || length(resolved) != 1L || is.na(resolved) ||
      !nzchar(resolved)) {
    stop(
      "sccomp2 says: output_directory must be a non-empty character string or NULL."
    )
  }
  dir.create(resolved, showWarnings = FALSE, recursive = TRUE)
  resolved
}

# ---------------------------------------------------------------------------
# Internal utilities
# ---------------------------------------------------------------------------

#' Pass-through when requested pseudo-chains do not exceed original chains
#'
#' Split only when \code{n_pseudochains > n_chains} (typically
#' \code{cores > n_chains}). Equal or fewer → pass fitted params through.
#'
#' @keywords internal
#' @noRd
.sccomp_should_pass_through_pseudochains <- function(n_pseudochains, n_chains) {
  isTRUE(as.integer(n_pseudochains) <= as.integer(n_chains))
}

#' @keywords internal
#' @noRd
.sccomp_is_identity_pseudochain_plan <- function(plan) {
  # Kept for older tests / call sites; prefer
  # `.sccomp_should_pass_through_pseudochains`.
  .sccomp_should_pass_through_pseudochains(
    plan$n_pseudochains,
    plan$n_original_chains
  )
}

#' @keywords internal
#' @noRd
.sccomp_require_posterior <- function() {
  if (!requireNamespace("posterior", quietly = TRUE)) {
    stop(
      "sccomp says: the 'posterior' package is required for GQ pseudo-chain helpers. ",
      "Install it with install.packages(\"posterior\")."
    )
  }
}

#' @keywords internal
#' @noRd
.sccomp_require_cmdstanr_draws_to_csv <- function() {
  if (!requireNamespace("cmdstanr", quietly = TRUE)) {
    stop("sccomp says: cmdstanr is required to write fitted-params CSVs.")
  }
  if (!is.function(cmdstanr::draws_to_csv)) {
    stop("sccomp says: cmdstanr::draws_to_csv is unavailable; upgrade cmdstanr.")
  }
}

#' @keywords internal
#' @noRd
.sccomp_infer_n_chains <- function(fitted_params) {
  if (is.list(fitted_params) && is.function(fitted_params$num_chains)) {
    return(as.integer(fitted_params$num_chains()))
  }
  if (inherits(fitted_params, "CmdStanPathfinder") ||
      inherits(fitted_params, "CmdStanVB")) {
    return(1L)
  }
  if (requireNamespace("posterior", quietly = TRUE)) {
    if (posterior::is_draws(fitted_params)) {
      return(as.integer(posterior::nchains(fitted_params)))
    }
  }
  1L
}

#' @keywords internal
#' @noRd
.sccomp_as_draw_matrix <- function(draws) {
  if (is.list(draws) && is.function(draws$draws)) {
    return(as.matrix(draws$draws(format = "matrix")))
  }
  if (is.matrix(draws)) {
    return(draws)
  }
  .sccomp_require_posterior()
  if (posterior::is_draws(draws)) {
    return(posterior::as_draws_matrix(draws))
  }
  stop("sccomp says: unsupported draws type for pseudo-chain split.")
}

#' @keywords internal
#' @noRd
.sccomp_as_draws_df <- function(draws) {
  if (is.list(draws) && is.function(draws$draws)) {
    draws <- draws$draws(format = "draws_df")
  }
  if (is.data.frame(draws) && all(c(".chain", ".iteration", ".draw") %in% names(draws))) {
    return(draws)
  }
  .sccomp_require_posterior()
  posterior::as_draws_df(draws)
}

#' @keywords internal
#' @noRd
.sccomp_draws_index <- function(draws, n_chains = 1L) {
  # Prefer rich chain metadata when available
  if (is.list(draws) && is.function(draws$draws)) {
    if (requireNamespace("posterior", quietly = TRUE)) {
      df <- tryCatch(
        draws$draws(format = "draws_df"),
        error = function(e) NULL
      )
      if (!is.null(df)) {
        return(
          data.frame(
            .chain = as.integer(df$.chain),
            .iteration = as.integer(df$.iteration),
            .draw = as.integer(df$.draw),
            stringsAsFactors = FALSE
          )
        )
      }
    }
    mat <- as.matrix(draws$draws(format = "matrix"))
    return(.sccomp_index_from_matrix(mat, n_chains = .sccomp_infer_n_chains(draws)))
  }

  if (requireNamespace("posterior", quietly = TRUE) && posterior::is_draws(draws)) {
    df <- posterior::as_draws_df(draws)
    return(
      data.frame(
        .chain = as.integer(df$.chain),
        .iteration = as.integer(df$.iteration),
        .draw = as.integer(df$.draw),
        stringsAsFactors = FALSE
      )
    )
  }

  if (is.matrix(draws) || is.data.frame(draws)) {
    mat <- as.matrix(draws)
    return(.sccomp_index_from_matrix(mat, n_chains = n_chains))
  }

  stop("sccomp says: cannot build a draw index from the supplied object.")
}

#' @keywords internal
#' @noRd
.sccomp_index_from_matrix <- function(mat, n_chains = 1L) {
  n_draws <- nrow(mat)
  n_chains <- as.integer(n_chains)
  if (is.na(n_chains) || n_chains < 1L) {
    n_chains <- 1L
  }
  if (n_draws %% n_chains != 0L) {
    stop(
      "sccomp says: nrow(draws) (", n_draws,
      ") is not divisible by n_chains (", n_chains,
      "); pass a posterior draws object with chain metadata instead."
    )
  }
  n_iter <- n_draws %/% n_chains
  data.frame(
    .chain = rep(seq_len(n_chains), each = n_iter),
    .iteration = rep(seq_len(n_iter), times = n_chains),
    .draw = seq_len(n_draws),
    stringsAsFactors = FALSE
  )
}
