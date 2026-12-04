#' Extract design-free LNM parameters per posterior draw
#'
#' Extracts the design-free parameters of the logistic-normal multinomial (LNM)
#' Stan model (`inst/stan/glm_logistic_normal_multinomial.stan`) from posterior
#' draws into a list of length equal to the number of draws, so design matrices
#' (`XA`, `XB`, `XC`, `XBR`, `XBR2`) can be applied outside Stan in R.
#'
#' Each element of the returned list is a named list of parameters formatted
#' identically to their Stan declarations:
#' \itemize{
#'   \item `alpha_shift` (`vector[A]`): numeric vector of length `A`.
#'   \item `beta` (`matrix[B, M-1]`): numeric matrix of dimension `B x (M-1)`.
#'   \item `tV` (log-VCoV per C-covariate): list of length `C` of symmetric
#'     numeric `(M-1) x (M-1)` matrices, reconstructed from Stan's `diag_tV`
#'     (`matrix[C, M-1]`) and `offdiag_tV` (`matrix[C, (M-1)*(M-2)/2]`) using
#'     the exact subdiagonal ordering of `sym_matrix_from_vectors()` in
#'     `inst/stan/matrix_exponential_and_logarithm.stan`.
#'   \item Optional composition random-effect grouping 1 (included when present,
#'     i.e. `ncol_XBR[1] > 0`):
#'     \itemize{
#'       \item `beta_random` (`matrix[ncol_XBR[1], M-1]`): numeric matrix.
#'       \item `beta_random_sigma` (`array[M-1] vector[F1]`): list of length
#'         `M-1` of numeric vectors of length `F1`.
#'       \item `sigma_correlation_factor_B` (`array[M-1] cholesky_factor_corr[F1]`):
#'         list of length `M-1` of numeric `F1 x F1` matrices.
#'       \item `beta_random_sigma_mu` (`array[2] real`): numeric vector of
#'         length `2`.
#'       \item `beta_random_sigma_sigma` (`array[2] real`): numeric vector of
#'         length `2`.
#'     }
#'   \item Optional composition random-effect grouping 2 (included when present,
#'     i.e. `ncol_XBR[2] > 0`):
#'     \itemize{
#'       \item `beta_random_2` (`matrix[ncol_XBR[2], M-1]`): numeric matrix.
#'       \item `beta_random_sigma_2` (`array[M-1] vector[F2]`): list of length
#'         `M-1` of numeric vectors of length `F2`.
#'       \item `sigma_correlation_factor_B_2` (`array[M-1] cholesky_factor_corr[F2]`):
#'         list of length `M-1` of numeric `F2 x F2` matrices.
#'     }
#' }
#'
#' Design-applied quantities (`Xalpha_shift`, `Xbeta`, `XtV`, `XBRbeta`,
#' `XBRbeta2`), sampler diagnostics, and generated quantities are excluded.
#' Draw order is preserved; `.chain`, `.iteration`, and `.draw` metadata are
#' attached as the `"draw_metadata"` attribute on the outer list rather than
#' included inside each per-draw parameter list.
#'
#' @param x Posterior draws from an LNM fit: an `sccomp2_tbl` returned by
#'   [sccomp2_estimate()] (uses its `"fit"` attribute), a `CmdStanMCMC` /
#'   `CmdStanVB` / `CmdStanPathfinder` (or any object with a `$draws()` method),
#'   a `posterior` draws object (`draws_df`, `draws_matrix`, `draws_array`,
#'   `draws_list`, `draws_rvars`), or a plain `data.frame` / numeric `matrix`
#'   whose column names are Stan parameter names.
#' @param include_raw Logical. If `FALSE` (default), return only the
#'   model-scale design-free parameters needed to apply designs outside Stan.
#'   If `TRUE`, also include any present raw/intermediate design-free Stan
#'   parameters (`alpha_shift_raw`, `beta_raw`, `diag_tV_raw`,
#'   `diag_tV_raw_scaled`, `diag_tV`, `offdiag_tV_raw`, `offdiag_tV`,
#'   `beta_random_raw`, `beta_random_raw_2`, `beta_random_sigma_raw`,
#'   `beta_random_sigma_raw_2`, `zero_beta_random`).
#'
#' @return A list of length `n_draws` where each element is a named list of
#'   design-free LNM parameters for that draw. The outer list carries a
#'   `"draw_metadata"` attribute (a tibble with integer columns `.chain`,
#'   `.iteration`, `.draw`).
#'
#' @export
#'
#' @examples
#' draws <- data.frame(
#'   `alpha_shift[1]` = c(0.1, -0.2),
#'   `beta[1,1]` = c(0.5, 0.6),
#'   `beta[1,2]` = c(-0.3, -0.4),
#'   `diag_tV[1,1]` = c(0.2, -0.1),
#'   `diag_tV[1,2]` = c(-0.2, 0.1),
#'   `offdiag_tV[1,1]` = c(0.15, 0.05),
#'   check.names = FALSE
#' )
#' params <- sccomp2_extract_parameters(draws)
#' length(params)
#' params[[1]]$tV[[1]]
sccomp2_extract_parameters <- function(x, include_raw = FALSE) {
  if (!is.logical(include_raw) || length(include_raw) != 1L || is.na(include_raw)) {
    stop("sccomp2 says: `include_raw` must be TRUE or FALSE.")
  }

  norm <- .sccomp2_normalize_draws_input(x)
  draw_matrix <- norm$draw_matrix
  draw_metadata <- norm$draw_metadata
  var_names <- colnames(draw_matrix)

  if (is.null(var_names) || length(var_names) == 0L) {
    stop("sccomp2 says: draws must have column names corresponding to Stan parameters.")
  }

  # Pre-parse variable names once so per-draw extraction uses integer indexing only.
  parsed_vars <- .sccomp2_parse_stan_varnames(var_names)

  # Build extraction plan for scalar/vector/matrix/array design-free parameters.
  spec <- sccomp2_lnm_parameter_spec(include_raw = include_raw)
  param_plans <- list()
  for (param_name in names(spec)) {
    plan <- sccomp2_plan_stan_variable(
      var_names = var_names,
      name = param_name,
      type = spec[[param_name]],
      parsed = parsed_vars
    )
    if (!is.null(plan)) {
      param_plans[[param_name]] <- plan
    }
  }

  # Build log-VCoV reconstruction plan from diag_tV and offdiag_tV.
  diag_plan <- sccomp2_plan_stan_variable(
    var_names = var_names,
    name = "diag_tV",
    type = "matrix",
    parsed = parsed_vars
  )
  offdiag_plan <- sccomp2_plan_stan_variable(
    var_names = var_names,
    name = "offdiag_tV",
    type = "matrix",
    parsed = parsed_vars
  )
  tv_plan <- .sccomp2_plan_log_vcov(diag_plan, offdiag_plan)

  if (length(param_plans) == 0L && is.null(tv_plan)) {
    stop(
      "sccomp2 says: no LNM design-free parameters found in draws. ",
      "Expected parameters from `glm_logistic_normal_multinomial.stan` ",
      "(e.g. `alpha_shift`, `beta`, `diag_tV`, `offdiag_tV`)."
    )
  }

  # Canonical output key ordering: alpha_shift, beta, tV, RE1, RE2, then optional raw.
  out_order <- .sccomp2_output_parameter_order(
    present_plans = names(param_plans),
    has_tv = !is.null(tv_plan)
  )

  n_draws <- nrow(draw_matrix)
  out <- vector("list", n_draws)

  for (d in seq_len(n_draws)) {
    row_vals <- draw_matrix[d, ]
    entry <- vector("list", length(out_order))
    names(entry) <- out_order

    for (nm in out_order) {
      if (identical(nm, "tV")) {
        entry[[nm]] <- .sccomp2_extract_log_vcov_draw(row_vals, tv_plan)
      } else {
        entry[[nm]] <- sccomp2_extract_stan_variable(row_vals, param_plans[[nm]])
      }
    }
    out[[d]] <- entry
  }

  attr(out, "draw_metadata") <- draw_metadata
  out
}

# ---------------------------------------------------------------------------
# LNM parameter specification & log-VCoV reconstruction helpers
# ---------------------------------------------------------------------------

#' Design-free parameter specification for `glm_logistic_normal_multinomial.stan`
#'
#' Lists every design-free parameter (excluding design-applied `Xalpha_shift`,
#' `Xbeta`, `XtV`, `XBRbeta`, `XBRbeta2`) and its Stan container type. Note
#' that `tV` is reconstructed separately from `diag_tV` and `offdiag_tV` via
#' [sccomp2_sym_matrix_from_vectors()].
#'
#' @keywords internal
#' @noRd
sccomp2_lnm_parameter_spec <- function(include_raw = FALSE) {
  # Model-scale design-free parameters (tV handled separately from diag_tV/offdiag_tV)
  core <- c(
    alpha_shift = "vector",
    beta = "matrix",
    # Composition RE grouping 1 (present when ncol_XBR[1] > 0)
    beta_random = "matrix",
    beta_random_sigma = "array_vector",
    sigma_correlation_factor_B = "array_matrix",
    beta_random_sigma_mu = "vector",
    beta_random_sigma_sigma = "vector",
    # Composition RE grouping 2 (present when ncol_XBR[2] > 0)
    beta_random_2 = "matrix",
    beta_random_sigma_2 = "array_vector",
    sigma_correlation_factor_B_2 = "array_matrix"
  )

  if (!isTRUE(include_raw)) {
    return(core)
  }

  raw <- c(
    alpha_shift_raw = "vector",
    beta_raw = "matrix",
    diag_tV_raw = "matrix",
    diag_tV_raw_scaled = "matrix",
    diag_tV = "matrix",
    offdiag_tV_raw = "matrix",
    offdiag_tV = "matrix",
    beta_random_raw = "array_vector",
    beta_random_raw_2 = "array_vector",
    beta_random_sigma_raw = "array_vector",
    beta_random_sigma_raw_2 = "array_vector",
    zero_beta_random = "vector"
  )
  c(core, raw)
}

#' Canonical key order inside each per-draw parameter list
#'
#' @keywords internal
#' @noRd
.sccomp2_output_parameter_order <- function(present_plans, has_tv) {
  canonical <- c(
    "alpha_shift",
    "beta",
    "tV",
    "beta_random",
    "beta_random_sigma",
    "sigma_correlation_factor_B",
    "beta_random_sigma_mu",
    "beta_random_sigma_sigma",
    "beta_random_2",
    "beta_random_sigma_2",
    "sigma_correlation_factor_B_2",
    "alpha_shift_raw",
    "beta_raw",
    "diag_tV_raw",
    "diag_tV_raw_scaled",
    "diag_tV",
    "offdiag_tV_raw",
    "offdiag_tV",
    "beta_random_raw",
    "beta_random_raw_2",
    "beta_random_sigma_raw",
    "beta_random_sigma_raw_2",
    "zero_beta_random"
  )
  active <- c(present_plans, if (isTRUE(has_tv)) "tV")
  canonical[canonical %in% active]
}

#' Precompute column-major linear indices for Stan `sym_matrix_from_vectors`
#'
#' Mirrors `sym_matrix_from_vectors(vector diag_b, vector off_diag_b)` in
#' `inst/stan/matrix_exponential_and_logarithm.stan`: off-diagonal entries are
#' packed by successive subdiagonals (`m = 2:D`, offset `m - 1`, length
#' `D - m + 1`), not column-major `lower.tri()`.
#'
#' @keywords internal
#' @noRd
.sccomp2_sym_matrix_indices <- function(D) {
  D <- as.integer(D)
  if (length(D) != 1L || is.na(D) || D < 1L) {
    stop("sccomp2 says: matrix dimension `D` must be a positive integer.")
  }

  diag_pos <- (seq_len(D) - 1L) * (D + 1L) + 1L
  n_off <- (D * (D - 1L)) %/% 2L
  lower_pos <- integer(n_off)
  upper_pos <- integer(n_off)

  if (D >= 2L) {
    pos <- 0L
    for (m in 2L:D) {
      len <- D - m + 1L
      cols <- seq_len(len)
      rows <- (m - 1L) + cols
      idx <- seq.int(pos + 1L, pos + len)
      lower_pos[idx] <- rows + (cols - 1L) * D
      upper_pos[idx] <- cols + (rows - 1L) * D
      pos <- pos + len
    }
  }

  list(
    D = D,
    n_off = n_off,
    diag_pos = diag_pos,
    lower_pos = lower_pos,
    upper_pos = upper_pos
  )
}

#' Assemble a symmetric matrix from diagonal and subdiagonal vectors
#'
#' Exact R counterpart of `sym_matrix_from_vectors(diag_b, off_diag_b)` in
#' `inst/stan/matrix_exponential_and_logarithm.stan`.
#'
#' @param diag_v Numeric vector of length `D` (main diagonal).
#' @param offdiag_v Numeric vector of length `D * (D - 1) / 2` ordered by
#'   successive subdiagonals (`(2,1), (3,2), ..., (D,D-1), (3,1), ..., (D,1)`).
#' @return Symmetric `D x D` numeric matrix.
#' @keywords internal
#' @noRd
sccomp2_sym_matrix_from_vectors <- function(diag_v, offdiag_v = numeric(0)) {
  diag_v <- as.numeric(diag_v)
  offdiag_v <- as.numeric(offdiag_v)
  D <- length(diag_v)
  if (D < 1L) {
    stop("sccomp2 says: `diag_v` must have length >= 1.")
  }

  idx <- .sccomp2_sym_matrix_indices(D)
  if (length(offdiag_v) != idx$n_off) {
    stop(sprintf(
      "sccomp2 says: `offdiag_v` must have length %d for a %d x %d matrix; got %d.",
      idx$n_off, D, D, length(offdiag_v)
    ))
  }

  buf <- numeric(D * D)
  buf[idx$diag_pos] <- diag_v
  if (idx$n_off > 0L) {
    buf[idx$lower_pos] <- offdiag_v
    buf[idx$upper_pos] <- offdiag_v
  }
  dim(buf) <- c(D, D)
  buf
}

#' Reconstruct per-covariate symmetric log-VCoV matrices from `diag_tV` & `offdiag_tV`
#'
#' @param diag_tV Numeric matrix `C x (M-1)`.
#' @param offdiag_tV Numeric matrix `C x ((M-1)*(M-2)/2)`.
#' @return List of length `C` of symmetric `(M-1) x (M-1)` numeric matrices.
#' @keywords internal
#' @noRd
sccomp2_reconstruct_log_vcov <- function(diag_tV, offdiag_tV) {
  if (!is.matrix(diag_tV)) {
    stop("sccomp2 says: `diag_tV` must be a numeric matrix of dimension C x (M-1).")
  }
  if (!is.matrix(offdiag_tV)) {
    stop("sccomp2 says: `offdiag_tV` must be a numeric matrix of dimension C x ((M-1)*(M-2)/2).")
  }
  if (nrow(diag_tV) != nrow(offdiag_tV)) {
    stop(sprintf(
      "sccomp2 says: `diag_tV` (%d rows) and `offdiag_tV` (%d rows) must have the same number of C-covariates.",
      nrow(diag_tV), nrow(offdiag_tV)
    ))
  }

  n_cov <- nrow(diag_tV)
  D <- ncol(diag_tV)
  expected_off <- (D * (D - 1L)) %/% 2L
  if (ncol(offdiag_tV) != expected_off) {
    stop(sprintf(
      "sccomp2 says: `offdiag_tV` has %d columns, expected %d for `diag_tV` with %d columns.",
      ncol(offdiag_tV), expected_off, D
    ))
  }

  lapply(seq_len(n_cov), function(c_idx) {
    sccomp2_sym_matrix_from_vectors(
      diag_v = diag_tV[c_idx, ],
      offdiag_v = offdiag_tV[c_idx, ]
    )
  })
}

#' Precompute extraction plan for log-VCoV `tV` from `diag_tV` & `offdiag_tV` plans
#'
#' @keywords internal
#' @noRd
.sccomp2_plan_log_vcov <- function(diag_plan, offdiag_plan) {
  if (is.null(diag_plan) && is.null(offdiag_plan)) {
    return(NULL)
  }
  if (is.null(diag_plan)) {
    stop("sccomp2 says: both `diag_tV` and `offdiag_tV` are required to reconstruct log-VCoV `tV` (missing `diag_tV`).")
  }

  n_cov <- diag_plan$dims[[1L]]
  D <- diag_plan$dims[[2L]]
  sym_idx <- .sccomp2_sym_matrix_indices(D)

  if (is.null(offdiag_plan)) {
    if (sym_idx$n_off > 0L) {
      stop("sccomp2 says: both `diag_tV` and `offdiag_tV` are required to reconstruct log-VCoV `tV` (missing `offdiag_tV`).")
    }
    off_cols <- lapply(seq_len(n_cov), function(c_idx) integer(0))
  } else {
    if (offdiag_plan$dims[[1L]] != n_cov) {
      stop(sprintf(
        "sccomp2 says: `diag_tV` (%d C-covariates) and `offdiag_tV` (%d C-covariates) have mismatched row counts.",
        n_cov, offdiag_plan$dims[[1L]]
      ))
    }
    if (offdiag_plan$dims[[2L]] != sym_idx$n_off) {
      stop(sprintf(
        "sccomp2 says: `offdiag_tV` has %d columns, expected %d for `diag_tV` with %d columns.",
        offdiag_plan$dims[[2L]], sym_idx$n_off, D
      ))
    }
    # offdiag_plan$col_idx is in column-major order of a [n_cov x n_off] matrix:
    # entry (c, k) sits at position c + (k - 1) * n_cov.
    off_cols <- lapply(seq_len(n_cov), function(c_idx) {
      offdiag_plan$col_idx[c_idx + (seq_len(sym_idx$n_off) - 1L) * n_cov]
    })
  }

  diag_cols <- lapply(seq_len(n_cov), function(c_idx) {
    diag_plan$col_idx[c_idx + (seq_len(D) - 1L) * n_cov]
  })

  list(
    n_cov = n_cov,
    sym_idx = sym_idx,
    diag_cols = diag_cols,
    off_cols = off_cols
  )
}

#' Reconstruct list of `C` symmetric log-VCoV matrices for a single draw
#'
#' @keywords internal
#' @noRd
.sccomp2_extract_log_vcov_draw <- function(draw_row, tv_plan) {
  sym_idx <- tv_plan$sym_idx
  D <- sym_idx$D
  n_off <- sym_idx$n_off
  diag_pos <- sym_idx$diag_pos
  lower_pos <- sym_idx$lower_pos
  upper_pos <- sym_idx$upper_pos

  out <- vector("list", tv_plan$n_cov)
  for (c_idx in seq_len(tv_plan$n_cov)) {
    buf <- numeric(D * D)
    buf[diag_pos] <- as.numeric(draw_row[tv_plan$diag_cols[[c_idx]]])
    if (n_off > 0L) {
      off_vals <- as.numeric(draw_row[tv_plan$off_cols[[c_idx]]])
      buf[lower_pos] <- off_vals
      buf[upper_pos] <- off_vals
    }
    dim(buf) <- c(D, D)
    out[[c_idx]] <- buf
  }
  out
}

# ---------------------------------------------------------------------------
# Generic Stan variable parsing & extraction helpers
# ---------------------------------------------------------------------------

#' Parse Stan variable names into base name + index strings
#'
#' @keywords internal
#' @noRd
.sccomp2_parse_stan_varnames <- function(var_names) {
  has_bracket <- grepl("\\[", var_names, perl = TRUE)
  base <- ifelse(has_bracket, sub("\\[.*$", "", var_names, perl = TRUE), var_names)
  idx_str <- rep(NA_character_, length(var_names))
  if (any(has_bracket)) {
    valid <- grepl("^[^\\[\\]]+\\[[0-9]+(?:,[0-9]+)*\\]$", var_names[has_bracket], perl = TRUE)
    bracket_pos <- which(has_bracket)
    valid_pos <- bracket_pos[valid]
    idx_str[valid_pos] <- sub("^[^\\[]+\\[([0-9,]+)\\]$", "\\1", var_names[valid_pos], perl = TRUE)
  }
  list(
    base = base,
    has_bracket = has_bracket,
    idx_str = idx_str
  )
}

#' Build a precomputed column-index plan for one Stan variable
#'
#' Supports Stan container types:
#' \itemize{
#'   \item `"vector"`: 1D numeric vector (`vector[L]` or `array[L] real`).
#'   \item `"matrix"`: 2D numeric matrix (`matrix[R, C]`).
#'   \item `"array_vector"`: list of `K` numeric vectors (`array[K] vector[D]`).
#'   \item `"array_matrix"`: list of `K` numeric matrices (`array[K] matrix[R, C]`
#'     or `array[K] cholesky_factor_corr[F]`).
#'   \item `"int_array"`: integer vector (1D), integer matrix (2D), or integer
#'     array (higher-D) (`array[...] int`).
#' }
#'
#' @keywords internal
#' @noRd
sccomp2_plan_stan_variable <- function(var_names,
                                       name,
                                       type = c("vector", "matrix", "array_vector", "array_matrix", "int_array"),
                                       parsed = NULL) {
  type <- match.arg(type)
  if (is.null(parsed)) {
    parsed <- .sccomp2_parse_stan_varnames(var_names)
  }

  matched <- which(parsed$base == name)
  if (length(matched) == 0L) {
    return(NULL)
  }

  # Handle bare unindexed scalar/length-1 name (e.g. posterior::as_draws_rvars
  # drops `[1]` on length-1 vectors).
  if (length(matched) == 1L && !parsed$has_bracket[[matched]]) {
    if (type %in% c("vector", "int_array")) {
      return(list(
        name = name,
        type = type,
        dims = 1L,
        col_idx = matched
      ))
    }
    stop(sprintf(
      "sccomp2 says: parameter `%s` of type '%s' requires Stan bracket indices.",
      name, type
    ))
  }

  if (any(!parsed$has_bracket[matched]) || anyNA(parsed$idx_str[matched])) {
    stop(sprintf(
      "sccomp2 says: malformed Stan index syntax for parameter `%s`.",
      name
    ))
  }

  idx_splits <- strsplit(parsed$idx_str[matched], ",", fixed = TRUE)
  ranks <- lengths(idx_splits)
  if (length(unique(ranks)) != 1L) {
    stop(sprintf(
      "sccomp2 says: inconsistent index rank across columns for parameter `%s`.",
      name
    ))
  }
  rank <- ranks[[1L]]

  expected_rank <- switch(
    type,
    vector = 1L,
    matrix = 2L,
    array_vector = 2L,
    array_matrix = 3L,
    int_array = rank
  )
  if (rank != expected_rank) {
    stop(sprintf(
      "sccomp2 says: parameter `%s` expected rank %d for type '%s', got %d.",
      name, expected_rank, type, rank
    ))
  }

  idx_mat <- do.call(rbind, lapply(idx_splits, as.integer))
  if (anyNA(idx_mat) || any(idx_mat < 1L)) {
    stop(sprintf(
      "sccomp2 says: non-positive or NA Stan index for parameter `%s`.",
      name
    ))
  }

  dims <- apply(idx_mat, 2L, max)
  expected_count <- prod(dims)

  if (nrow(idx_mat) != expected_count) {
    stop(sprintf(
      "sccomp2 says: incomplete or duplicate columns for parameter `%s` (got %d columns, expected %d for dims [%s]).",
      name, nrow(idx_mat), expected_count, paste(dims, collapse = ", ")
    ))
  }

  if (type == "vector") {
    col_idx <- rep(NA_integer_, dims[[1L]])
    col_idx[idx_mat[, 1L]] <- matched
    if (anyNA(col_idx)) {
      stop(sprintf("sccomp2 says: duplicate/missing indices for vector `%s`.", name))
    }
    return(list(name = name, type = type, dims = dims, col_idx = col_idx))
  }

  if (type == "matrix") {
    R <- dims[[1L]]
    C <- dims[[2L]]
    # R column-major linear position: r + (c - 1) * R
    lin <- idx_mat[, 1L] + (idx_mat[, 2L] - 1L) * R
    col_idx <- rep(NA_integer_, R * C)
    col_idx[lin] <- matched
    if (anyNA(col_idx)) {
      stop(sprintf("sccomp2 says: duplicate/missing indices for matrix `%s`.", name))
    }
    return(list(name = name, type = type, dims = dims, col_idx = col_idx))
  }

  if (type == "array_vector") {
    K <- dims[[1L]]
    D <- dims[[2L]]
    col_idx <- vector("list", K)
    for (k in seq_len(K)) {
      sel <- idx_mat[, 1L] == k
      sub_idx <- rep(NA_integer_, D)
      sub_idx[idx_mat[sel, 2L]] <- matched[sel]
      if (anyNA(sub_idx)) {
        stop(sprintf("sccomp2 says: duplicate/missing indices for `%s[%d, ]`.", name, k))
      }
      col_idx[[k]] <- sub_idx
    }
    return(list(name = name, type = type, dims = dims, col_idx = col_idx))
  }

  if (type == "array_matrix") {
    K <- dims[[1L]]
    R <- dims[[2L]]
    C <- dims[[3L]]
    col_idx <- vector("list", K)
    for (k in seq_len(K)) {
      sel <- idx_mat[, 1L] == k
      lin <- idx_mat[sel, 2L] + (idx_mat[sel, 3L] - 1L) * R
      sub_idx <- rep(NA_integer_, R * C)
      sub_idx[lin] <- matched[sel]
      if (anyNA(sub_idx)) {
        stop(sprintf("sccomp2 says: duplicate/missing indices for `%s[%d, , ]`.", name, k))
      }
      col_idx[[k]] <- sub_idx
    }
    return(list(name = name, type = type, dims = dims, col_idx = col_idx))
  }

  # int_array: general 1D (integer vector), 2D (integer matrix), or kD integer array
  strides <- cumprod(c(1L, dims[-length(dims)]))
  lin <- as.integer(1L + (idx_mat - 1L) %*% strides)
  col_idx <- rep(NA_integer_, expected_count)
  col_idx[lin] <- matched
  if (anyNA(col_idx)) {
    stop(sprintf("sccomp2 says: duplicate/missing indices for integer array `%s`.", name))
  }
  list(name = name, type = type, dims = dims, col_idx = col_idx)
}

#' Extract one Stan variable from a single draw row using a precomputed plan
#'
#' @keywords internal
#' @noRd
sccomp2_extract_stan_variable <- function(draw_row, plan) {
  type <- plan$type
  dims <- plan$dims

  if (type == "vector") {
    return(unname(as.numeric(draw_row[plan$col_idx])))
  }

  if (type == "matrix") {
    return(matrix(
      as.numeric(draw_row[plan$col_idx]),
      nrow = dims[[1L]],
      ncol = dims[[2L]]
    ))
  }

  if (type == "array_vector") {
    return(lapply(plan$col_idx, function(idx) {
      unname(as.numeric(draw_row[idx]))
    }))
  }

  if (type == "array_matrix") {
    R <- dims[[2L]]
    C <- dims[[3L]]
    return(lapply(plan$col_idx, function(idx) {
      matrix(as.numeric(draw_row[idx]), nrow = R, ncol = C)
    }))
  }

  # int_array
  vals <- as.numeric(draw_row[plan$col_idx])
  if (any(!is.na(vals) & vals != trunc(vals))) {
    stop(sprintf(
      "sccomp2 says: non-integer value encountered for integer array `%s`.",
      plan$name
    ))
  }
  int_vals <- unname(as.integer(vals))
  if (length(dims) == 1L) {
    return(int_vals)
  }
  if (length(dims) == 2L) {
    return(matrix(int_vals, nrow = dims[[1L]], ncol = dims[[2L]]))
  }
  array(int_vals, dim = dims)
}

# ---------------------------------------------------------------------------
# Input normalization (sccomp2_tbl, CmdStan fits, posterior draws, df/matrix)
# ---------------------------------------------------------------------------

#' Normalize supported fit/draw objects into a numeric draw matrix + metadata
#'
#' Preserves exact draw order without polluting parameter columns with
#' `.chain`/`.iteration`/`.draw`.
#'
#' @keywords internal
#' @noRd
.sccomp2_normalize_draws_input <- function(x) {
  # 1. sccomp2_estimate() output
  if (inherits(x, "sccomp2_tbl")) {
    noise_model <- attr(x, "noise_model")
    if (!is.null(noise_model) && !identical(noise_model, "logistic_normal_multinomial")) {
      stop(sprintf(
        "sccomp2 says: `sccomp2_extract_parameters()` supports the LNM model only; got noise_model = '%s'.",
        as.character(noise_model)
      ))
    }
    fit <- attr(x, "fit")
    if (is.null(fit)) {
      stop(
        "sccomp2 says: `x` has no 'fit' attribute. ",
        "Refit with `pass_fit = TRUE` or pass a CmdStan fit / draws object directly."
      )
    }
    return(.sccomp2_normalize_draws_input(fit))
  }

  # Reject beta-binomial sccomp_tbl cleanly
  if (inherits(x, "sccomp_tbl")) {
    stop(
      "sccomp2 says: `sccomp2_extract_parameters()` currently supports LNM (`sccomp2_estimate()`) ",
      "fits only, not beta-binomial `sccomp_tbl` objects."
    )
  }

  # 2. CmdStan fit (R6 environment) or mock fit list with $draws()
  if ((is.list(x) || is.environment(x)) && !is.data.frame(x) && is.function(x$draws)) {
    fmls <- names(formals(x$draws))
    draws_obj <- if ("format" %in% fmls || "..." %in% fmls) {
      if (requireNamespace("posterior", quietly = TRUE)) {
        x$draws(format = "draws_df")
      } else {
        x$draws(format = "matrix")
      }
    } else {
      x$draws()
    }
    return(.sccomp2_normalize_draws_input(draws_obj))
  }

  # 3. posterior draws objects (draws_df, draws_matrix, draws_array, draws_list, draws_rvars)
  if (requireNamespace("posterior", quietly = TRUE) && posterior::is_draws(x)) {
    if (inherits(x, "draws_df")) {
      return(.sccomp2_from_draws_df(x))
    }
    if (inherits(x, "draws_matrix")) {
      return(.sccomp2_from_draws_matrix(x))
    }
    return(.sccomp2_from_draws_df(posterior::as_draws_df(x)))
  }

  # 4. Plain data.frame / tibble
  if (is.data.frame(x)) {
    return(.sccomp2_from_draws_df(x))
  }

  # 5. Plain numeric matrix
  if (is.matrix(x)) {
    if (!is.numeric(x)) {
      stop("sccomp2 says: draw matrix must be numeric.")
    }
    n_draws <- nrow(x)
    mat <- matrix(as.numeric(x), nrow = n_draws, ncol = ncol(x))
    colnames(mat) <- colnames(x)
    meta <- tibble::tibble(
      .chain = rep(1L, n_draws),
      .iteration = seq_len(n_draws),
      .draw = seq_len(n_draws)
    )
    return(list(draw_matrix = mat, draw_metadata = meta))
  }

  stop(
    "sccomp2 says: unsupported input of class ",
    paste(class(x), collapse = "/"),
    ". Expected an `sccomp2_tbl`, CmdStan fit, `posterior` draws object, data.frame, or numeric matrix."
  )
}

#' Extract numeric draw matrix and metadata from a draws_df or plain data.frame
#'
#' @keywords internal
#' @noRd
.sccomp2_from_draws_df <- function(df) {
  df_plain <- as.data.frame(df, stringsAsFactors = FALSE)
  n_draws <- nrow(df_plain)
  reserved <- c(".chain", ".iteration", ".draw")

  if (all(reserved %in% names(df_plain))) {
    meta <- tibble::tibble(
      .chain = as.integer(df_plain$.chain),
      .iteration = as.integer(df_plain$.iteration),
      .draw = as.integer(df_plain$.draw)
    )
  } else {
    meta <- tibble::tibble(
      .chain = rep(1L, n_draws),
      .iteration = seq_len(n_draws),
      .draw = seq_len(n_draws)
    )
  }

  var_cols <- setdiff(names(df_plain), reserved)
  if (length(var_cols) == 0L) {
    stop("sccomp2 says: draw table contains no parameter columns.")
  }

  sub_df <- df_plain[, var_cols, drop = FALSE]
  non_num <- vapply(sub_df, function(col) !is.numeric(col), logical(1L))
  if (any(non_num)) {
    stop(sprintf(
      "sccomp2 says: non-numeric parameter column(s) in draws: %s.",
      paste(var_cols[non_num], collapse = ", ")
    ))
  }

  mat <- as.matrix(sub_df)
  storage.mode(mat) <- "double"
  colnames(mat) <- var_cols
  rownames(mat) <- NULL

  list(draw_matrix = mat, draw_metadata = meta)
}

#' Extract numeric draw matrix and metadata from a posterior draws_matrix
#'
#' @keywords internal
#' @noRd
.sccomp2_from_draws_matrix <- function(dm) {
  n_draws <- nrow(dm)
  n_chains <- as.integer(posterior::nchains(dm))
  n_iter <- as.integer(posterior::niterations(dm))

  if (length(n_chains) == 1L && length(n_iter) == 1L &&
      !is.na(n_chains) && !is.na(n_iter) &&
      n_chains * n_iter == n_draws) {
    meta <- tibble::tibble(
      .chain = rep(seq_len(n_chains), each = n_iter),
      .iteration = rep(seq_len(n_iter), times = n_chains),
      .draw = seq_len(n_draws)
    )
  } else {
    return(.sccomp2_from_draws_df(posterior::as_draws_df(dm)))
  }

  mat <- matrix(as.numeric(dm), nrow = n_draws, ncol = ncol(dm))
  colnames(mat) <- colnames(dm)

  list(draw_matrix = mat, draw_metadata = meta)
}
