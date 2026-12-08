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
#' `XBRbeta2`) are not written to CmdStan draw CSVs (they are model/GQ
#' locals); [sccomp2_apply_design()] rebuilds them in R. Sampler diagnostics
#' and generated quantities are also excluded. Draw order is preserved;
#' `.chain`, `.iteration`, and `.draw` metadata are attached as the
#' `"draw_metadata"` attribute on the outer list rather than included inside
#' each per-draw parameter list.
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
#'   `beta_random_sigma_raw_2`).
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

#' Apply arbitrary design matrices to extracted LNM parameters in CLR space
#'
#' Applies user-supplied design matrices (`XB`, `XA`, `XC`, and optionally
#' `XBR`, `XBR2`) to the per-draw design-free LNM parameters returned by
#' [sccomp2_extract_parameters()], maps the composition mean and covariance
#' from ILR space into centered-log-ratio (CLR) space via an isometric basis
#' (canonical Helmert by default), and moves the covariance matrix out of
#' log-space via [expm::expm()].
#'
#' Design matrices need not match those used during model fitting (e.g., new
#' prediction grids, linear interpolation/extrapolation of continuous
#' predictors, or marginal predictions omitting random effects).
#'
#' For each posterior draw and each design row \eqn{n = 1, \dots, N}, the
#' exact Stan equations from `inst/stan/glm_logistic_normal_multinomial.stan`
#' and `inst/stan/LNM_under_ILR.stan` are evaluated:
#' \itemize{
#'   \item Composition mean (when any of `XB`, `XBR`, `XBR2` is supplied):
#'     \deqn{\mu_{\mathrm{ILR}} = X_B \beta + X_{BR} \beta_{\mathrm{random}} +
#'       X_{BR2} \beta_{\mathrm{random},2}}
#'     \deqn{\mu_{\mathrm{CLR}} = \mu_{\mathrm{ILR}} H^{\top}}
#'     where \eqn{H} is the \eqn{M \times (M - 1)} basis matrix (`basis`,
#'     defaulting to the canonical Helmert basis `canonical_Helmert(M)`).
#'   \item Variability scaling (when `XA` is supplied):
#'     \deqn{s_n = \exp\bigl((X_A \alpha_{\mathrm{shift}})_n\bigr)}
#'     which is the standard-deviation scale multiplier applied to the ILR
#'     Cholesky factor in Stan (`exp(Xalpha_shift[n]) * XLv`).
#'   \item Covariance matrix (when `XC` is supplied):
#'     \deqn{\log V_n = \sum_{c=1}^{C} (X_C)_{n,c}\, \mathrm{tV}_c}
#'     \deqn{\Sigma_{\mathrm{ILR},n} = s_n^2 \, \mathrm{expm}(\log V_n) =
#'       \exp\bigl(2 (X_A \alpha_{\mathrm{shift}})_n\bigr)\,
#'       \mathrm{expm}(\log V_n)}
#'     \deqn{\Sigma_{\mathrm{CLR},n} = H \, \Sigma_{\mathrm{ILR},n} \, H^{\top}}
#'     When `XC` is supplied without `XA`, \eqn{s_n = 1} (no variability
#'     scaling) is used, returning the normalized (determinant-1 in ILR)
#'     covariance structure in CLR space.
#'   \item Design-applied log-VCoV packing (when `XC` is supplied): each
#'     symmetric \eqn{\log V_n} is also packed into a numeric vector of length
#'     \eqn{D(D+1)/2} as main diagonal followed by lower off-diagonals in the
#'     exact subdiagonal order of Stan's `sym_matrix_from_vectors()`
#'     (`inst/stan/matrix_exponential_and_logarithm.stan`), i.e. the reverse of
#'     reconstruction used by [sccomp2_extract_parameters()]. This packing does
#'     not include variability scaling (`alpha_shift` / `XA`).
#' }
#'
#' Identical rows of `XC` (and identical `(XA, XC)` pairs) are deduplicated
#' internally so [expm::expm()] and the basis conjugation are evaluated only
#' once per unique covariance design row per draw.
#'
#' @param params A non-empty list of per-draw LNM parameter lists as returned
#'   by [sccomp2_extract_parameters()].
#' @param XB Optional numeric design matrix (`N x B`) for fixed-effect
#'   composition mean (`beta`).
#' @param XA Optional numeric design matrix (`N x A`) for variability scaling
#'   (`alpha_shift`).
#' @param XC Optional numeric design matrix (`N x C`) for log-VCoV covariance
#'   structure (`tV`).
#' @param XBR Optional numeric design matrix (`N x ncol_XBR[1]`) for the first
#'   composition random-effect grouping (`beta_random`). Omit (`NULL`) for
#'   marginal / population-level predictions.
#' @param XBR2 Optional numeric design matrix (`N x ncol_XBR[2]`) for the
#'   second composition random-effect grouping (`beta_random_2`).
#' @param basis Optional numeric matrix of dimension `M x (M - 1)` mapping
#'   ILR coordinates to CLR coordinates (same orientation as `external_basis`
#'   in Stan and [sccomp2_estimate()]). Defaults to `NULL`, which uses the
#'   canonical Helmert basis (`canonical_Helmert(M)`).
#' @param cell_groups Optional character vector of length `M` naming the cell
#'   groups in CLR space. Applied to `colnames(mu_clr)` and `dimnames` of each
#'   matrix in `Sigma_clr`. If `NULL` and `basis` has rownames, those rownames
#'   are used.
#'
#' @return A list of length `length(params)` preserving draw order and the
#'   `"draw_metadata"` attribute from `params`. Each draw element is a named
#'   list containing the subsets requested by the supplied design matrices:
#'   \itemize{
#'     \item `mu_clr`: numeric matrix `N x M` of CLR composition means (rows
#'       sum to 0 for any zero-column-sum basis such as canonical Helmert).
#'       Present when any of `XB`, `XBR`, `XBR2` is supplied.
#'     \item `variability_scale`: numeric vector of length `N` giving
#'       `exp(XA %*% alpha_shift)` (the SD-scale variability multiplier;
#'       `variability_scale^2` scales `Sigma_clr`). Present when `XA` is
#'       supplied.
#'     \item `Sigma_clr`: list of length `N` of symmetric positive
#'       semi-definite `M x M` CLR covariance matrices (row and column sums
#'       equal to 0 for any zero-column-sum basis). Present when `XC` is
#'       supplied.
#'     \item `log_vcov_lower`: list of length `N` of numeric vectors of length
#'       `D * (D + 1) / 2` packing each design-applied ILR log-VCoV
#'       `\log V_n` as main diagonal followed by lower off-diagonals in Stan's
#'       subdiagonal order (same order as `diag_tV` / `offdiag_tV` packing;
#'       reverse of [sccomp2_sym_matrix_from_vectors()]). Present when `XC` is
#'       supplied (same condition as `Sigma_clr`).
#'   }
#'
#' @export
#'
#' @examples
#' draws <- data.frame(
#'   `alpha_shift[1]` = c(0.1, -0.2),
#'   `alpha_shift[2]` = c(0.05, 0.15),
#'   `beta[1,1]` = c(0.5, 0.6),
#'   `beta[2,1]` = c(-0.2, -0.1),
#'   `beta[1,2]` = c(-0.3, -0.4),
#'   `beta[2,2]` = c(0.4, 0.2),
#'   `diag_tV[1,1]` = c(0.2, -0.1),
#'   `diag_tV[1,2]` = c(-0.2, 0.1),
#'   `offdiag_tV[1,1]` = c(0.15, 0.05),
#'   check.names = FALSE
#' )
#' params <- sccomp2_extract_parameters(draws)
#'
#' # Evaluate along a continuous predictor grid (interpolation / extrapolation)
#' x_grid <- c(0, 0.5, 1, 2)
#' X_grid <- cbind(1, x_grid)
#' XC_grid <- matrix(1, nrow = length(x_grid), ncol = 1)
#'
#' res <- sccomp2_apply_design(
#'   params,
#'   XB = X_grid,
#'   XA = X_grid,
#'   XC = XC_grid,
#'   cell_groups = c("T_cell", "B_cell", "NK")
#' )
#' res[[1]]$mu_clr
#' res[[1]]$Sigma_clr[[1]]
sccomp2_apply_design <- function(params,
                                 XB = NULL,
                                 XA = NULL,
                                 XC = NULL,
                                 XBR = NULL,
                                 XBR2 = NULL,
                                 basis = NULL,
                                 cell_groups = NULL) {
  if (!is.list(params) || is.data.frame(params) || length(params) == 0L) {
    stop(
      "sccomp2 says: `params` must be a non-empty list of per-draw parameter lists ",
      "as returned by `sccomp2_extract_parameters()`."
    )
  }

  designs <- list(XB = XB, XA = XA, XC = XC, XBR = XBR, XBR2 = XBR2)
  non_null_names <- names(designs)[!vapply(designs, is.null, logical(1L))]
  if (length(non_null_names) == 0L) {
    stop(
      "sccomp2 says: at least one design matrix (`XB`, `XA`, `XC`, `XBR`, or `XBR2`) ",
      "must be provided."
    )
  }

  # Validate each supplied design matrix and check common row count N.
  N <- NULL
  design_rownames <- NULL
  for (nm in non_null_names) {
    X <- designs[[nm]]
    if (!is.matrix(X) || !is.numeric(X)) {
      stop(sprintf("sccomp2 says: `%s` must be a numeric matrix.", nm))
    }
    if (nrow(X) < 1L || ncol(X) < 1L) {
      stop(sprintf(
        "sccomp2 says: `%s` must have at least 1 row and 1 column; got %d x %d.",
        nm, nrow(X), ncol(X)
      ))
    }
    if (any(!is.finite(X))) {
      stop(sprintf("sccomp2 says: `%s` must contain only finite numeric values.", nm))
    }
    if (is.null(N)) {
      N <- nrow(X)
    } else if (nrow(X) != N) {
      stop(sprintf(
        "sccomp2 says: all supplied design matrices must have the same number of rows (`%s` has %d rows, expected %d).",
        nm, nrow(X), N
      ))
    }
    if (is.null(design_rownames) && !is.null(rownames(X))) {
      design_rownames <- rownames(X)
    }
    # Normalize storage mode to double for matrix ops.
    if (storage.mode(X) != "double") {
      storage.mode(X) <- "double"
      designs[[nm]] <- X
    }
  }

  XB <- designs$XB
  XA <- designs$XA
  XC <- designs$XC
  XBR <- designs$XBR
  XBR2 <- designs$XBR2

  need_mu <- !is.null(XB) || !is.null(XBR) || !is.null(XBR2)
  need_scale <- !is.null(XA)
  need_sigma <- !is.null(XC)
  need_ilr <- need_mu || need_sigma

  # Validate every draw's structure & dimensions against supplied design matrices.
  n_draws <- length(params)
  D <- NULL

  for (d in seq_len(n_draws)) {
    p <- params[[d]]
    if (!is.list(p) || is.data.frame(p)) {
      stop(sprintf("sccomp2 says: `params[[%d]]` must be a named list of parameters.", d))
    }

    if (!is.null(XB)) {
      if (is.null(p$beta)) {
        stop(sprintf("sccomp2 says: `XB` was supplied but `beta` is missing in `params[[%d]]`.", d))
      }
      if (!is.matrix(p$beta) || !is.numeric(p$beta)) {
        stop(sprintf("sccomp2 says: `params[[%d]]$beta` must be a numeric matrix.", d))
      }
      if (ncol(XB) != nrow(p$beta)) {
        stop(sprintf(
          "sccomp2 says: `XB` has %d columns, expected %d to match `nrow(beta)` in `params[[%d]]`.",
          ncol(XB), nrow(p$beta), d
        ))
      }
      D <- .sccomp2_check_ilr_dim(D, ncol(p$beta), "beta", d)
    }

    if (!is.null(XBR)) {
      if (is.null(p$beta_random)) {
        stop(sprintf(
          "sccomp2 says: `XBR` was supplied but `beta_random` is missing in `params[[%d]]`.",
          d
        ))
      }
      if (!is.matrix(p$beta_random) || !is.numeric(p$beta_random)) {
        stop(sprintf("sccomp2 says: `params[[%d]]$beta_random` must be a numeric matrix.", d))
      }
      if (ncol(XBR) != nrow(p$beta_random)) {
        stop(sprintf(
          "sccomp2 says: `XBR` has %d columns, expected %d to match `nrow(beta_random)` in `params[[%d]]`.",
          ncol(XBR), nrow(p$beta_random), d
        ))
      }
      D <- .sccomp2_check_ilr_dim(D, ncol(p$beta_random), "beta_random", d)
    }

    if (!is.null(XBR2)) {
      if (is.null(p$beta_random_2)) {
        stop(sprintf(
          "sccomp2 says: `XBR2` was supplied but `beta_random_2` is missing in `params[[%d]]`.",
          d
        ))
      }
      if (!is.matrix(p$beta_random_2) || !is.numeric(p$beta_random_2)) {
        stop(sprintf("sccomp2 says: `params[[%d]]$beta_random_2` must be a numeric matrix.", d))
      }
      if (ncol(XBR2) != nrow(p$beta_random_2)) {
        stop(sprintf(
          "sccomp2 says: `XBR2` has %d columns, expected %d to match `nrow(beta_random_2)` in `params[[%d]]`.",
          ncol(XBR2), nrow(p$beta_random_2), d
        ))
      }
      D <- .sccomp2_check_ilr_dim(D, ncol(p$beta_random_2), "beta_random_2", d)
    }

    if (!is.null(XA)) {
      if (is.null(p$alpha_shift)) {
        stop(sprintf(
          "sccomp2 says: `XA` was supplied but `alpha_shift` is missing in `params[[%d]]`.",
          d
        ))
      }
      if (!is.numeric(p$alpha_shift) || is.matrix(p$alpha_shift)) {
        stop(sprintf("sccomp2 says: `params[[%d]]$alpha_shift` must be a numeric vector.", d))
      }
      if (ncol(XA) != length(p$alpha_shift)) {
        stop(sprintf(
          "sccomp2 says: `XA` has %d columns, expected %d to match `length(alpha_shift)` in `params[[%d]]`.",
          ncol(XA), length(p$alpha_shift), d
        ))
      }
    }

    if (!is.null(XC)) {
      if (is.null(p$tV)) {
        stop(sprintf("sccomp2 says: `XC` was supplied but `tV` is missing in `params[[%d]]`.", d))
      }
      if (!is.list(p$tV) || length(p$tV) == 0L) {
        stop(sprintf("sccomp2 says: `params[[%d]]$tV` must be a non-empty list of square matrices.", d))
      }
      if (ncol(XC) != length(p$tV)) {
        stop(sprintf(
          "sccomp2 says: `XC` has %d columns, expected %d to match `length(tV)` in `params[[%d]]`.",
          ncol(XC), length(p$tV), d
        ))
      }
      for (c_idx in seq_along(p$tV)) {
        tv_c <- p$tV[[c_idx]]
        if (!is.matrix(tv_c) || !is.numeric(tv_c) || nrow(tv_c) != ncol(tv_c) || nrow(tv_c) < 1L) {
          stop(sprintf(
            "sccomp2 says: `params[[%d]]$tV[[%d]]` must be a non-empty square numeric matrix.",
            d, c_idx
          ))
        }
        D <- .sccomp2_check_ilr_dim(D, nrow(tv_c), sprintf("tV[[%d]]", c_idx), d)
      }
    }
  }

  # Resolve ILR -> CLR basis H (M x D) and optional cell group names.
  H <- NULL
  Ht <- NULL
  sigma_dimnames <- NULL

  if (need_ilr) {
    M <- D + 1L
    if (is.null(basis)) {
      H <- .sccomp2_default_helmert_basis(M)
    } else {
      if (!is.matrix(basis) || !is.numeric(basis) || any(!is.finite(basis))) {
        stop("sccomp2 says: `basis` must be a finite numeric matrix of dimension M x (M - 1).")
      }
      if (nrow(basis) != M || ncol(basis) != D) {
        stop(sprintf(
          "sccomp2 says: `basis` must have dimension %d x %d (M x (M - 1)); got %d x %d.",
          M, D, nrow(basis), ncol(basis)
        ))
      }
      H <- matrix(as.numeric(basis), nrow = M, ncol = D)
      if (is.null(cell_groups) && !is.null(rownames(basis))) {
        cell_groups <- rownames(basis)
      }
    }
    Ht <- t(H)

    if (!is.null(cell_groups)) {
      if (!is.character(cell_groups) || length(cell_groups) != M || anyNA(cell_groups)) {
        stop(sprintf(
          "sccomp2 says: `cell_groups` must be a character vector of length %d without NAs.",
          M
        ))
      }
      sigma_dimnames <- list(cell_groups, cell_groups)
    }
  } else if (!is.null(cell_groups)) {
    if (!is.character(cell_groups) || anyNA(cell_groups)) {
      stop("sccomp2 says: `cell_groups` must be a character vector without NAs.")
    }
  }

  # Precompute unique row maps for XC and (XA, XC) once across all draws.
  xc_dedup <- NULL
  xac_dedup <- NULL
  if (need_sigma) {
    xc_dedup <- .sccomp2_unique_row_index(XC)
    if (need_scale) {
      xac_dedup <- .sccomp2_unique_row_index(cbind(XA, XC))
    }
  }

  out <- vector("list", n_draws)

  for (d in seq_len(n_draws)) {
    p <- params[[d]]
    entry <- list()

    # 1. Composition mean: ILR -> CLR
    if (need_mu) {
      mu_ilr <- matrix(0, nrow = N, ncol = D)
      if (!is.null(XB)) {
        mu_ilr <- mu_ilr + XB %*% p$beta
      }
      if (!is.null(XBR)) {
        mu_ilr <- mu_ilr + XBR %*% p$beta_random
      }
      if (!is.null(XBR2)) {
        mu_ilr <- mu_ilr + XBR2 %*% p$beta_random_2
      }
      mu_clr <- mu_ilr %*% Ht
      if (!is.null(design_rownames) || !is.null(cell_groups)) {
        dimnames(mu_clr) <- list(design_rownames, cell_groups)
      } else {
        dimnames(mu_clr) <- NULL
      }
      entry$mu_clr <- mu_clr
    }

    # 2. Variability scaling: exp(XA %*% alpha_shift)
    a_vec <- NULL
    if (need_scale) {
      a_vec <- as.numeric(XA %*% p$alpha_shift)
      v_scale <- exp(a_vec)
      if (!is.null(design_rownames)) {
        names(v_scale) <- design_rownames
      }
      entry$variability_scale <- v_scale
    }

    # 3. Covariance matrix: exp(2 * XA %*% alpha_shift) * H %*% expm(XC * tV) %*% H^T
    #    Plus Stan-packed design-applied log-VCoV lower triangle (diag + subdiagonals).
    if (need_sigma) {
      # Vectorized linear combination across C log-VCoV matrices for unique XC rows
      tV_mat <- do.call(rbind, lapply(p$tV, as.numeric))
      XtV_unique <- xc_dedup$unique_rows %*% tV_mat
      n_u_c <- nrow(XtV_unique)
      sym_idx <- .sccomp2_sym_matrix_indices(D)

      V_clr_unique <- vector("list", n_u_c)
      log_vcov_lower_unique <- vector("list", n_u_c)
      for (u in seq_len(n_u_c)) {
        log_V <- matrix(XtV_unique[u, ], nrow = D, ncol = D)
        log_V <- 0.5 * (log_V + t(log_V))
        log_vcov_lower_unique[[u]] <- .sccomp2_vectors_from_sym_matrix(log_V, sym_idx)
        V_ilr <- expm::expm(log_V)
        V_ilr <- 0.5 * (V_ilr + t(V_ilr))
        V_clr <- H %*% V_ilr %*% Ht
        V_clr <- 0.5 * (V_clr + t(V_clr))
        if (!is.null(sigma_dimnames)) {
          dimnames(V_clr) <- sigma_dimnames
        }
        V_clr_unique[[u]] <- V_clr
      }

      log_vcov_lower <- log_vcov_lower_unique[xc_dedup$row_map]

      if (need_scale) {
        n_u_ac <- length(xac_dedup$first_idx)
        Sigma_unique <- vector("list", n_u_ac)
        for (k in seq_len(n_u_ac)) {
          rep_row <- xac_dedup$first_idx[[k]]
          u_c <- xc_dedup$row_map[[rep_row]]
          Sigma_unique[[k]] <- exp(2 * a_vec[[rep_row]]) * V_clr_unique[[u_c]]
        }
        Sigma_clr <- Sigma_unique[xac_dedup$row_map]
      } else {
        Sigma_clr <- V_clr_unique[xc_dedup$row_map]
      }

      if (!is.null(design_rownames)) {
        names(Sigma_clr) <- design_rownames
        names(log_vcov_lower) <- design_rownames
      }
      entry$Sigma_clr <- Sigma_clr
      entry$log_vcov_lower <- log_vcov_lower
    }

    out[[d]] <- entry
  }

  attr(out, "draw_metadata") <- attr(params, "draw_metadata")
  out
}

#' Canonical Helmert basis (M x (M - 1)) matching Stan `canonical_Helmert(M)`
#'
#' Identical to `sccomp2_helmert_basis(M)` in `R/sccomp2_estimate.R` and
#' `canonical_Helmert(M)` in `inst/stan/LNM_under_ILR.stan`, kept self-contained
#' here so `R/sccomp2_extract_parameters.R` can be used standalone.
#'
#' @keywords internal
#' @noRd
.sccomp2_default_helmert_basis <- function(M) {
  M <- as.integer(M)
  if (length(M) != 1L || is.na(M) || M < 2L) {
    stop("sccomp2 says: `M` must be an integer >= 2 for the Helmert basis.")
  }
  H <- matrix(0, nrow = M, ncol = M - 1L)
  for (i in seq_len(M - 1L)) {
    denom <- sqrt(i * (i + 1))
    H[seq_len(i), i] <- 1 / denom
    H[i + 1L, i] <- -i / denom
  }
  H
}

#' Check consistent ILR dimension `D = M - 1` across parameters and draws
#'
#' @keywords internal
#' @noRd
.sccomp2_check_ilr_dim <- function(current_D, candidate_D, param_name, draw_idx) {
  candidate_D <- as.integer(candidate_D)
  if (length(candidate_D) != 1L || is.na(candidate_D) || candidate_D < 1L) {
    stop(sprintf(
      "sccomp2 says: invalid ILR dimension in `params[[%d]]$%s`.",
      draw_idx, param_name
    ))
  }
  if (is.null(current_D)) {
    return(candidate_D)
  }
  if (current_D != candidate_D) {
    stop(sprintf(
      "sccomp2 says: inconsistent ILR dimension `M - 1` in `params[[%d]]$%s` (got %d, expected %d).",
      draw_idx, param_name, candidate_D, current_D
    ))
  }
  current_D
}

#' Exact IEEE-754 row deduplication for numeric design matrices
#'
#' Uses exact hexadecimal floating-point formatting (`%a`) after normalizing
#' `-0.0` to `+0.0` so floating-point rows are deduplicated without rounding
#' precision loss.
#'
#' @keywords internal
#' @noRd
.sccomp2_unique_row_index <- function(mat) {
  n <- nrow(mat)
  if (n == 1L) {
    return(list(
      unique_rows = mat,
      first_idx = 1L,
      row_map = 1L
    ))
  }
  # Adding 0 normalizes IEEE-754 -0.0 to +0.0 without altering other finite values.
  mat_norm <- mat + 0
  cols_hex <- lapply(seq_len(ncol(mat_norm)), function(j) {
    sprintf("%a", mat_norm[, j])
  })
  keys <- if (length(cols_hex) == 1L) {
    cols_hex[[1L]]
  } else {
    do.call(paste, c(cols_hex, list(sep = "|")))
  }
  first_idx <- which(!duplicated(keys))
  row_map <- match(keys, keys[first_idx])
  list(
    unique_rows = mat[first_idx, , drop = FALSE],
    first_idx = first_idx,
    row_map = row_map
  )
}

# ---------------------------------------------------------------------------
# LNM parameter specification & log-VCoV reconstruction helpers
# ---------------------------------------------------------------------------

#' Design-free parameter specification for `glm_logistic_normal_multinomial.stan`
#'
#' Lists every design-free parameter (design-applied `Xalpha_shift`,
#' `Xbeta`, `XtV`, `XBRbeta`, `XBRbeta2` are model/GQ locals, not CSV draws)
#' and its Stan container type. Note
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
    beta_random_sigma_raw_2 = "array_vector"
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
    "beta_random_sigma_raw_2"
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

#' Pack a symmetric matrix into Stan `diag` + subdiagonal `off_diag` vectors
#'
#' Exact reverse of [sccomp2_sym_matrix_from_vectors()] / Stan's
#' `sym_matrix_from_vectors()`: returns `c(diag, off_diag)` where `off_diag`
#' follows successive subdiagonals
#' (`(2,1), (3,2), ..., (D,D-1), (3,1), ..., (D,1)`), not column-major
#' `lower.tri()`.
#'
#' @param mat Symmetric numeric `D x D` matrix.
#' @param sym_idx Optional precomputed index list from
#'   [`.sccomp2_sym_matrix_indices()`].
#' @return Numeric vector of length `D * (D + 1) / 2`.
#' @keywords internal
#' @noRd
.sccomp2_vectors_from_sym_matrix <- function(mat, sym_idx = NULL) {
  if (!is.matrix(mat) || !is.numeric(mat) || nrow(mat) != ncol(mat) || nrow(mat) < 1L) {
    stop("sccomp2 says: `mat` must be a non-empty square numeric matrix.")
  }
  D <- nrow(mat)
  if (is.null(sym_idx)) {
    sym_idx <- .sccomp2_sym_matrix_indices(D)
  } else if (!identical(as.integer(sym_idx$D), as.integer(D))) {
    stop(sprintf(
      "sccomp2 says: `sym_idx$D` (%d) does not match `nrow(mat)` (%d).",
      sym_idx$D, D
    ))
  }
  buf <- as.numeric(mat)
  c(buf[sym_idx$diag_pos], if (sym_idx$n_off > 0L) buf[sym_idx$lower_pos] else numeric(0))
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
