# Reference helpers mirroring inst/stan/glm_logistic_normal_multinomial.stan,
# inst/stan/matrix_exponential_and_logarithm.stan, and inst/stan/common_functions.stan

stan_sym_matrix_from_vectors_ref <- function(diag_b, off_diag_b) {
  M <- length(diag_b)
  B <- diag(diag_b, nrow = M, ncol = M)
  j <- 0L
  if (M >= 2L) {
    for (m in 2L:M) {
      i <- j + 1L
      j <- i + M - m
      vals <- off_diag_b[i:j]
      len <- M - m + 1L
      sub_diag <- diag(vals, nrow = len, ncol = len)
      B[m:M, 1L:len] <- B[m:M, 1L:len] + sub_diag
      B[1L:len, m:M] <- B[1L:len, m:M] + sub_diag
    }
  }
  B
}

stan_get_random_effect_matrix_ref <- function(M_ilr,
                                              n_groups,
                                              n_factors,
                                              ncol_xbr,
                                              group_factor_indexes,
                                              beta_random_raw,
                                              beta_random_sigma,
                                              sigma_corr_chol) {
  # beta_random_raw: list[ncol_xbr] of vector[M_ilr]
  re_raw_mat <- do.call(rbind, beta_random_raw)
  re_out <- matrix(0, nrow = ncol_xbr, ncol = M_ilr)
  for (m in seq_len(M_ilr)) {
    # reshape_to_3d_matrix
    raw_3d <- matrix(0, nrow = n_factors, ncol = n_groups)
    for (g in seq_len(n_groups)) {
      for (f in seq_len(n_factors)) {
        idx <- group_factor_indexes[f, g]
        if (idx > 0L) {
          raw_3d[f, g] <- re_raw_mat[idx, m]
        }
      }
    }
    L_m <- diag(beta_random_sigma[[m]], nrow = n_factors, ncol = n_factors) %*%
      sigma_corr_chol[[m]]
    eff_m <- L_m %*% raw_3d
    # reshape_to_2d_matrix
    for (g in seq_len(n_groups)) {
      for (f in seq_len(n_factors)) {
        idx <- group_factor_indexes[f, g]
        if (idx > 0L) {
          re_out[idx, m] <- eff_m[f, g]
        }
      }
    }
  }
  re_out
}

# Build a synthetic multi-chain draws data.frame matching design-free LNM draws.
# Design-applied X* (Xalpha_shift, Xbeta, XtV, XBRbeta*) are Stan model/GQ
# locals (not CmdStan CSV); include_design_applied only injects them into the
# synthetic frame to assert extract_parameters still filters them out.
make_synthetic_lnm_draws <- function(n_iter = 3L,
                                     n_chains = 2L,
                                     A = 2L,
                                     B = 3L,
                                     C = 2L,
                                     M = 5L,
                                     ncol_XBR = c(0L, 0L),
                                     n_factors = c(0L, 0L),
                                     include_design_applied = TRUE,
                                     include_raw = TRUE,
                                     XA = NULL,
                                     XB = NULL,
                                     XC = NULL,
                                     XBR = NULL,
                                     XBR2 = NULL,
                                     group_factor_indexes_XBR = NULL,
                                     group_factor_indexes_XBR2 = NULL,
                                     seed = 42L) {
  set.seed(seed)
  D <- M - 1L
  cholesky_df <- (D * (D - 1L)) %/% 2L
  n_draws <- n_iter * n_chains
  H_minus_1 <- sccomp2_helmert_basis(D)

  if (is.null(XA)) XA <- matrix(rnorm(4L * A), nrow = 4L, ncol = A)
  if (is.null(XB)) XB <- matrix(rnorm(5L * B), nrow = 5L, ncol = B)
  if (is.null(XC)) XC <- matrix(rnorm(3L * C), nrow = 3L, ncol = C)

  # Helper to pack a per-draw list of Stan objects into named columns
  col_store <- list()
  add_vec <- function(name, vals_by_draw) {
    L <- length(vals_by_draw[[1L]])
    for (i in seq_len(L)) {
      col_store[[sprintf("%s[%d]", name, i)]] <<- vapply(vals_by_draw, `[[`, numeric(1L), i)
    }
  }
  add_mat <- function(name, mats_by_draw) {
    nr <- nrow(mats_by_draw[[1L]])
    nc <- ncol(mats_by_draw[[1L]])
    # CmdStan emits matrices in column-major order
    for (j in seq_len(nc)) {
      for (i in seq_len(nr)) {
        col_store[[sprintf("%s[%d,%d]", name, i, j)]] <<- vapply(
          mats_by_draw,
          function(m) m[i, j],
          numeric(1L)
        )
      }
    }
  }
  add_arr_vec <- function(name, arr_by_draw) {
    K <- length(arr_by_draw[[1L]])
    L <- length(arr_by_draw[[1L]][[1L]])
    for (k in seq_len(K)) {
      for (i in seq_len(L)) {
        col_store[[sprintf("%s[%d,%d]", name, k, i)]] <<- vapply(
          arr_by_draw,
          function(a) a[[k]][[i]],
          numeric(1L)
        )
      }
    }
  }
  add_arr_mat <- function(name, arr_by_draw) {
    K <- length(arr_by_draw[[1L]])
    nr <- nrow(arr_by_draw[[1L]][[1L]])
    nc <- ncol(arr_by_draw[[1L]][[1L]])
    for (j in seq_len(nc)) {
      for (i in seq_len(nr)) {
        for (k in seq_len(K)) {
          col_store[[sprintf("%s[%d,%d,%d]", name, k, i, j)]] <<- vapply(
            arr_by_draw,
            function(a) a[[k]][i, j],
            numeric(1L)
          )
        }
      }
    }
  }

  truth <- vector("list", n_draws)
  design_applied <- vector("list", n_draws)

  for (d in seq_len(n_draws)) {
    alpha_shift_raw <- rnorm(A)
    alpha_shift <- alpha_shift_raw * 0.5 + 0.1
    beta_raw <- matrix(rnorm(B * D), nrow = B, ncol = D)
    beta <- beta_raw * 0.8 - 0.2
    diag_tV_raw <- matrix(rnorm(C * (M - 2L)), nrow = C, ncol = M - 2L)
    diag_tV_raw_scaled <- diag_tV_raw * 0.4 + 0.05
    diag_tV <- diag_tV_raw_scaled %*% t(H_minus_1)
    offdiag_tV_raw <- matrix(rnorm(C * cholesky_df), nrow = C, ncol = cholesky_df)
    offdiag_tV <- offdiag_tV_raw * 0.3

    tV_list <- lapply(seq_len(C), function(c_idx) {
      stan_sym_matrix_from_vectors_ref(diag_tV[c_idx, ], offdiag_tV[c_idx, ])
    })
    tV_flat <- do.call(rbind, lapply(tV_list, as.vector))

    tr <- list(
      alpha_shift = alpha_shift,
      beta = beta,
      tV = tV_list,
      alpha_shift_raw = alpha_shift_raw,
      beta_raw = beta_raw,
      diag_tV_raw = diag_tV_raw,
      diag_tV_raw_scaled = diag_tV_raw_scaled,
      diag_tV = diag_tV,
      offdiag_tV_raw = offdiag_tV_raw,
      offdiag_tV = offdiag_tV
    )
    da <- list(
      Xalpha_shift = as.vector(XA %*% alpha_shift),
      Xbeta = XB %*% beta,
      tV_flat = tV_flat,
      XtV = XC %*% tV_flat
    )

    if (ncol_XBR[1L] > 0L) {
      F1 <- n_factors[1L]
      n_g1 <- ncol_XBR[1L] %/% F1
      if (is.null(group_factor_indexes_XBR)) {
        group_factor_indexes_XBR <- matrix(seq_len(ncol_XBR[1L]), nrow = F1, ncol = n_g1)
      }
      if (is.null(XBR)) {
        XBR <- matrix(rnorm(4L * ncol_XBR[1L]), nrow = 4L, ncol = ncol_XBR[1L])
      }
      tr$beta_random_sigma_mu <- rnorm(2L)
      tr$beta_random_sigma_sigma <- abs(rnorm(2L)) + 0.2
      tr$beta_random_raw <- lapply(seq_len(ncol_XBR[1L]), function(i) rnorm(D))
      tr$beta_random_sigma_raw <- lapply(seq_len(D), function(k) rnorm(F1))
      tr$beta_random_sigma <- lapply(seq_len(D), function(k) {
        exp((tr$beta_random_sigma_mu[1L] +
               tr$beta_random_sigma_sigma[1L] * tr$beta_random_sigma_raw[[k]]) / 3.0)
      })
      tr$sigma_correlation_factor_B <- lapply(seq_len(D), function(k) {
        if (F1 == 1L) {
          matrix(1, 1L, 1L)
        } else {
          A_tmp <- matrix(rnorm(F1 * F1), F1, F1)
          R_mat <- cov2cor(crossprod(A_tmp) + diag(F1))
          t(chol(R_mat))
        }
      })
      tr$beta_random <- stan_get_random_effect_matrix_ref(
        M_ilr = D,
        n_groups = ncol(group_factor_indexes_XBR),
        n_factors = F1,
        ncol_xbr = ncol_XBR[1L],
        group_factor_indexes = group_factor_indexes_XBR,
        beta_random_raw = tr$beta_random_raw,
        beta_random_sigma = tr$beta_random_sigma,
        sigma_corr_chol = tr$sigma_correlation_factor_B
      )
      da$XBRbeta <- XBR %*% tr$beta_random
    }

    if (ncol_XBR[2L] > 0L) {
      F2 <- n_factors[2L]
      n_g2 <- ncol_XBR[2L] %/% F2
      if (is.null(group_factor_indexes_XBR2)) {
        group_factor_indexes_XBR2 <- matrix(seq_len(ncol_XBR[2L]), nrow = F2, ncol = n_g2)
      }
      if (is.null(XBR2)) {
        XBR2 <- matrix(rnorm(4L * ncol_XBR[2L]), nrow = 4L, ncol = ncol_XBR[2L])
      }
      tr$beta_random_raw_2 <- lapply(seq_len(ncol_XBR[2L]), function(i) rnorm(D))
      tr$beta_random_sigma_raw_2 <- lapply(seq_len(D), function(k) rnorm(F2))
      tr$beta_random_sigma_2 <- lapply(seq_len(D), function(k) {
        exp((tr$beta_random_sigma_mu[2L] +
               tr$beta_random_sigma_sigma[2L] * tr$beta_random_sigma_raw_2[[k]]) / 3.0)
      })
      tr$sigma_correlation_factor_B_2 <- lapply(seq_len(D), function(k) {
        if (F2 == 1L) {
          matrix(1, 1L, 1L)
        } else {
          A_tmp <- matrix(rnorm(F2 * F2), F2, F2)
          R_mat <- cov2cor(crossprod(A_tmp) + diag(F2))
          t(chol(R_mat))
        }
      })
      tr$beta_random_2 <- stan_get_random_effect_matrix_ref(
        M_ilr = D,
        n_groups = ncol(group_factor_indexes_XBR2),
        n_factors = F2,
        ncol_xbr = ncol_XBR[2L],
        group_factor_indexes = group_factor_indexes_XBR2,
        beta_random_raw = tr$beta_random_raw_2,
        beta_random_sigma = tr$beta_random_sigma_2,
        sigma_corr_chol = tr$sigma_correlation_factor_B_2
      )
      da$XBRbeta2 <- XBR2 %*% tr$beta_random_2
    }

    truth[[d]] <- tr
    design_applied[[d]] <- da
  }

  # Populate columns
  col_store[["lp__"]] <- rnorm(n_draws)
  if (include_raw) {
    add_vec("alpha_shift_raw", lapply(truth, `[[`, "alpha_shift_raw"))
    add_mat("beta_raw", lapply(truth, `[[`, "beta_raw"))
    add_mat("diag_tV_raw", lapply(truth, `[[`, "diag_tV_raw"))
    add_mat("offdiag_tV_raw", lapply(truth, `[[`, "offdiag_tV_raw"))
    add_mat("diag_tV_raw_scaled", lapply(truth, `[[`, "diag_tV_raw_scaled"))
  }

  add_vec("alpha_shift", lapply(truth, `[[`, "alpha_shift"))
  add_mat("beta", lapply(truth, `[[`, "beta"))
  add_mat("diag_tV", lapply(truth, `[[`, "diag_tV"))
  add_mat("offdiag_tV", lapply(truth, `[[`, "offdiag_tV"))
  if (include_design_applied) {
    add_mat("tV", lapply(design_applied, `[[`, "tV_flat"))
    add_vec("Xalpha_shift", lapply(design_applied, `[[`, "Xalpha_shift"))
    add_mat("Xbeta", lapply(design_applied, `[[`, "Xbeta"))
    add_mat("XtV", lapply(design_applied, `[[`, "XtV"))
  }

  if (ncol_XBR[1L] > 0L) {
    if (include_raw) {
      add_arr_vec("beta_random_raw", lapply(truth, `[[`, "beta_random_raw"))
      add_arr_vec("beta_random_sigma_raw", lapply(truth, `[[`, "beta_random_sigma_raw"))
    }
    add_vec("beta_random_sigma_mu", lapply(truth, `[[`, "beta_random_sigma_mu"))
    add_vec("beta_random_sigma_sigma", lapply(truth, `[[`, "beta_random_sigma_sigma"))
    add_arr_mat("sigma_correlation_factor_B", lapply(truth, `[[`, "sigma_correlation_factor_B"))
    add_arr_vec("beta_random_sigma", lapply(truth, `[[`, "beta_random_sigma"))
    add_mat("beta_random", lapply(truth, `[[`, "beta_random"))
    if (include_design_applied) {
      add_mat("XBRbeta", lapply(design_applied, `[[`, "XBRbeta"))
    }
  }

  if (ncol_XBR[2L] > 0L) {
    if (include_raw) {
      add_arr_vec("beta_random_raw_2", lapply(truth, `[[`, "beta_random_raw_2"))
      add_arr_vec("beta_random_sigma_raw_2", lapply(truth, `[[`, "beta_random_sigma_raw_2"))
    }
    add_arr_mat("sigma_correlation_factor_B_2", lapply(truth, `[[`, "sigma_correlation_factor_B_2"))
    add_arr_vec("beta_random_sigma_2", lapply(truth, `[[`, "beta_random_sigma_2"))
    add_mat("beta_random_2", lapply(truth, `[[`, "beta_random_2"))
    if (include_design_applied) {
      add_mat("XBRbeta2", lapply(design_applied, `[[`, "XBRbeta2"))
    }
  }

  df <- as.data.frame(col_store, check.names = FALSE)
  df$.chain <- rep(seq_len(n_chains), each = n_iter)
  df$.iteration <- rep(seq_len(n_iter), times = n_chains)
  df$.draw <- seq_len(n_draws)

  list(
    draws_df = posterior::as_draws_df(df),
    plain_df = df,
    truth = truth,
    design_applied = design_applied,
    designs = list(
      XA = XA,
      XB = XB,
      XC = XC,
      XBR = XBR,
      XBR2 = XBR2,
      group_factor_indexes_XBR = group_factor_indexes_XBR,
      group_factor_indexes_XBR2 = group_factor_indexes_XBR2
    )
  )
}

# ---------------------------------------------------------------------------
# 1. Log-VCoV reconstruction matches Stan sym_matrix_from_vectors identically
# ---------------------------------------------------------------------------

test_that("sccomp2_sym_matrix_from_vectors matches Stan subdiagonal ordering for D = 1..6", {
  for (D in 1L:6L) {
    n_off <- (D * (D - 1L)) %/% 2L
    diag_v <- seq_len(D) * 1.1
    offdiag_v <- if (n_off > 0L) seq_len(n_off) * 0.25 - 0.5 else numeric(0)

    got <- sccomp2_sym_matrix_from_vectors(diag_v, offdiag_v)
    expected <- stan_sym_matrix_from_vectors_ref(diag_v, offdiag_v)

    expect_true(is.matrix(got))
    expect_equal(dim(got), c(D, D))
    expect_equal(got, expected, tolerance = 0)
    expect_equal(got, t(got), tolerance = 0)
    expect_equal(diag(got), diag_v, tolerance = 0)
  }
})

test_that("sccomp2_sym_matrix_from_vectors uses subdiagonal order, not column-major lower.tri", {
  # D = 4 (M = 5): offdiag has length 6
  # subdiag 1 (m=2): (2,1)=1, (3,2)=2, (4,3)=3
  # subdiag 2 (m=3): (3,1)=4, (4,2)=5
  # subdiag 3 (m=4): (4,1)=6
  diag_v <- c(10, 20, 30, 40)
  offdiag_v <- c(1, 2, 3, 4, 5, 6)
  got <- sccomp2_sym_matrix_from_vectors(diag_v, offdiag_v)

  expected <- matrix(
    c(
      10, 1, 4, 6,
      1, 20, 2, 5,
      4, 2, 30, 3,
      6, 5, 3, 40
    ),
    nrow = 4L, ncol = 4L, byrow = TRUE
  )
  expect_identical(got, expected)

  # Confirm it differs from naive column-major lower.tri fill
  naive <- diag(diag_v)
  naive[lower.tri(naive)] <- offdiag_v
  naive <- naive + t(naive) - diag(diag_v)
  expect_false(identical(got, naive))
})

test_that("sccomp2_reconstruct_log_vcov validates dimensions and handles C = 1 and C > 1", {
  # M = 3 -> D = 2, Cholesky_df = 1; C = 1
  diag_1 <- matrix(c(0.4, -0.4), nrow = 1L, ncol = 2L)
  off_1 <- matrix(0.25, nrow = 1L, ncol = 1L)
  tv_1 <- sccomp2_reconstruct_log_vcov(diag_1, off_1)
  expect_type(tv_1, "list")
  expect_length(tv_1, 1L)
  expect_equal(tv_1[[1L]], matrix(c(0.4, 0.25, 0.25, -0.4), nrow = 2L, ncol = 2L))

  # Dimension mismatch errors
  expect_error(
    sccomp2_reconstruct_log_vcov(diag_1, matrix(c(0.1, 0.2), nrow = 2L, ncol = 1L)),
    "same number of C-covariates"
  )
  expect_error(
    sccomp2_reconstruct_log_vcov(diag_1, matrix(c(0.1, 0.2), nrow = 1L, ncol = 2L)),
    "expected 1"
  )
})

# ---------------------------------------------------------------------------
# 2. Exact Stan container indexing: vector, matrix, array_vector, array_matrix, int_array
# ---------------------------------------------------------------------------

test_that("Stan variable unpacker preserves exact indexing regardless of column order", {
  # Intentionally shuffle column order
  row_map <- c(
    "v[3]" = 30, "v[1]" = 10, "v[2]" = 20,
    "m[2,1]" = 21, "m[1,3]" = 13, "m[1,1]" = 11, "m[2,3]" = 23, "m[1,2]" = 12, "m[2,2]" = 22,
    "av[2,1]" = 201, "av[1,2]" = 102, "av[1,1]" = 101, "av[2,2]" = 202,
    "am[2,1,2]" = 212, "am[1,2,1]" = 121, "am[1,1,1]" = 111, "am[2,2,2]" = 222,
    "am[1,1,2]" = 112, "am[2,1,1]" = 211, "am[1,2,2]" = 122, "am[2,2,1]" = 221,
    "iv[2]" = 8, "iv[1]" = 4, "iv[3]" = 12,
    "im[2,2]" = 22, "im[1,1]" = 11, "im[2,1]" = 21, "im[1,2]" = 12
  )
  var_names <- names(row_map)
  row_vals <- unname(row_map)

  # vector
  v_plan <- sccomp2_plan_stan_variable(var_names, "v", "vector")
  v_out <- sccomp2_extract_stan_variable(row_vals, v_plan)
  expect_true(is.numeric(v_out) && is.null(dim(v_out)))
  expect_identical(v_out, c(10, 20, 30))

  # matrix (2 x 3)
  m_plan <- sccomp2_plan_stan_variable(var_names, "m", "matrix")
  m_out <- sccomp2_extract_stan_variable(row_vals, m_plan)
  expect_true(is.matrix(m_out) && is.numeric(m_out))
  expect_identical(m_out, matrix(c(11, 21, 12, 22, 13, 23), nrow = 2L, ncol = 3L))

  # array[2] vector[2]
  av_plan <- sccomp2_plan_stan_variable(var_names, "av", "array_vector")
  av_out <- sccomp2_extract_stan_variable(row_vals, av_plan)
  expect_type(av_out, "list")
  expect_length(av_out, 2L)
  expect_identical(av_out[[1L]], c(101, 102))
  expect_identical(av_out[[2L]], c(201, 202))

  # array[2] matrix[2, 2]
  am_plan <- sccomp2_plan_stan_variable(var_names, "am", "array_matrix")
  am_out <- sccomp2_extract_stan_variable(row_vals, am_plan)
  expect_type(am_out, "list")
  expect_length(am_out, 2L)
  expect_identical(am_out[[1L]], matrix(c(111, 121, 112, 122), nrow = 2L, ncol = 2L))
  expect_identical(am_out[[2L]], matrix(c(211, 221, 212, 222), nrow = 2L, ncol = 2L))

  # 1D array of integers -> integer vector
  iv_plan <- sccomp2_plan_stan_variable(var_names, "iv", "int_array")
  iv_out <- sccomp2_extract_stan_variable(row_vals, iv_plan)
  expect_true(is.integer(iv_out) && is.null(dim(iv_out)))
  expect_identical(iv_out, c(4L, 8L, 12L))

  # 2D array of integers -> integer matrix
  im_plan <- sccomp2_plan_stan_variable(var_names, "im", "int_array")
  im_out <- sccomp2_extract_stan_variable(row_vals, im_plan)
  expect_true(is.matrix(im_out) && is.integer(im_out))
  expect_identical(im_out, matrix(c(11L, 21L, 12L, 22L), nrow = 2L, ncol = 2L))

  # Non-integer value in int_array raises error
  bad_row <- row_vals
  bad_row[which(var_names == "iv[1]")] <- 4.5
  expect_error(
    sccomp2_extract_stan_variable(bad_row, iv_plan),
    "non-integer"
  )
})

test_that("Single-dimension edge cases preserve matrix and list-of-matrix shapes", {
  # A=1, B=1, C=1, M=3 (D=2, Cholesky_df=1), RE1 with F1=1, ncol_XBR[1]=1
  syn <- make_synthetic_lnm_draws(
    n_iter = 2L, n_chains = 1L,
    A = 1L, B = 1L, C = 1L, M = 3L,
    ncol_XBR = c(1L, 0L), n_factors = c(1L, 0L)
  )
  res <- sccomp2_extract_parameters(syn$draws_df)
  expect_length(res, 2L)

  p1 <- res[[1L]]
  expect_true(is.numeric(p1$alpha_shift) && length(p1$alpha_shift) == 1L && is.null(dim(p1$alpha_shift)))
  expect_true(is.matrix(p1$beta) && identical(dim(p1$beta), c(1L, 2L)))
  expect_true(is.list(p1$tV) && length(p1$tV) == 1L && identical(dim(p1$tV[[1L]]), c(2L, 2L)))
  expect_true(is.matrix(p1$beta_random) && identical(dim(p1$beta_random), c(1L, 2L)))
  expect_true(is.list(p1$beta_random_sigma) && length(p1$beta_random_sigma) == 2L)
  expect_true(length(p1$beta_random_sigma[[1L]]) == 1L && is.null(dim(p1$beta_random_sigma[[1L]])))
  expect_true(is.list(p1$sigma_correlation_factor_B) && length(p1$sigma_correlation_factor_B) == 2L)
  expect_true(is.matrix(p1$sigma_correlation_factor_B[[1L]]) && identical(dim(p1$sigma_correlation_factor_B[[1L]]), c(1L, 1L)))
})

# ---------------------------------------------------------------------------
# 3. 0, 1, and 2 composition random effects + design-applied exclusion
# ---------------------------------------------------------------------------

test_that("sccomp2_extract_parameters handles 0, 1, and 2 composition random effects cleanly", {
  # --- 0 random effects ---
  syn0 <- make_synthetic_lnm_draws(
    n_iter = 3L, n_chains = 2L,
    A = 2L, B = 3L, C = 2L, M = 5L,
    ncol_XBR = c(0L, 0L), n_factors = c(0L, 0L)
  )
  res0 <- sccomp2_extract_parameters(syn0$draws_df)
  expect_length(res0, 6L)
  expect_identical(names(res0[[1L]]), c("alpha_shift", "beta", "tV"))
  # Design-applied (Stan model/GQ locals; not CSV) & diagnostics excluded
  for (forbidden in c("Xalpha_shift", "Xbeta", "XtV", "XBRbeta", "XBRbeta2", "lp__", ".chain", ".iteration", ".draw")) {
    expect_false(forbidden %in% names(res0[[1L]]))
  }

  # --- 1 random effect (2 factors x 3 groups = 6 cols) ---
  syn1 <- make_synthetic_lnm_draws(
    n_iter = 2L, n_chains = 2L,
    A = 2L, B = 2L, C = 1L, M = 4L,
    ncol_XBR = c(6L, 0L), n_factors = c(2L, 0L)
  )
  res1 <- sccomp2_extract_parameters(syn1$draws_df)
  expect_length(res1, 4L)
  expect_identical(
    names(res1[[1L]]),
    c(
      "alpha_shift", "beta", "tV",
      "beta_random", "beta_random_sigma", "sigma_correlation_factor_B",
      "beta_random_sigma_mu", "beta_random_sigma_sigma"
    )
  )
  expect_identical(dim(res1[[1L]]$beta_random), c(6L, 3L))
  expect_length(res1[[1L]]$beta_random_sigma, 3L)
  expect_length(res1[[1L]]$beta_random_sigma[[1L]], 2L)
  expect_length(res1[[1L]]$sigma_correlation_factor_B, 3L)
  expect_identical(dim(res1[[1L]]$sigma_correlation_factor_B[[1L]]), c(2L, 2L))
  expect_length(res1[[1L]]$beta_random_sigma_mu, 2L)
  expect_length(res1[[1L]]$beta_random_sigma_sigma, 2L)

  # --- 2 random effects (RE1: 2 factors x 2 groups = 4; RE2: 1 factor x 3 groups = 3) ---
  syn2 <- make_synthetic_lnm_draws(
    n_iter = 2L, n_chains = 2L,
    A = 2L, B = 3L, C = 2L, M = 5L,
    ncol_XBR = c(4L, 3L), n_factors = c(2L, 1L)
  )
  res2 <- sccomp2_extract_parameters(syn2$draws_df)
  expect_length(res2, 4L)
  expect_identical(
    names(res2[[1L]]),
    c(
      "alpha_shift", "beta", "tV",
      "beta_random", "beta_random_sigma", "sigma_correlation_factor_B",
      "beta_random_sigma_mu", "beta_random_sigma_sigma",
      "beta_random_2", "beta_random_sigma_2", "sigma_correlation_factor_B_2"
    )
  )
  expect_identical(dim(res2[[1L]]$beta_random_2), c(3L, 4L))
  expect_length(res2[[1L]]$beta_random_sigma_2, 4L)
  expect_length(res2[[1L]]$beta_random_sigma_2[[1L]], 1L)
  expect_length(res2[[1L]]$sigma_correlation_factor_B_2, 4L)
  expect_identical(dim(res2[[1L]]$sigma_correlation_factor_B_2[[1L]]), c(1L, 1L))

  # include_raw = TRUE adds raw / intermediate design-free parameters
  res2_raw <- sccomp2_extract_parameters(syn2$draws_df, include_raw = TRUE)
  expect_true(all(c(
    "alpha_shift_raw", "beta_raw", "diag_tV_raw", "diag_tV_raw_scaled",
    "diag_tV", "offdiag_tV_raw", "offdiag_tV",
    "beta_random_raw", "beta_random_raw_2",
    "beta_random_sigma_raw", "beta_random_sigma_raw_2"
  ) %in% names(res2_raw[[1L]])))
  expect_false("zero_beta_random" %in% names(res2_raw[[1L]]))
  # Still excludes design-applied quantities
  expect_false(any(c("Xalpha_shift", "Xbeta", "XtV", "XBRbeta", "XBRbeta2") %in% names(res2_raw[[1L]])))
})

# ---------------------------------------------------------------------------
# 4. Input types, draw order preservation, and draw_metadata attribute
# ---------------------------------------------------------------------------

test_that("sccomp2_extract_parameters accepts all standard draw/fit input types identically", {
  syn <- make_synthetic_lnm_draws(
    n_iter = 3L, n_chains = 2L,
    A = 1L, B = 2L, C = 2L, M = 4L,
    ncol_XBR = c(4L, 0L), n_factors = c(2L, 0L)
  )

  from_df <- sccomp2_extract_parameters(syn$draws_df)
  from_mat <- sccomp2_extract_parameters(posterior::as_draws_matrix(syn$draws_df))
  from_arr <- sccomp2_extract_parameters(posterior::as_draws_array(syn$draws_df))
  from_list <- sccomp2_extract_parameters(posterior::as_draws_list(syn$draws_df))
  from_rvars <- sccomp2_extract_parameters(posterior::as_draws_rvars(syn$draws_df))
  from_plain_df <- sccomp2_extract_parameters(syn$plain_df)

  plain_mat <- as.matrix(syn$plain_df[, setdiff(names(syn$plain_df), c(".chain", ".iteration", ".draw"))])
  from_plain_mat <- sccomp2_extract_parameters(plain_mat)

  # Mock CmdStanMCMC as list
  mock_fit_list <- list(draws = function(format = "draws_df") {
    if (format == "draws_df") syn$draws_df else posterior::as_draws_matrix(syn$draws_df)
  })
  from_mock_list <- sccomp2_extract_parameters(mock_fit_list)

  # Mock CmdStanMCMC as environment (like R6 CmdStanMCMC)
  mock_fit_env <- new.env(parent = emptyenv())
  mock_fit_env$draws <- function(format = "draws_df") syn$draws_df
  from_mock_env <- sccomp2_extract_parameters(mock_fit_env)

  # Mock sccomp2_tbl from sccomp2_estimate()
  mock_est <- tibble::tibble()
  attr(mock_est, "fit") <- mock_fit_env
  attr(mock_est, "noise_model") <- "logistic_normal_multinomial"
  class(mock_est) <- c("sccomp2_tbl", class(mock_est))
  from_sccomp2_tbl <- sccomp2_extract_parameters(mock_est)

  expect_equal(from_mat, from_df)
  expect_equal(from_arr, from_df)
  expect_equal(from_list, from_df)
  expect_equal(from_rvars, from_df)
  expect_equal(from_plain_df, from_df)
  expect_equal(from_mock_list, from_df)
  expect_equal(from_mock_env, from_df)
  expect_equal(from_sccomp2_tbl, from_df)

  # Plain matrix has identical parameter values (and default 1-chain metadata)
  expect_equal(unclass(from_plain_mat), unclass(from_df), ignore_attr = TRUE)
  meta <- attr(from_df, "draw_metadata")
  expect_s3_class(meta, "tbl_df")
  expect_identical(meta$.chain, c(1L, 1L, 1L, 2L, 2L, 2L))
  expect_identical(meta$.iteration, c(1L, 2L, 3L, 1L, 2L, 3L))
  expect_identical(meta$.draw, 1L:6L)
})

test_that("sccomp2_extract_parameters preserves custom draw ordering in draws_df", {
  syn <- make_synthetic_lnm_draws(n_iter = 3L, n_chains = 2L, A = 2L, B = 2L, C = 1L, M = 4L)
  perm <- c(6L, 2L, 5L, 1L, 4L, 3L)
  shuffled_df <- syn$plain_df[perm, , drop = FALSE]

  res <- sccomp2_extract_parameters(shuffled_df)
  meta <- attr(res, "draw_metadata")
  expect_identical(meta$.draw, perm)
  for (i in seq_along(perm)) {
    expect_equal(res[[i]]$alpha_shift, syn$truth[[perm[i]]]$alpha_shift)
    expect_equal(res[[i]]$beta, syn$truth[[perm[i]]]$beta)
    expect_equal(res[[i]]$tV, syn$truth[[perm[i]]]$tV)
  }

  # Shuffling all column names in a full 2-RE table produces identical results
  syn_col <- make_synthetic_lnm_draws(
    n_iter = 2L, n_chains = 2L,
    A = 2L, B = 3L, C = 3L, M = 5L,
    ncol_XBR = c(4L, 3L), n_factors = c(2L, 1L)
  )
  set.seed(99L)
  shuffled_cols_df <- syn_col$plain_df[, sample(names(syn_col$plain_df)), drop = FALSE]
  expect_identical(
    sccomp2_extract_parameters(shuffled_cols_df, include_raw = TRUE),
    sccomp2_extract_parameters(syn_col$plain_df, include_raw = TRUE)
  )
})

# ---------------------------------------------------------------------------
# 5. Applying design matrices in R reproduces Stan design-applied locals
#     (X* are model/GQ locals, not CmdStan CSV columns)
# ---------------------------------------------------------------------------

test_that("applying design matrices in R to extracted parameters reproduces Stan quantities exactly", {
  syn <- make_synthetic_lnm_draws(
    n_iter = 4L, n_chains = 2L,
    A = 3L, B = 4L, C = 3L, M = 6L,
    ncol_XBR = c(6L, 4L), n_factors = c(2L, 2L),
    include_design_applied = TRUE,
    include_raw = TRUE,
    seed = 123L
  )

  # Also test extracting when Stan's flattened tV columns are removed (reconstruct purely from diag_tV + offdiag_tV)
  df_no_flat_tV <- syn$plain_df[, !grepl("^tV\\[", names(syn$plain_df)), drop = FALSE]
  extracted <- sccomp2_extract_parameters(df_no_flat_tV, include_raw = TRUE)
  extracted_from_full <- sccomp2_extract_parameters(syn$draws_df, include_raw = FALSE)

  XA <- syn$designs$XA
  XB <- syn$designs$XB
  XC <- syn$designs$XC
  XBR <- syn$designs$XBR
  XBR2 <- syn$designs$XBR2
  gfi1 <- syn$designs$group_factor_indexes_XBR
  gfi2 <- syn$designs$group_factor_indexes_XBR2
  D <- 6L - 1L

  # Build a sample -> unique-row map Xn_to_XQ[N, 5] matching LNM_under_ILR.stan
  N <- 8L
  Xn_to_XQ <- cbind(
    rep_len(seq_len(nrow(XA)), N),
    rep_len(seq_len(nrow(XB)), N),
    rep_len(seq_len(nrow(XC)), N),
    rep_len(seq_len(nrow(XBR)), N),
    rep_len(seq_len(nrow(XBR2)), N)
  )

  for (d in seq_along(extracted)) {
    p <- extracted[[d]]
    p_core <- extracted_from_full[[d]]
    da_stan <- syn$design_applied[[d]]

    # Core and raw-excluded parameter values match identically
    expect_identical(p$alpha_shift, p_core$alpha_shift)
    expect_identical(p$beta, p_core$beta)
    expect_identical(p$tV, p_core$tV)
    expect_identical(p$beta_random, p_core$beta_random)
    expect_identical(p$beta_random_2, p_core$beta_random_2)

    # A axis: Xalpha_shift = XA * alpha_shift
    Xalpha_r <- as.vector(XA %*% p$alpha_shift)
    expect_equal(Xalpha_r, da_stan$Xalpha_shift, tolerance = 1e-12)

    # B axis FE: Xbeta = XB * beta
    Xbeta_r <- XB %*% p$beta
    expect_equal(Xbeta_r, da_stan$Xbeta, tolerance = 1e-12)

    # C axis log-VCoV: flattened tV matches Stan tV[c, ] and XC * tV matches Stan XtV
    tV_flat_r <- do.call(rbind, lapply(p$tV, as.vector))
    expect_equal(tV_flat_r, da_stan$tV_flat, tolerance = 1e-12)
    XtV_flat_r <- XC %*% tV_flat_r
    expect_equal(XtV_flat_r, da_stan$XtV, tolerance = 1e-12)

    # Applying XC directly to the list of symmetric matrices reproduces matrix(XtV[cr, ], D, D)
    for (cr in seq_len(nrow(XC))) {
      XtV_mat_r <- Reduce(`+`, Map(`*`, XC[cr, ], p$tV))
      XtV_mat_stan <- matrix(da_stan$XtV[cr, ], nrow = D, ncol = D)
      expect_equal(XtV_mat_r, XtV_mat_stan, tolerance = 1e-12)
      expect_equal(XtV_mat_r, t(XtV_mat_r), tolerance = 1e-12)
      # Trace of normalised log-VCoV is 0 (det(VCoV) = 1)
      expect_equal(sum(diag(XtV_mat_r)), 0, tolerance = 1e-12)
    }

    # B axis RE1 and RE2: XBRbeta = XBR * beta_random, XBRbeta2 = XBR2 * beta_random_2
    XBRbeta_r <- XBR %*% p$beta_random
    XBRbeta2_r <- XBR2 %*% p$beta_random_2
    expect_equal(XBRbeta_r, da_stan$XBRbeta, tolerance = 1e-12)
    expect_equal(XBRbeta2_r, da_stan$XBRbeta2, tolerance = 1e-12)

    # Reconstruct beta_random & beta_random_2 from raw + sigma + Cholesky factor
    br1_rebuilt <- stan_get_random_effect_matrix_ref(
      M_ilr = D, n_groups = ncol(gfi1), n_factors = nrow(gfi1),
      ncol_xbr = ncol(XBR), group_factor_indexes = gfi1,
      beta_random_raw = p$beta_random_raw,
      beta_random_sigma = p$beta_random_sigma,
      sigma_corr_chol = p$sigma_correlation_factor_B
    )
    br2_rebuilt <- stan_get_random_effect_matrix_ref(
      M_ilr = D, n_groups = ncol(gfi2), n_factors = nrow(gfi2),
      ncol_xbr = ncol(XBR2), group_factor_indexes = gfi2,
      beta_random_raw = p$beta_random_raw_2,
      beta_random_sigma = p$beta_random_sigma_2,
      sigma_corr_chol = p$sigma_correlation_factor_B_2
    )
    expect_equal(br1_rebuilt, p$beta_random, tolerance = 1e-12)
    expect_equal(br2_rebuilt, p$beta_random_2, tolerance = 1e-12)

    # Per-sample combined ILR mean matches LNM_under_ILR.stan composition_re_ilr + Xbeta
    for (n in seq_len(N)) {
      this_beta_r <- Xbeta_r[Xn_to_XQ[n, 2L], ] +
        XBRbeta_r[Xn_to_XQ[n, 4L], ] +
        XBRbeta2_r[Xn_to_XQ[n, 5L], ]
      this_beta_stan <- da_stan$Xbeta[Xn_to_XQ[n, 2L], ] +
        da_stan$XBRbeta[Xn_to_XQ[n, 4L], ] +
        da_stan$XBRbeta2[Xn_to_XQ[n, 5L], ]
      expect_equal(this_beta_r, this_beta_stan, tolerance = 1e-12)
    }
  }
})

# ---------------------------------------------------------------------------
# 6. Error handling & edge cases
# ---------------------------------------------------------------------------

test_that("sccomp2_extract_parameters validates errors and edge cases cleanly", {
  # sccomp2_tbl without fit
  no_fit <- tibble::tibble()
  class(no_fit) <- c("sccomp2_tbl", class(no_fit))
  expect_error(sccomp2_extract_parameters(no_fit), "no 'fit' attribute")

  # Beta-binomial sccomp_tbl rejected
  bb_tbl <- tibble::tibble()
  class(bb_tbl) <- c("sccomp_tbl", class(bb_tbl))
  expect_error(sccomp2_extract_parameters(bb_tbl), "beta-binomial")

  # Incomplete log-VCoV pair (diag_tV without offdiag_tV, and vice versa)
  expect_error(
    sccomp2_extract_parameters(data.frame(`diag_tV[1,1]` = 0.1, `diag_tV[1,2]` = -0.1, check.names = FALSE)),
    "offdiag_tV"
  )
  expect_error(
    sccomp2_extract_parameters(data.frame(`offdiag_tV[1,1]` = 0.2, check.names = FALSE)),
    "diag_tV"
  )

  # Missing matrix entry
  expect_error(
    sccomp2_extract_parameters(data.frame(`beta[1,1]` = 0.1, `beta[2,2]` = 0.2, check.names = FALSE)),
    "incomplete or duplicate"
  )

  # No LNM parameters present
  expect_error(
    sccomp2_extract_parameters(data.frame(`prec_coeff[1]` = 0.5, check.names = FALSE)),
    "no LNM design-free parameters"
  )

  # Unsupported input class
  expect_error(sccomp2_extract_parameters("not_draws"), "unsupported input")

  # Invalid include_raw
  expect_error(
    sccomp2_extract_parameters(data.frame(`alpha_shift[1]` = 1, check.names = FALSE), include_raw = NA),
    "include_raw"
  )

  # Zero draws returns length-0 list with 0-row draw_metadata
  empty_df <- data.frame(
    `alpha_shift[1]` = numeric(0),
    `beta[1,1]` = numeric(0),
    `beta[1,2]` = numeric(0),
    `diag_tV[1,1]` = numeric(0),
    `diag_tV[1,2]` = numeric(0),
    `offdiag_tV[1,1]` = numeric(0),
    check.names = FALSE
  )
  empty_res <- sccomp2_extract_parameters(empty_df)
  expect_length(empty_res, 0L)
  expect_identical(nrow(attr(empty_res, "draw_metadata")), 0L)
})

# ---------------------------------------------------------------------------
# 7. sccomp2_apply_design(): Helmert basis & exact Stan ILR -> CLR + expm math
# ---------------------------------------------------------------------------

test_that(".sccomp2_default_helmert_basis matches sccomp2_helmert_basis and Stan canonical_Helmert", {
  for (M in 2L:8L) {
    H_default <- .sccomp2_default_helmert_basis(M)
    H_est <- sccomp2_helmert_basis(M)
    expect_equal(dim(H_default), c(M, M - 1L))
    expect_equal(H_default, unname(as.matrix(H_est)), tolerance = 1e-15)
    # Orthonormal columns summing to zero
    expect_equal(crossprod(H_default), diag(M - 1L), tolerance = 1e-14)
    expect_equal(colSums(H_default), rep(0, M - 1L), tolerance = 1e-14)
    # H %*% t(H) is the centering projection I_M - (1/M) 1 1^T
    P_center <- diag(M) - matrix(1 / M, nrow = M, ncol = M)
    expect_equal(tcrossprod(H_default), P_center, tolerance = 1e-14)
  }
})

test_that("sccomp2_apply_design matches Stan ILR, scaling, matrix_exp, and CLR equations exactly", {
  M <- 5L
  D <- M - 1L
  A <- 2L
  B <- 3L
  C <- 2L
  N <- 6L

  set.seed(2026)
  XA <- cbind(1, rnorm(N))
  XB <- cbind(1, rnorm(N), rnorm(N))
  XC <- cbind(1, seq(-1, 1, length.out = N))
  rownames(XB) <- paste0("cond_", seq_len(N))
  cell_names <- paste0("cell_", seq_len(M))

  syn <- make_synthetic_lnm_draws(
    n_iter = 3L, n_chains = 2L,
    A = A, B = B, C = C, M = M,
    seed = 701L
  )
  params <- sccomp2_extract_parameters(syn$draws_df)

  applied <- sccomp2_apply_design(
    params,
    XB = XB,
    XA = XA,
    XC = XC,
    cell_groups = cell_names
  )

  expect_length(applied, length(params))
  expect_equal(attr(applied, "draw_metadata"), attr(params, "draw_metadata"))

  H <- sccomp2_helmert_basis(M)

  for (d in seq_along(params)) {
    p <- params[[d]]
    res <- applied[[d]]

    expect_identical(
      names(res),
      c("mu_clr", "variability_scale", "Sigma_clr", "log_vcov_lower")
    )
    expect_equal(dim(res$mu_clr), c(N, M))
    expect_identical(rownames(res$mu_clr), rownames(XB))
    expect_identical(colnames(res$mu_clr), cell_names)
    expect_identical(names(res$variability_scale), rownames(XB))
    expect_identical(names(res$Sigma_clr), rownames(XB))
    expect_identical(names(res$log_vcov_lower), rownames(XB))
    expect_length(res$log_vcov_lower, N)

    # Reference Stan composition mean: mu_clr = (XB * beta) * H^T
    mu_ilr_ref <- XB %*% p$beta
    mu_clr_ref <- mu_ilr_ref %*% t(H)
    expect_equal(unname(res$mu_clr), unname(mu_clr_ref), tolerance = 1e-12)
    # CLR mean invariant: every row sums to 0
    expect_equal(unname(rowSums(res$mu_clr)), rep(0, N), tolerance = 1e-12)

    # Reference Stan variability scaling: exp(XA * alpha_shift)
    a_ref <- as.numeric(XA %*% p$alpha_shift)
    expect_equal(unname(res$variability_scale), exp(a_ref), tolerance = 1e-12)

    for (n in seq_len(N)) {
      # Reference Stan log-VCoV linear combination: sum_c XC[n, c] * tV[[c]]
      log_V_ref <- matrix(0, nrow = D, ncol = D)
      for (c_idx in seq_len(C)) {
        log_V_ref <- log_V_ref + XC[n, c_idx] * p$tV[[c_idx]]
      }
      log_V_ref <- 0.5 * (log_V_ref + t(log_V_ref))

      # Packed design-applied log-VCoV matches Stan diag + subdiagonal order
      packed_ref <- .sccomp2_vectors_from_sym_matrix(log_V_ref)
      expect_equal(res$log_vcov_lower[[n]], packed_ref, tolerance = 1e-12)
      expect_length(res$log_vcov_lower[[n]], as.integer(D * (D + 1L) / 2L))
      # Round-trip: unpacking packed diag/offdiag rebuilds log_V_n
      expect_equal(
        sccomp2_sym_matrix_from_vectors(
          packed_ref[seq_len(D)],
          packed_ref[seq.int(D + 1L, length(packed_ref))]
        ),
        log_V_ref,
        tolerance = 1e-12
      )

      # Exact Stan unvectorized_matrix_exp_spd + LNM_under_ILR cov_function:
      # XLv = cholesky_decompose(Q * diag(exp(lambda)) * Q')
      # Sigma_ilr = (exp(Xalpha_shift[n]) * XLv) * (exp(Xalpha_shift[n]) * XLv)'
      eig <- eigen(log_V_ref, symmetric = TRUE)
      V_ilr_ref <- eig$vectors %*% diag(exp(eig$values), nrow = D) %*% t(eig$vectors)
      V_ilr_ref <- 0.5 * (V_ilr_ref + t(V_ilr_ref))
      L_V_ref <- t(chol(V_ilr_ref))
      L_scaled_ref <- exp(a_ref[[n]]) * L_V_ref
      Sigma_ilr_ref <- L_scaled_ref %*% t(L_scaled_ref)

      # Equivalent check: expm(log_V + 2 * a * I_D) == exp(2 * a) * expm(log_V)
      Sigma_ilr_shifted <- expm::expm(log_V_ref + 2 * a_ref[[n]] * diag(D))
      expect_equal(Sigma_ilr_ref, Sigma_ilr_shifted, tolerance = 1e-12)

      Sigma_clr_ref <- H %*% Sigma_ilr_ref %*% t(H)
      S <- res$Sigma_clr[[n]]

      expect_identical(dimnames(S), list(cell_names, cell_names))
      expect_equal(unname(S), unname(Sigma_clr_ref), tolerance = 1e-12)

      # CLR covariance invariants: exact symmetry, PSD with 1 zero eigenvalue, zero row/col sums
      expect_equal(max(abs(S - t(S))), 0)
      expect_equal(unname(rowSums(S)), rep(0, M), tolerance = 1e-12)
      expect_equal(unname(colSums(S)), rep(0, M), tolerance = 1e-12)

      ev <- sort(eigen(S, symmetric = TRUE, only.values = TRUE)$values)
      expect_equal(ev[1L], 0, tolerance = 1e-11)
      expect_true(all(ev[-1L] > 0))
      # Because tr(log_V) == 0, det(expm(log_V)) == 1, and H is orthonormal,
      # the product of the M-1 non-zero eigenvalues of Sigma_clr equals exp(2 * (M - 1) * a_n).
      expect_equal(prod(ev[-1L]), exp(2 * D * a_ref[[n]]), tolerance = 1e-10)
    }
  }
})

test_that("sccomp2_apply_design supports arbitrary continuous-predictor interpolation and extrapolation", {
  M <- 4L
  # Model fitted on discrete x in {0, 1}, then evaluated on arbitrary continuous grid
  syn <- make_synthetic_lnm_draws(
    n_iter = 2L, n_chains = 2L,
    A = 2L, B = 2L, C = 2L, M = M,
    XA = cbind(1, c(0, 1)),
    XB = cbind(1, c(0, 1)),
    XC = cbind(1, c(0, 1)),
    seed = 702L
  )
  params <- sccomp2_extract_parameters(syn$draws_df)

  # Continuous grid: extrapolation below (x = -0.5), interpolation (0.25, 0.5, 0.75),
  # and extrapolation above (1.5, 3.0)
  x_grid <- c(-0.5, 0, 0.25, 0.5, 0.75, 1, 1.5, 3.0)
  X_grid <- cbind(1, x_grid)
  rownames(X_grid) <- paste0("x=", x_grid)

  res <- sccomp2_apply_design(params, XB = X_grid, XA = X_grid, XC = X_grid)
  H <- sccomp2_helmert_basis(M)

  for (d in seq_along(params)) {
    p <- params[[d]]
    mu <- res[[d]]$mu_clr
    sc <- res[[d]]$variability_scale
    Sig <- res[[d]]$Sigma_clr

    # Exact linear interpolation & extrapolation in CLR mean
    expect_equal(mu["x=0.5", ], 0.5 * (mu["x=0", ] + mu["x=1", ]), tolerance = 1e-12)
    expect_equal(mu["x=0.25", ], 0.75 * mu["x=0", ] + 0.25 * mu["x=1", ], tolerance = 1e-12)
    expect_equal(mu["x=-0.5", ], 1.5 * mu["x=0", ] - 0.5 * mu["x=1", ], tolerance = 1e-12)
    expect_equal(mu["x=3", ], -2 * mu["x=0", ] + 3 * mu["x=1", ], tolerance = 1e-12)
    expect_equal(unname(rowSums(mu)), rep(0, length(x_grid)), tolerance = 1e-12)

    # Exact log-linear scaling of variability_scale across continuous x
    expect_equal(
      unname(log(sc["x=0.5"])),
      unname(0.5 * (log(sc["x=0"]) + log(sc["x=1"]))),
      tolerance = 1e-12
    )
    expect_equal(
      unname(log(sc["x=3"])),
      unname(-2 * log(sc["x=0"]) + 3 * log(sc["x=1"])),
      tolerance = 1e-12
    )

    # Exact matrix-exponential covariance at interpolated/extrapolated points
    for (idx in seq_along(x_grid)) {
      xv <- x_grid[[idx]]
      expected_S <- exp(2 * (p$alpha_shift[1L] + xv * p$alpha_shift[2L])) *
        (H %*% expm::expm(p$tV[[1L]] + xv * p$tV[[2L]]) %*% t(H))
      expect_equal(Sig[[idx]], expected_S, tolerance = 1e-12)
      expect_equal(rowSums(Sig[[idx]]), rep(0, M), tolerance = 1e-12)
      expect_equal(colSums(Sig[[idx]]), rep(0, M), tolerance = 1e-12)
    }
  }
})

test_that("sccomp2_apply_design handles 0, 1, and 2 composition random effects and marginal predictions", {
  M <- 4L
  H <- sccomp2_helmert_basis(M)

  # 1 RE grouping
  gfi1 <- matrix(1L:4L, nrow = 2L, ncol = 2L)
  syn1 <- make_synthetic_lnm_draws(
    n_iter = 2L, n_chains = 1L,
    A = 1L, B = 2L, C = 1L, M = M,
    ncol_XBR = c(4L, 0L), n_factors = c(2L, 0L),
    group_factor_indexes_XBR = gfi1,
    seed = 703L
  )
  p1 <- sccomp2_extract_parameters(syn1$draws_df)

  XB_new <- cbind(1, c(0, 1, 2))
  XBR_new <- rbind(
    c(1, 0, 0, 0),
    c(1, 1, 0, 0),
    c(0, 0, 1, 2)
  )
  res1_cond <- sccomp2_apply_design(p1, XB = XB_new, XBR = XBR_new)
  res1_marg <- sccomp2_apply_design(p1, XB = XB_new)
  res1_re_only <- sccomp2_apply_design(p1, XBR = XBR_new)

  for (d in seq_along(p1)) {
    expected_fixed <- (XB_new %*% p1[[d]]$beta) %*% t(H)
    expected_re <- (XBR_new %*% p1[[d]]$beta_random) %*% t(H)
    expect_equal(res1_marg[[d]]$mu_clr, expected_fixed, tolerance = 1e-12)
    expect_equal(res1_re_only[[d]]$mu_clr, expected_re, tolerance = 1e-12)
    expect_equal(res1_cond[[d]]$mu_clr, expected_fixed + expected_re, tolerance = 1e-12)
    expect_equal(rowSums(res1_cond[[d]]$mu_clr), rep(0, 3L), tolerance = 1e-12)
  }

  # 2 RE groupings
  gfi2 <- matrix(1L:3L, nrow = 1L, ncol = 3L)
  syn2 <- make_synthetic_lnm_draws(
    n_iter = 2L, n_chains = 1L,
    A = 1L, B = 2L, C = 1L, M = M,
    ncol_XBR = c(4L, 3L), n_factors = c(2L, 1L),
    group_factor_indexes_XBR = gfi1,
    group_factor_indexes_XBR2 = gfi2,
    seed = 704L
  )
  p2 <- sccomp2_extract_parameters(syn2$draws_df)
  XBR2_new <- rbind(
    c(1, 0, 0),
    c(0, 1, 0),
    c(0.5, 0, 0.5)
  )
  res2 <- sccomp2_apply_design(p2, XB = XB_new, XBR = XBR_new, XBR2 = XBR2_new)

  for (d in seq_along(p2)) {
    expected_ilr <- XB_new %*% p2[[d]]$beta +
      XBR_new %*% p2[[d]]$beta_random +
      XBR2_new %*% p2[[d]]$beta_random_2
    expect_equal(res2[[d]]$mu_clr, expected_ilr %*% t(H), tolerance = 1e-12)
    expect_equal(rowSums(res2[[d]]$mu_clr), rep(0, 3L), tolerance = 1e-12)
  }
})

test_that("sccomp2_apply_design handles partial design subsets, N = 1, and M = 2 edge cases", {
  M <- 4L
  syn <- make_synthetic_lnm_draws(
    n_iter = 2L, n_chains = 1L,
    A = 2L, B = 2L, C = 2L, M = M,
    seed = 705L
  )
  params <- sccomp2_extract_parameters(syn$draws_df)

  XB <- cbind(1, c(0, 1))
  XA <- cbind(1, c(-0.5, 0.5))
  XC <- cbind(1, c(0.2, -0.3))

  # XB only
  r_b <- sccomp2_apply_design(params, XB = XB)
  expect_identical(names(r_b[[1L]]), "mu_clr")
  expect_equal(dim(r_b[[1L]]$mu_clr), c(2L, M))

  # XA only
  r_a <- sccomp2_apply_design(params, XA = XA)
  expect_identical(names(r_a[[1L]]), "variability_scale")
  expect_equal(r_a[[1L]]$variability_scale, exp(as.numeric(XA %*% params[[1L]]$alpha_shift)), tolerance = 1e-12)

  # XC only (unscaled normalized determinant-1 covariance in ILR)
  r_c <- sccomp2_apply_design(params, XC = XC)
  expect_identical(names(r_c[[1L]]), c("Sigma_clr", "log_vcov_lower"))
  expect_length(r_c[[1L]]$Sigma_clr, 2L)
  expect_length(r_c[[1L]]$log_vcov_lower, 2L)
  expect_length(r_c[[1L]]$log_vcov_lower[[1L]], as.integer((M - 1L) * M / 2L)) # D*(D+1)/2 with D=M-1
  ev_unscaled <- sort(eigen(r_c[[1L]]$Sigma_clr[[1L]], symmetric = TRUE, only.values = TRUE)$values)
  expect_equal(ev_unscaled[1L], 0, tolerance = 1e-11)
  expect_equal(prod(ev_unscaled[-1L]), 1, tolerance = 1e-10)

  # XA + XC only
  r_ac <- sccomp2_apply_design(params, XA = XA, XC = XC)
  expect_identical(names(r_ac[[1L]]), c("variability_scale", "Sigma_clr", "log_vcov_lower"))
  for (n in 1L:2L) {
    expect_equal(
      r_ac[[1L]]$Sigma_clr[[n]],
      (r_ac[[1L]]$variability_scale[[n]]^2) * r_c[[1L]]$Sigma_clr[[n]],
      tolerance = 1e-12
    )
    # log_vcov_lower is unscaled (depends on XC only, not XA)
    expect_identical(r_ac[[1L]]$log_vcov_lower[[n]], r_c[[1L]]$log_vcov_lower[[n]])
  }

  # Single-row design (N = 1) keeps matrix / list dimensions intact
  r_1 <- sccomp2_apply_design(
    params,
    XB = XB[1L, , drop = FALSE],
    XA = XA[1L, , drop = FALSE],
    XC = XC[1L, , drop = FALSE]
  )
  expect_true(is.matrix(r_1[[1L]]$mu_clr))
  expect_equal(dim(r_1[[1L]]$mu_clr), c(1L, M))
  expect_length(r_1[[1L]]$variability_scale, 1L)
  expect_length(r_1[[1L]]$Sigma_clr, 1L)
  expect_equal(dim(r_1[[1L]]$Sigma_clr[[1L]]), c(M, M))
  expect_length(r_1[[1L]]$log_vcov_lower, 1L)

  # Minimal M = 2 (D = 1) edge case: packed vector is just the single diagonal entry
  draws_m2 <- data.frame(
    `alpha_shift[1]` = c(0.3, -0.1),
    `beta[1,1]` = c(0.8, -0.4),
    `diag_tV[1,1]` = c(0.0, 0.0),
    check.names = FALSE
  )
  p_m2 <- sccomp2_extract_parameters(draws_m2)
  X1 <- matrix(1, nrow = 1L, ncol = 1L)
  r_m2 <- sccomp2_apply_design(p_m2, XB = X1, XA = X1, XC = X1, cell_groups = c("A", "B"))
  expect_equal(dim(r_m2[[1L]]$mu_clr), c(1L, 2L))
  expect_equal(unname(rowSums(r_m2[[1L]]$mu_clr)), 0, tolerance = 1e-14)
  expect_equal(dim(r_m2[[1L]]$Sigma_clr[[1L]]), c(2L, 2L))
  expect_equal(unname(rowSums(r_m2[[1L]]$Sigma_clr[[1L]])), c(0, 0), tolerance = 1e-14)
  expect_equal(r_m2[[1L]]$log_vcov_lower[[1L]], 0, tolerance = 1e-14)
  expect_length(r_m2[[1L]]$log_vcov_lower[[1L]], 1L)
})

test_that("sccomp2_apply_design supports custom isometric basis and rownames fallback", {
  M <- 5L
  D <- M - 1L
  syn <- make_synthetic_lnm_draws(
    n_iter = 2L, n_chains = 1L,
    A = 1L, B = 2L, C = 1L, M = M,
    seed = 706L
  )
  params <- sccomp2_extract_parameters(syn$draws_df)

  # Rotate canonical Helmert basis by an arbitrary orthogonal D x D matrix Q
  set.seed(706L)
  Q <- qr.Q(qr(matrix(rnorm(D * D), nrow = D, ncol = D)))
  H_custom <- sccomp2_helmert_basis(M) %*% Q
  rownames(H_custom) <- paste0("taxon_", seq_len(M))

  XB <- cbind(1, c(0, 1))
  XA <- matrix(1, nrow = 2L, ncol = 1L)
  XC <- matrix(1, nrow = 2L, ncol = 1L)

  res_custom <- sccomp2_apply_design(params, XB = XB, XA = XA, XC = XC, basis = H_custom)

  # rownames(basis) automatically used when cell_groups = NULL
  expect_identical(colnames(res_custom[[1L]]$mu_clr), rownames(H_custom))
  expect_identical(dimnames(res_custom[[1L]]$Sigma_clr[[1L]]), list(rownames(H_custom), rownames(H_custom)))

  # Explicit cell_groups overrides rownames(basis)
  override_names <- paste0("grp_", seq_len(M))
  res_override <- sccomp2_apply_design(
    params, XB = XB, XA = XA, XC = XC,
    basis = H_custom, cell_groups = override_names
  )
  expect_identical(colnames(res_override[[1L]]$mu_clr), override_names)

  # Exact match to custom basis formulas and CLR invariants
  for (d in seq_along(params)) {
    p <- params[[d]]
    expected_mu <- (XB %*% p$beta) %*% t(H_custom)
    expect_equal(unname(res_custom[[d]]$mu_clr), unname(expected_mu), tolerance = 1e-12)
    expect_equal(unname(rowSums(res_custom[[d]]$mu_clr)), c(0, 0), tolerance = 1e-12)

    expected_S <- exp(2 * p$alpha_shift[1L]) * (H_custom %*% expm::expm(p$tV[[1L]]) %*% t(H_custom))
    expect_equal(unname(res_custom[[d]]$Sigma_clr[[1L]]), unname(expected_S), tolerance = 1e-12)
    expect_equal(unname(rowSums(res_custom[[d]]$Sigma_clr[[1L]])), rep(0, M), tolerance = 1e-12)
  }
})

test_that("sccomp2_apply_design deduplicates identical XC and (XA, XC) rows without precision loss", {
  # Exact IEEE-754 deduplication handles -0.0 == +0.0 and separates 1e-15 differences
  eps <- 1e-15
  mat_test <- rbind(
    c(1.0, 0.0),
    c(1.0, -0.0),
    c(1.0, 1.0),
    c(1.0, 1.0 + eps),
    c(1.0, 0.0)
  )
  dedup <- .sccomp2_unique_row_index(mat_test)
  expect_identical(nrow(dedup$unique_rows), 3L)
  expect_identical(dedup$row_map, c(1L, 1L, 2L, 3L, 1L))

  # Repeated XC rows with varying XA match row-by-row calculation exactly
  M <- 4L
  syn <- make_synthetic_lnm_draws(
    n_iter = 2L, n_chains = 1L,
    A = 2L, B = 1L, C = 2L, M = M,
    seed = 707L
  )
  params <- sccomp2_extract_parameters(syn$draws_df)

  XA <- rbind(c(1, 0), c(1, 0), c(1, 0.5), c(1, 1.0), c(1, 0.5), c(1, 1.0))
  XC <- rbind(c(1, 0), c(1, 0), c(1, 0),   c(1, 1.0), c(1, 0),   c(1, 1.0))
  res_batch <- sccomp2_apply_design(params, XA = XA, XC = XC)

  for (n in seq_len(nrow(XA))) {
    res_single <- sccomp2_apply_design(
      params,
      XA = XA[n, , drop = FALSE],
      XC = XC[n, , drop = FALSE]
    )
    for (d in seq_along(params)) {
      expect_identical(res_batch[[d]]$Sigma_clr[[n]], res_single[[d]]$Sigma_clr[[1L]])
      expect_identical(res_batch[[d]]$variability_scale[[n]], res_single[[d]]$variability_scale[[1L]])
      expect_identical(res_batch[[d]]$log_vcov_lower[[n]], res_single[[d]]$log_vcov_lower[[1L]])
    }
  }
})

test_that("log_vcov_lower packing matches Stan subdiagonal order (not lower.tri)", {
  # Explicit 3 x 3 matrix: D = 3, packed length = 6
  # Stan offdiag order by subdiagonals: (2,1), (3,2), (3,1)
  # NOT column-major lower.tri which would be (2,1), (3,1), (3,2)
  mat <- matrix(
    c(
      1.1, 0.2, 0.4,
      0.2, -0.5, 0.3,
      0.4, 0.3, -0.6
    ),
    nrow = 3L, ncol = 3L, byrow = TRUE
  )
  packed <- .sccomp2_vectors_from_sym_matrix(mat)
  expect_equal(packed, c(1.1, -0.5, -0.6, 0.2, 0.3, 0.4), tolerance = 1e-15)
  expect_false(identical(
    packed[4:6],
    mat[lower.tri(mat)] # column-major lower.tri: (2,1)=0.2, (3,1)=0.4, (3,2)=0.3
  ))
  expect_equal(
    sccomp2_sym_matrix_from_vectors(packed[1:3], packed[4:6]),
    mat,
    tolerance = 1e-15
  )

  # End-to-end: design-applied packing uses the same order as extract's reconstruction
  D <- 3L
  C <- 2L
  diag_tV <- rbind(c(0.2, -0.1, -0.1), c(-0.3, 0.4, -0.1))
  # offdiag length = 3 for D = 3; fill known Stan-order values
  offdiag_tV <- rbind(c(0.15, -0.05, 0.25), c(0.05, 0.10, -0.20))
  tV <- sccomp2_reconstruct_log_vcov(diag_tV, offdiag_tV)
  params <- list(list(
    alpha_shift = 0,
    beta = matrix(0, nrow = 1L, ncol = D),
    tV = tV
  ))
  attr(params, "draw_metadata") <- tibble::tibble(.chain = 1L, .iteration = 1L, .draw = 1L)

  XC <- rbind(c(1, 0), c(0, 1), c(0.5, 0.5))
  res <- sccomp2_apply_design(params, XC = XC)

  for (n in seq_len(3L)) {
    log_V_n <- XC[n, 1L] * tV[[1L]] + XC[n, 2L] * tV[[2L]]
    expect_equal(
      res[[1L]]$log_vcov_lower[[n]],
      .sccomp2_vectors_from_sym_matrix(log_V_n),
      tolerance = 1e-12
    )
  }
  # First design row equals packed diag_tV[1,] + offdiag_tV[1,]
  expect_equal(
    res[[1L]]$log_vcov_lower[[1L]],
    c(diag_tV[1L, ], offdiag_tV[1L, ]),
    tolerance = 1e-12
  )
})

test_that("sccomp2_apply_design validates arguments and error conditions clearly", {
  syn <- make_synthetic_lnm_draws(
    n_iter = 2L, n_chains = 1L,
    A = 2L, B = 3L, C = 2L, M = 4L,
    seed = 708L
  )
  params <- sccomp2_extract_parameters(syn$draws_df)
  XB <- matrix(1, nrow = 2L, ncol = 3L)
  XA <- matrix(1, nrow = 2L, ncol = 2L)
  XC <- matrix(1, nrow = 2L, ncol = 2L)

  # Invalid params
  expect_error(sccomp2_apply_design(list(), XB = XB), "non-empty list")
  expect_error(sccomp2_apply_design(data.frame(a = 1), XB = XB), "non-empty list")
  expect_error(sccomp2_apply_design(list("bad"), XB = XB), "named list")

  # No designs supplied
  expect_error(sccomp2_apply_design(params), "at least one design matrix")

  # Non-matrix / non-numeric / empty / non-finite designs
  expect_error(sccomp2_apply_design(params, XB = c(1, 2, 3)), "numeric matrix")
  expect_error(sccomp2_apply_design(params, XB = matrix("a", 2L, 3L)), "numeric matrix")
  expect_error(sccomp2_apply_design(params, XB = matrix(numeric(0), 0L, 3L)), "at least 1 row")
  XB_na <- XB; XB_na[1L, 1L] <- NA_real_
  expect_error(sccomp2_apply_design(params, XB = XB_na), "finite")
  XC_inf <- XC; XC_inf[1L, 1L] <- Inf
  expect_error(sccomp2_apply_design(params, XC = XC_inf), "finite")

  # Row count mismatch across designs
  expect_error(
    sccomp2_apply_design(params, XB = XB, XA = matrix(1, nrow = 3L, ncol = 2L)),
    "same number of rows"
  )

  # Column count mismatches vs parameter dimensions
  expect_error(sccomp2_apply_design(params, XB = matrix(1, 2L, 2L)), "nrow\\(beta\\)")
  expect_error(sccomp2_apply_design(params, XA = matrix(1, 2L, 3L)), "length\\(alpha_shift\\)")
  expect_error(sccomp2_apply_design(params, XC = matrix(1, 2L, 1L)), "length\\(tV\\)")

  # Random-effect design passed when RE parameters absent
  expect_error(
    sccomp2_apply_design(params, XB = XB, XBR = matrix(1, 2L, 2L)),
    "beta_random"
  )
  expect_error(
    sccomp2_apply_design(params, XB = XB, XBR2 = matrix(1, 2L, 2L)),
    "beta_random_2"
  )

  # Invalid basis and cell_groups
  expect_error(
    sccomp2_apply_design(params, XB = XB, basis = matrix(1, 3L, 3L)),
    "dimension 4 x 3"
  )
  expect_error(
    sccomp2_apply_design(params, XB = XB, basis = matrix(NA_real_, 4L, 3L)),
    "finite numeric matrix"
  )
  expect_error(
    sccomp2_apply_design(params, XB = XB, cell_groups = c("a", "b")),
    "length 4"
  )
  expect_error(
    sccomp2_apply_design(params, XB = XB, cell_groups = c("a", "b", "c", NA_character_)),
    "without NAs"
  )
})
