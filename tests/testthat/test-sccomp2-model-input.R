test_that("sccomp2_data_spread_to_model_input preserves sample column for rownames on non-rectangular RE data", {
  # Sparse (non-rectangular) counts with custom column names and random effect
  df <- tibble::tibble(
    sample_id = c(
      "s1", "s1", "s1",
      "s2", "s2",
      "s3", "s3", "s3", "s3",
      "s4", "s4", "s4"
    ),
    cell_type_unified_ensemble = c(
      "t_cell", "b_cell", "mono",
      "t_cell", "nk",
      "t_cell", "b_cell", "mono", "nk",
      "b_cell", "mono", "nk"
    ),
    disease = c(
      "tumor", "tumor", "tumor",
      "tumor", "tumor",
      "normal", "normal", "normal", "normal",
      "normal", "normal", "normal"
    ),
    dataset_id = c(
      "d1", "d1", "d1",
      "d2", "d2",
      "d1", "d1", "d1", "d1",
      "d2", "d2", "d2"
    ),
    count = as.integer(c(10, 5, 2, 8, 3, 12, 6, 4, 1, 7, 9, 2))
  )

  formula_composition <- ~ disease + (1 | dataset_id)
  formula_variability <- ~ disease
  formula_correlation <- ~ disease
  .sample <- as.symbol("sample_id")
  .cell_group <- as.symbol("cell_type_unified_ensemble")
  .count <- as.symbol("count")

  expect_warning(
    df_rect <- df |>
      make_rectangular_data(!!.sample, !!.cell_group, !!.count, formula_composition),
    "does not have the same number of `cell_type_unified_ensemble`, for all `sample_id`"
  )

  re_elements <- parse_formula_random_effect(formula_composition)
  grouping_cols <- re_elements |> dplyr::pull(grouping) |> unique()
  formula_union <- sccomp2_formula_union(
    formula_composition, formula_variability, formula_correlation
  )

  data_spread <- df_rect |>
    data_to_spread(formula_union, !!.sample, !!.cell_group, !!.count, grouping_cols) |>
    check_if_sample_is_a_unique_identifier(!!.sample)

  model_input <- sccomp2_data_spread_to_model_input(
    data_spread = data_spread,
    formula_composition = formula_composition,
    formula_variability = formula_variability,
    formula_correlation = formula_correlation,
    .sample = !!.sample,
    random_effect_elements = re_elements
  )

  expect_false(model_input$is_proportion)
  expect_equal(model_input$N, 4L)
  expect_equal(model_input$M, 4L)
  expect_equal(dim(model_input$y), c(4L, 4L))
  expect_equal(rownames(model_input$y), model_input$sample_names)
  expect_setequal(rownames(model_input$y), c("s1", "s2", "s3", "s4"))
  expect_false("sample_id" %in% colnames(model_input$y))
  expect_setequal(colnames(model_input$y), c("t_cell", "b_cell", "mono", "nk"))

  # Missing sample/cell-group pairs are filled with 0; observed counts preserved
  expect_equal(unname(model_input$y["s1", "nk"]), 0L)
  expect_equal(unname(model_input$y["s2", "b_cell"]), 0L)
  expect_equal(unname(model_input$y["s2", "mono"]), 0L)
  expect_equal(unname(model_input$y["s4", "t_cell"]), 0L)
  expect_equal(unname(model_input$y["s1", "t_cell"]), 10L)
  expect_equal(unname(model_input$y["s3", "mono"]), 4L)

  # Random-effect and fixed-effect design indices align with sample_names
  expect_equal(model_input$n_groups_B, c(2L, 0L))
  expect_equal(dim(model_input$Xn_to_XQ), c(4L, 5L))
  expect_false(anyNA(model_input$Xn_to_XQ))
})

test_that("sccomp2_data_spread_to_model_input works without random effects and for proportions", {
  df <- tibble::tibble(
    my_sample = rep(c("a", "b", "c", "d"), each = 3),
    my_group = rep(c("g1", "g2", "g3"), times = 4),
    cond = rep(c("ctrl", "trt"), each = 6),
    prop = c(0.2, 0.3, 0.5, 0.25, 0.25, 0.5, 0.4, 0.4, 0.2, 0.5, 0.3, 0.2),
    random_effect = "1"
  )

  re_elements <- parse_formula_random_effect(~ cond)
  data_spread <- df |>
    data_to_spread(~ cond, my_sample, my_group, prop, "random_effect") |>
    check_if_sample_is_a_unique_identifier(my_sample)

  model_input <- sccomp2_data_spread_to_model_input(
    data_spread = data_spread,
    formula_composition = ~ cond,
    formula_variability = ~ 1,
    formula_correlation = ~ 1,
    .sample = my_sample,
    random_effect_elements = re_elements
  )

  expect_true(model_input$is_proportion)
  expect_equal(model_input$N, 4L)
  expect_equal(model_input$M, 3L)
  expect_equal(dim(model_input$y), c(0L, 3L))
  expect_equal(dim(model_input$y_proportion), c(4L, 3L))
  expect_setequal(rownames(model_input$y_proportion), c("a", "b", "c", "d"))
  expect_setequal(colnames(model_input$y_proportion), c("g1", "g2", "g3"))

  # Student-t toggles default to all-normal; nu present but unused
  expect_identical(model_input$use_student_t, c(0L, 0L, 0L, 0L, 0L))
  expect_equal(model_input$prior_student_nu, c(3, 3, 3, 3, 3))
})

test_that("sccomp2_data_spread_to_model_input accepts Student-t prior overrides", {
  df <- tibble::tibble(
    my_sample = rep(c("a", "b", "c", "d"), each = 3),
    my_group = rep(c("g1", "g2", "g3"), times = 4),
    cond = rep(c("ctrl", "trt"), each = 6),
    count = as.integer(c(2, 3, 5, 4, 4, 2, 6, 3, 1, 5, 2, 3)),
    random_effect = "1"
  )

  re_elements <- parse_formula_random_effect(~ cond)
  data_spread <- df |>
    data_to_spread(~ cond, my_sample, my_group, count, "random_effect") |>
    check_if_sample_is_a_unique_identifier(my_sample)

  model_input <- sccomp2_data_spread_to_model_input(
    data_spread = data_spread,
    formula_composition = ~ cond,
    formula_variability = ~ 1,
    formula_correlation = ~ 1,
    .sample = my_sample,
    random_effect_elements = re_elements,
    prior = list(
      # slots: A, B, C diag, C offdiag, RE sigma_raw
      use_student_t = c(1, 0, 1, 0, 1),
      prior_student_nu = c(5, 3, 7, 3, 4)
    )
  )

  expect_identical(model_input$use_student_t, c(1L, 0L, 1L, 0L, 1L))
  expect_equal(model_input$prior_student_nu, c(5, 3, 7, 3, 4))
})

test_that("sccomp2_normalise_student_t_priors validates slot vectors", {
  ok <- sccomp2_default_priors(A = 1L, B = 1L, C = 1L, M = 3L)
  expect_identical(
    sccomp2_normalise_student_t_priors(ok)$use_student_t,
    c(0L, 0L, 0L, 0L, 0L)
  )

  bad_use <- ok
  bad_use$use_student_t <- c(1, 2, 0, 0, 0)
  expect_error(sccomp2_normalise_student_t_priors(bad_use), "use_student_t")

  bad_len <- ok
  bad_len$use_student_t <- c(0L, 0L, 0L, 0L)
  expect_error(sccomp2_normalise_student_t_priors(bad_len), "use_student_t")

  bad_nu <- ok
  bad_nu$prior_student_nu <- c(3, 0, 3, 3, 3)
  expect_error(sccomp2_normalise_student_t_priors(bad_nu), "prior_student_nu")
})
