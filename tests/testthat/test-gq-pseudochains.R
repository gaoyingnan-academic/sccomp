test_that("sccomp_pseudochain_chunk_sizes handles remainders without dropping draws", {
  expect_equal(sccomp_pseudochain_chunk_sizes(20L, 4L), rep(5L, 4L))
  # User-style: 2 chains × 1000 → 20 pseudo-chains of 100
  expect_equal(sccomp_pseudochain_chunk_sizes(2000L, 20L), rep(100L, 20L))

  sizes <- sccomp_pseudochain_chunk_sizes(1000L, 7L)
  expect_equal(sum(sizes), 1000L)
  expect_equal(length(sizes), 7L)
  expect_true(max(sizes) - min(sizes) <= 1L)
  expect_equal(sizes[1: (1000L %% 7L)], rep(1000L %/% 7L + 1L, 1000L %% 7L))

  # More requested chains than draws → one draw per chain
  expect_equal(sccomp_pseudochain_chunk_sizes(3L, 10L), rep(1L, 3L))

  expect_error(sccomp_pseudochain_chunk_sizes(0L, 2L))
  expect_error(sccomp_pseudochain_chunk_sizes(10L, 0L))
})

test_that("sccomp_plan_pseudochains maps flat indices invertibly", {
  skip_if_not_installed("posterior")

  # 2 chains × 5 iterations
  arr <- array(
    seq_len(20),
    dim = c(5, 2, 2),
    dimnames = list(iteration = NULL, chain = NULL, variable = c("a", "b"))
  )
  draws <- posterior::as_draws_array(arr)

  plan <- sccomp_plan_pseudochains(draws, n_pseudochains = 4L)
  expect_equal(plan$n_draws, 10L)
  expect_equal(plan$n_pseudochains, 4L)
  expect_equal(sum(plan$chunk_sizes), 10L)
  expect_equal(plan$chunk_sizes, c(3L, 3L, 2L, 2L))

  # Every original draw appears once
  expect_equal(sort(plan$mapping$.draw), seq_len(10L))
  expect_equal(nrow(unique(plan$mapping[, c("pseudo_chain", "pseudo_iteration")])), 10L)

  # Chain-major flattening: first five flat rows are chain 1
  expect_equal(plan$mapping$.chain[1:5], rep(1L, 5L))
  expect_equal(plan$mapping$.chain[6:10], rep(2L, 5L))
})

test_that("sccomp_map_gq_to_original_chains restores chain identity", {
  skip_if_not_installed("posterior")

  arr <- array(
    seq_len(20),
    dim = c(5, 2, 2),
    dimnames = list(iteration = NULL, chain = NULL, variable = c("theta", "mu"))
  )
  draws <- posterior::as_draws_array(arr)
  plan <- sccomp_plan_pseudochains(draws, n_pseudochains = 4L)

  # Fake GQ draws labelled by pseudo-chain coordinates, carrying a known marker
  gq_rows <- lapply(seq_len(nrow(plan$mapping)), function(i) {
    data.frame(
      .chain = plan$mapping$pseudo_chain[i],
      .iteration = plan$mapping$pseudo_iteration[i],
      .draw = i,
      sim_y = plan$mapping$.draw[i] * 10,
      stringsAsFactors = FALSE
    )
  })
  gq_df <- posterior::as_draws_df(do.call(rbind, gq_rows))

  restored <- sccomp_map_gq_to_original_chains(gq_df, plan, format = "draws_df")
  expect_equal(as.integer(restored$.chain), plan$mapping$.chain[order(plan$mapping$.chain, plan$mapping$.iteration)])
  expect_equal(nrow(restored), 10L)
  expect_equal(posterior::nchains(restored), 2L)

  # Marker tracks original .draw
  restored_ordered <- restored[order(restored$.draw), ]
  expect_equal(as.numeric(restored_ordered$sim_y), seq_len(10L) * 10)
})

test_that("matrix draws with n_chains build a consistent plan", {
  mat <- matrix(
    rnorm(40),
    nrow = 20,
    ncol = 2,
    dimnames = list(NULL, c("beta[1]", "beta[2]"))
  )
  plan <- sccomp_plan_pseudochains(mat, n_pseudochains = 5L, n_chains = 2L)
  expect_equal(plan$n_original_chains, 2L)
  expect_equal(plan$n_pseudochains, 5L)
  expect_equal(sum(plan$chunk_sizes), 20L)
  expect_true(max(plan$chunk_sizes) - min(plan$chunk_sizes) <= 1L)
})

test_that("pass-through when n_pseudochains <= n_chains; split only if cores > chains", {
  skip_if_not_installed("posterior")

  # 4 chains × 10 iterations
  arr4 <- array(
    seq_len(80),
    dim = c(10, 4, 2),
    dimnames = list(iteration = NULL, chain = NULL, variable = c("a", "b"))
  )
  draws4 <- posterior::as_draws_array(arr4)

  # 2 cores, 4 chains → pass-through (do not merge into 2 pseudo-chains)
  expect_true(.sccomp_should_pass_through_pseudochains(2L, 4L))
  expect_equal(min(4L, 2L), 2L) # parallel_chains cap when n_chains > cores

  # Equal → pass-through
  expect_true(.sccomp_should_pass_through_pseudochains(4L, 4L))

  # More cores than chains → split
  expect_false(.sccomp_should_pass_through_pseudochains(8L, 4L))

  # 2-chain draws: equal plan still maps 1:1
  arr2 <- array(
    seq_len(40),
    dim = c(10, 2, 2),
    dimnames = list(iteration = NULL, chain = NULL, variable = c("a", "b"))
  )
  draws2 <- posterior::as_draws_array(arr2)
  equal_plan <- sccomp_plan_pseudochains(draws2, n_pseudochains = 2L)
  expect_true(.sccomp_is_identity_pseudochain_plan(equal_plan))
  expect_equal(equal_plan$mapping$pseudo_chain, equal_plan$mapping$.chain)
  expect_equal(equal_plan$mapping$pseudo_iteration, equal_plan$mapping$.iteration)

  split_plan <- sccomp_plan_pseudochains(draws2, n_pseudochains = 4L)
  expect_false(.sccomp_should_pass_through_pseudochains(
    split_plan$n_pseudochains,
    split_plan$n_original_chains
  ))
})
