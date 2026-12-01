testthat::test_that("recensor_sim_rpsftm modifies the control arm only", {
  args <- list(
    nsim = 2L, n = 200L, shape = 1.5, scale = exp(6.3169), gamma = 0.001,
    tfmin = 407.5, tfmax = 407.5, psi = log(0.5) / 1.5, omega = 0,
    pswitch = 0, a = 2, b = 4, low_psi = -5, hi_psi = 5,
    admin_recensor_only = TRUE, autoswitch = TRUE, boot = FALSE,
    n_boot = 10L, seed = 314159L)

  for (recensor_type in 0:3) {
    args$recensor_type <- recensor_type
    unmodified <- do.call(
      recensor_sim_rpsftm, c(args, list(treat_modifier = 1)))
    modified <- do.call(
      recensor_sim_rpsftm, c(args, list(treat_modifier = 0.5)))

    testthat::expect_true(all(is.finite(unmodified$psi_est)))
    testthat::expect_equal(modified, unmodified, tolerance = 1e-12)
  }

  args$pswitch <- 0.7
  args$recensor_type <- 0L
  unmodified <- do.call(
    recensor_sim_rpsftm, c(args, list(treat_modifier = 1)))
  modified <- do.call(
    recensor_sim_rpsftm, c(args, list(treat_modifier = 0.5)))

  testthat::expect_false(isTRUE(all.equal(
    modified$psi_est, unmodified$psi_est, tolerance = 1e-5)))
})

testthat::test_that("recensor_sim_rpsftm requires a positive finite modifier", {
  for (modifier in c(0, -1, Inf, NaN)) {
    testthat::expect_error(
      recensor_sim_rpsftm(treat_modifier = modifier),
      "treat_modifier must be positive", fixed = TRUE)
  }
})
