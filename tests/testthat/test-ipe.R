library(dplyr, warn.conflicts = FALSE)
library(survival)

testthat::test_that("ipe: treatment modifier applies only to control", {
  data1 <- transform(
    immdef, rx = ifelse(imm == 1, 0.75, 1 - xoyrs / progyrs))
  modifier <- 0.5
  configurations <- expand.grid(recensor = c(FALSE, TRUE),
                                root_finding = c("brent", "bisection"),
                                stringsAsFactors = FALSE)
  reference_data <- function(data, psi, recensor, untreated) {
    acceleration <- exp(psi * ifelse(data$imm == 0, modifier, 1))
    if (untreated) {
      counterfactual <- data$progyrs * (
        1 - data$rx + data$rx * acceleration)
    } else {
      counterfactual <- data$progyrs * ifelse(
        data$imm == 0, 1 - data$rx + data$rx * acceleration,
        data$rx + (1 - data$rx) / acceleration)
      acceleration <- ifelse(data$imm == 0, acceleration, 1 / acceleration)
    }
    censor <- if (recensor) data$censyrs * pmin(1, acceleration) else Inf
    data.frame(t_star = pmin(counterfactual, censor),
               d_star = ifelse(censor < counterfactual, 0, data$prog),
               imm = data$imm)
  }

  for (index in seq_len(nrow(configurations))) {
    recensor <- configurations$recensor[index]
    root_finding <- configurations$root_finding[index]
    fit <- ipe(
      data1, id = "id", time = "progyrs", event = "prog", treat = "imm",
      rx = "rx", censor_time = "censyrs", treat_modifier = modifier,
      recensor = recensor, root_finding = root_finding, tol = 1e-8)

    testthat::expect_false(fit$psimissing)
    for (frame in c("Sstar", "data_aft", "data_outcome")) {
      observed <- fit[[frame]]
      original <- data1[match(observed$id, data1$id), ]
      expected <- reference_data(original, fit$psi, recensor, frame == "Sstar")
      testthat::expect_equal(observed$t_star, expected$t_star)
      testthat::expect_equal(observed$d_star, expected$d_star)
    }

    objective <- function(psi) {
      aft_data <- reference_data(data1, psi, recensor, FALSE)
      reference <- survreg(Surv(t_star, d_star) ~ imm,
                           data = aft_data, dist = "weibull")
      -unname(coef(reference)["imm"]) - psi
    }
    # Recensoring can make the fixed-point objective discontinuous.
    testthat::expect_gte(objective(fit$psi - 1e-5), 0)
    testthat::expect_lte(objective(fit$psi + 1e-5), 0)

    if (!recensor && root_finding == "brent") {
      rpsftm_fit <- rpsftm(
        data1, id = "id", time = "progyrs", event = "prog", treat = "imm",
        rx = "rx", censor_time = "censyrs", treat_modifier = modifier,
        recensor = FALSE, psi_test = "lifereg", gridsearch = FALSE,
        n_eval_z = 21, tol = 1e-8)
      testthat::expect_equal(fit$psi, rpsftm_fit$psi, tolerance = 1e-5)
      positional_fit <- ipe(
        data1, "id", "", "progyrs", "prog", "imm", "rx", "censyrs",
        "", "weibull", TRUE, -2, 2, modifier, FALSE, tol = 1e-8)
      testthat::expect_equal(positional_fit$psi, fit$psi)
      testthat::expect_equal(positional_fit$data_outcome, fit$data_outcome)
      cpp_fit <- ipecpp(
        data1, "id", "", "progyrs", "prog", "imm", "rx", "censyrs",
        "", "weibull", TRUE, -2, 2, modifier, FALSE, tol = 1e-8)
      testthat::expect_equal(cpp_fit$psi, fit$psi)
      testthat::expect_equal(cpp_fit$hr, fit$hr)
    }
  }

  data_with_dropouts <- data1
  dropouts <- data1$prog == 0 & data1$id %% 2 == 0
  data_with_dropouts$censyrs[dropouts] <- data1$censyrs[dropouts] + 3
  dropout_fit <- ipe(
    data_with_dropouts, id = "id", time = "progyrs", event = "prog",
    treat = "imm", rx = "rx", censor_time = "censyrs",
    treat_modifier = modifier, recensor = TRUE, admin_recensor_only = FALSE)
  testthat::expect_false(dropout_fit$psimissing)
  for (frame in c("Sstar", "data_aft", "data_outcome")) {
    observed <- dropout_fit[[frame]]
    original <- data_with_dropouts[match(observed$id, data_with_dropouts$id), ]
    administrative <- reference_data(
      original, dropout_fit$psi, TRUE, frame == "Sstar")
    original$censyrs <- ifelse(original$prog == 0,
                               original$progyrs, original$censyrs)
    expected <- reference_data(
      original, dropout_fit$psi, TRUE, frame == "Sstar")
    testthat::expect_true(any(abs(expected$t_star - administrative$t_star) > 1e-8))
    testthat::expect_equal(observed$t_star, expected$t_star)
    testthat::expect_equal(observed$d_star, expected$d_star)
  }

  description <- summary(dropout_fit)$reporting$information[2]
  testthat::expect_match(description, "e^{k_i\\psi}", fixed = TRUE)
  testthat::expect_match(
    description, "modifier k_i is 0.5 for participants randomized to control",
    fixed = TRUE)
  testthat::expect_match(description, "time ratio in the active arm", fixed = TRUE)
  testthat::expect_error(
    ipe(data1, treat_modifier_control_only = TRUE), "unused argument")
})

testthat::test_that("ipe: control-only modifier is used in bootstrap fits", {
  data1 <- transform(immdef, rx = ifelse(imm == 1, 0.75, 0))
  fit <- function(modifier) {
    ipe(
      data1, id = "id", time = "progyrs", event = "prog", treat = "imm",
      rx = "rx", censor_time = "censyrs", treat_modifier = modifier,
      recensor = FALSE, low_psi = -4, hi_psi = 4, tol = 1e-8,
      boot = TRUE, n_boot = 100, seed = 123, nthreads = 1)
  }
  modified <- fit(0.5)
  unmodified <- fit(1)
  testthat::expect_false(modified$psimissing)
  testthat::expect_false(unmodified$psimissing)
  testthat::expect_identical(modified$fail_boots, unmodified$fail_boots)
  ok <- !as.logical(modified$fail_boots)
  testthat::expect_gt(sum(ok), 1L)
  testthat::expect_equal(modified$psi, unmodified$psi)
  testthat::expect_equal(modified$psi_boots[ok], unmodified$psi_boots[ok])
  testthat::expect_equal(modified$hr_boots[ok], unmodified$hr_boots[ok])
  testthat::expect_equal(modified$psi_CI, unmodified$psi_CI)
  testthat::expect_equal(modified$hr_CI, unmodified$hr_CI)
})

testthat::test_that("ipe: control to active switch", {
  data1 <- immdef %>% mutate(rx = 1-xoyrs/progyrs)
  
  fit1 <- ipe(
    data1, id = "id", time = "progyrs", event = "prog", treat = "imm", 
    rx = "rx", censor_time = "censyrs", aft_dist = "weibull",
    boot = FALSE)
  testthat::expect_identical(fit1$pvalue_type, "ITT log-rank")
  testthat::expect_identical(fit1$hr_CI_type, "ITT log-rank p-value")
  testthat::expect_identical(fit1$psi_CI_type, "ITT log-rank p-value")
  fit_output <- capture.output(print(fit1))
  testthat::expect_true(any(grepl(
    "P-value (ITT log-rank)", fit_output, fixed = TRUE)))
  testthat::expect_true(any(grepl(
    "Hazard ratio (HR; ITT log-rank p-value)", fit_output, fixed = TRUE)))
  
  # log-rank for ITT
  fit_lr <- survdiff(Surv(progyrs, prog) ~ imm, data = data1)
  z_lr <- sqrt(fit_lr$chisq)
  if (fit_lr$obs[2] < fit_lr$exp[2]) z_lr <- -z_lr
  
  f <- function(psi) {
    data1 %>%
      filter(imm == 0) %>%
      mutate(u_star = xoyrs + (progyrs - xoyrs)*exp(psi),
             c_star = pmin(censyrs, censyrs*exp(psi)),
             t_star = pmin(u_star, c_star),
             d_star = ifelse(c_star < u_star, 0, prog)) %>%
      select(-c("u_star", "c_star")) %>%
      bind_rows(data1 %>%
                  filter(imm == 1) %>%
                  mutate(t_star = progyrs, 
                         d_star = prog))
  }
  
  g <- function(psi) {
    data2 <- f(psi)
    fit_aft <- survreg(Surv(t_star, d_star) ~ imm, 
                       data = data2, dist = "weibull")
    -fit_aft$coefficients[2] - psi
  }
  
  # psi based on AFT model
  psi <- uniroot(g, c(-2,2), tol = 1e-6)$root
  
  data2 <- f(psi)
  fit <- coxph(Surv(t_star, d_star) ~ imm, data = data2)
  beta <- as.numeric(fit$coefficients[1])
  se <- beta/z_lr
  
  zcrit <- qnorm(0.975)
  hr1 <- exp(c(beta, beta - zcrit*se, beta + zcrit*se))
  testthat::expect_equal(hr1, c(fit1$hr, fit1$hr_CI))
  
  plots <- plot(fit1, show_hr = FALSE, show_risk = FALSE)
  testthat::expect_named(plots, c("p_res", "p_kmstar", "p_km"))
  testthat::expect_s3_class(plots$p_kmstar, "ggplot")
  testthat::expect_equal(nrow(plots$p_kmstar$data), nrow(fit1$kmstar))
  
  s <- summary(fit1)
  testthat::expect_match(
    s$reporting$information[3],
    "Residual plots from plot(object) are helpful for model diagnostics",
    fixed = TRUE)
  testthat::expect_match(
    tail(s$reporting$information, 1),
    "Use adjusted data and parametric survival models for extrapolation.",
    fixed = TRUE)
  included <- s$model_missingness
  included <- included[included$model == "Outcome" &
                         included$predictor == "Included in model", ]
  subjects <- unique(fit1$data_outcome[, c(fit1$settings$id, fit1$settings$treat)])
  expected <- table(as.character(subjects[[fit1$settings$treat]]))
  testthat::expect_equal(included$n,
                         as.integer(expected[included[[fit1$settings$treat]]]))
  testthat::expect_false(any(grepl(
    "Model covariate missingness (subjects)",
    capture.output(print(s)), fixed = TRUE)))
  testthat::expect_s3_class(s, "summary.ipe")
  testthat::expect_true(is.call(fit1$call))
  testthat::expect_identical(s$call, fit1$call)
  testthat::expect_equal(
    s$estimates$estimate,
    c(fit1$psi, exp(-fit1$psi))
  )
  testthat::expect_equal(nrow(s$population), 2L)
  testthat::expect_true(all(c(
    "estimates", "aft_estimates", "outcome_estimates", "reporting"
  ) %in% names(s)))
  testthat::expect_identical(s$reporting$item, paste0("IPE", 1:8))
  testthat::expect_identical(
    names(s$outcome_estimates),
    c("param", "coef", "exp(coef)", "se(coef)", "z", "p")
  )
  testthat::expect_identical(
    names(s$aft_estimates),
    c("param", "coef", "exp(coef)", "se(coef)", "z", "p")
  )
  testthat::expect_match(
    s$reporting$information[2],
    "e^{-\\psi} representing the causal survival time ratio",
    fixed = TRUE
  )
  testthat::expect_match(
    s$reporting$information[2],
    paste0("plausibility of the structural model should be justified using ",
           "clinical and scientific evidence"),
    fixed = TRUE
  )
  testthat::expect_match(s$reporting$information[2], fit1$settings$rx)
  testthat::expect_match(
    s$reporting$information[3], "baseline covariates: None\\."
  )
  testthat::expect_match(s$reporting$information[5], "p_kmstar")
  testthat::expect_match(
    s$reporting$information[6], "stratification variables: None"
  )
  testthat::expect_match(s$reporting$information[6], "ties method: efron\\.")
  testthat::expect_identical(s$pvalue_type, "ITT log-rank")
  testthat::expect_null(s$bootstrap)
  
  printed <- capture.output(print(s))
  population_output <- printed[
    seq_len(match(TRUE, grepl("IPE reporting checklist", printed)) - 1L)
  ]
  population_pct <- unlist(lapply(
    s$population[grep("_pct$", names(s$population))],
    formatC, format = "f", digits = 1
  ))
  testthat::expect_true(all(vapply(
    population_pct,
    function(value) any(grepl(value, population_output, fixed = TRUE)),
    logical(1)
  )))
  fixed_precision <- capture.output(print(s, digits = 1))
  testthat::expect_true(all(vapply(
    unlist(s$estimates[c("estimate", "lower", "upper")]),
    function(value) any(grepl(
      formatC(value, format = "f", digits = 3), fixed_precision, fixed = TRUE
    )), logical(1)
  )))
  formatted_pvalue <- ifelse(
    s$pvalue < 1e-4, "<.0001",
    ifelse(s$pvalue > 0.9999, ">.9999",
           formatC(s$pvalue, format = "f", digits = 4))
  )
  testthat::expect_true(any(grepl(
    paste0("P-value (", s$pvalue_type, "): ", formatted_pvalue),
    fixed_precision, fixed = TRUE
  )))
  hr_ci <- paste0(
    formatC(fit1$hr, format = "f", digits = 3), " (",
    formatC(fit1$hr_CI[1], format = "f", digits = 3), ", ",
    formatC(fit1$hr_CI[2], format = "f", digits = 3), ")"
  )
  testthat::expect_true(any(grepl(hr_ci, printed, fixed = TRUE)))
  testthat::expect_true(any(grepl(
    "CI type: ITT log-rank p-value", printed, fixed = TRUE)))
  testthat::expect_true(any(grepl("IPE reporting checklist", printed)))
  headings <- c("Analysis population", "IPE1:", "IPE3:",
                "AFT model parameter estimates", "IPE4:",
                "Causal parameter estimates (", "IPE6:",
                "Outcome model parameter estimates")
  heading_positions <- vapply(headings, function(heading) {
    match(TRUE, grepl(heading, printed, fixed = TRUE))
  }, integer(1))
  testthat::expect_true(all(diff(heading_positions) > 0L))
  testthat::expect_true(
    match(TRUE, grepl("Adjusted hazard ratio", printed, fixed = TRUE)) >
      match(TRUE, grepl("IPE6:", printed, fixed = TRUE))
  )
  format_pvalue <- function(value) {
    ifelse(value < 1e-4, "<.0001",
           ifelse(value > 0.9999, ">.9999",
                  formatC(value, format = "f", digits = 4)))
  }
  testthat::expect_true(all(vapply(
    unlist(s$aft_estimates[c("coef", "exp(coef)", "se(coef)")]),
    function(value) any(grepl(formatC(value, format = "f", digits = 4), printed,
                              fixed = TRUE)), logical(1)
  )))
  testthat::expect_true(all(vapply(
    unlist(s$outcome_estimates[c("coef", "exp(coef)", "se(coef)")]),
    function(value) any(grepl(formatC(value, format = "f", digits = 4), printed,
                              fixed = TRUE)), logical(1)
  )))
  for (estimates in list(s$aft_estimates, s$outcome_estimates)) {
    testthat::expect_true(all(vapply(estimates$z, function(value) {
      any(grepl(formatC(value, format = "f", digits = 3), printed, 
                fixed = TRUE))
    }, logical(1))))
    testthat::expect_true(all(vapply(estimates$p, function(value) {
      any(grepl(format_pvalue(value), printed, fixed = TRUE))
    }, logical(1))))
  }
  extreme_summary <- s
  extreme_summary$aft_estimates$p <- rep(
    c(0, 1), length.out = nrow(extreme_summary$aft_estimates)
  )
  extreme_summary$outcome_estimates$p <- rep(
    c(0, 1), length.out = nrow(extreme_summary$outcome_estimates)
  )
  extreme_printed <- capture.output(print(extreme_summary))
  testthat::expect_true(any(grepl("<.0001", extreme_printed, fixed = TRUE)))
  testthat::expect_true(any(grepl(">.9999", extreme_printed, fixed = TRUE)))
})
