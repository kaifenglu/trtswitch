library(dplyr, warn.conflicts = FALSE)
library(survival)

testthat::test_that("model missingness counts distinct subjects and covariate unions", {
  data <- data.frame(id = c(1, 1, 2, 3, 4), treat = c(0, 0, 0, 0, 1),
                     first = c(NA, 1, NA, 1, 1),
                     second = c(NA, 1, 1, NA, 1))
  missingness <- summarize_missing_subjects(
    data, "id", "treat", c("first", "second"), "Outcome")
  control <- missingness[missingness$treat == "0", ]
  testthat::expect_identical(control$n, c(2L, 2L, 3L, 1L))
  testthat::expect_identical(control$total, rep(3L, 4))
  testthat::expect_equal(control$pct, 100 * c(2, 2, 3, 1) / 3)

  without_covariates <- summarize_missing_subjects(
    data, "id", "treat", "", "Outcome")
  testthat::expect_identical(without_covariates$n, c(0L, 3L, 0L, 1L))
  excluded <- summarize_missing_subjects(
    data, "id", "treat", "first", "Outcome", rep(FALSE, nrow(data)))
  testthat::expect_true(all(excluded$n == 0))
  testthat::expect_true(all(is.na(excluded$pct)))

  transformed <- summarize_missing_subjects(
    data, "id", "treat", c("I(first^2)", "factor(second)"), "Outcome")
  testthat::expect_identical(transformed$n, missingness$n)
})

testthat::test_that("all switching methods report model missingness and inclusion", {
  data <- data.frame(
    id = c("a", "a", "b", "c", "d", "e", "f", "g"),
    treat = factor(rep(c("Control", "Active"), each = 4),
                   levels = c("Active", "Control")),
    first = c(NA, 1, NA, 1, 1, 1, NA, 1),
    second = c(NA, 1, 1, NA, 1, NA, NA, 1),
    time = 1, event = 1, rx = 0.5, censor_time = 2,
    tstart = 0, tstop = 1, pd = 1, pd_time = 0,
    swtrt = 1, swtrt_time = 2)
  data <- data[c(5:8, 1:4), ]
  fitted <- data[complete.cases(data), ]
  settings <- list(
    data = data, id = "id", treat = "treat", stratum = "",
    time = "time", event = "event", rx = "rx", censor_time = "censor_time",
    tstart = "tstart", tstop = "tstop", pd = "pd", pd_time = "pd_time",
    swtrt = "swtrt", swtrt_time = "swtrt_time",
    base_cov = c("first", "second"), base2_cov = c("first", "second"),
    conf_cov = c("first", "second"), denominator = c("first", "second"),
    numerator = "first", stabilized_weights = TRUE,
    swtrt_control_only = FALSE, logistic_switching_model = TRUE,
    psi_test = "phreg")
  object <- list(
    settings = settings,
    event_summary = data.frame(treated = 0:1, treat = c("Control", "Active")),
    Sstar = fitted, data_outcome = fitted,
    data_switch = list(list(data = fitted)),
    data_nullcox = list(list(data = fitted)),
    data_logis = list(list(data = fitted)))
  for (method in c("rpsftm", "ipe", "tsesimp", "tsegest", "ipcw", "msm")) {
    class(object) <- method
    object$data_aft <- if (method == "ipe") fitted else list(list(data = fitted))
    missingness <- summarize_model_subjects(object)
    testthat::expect_identical(
      names(missingness), c("model", "treat", "predictor", "n", "total", "pct"))
    for (model in unique(missingness$model)) {
      testthat::expect_identical(
        unique(missingness$treat[missingness$model == model]),
        c("Control", "Active"))
    }
    outcome <- missingness[missingness$model == "Outcome", ]
    control <- outcome[outcome$treat == "Control", ]
    active <- outcome[outcome$treat == "Active", ]
    testthat::expect_identical(control$n, c(2L, 2L, 3L, 1L))
    testthat::expect_identical(active$n, c(1L, 2L, 2L, 2L))
    testthat::expect_identical(control$total, rep(3L, 4))
    testthat::expect_identical(active$total, rep(4L, 4))
    testthat::expect_equal(control$pct, 100 * c(2, 2, 3, 1) / 3)
    testthat::expect_equal(active$pct, c(25, 50, 50, 50))
    testthat::expect_true(all(missingness$n <= missingness$total))

    included <- missingness[missingness$predictor == "Included in model", ]
    testthat::expect_true(all(included$n[included$treat == "Control"] == 1L))
    testthat::expect_true(all(included$n[included$treat == "Active"] == 2L))
    if (method %in% c("ipcw", "msm")) {
      numerator <- missingness[missingness$model == "Numerator" &
                                missingness$treat == "Control", ]
      testthat::expect_identical(numerator$n, c(2L, 2L, 1L))
    }
    if (method %in% c("tsesimp", "tsegest", "ipcw", "msm")) {
      estimation <- missingness[missingness$model != "Outcome", ]
      testthat::expect_identical(unique(estimation$treat),
                                 c("Control", "Active"))
      printed_split <- capture.output(
        print_model_subjects(missingness, split_outcome = TRUE))
      testthat::expect_true(any(grepl("Estimation models", printed_split,
                                     fixed = TRUE)))
      testthat::expect_true(any(grepl("Outcome model", printed_split,
                                     fixed = TRUE)))
      testthat::expect_true(any(grepl(
        "^\\s*treat\\s+model\\s+predictor\\s+total\\s+Subjects, n \\(%\\)",
        printed_split)))
      testthat::expect_true(any(grepl(
        "^\\s*treat\\s+predictor\\s+total\\s+Subjects, n \\(%\\)",
        printed_split)))
    }
    printed <- capture.output(print_model_subjects(missingness))
    testthat::expect_true(any(grepl(
      "^\\s*model\\s+treat\\s+predictor\\s+total\\s+Subjects, n \\(%\\)",
      printed)))
    testthat::expect_true(any(grepl("Any covariate missing", printed, fixed = TRUE)))
    testthat::expect_true(any(grepl("Included in model", printed, fixed = TRUE)))
    testthat::expect_true(any(grepl("3 (100.0%)", printed, fixed = TRUE)))

    object$settings$swtrt_control_only <- TRUE
    restricted <- summarize_model_subjects(object)
    if (method %in% c("tsesimp", "tsegest", "ipcw", "msm")) {
      testthat::expect_identical(
        unique(restricted$treat[restricted$model != "Outcome"]), "Control")
    }
    object$settings$swtrt_control_only <- FALSE
    if (method %in% c("tsesimp", "tsegest", "ipcw", "msm")) {
      if (method == "tsesimp") {
        object$settings$data$pd <- 0
        object$settings$data$swtrt <- 0
      } else {
        object$settings$data$swtrt <- 0
      }
      empty <- summarize_model_subjects(object)
      empty <- empty[empty$model != "Outcome", ]
      testthat::expect_true(all(empty$total == 0L))
      testthat::expect_true(all(empty$n == 0L))
      testthat::expect_true(all(is.na(empty$pct)))
      object$settings$data <- data
    }
  }

  object$settings$stratum <- "stratum"
  object$settings$data$stratum <- ifelse(data$id == "g", NA, 1)
  object$data_outcome$stratum <- ifelse(fitted$id == "g", NA, 1)
  stratified <- summarize_model_subjects(object)
  active <- stratified[stratified$model == "Outcome" &
                         stratified$treat == "Active", ]
  testthat::expect_identical(active$n, c(1L, 2L, 1L, 3L, 1L))
  testthat::expect_identical(active$total, rep(4L, 5))
})

testthat::test_that("model missingness returns and prints the model before a named treatment arm", {
  data <- data.frame(id = 1:2, randomized_arm = c("Control", "Active"),
                     covariate = c(NA, 1))
  missingness <- summarize_missing_subjects(
    data, "id", "randomized_arm", "covariate", "Outcome")
  testthat::expect_identical(
    names(missingness),
    c("model", "randomized_arm", "predictor", "n", "total", "pct"))
  printed <- capture.output(print_model_subjects(missingness))
  testthat::expect_true(any(grepl(
    "^\\s*model\\s+randomized_arm\\s+predictor\\s+total\\s+Subjects, n \\(%\\)",
    printed)))
})

testthat::test_that("model inclusion checks expanded factor covariates", {
  data <- data.frame(id = 1:4, arm = c(0, 0, 1, 1),
                     group = factor(c("A", NA, "B", "A")),
                     time = 2, event = 1, censor = 3,
                     pd = 1, pd_time = 1, switch = 0, switch_time = NA_real_)
  old_options <- options("contrasts")
  on.exit(options(old_options), add = TRUE)
  for (contrast in c("contr.treatment", "contr.SAS")) {
    options(contrasts = c(contrast, "contr.poly"))
    design <- process_cov("group", data)
    object <- list(
      settings = list(data = data, id = "id", treat = "arm", stratum = "",
                      time = "time", event = "event", censor_time = "censor",
                      pd = "pd", pd_time = "pd_time", swtrt = "switch",
                      swtrt_time = "switch_time", base_cov = "",
                      base2_cov = "group", swtrt_control_only = FALSE),
      event_summary = data.frame(treated = 0:1, arm = 0:1),
      data_aft = list(list(data = design$df[, c("id", design$varnames),
                                            drop = FALSE])),
      data_outcome = data)
    class(object) <- "tsesimp"
    result <- summarize_model_subjects(object)
    included <- result[result$model == "AFT" & result$arm == "0" &
                         result$predictor == "Included in model", ]
    testthat::expect_equal(included$n, 1L)
  }
})

testthat::test_that("rpsftm and ipe report overlapping missing baseline covariates", {
  data <- transform(immdef, rx = 1 - xoyrs / progyrs,
                    first = seq_len(nrow(immdef)) %% 3,
                    second = seq_len(nrow(immdef)) %% 5)
  data$first[1:3] <- NA_real_
  data$second[2:4] <- NA_real_
  for (method in c("rpsftm", "ipe")) {
    fit <- do.call(method, list(
      data = data, id = "id", time = "progyrs", event = "prog", treat = "imm",
      rx = "rx", censor_time = "censyrs", base_cov = c("first", "second")))
    missingness <- summary(fit)$model_missingness
    outcome <- missingness[missingness$model == "Outcome", ]
    testthat::expect_equal(sum(outcome$n[outcome$predictor == "first"]), 3L)
    testthat::expect_equal(sum(outcome$n[outcome$predictor == "second"]), 3L)
    testthat::expect_equal(
      sum(outcome$n[outcome$predictor == "Any covariate missing"]), 4L)
    testthat::expect_equal(
      sum(outcome$n[outcome$predictor == "Included in model"]), nrow(data) - 4L)
    testthat::expect_equal(outcome$pct, 100 * outcome$n / outcome$total)
  }
})

testthat::test_that("rpsftm: treatment modifier applies only to control", {
  data1 <- immdef %>% mutate(rx = ifelse(imm == 1, 0.75, 1 - xoyrs / progyrs))
  modifier <- 0.5
  configurations <- expand.grid(recensor = c(FALSE, TRUE),
                                 gridsearch = c(FALSE, TRUE))

  for (index in seq_len(nrow(configurations))) {
    recensor <- configurations$recensor[index]
    gridsearch <- configurations$gridsearch[index]
    fit <- rpsftm(
      data1, id = "id", time = "progyrs", event = "prog", treat = "imm",
      rx = "rx", censor_time = "censyrs", treat_modifier = modifier,
      recensor = recensor, gridsearch = gridsearch,
      low_psi = -1.5, hi_psi = 1.5, n_eval_z = 21)

    expected <- vapply(fit$eval_z$psi, function(psi) {
      acceleration <- exp(psi * ifelse(data1$imm == 0, modifier, 1))
      untreated <- data1$progyrs * (1 - data1$rx + data1$rx * acceleration)
      censor <- if (recensor) data1$censyrs * pmin(1, acceleration) else Inf
      time <- pmin(untreated, censor)
      event <- ifelse(censor < untreated, 0, data1$prog)
      reference <- survdiff(Surv(time, event) ~ data1$imm)
      sign(reference$obs[2] - reference$exp[2]) * sqrt(reference$chisq)
    }, numeric(1))

    testthat::expect_equal(fit$eval_z$Z, expected, tolerance = 1e-7)
    testthat::expect_false(fit$psimissing)

    for (frame in c("Sstar", "data_outcome")) {
      observed <- fit[[frame]]
      original <- data1[match(observed$id, data1$id), ]
      acceleration <- exp(fit$psi * ifelse(original$imm == 0, modifier, 1))
      if (frame == "Sstar") {
        counterfactual <- original$progyrs * (
          1 - original$rx + original$rx * acceleration)
      } else {
        counterfactual <- original$progyrs * ifelse(
          original$imm == 0, 1 - original$rx + original$rx * acceleration,
          original$rx + (1 - original$rx) / acceleration)
        acceleration <- ifelse(original$imm == 0, acceleration, 1 / acceleration)
      }
      censor <- if (recensor) original$censyrs * pmin(1, acceleration) else Inf
      testthat::expect_equal(observed$t_star, pmin(counterfactual, censor))
      testthat::expect_equal(observed$d_star,
                             ifelse(censor < counterfactual, 0, original$prog))
    }
  }

  description <- summary(fit)$reporting$information[2]
  testthat::expect_match(description, "e^{k_i\\psi}", fixed = TRUE)
  testthat::expect_match(
    description, "modifier k_i is 0.5 for participants randomized to control",
    fixed = TRUE)
  testthat::expect_match(description, "time ratio in the active arm", fixed = TRUE)
  testthat::expect_error(
    rpsftm(data1, treat_modifier_control_only = TRUE), "unused argument")
})

testthat::test_that("rpsftm: control-only modifier matches the immdef vignette", {
  data1 <- transform(immdef, rx = 1 - xoyrs / progyrs)
  fit <- rpsftm(
    data1, id = "id", time = "progyrs", event = "prog", treat = "imm",
    rx = "rx", censor_time = "censyrs", treat_modifier = 0.5,
    low_psi = -1, hi_psi = 1, n_eval_z = 11, gridsearch = FALSE)

  expected <- vapply(fit$eval_z$psi, function(psi) {
    acceleration <- exp(psi * ifelse(data1$imm == 0, 0.5, 1))
    untreated <- data1$progyrs * (1 - data1$rx + data1$rx * acceleration)
    censor <- data1$censyrs * pmin(1, acceleration)
    censor[data1$imm == 1] <- Inf
    reference <- survdiff(
      Surv(pmin(untreated, censor),
           ifelse(censor < untreated, 0, data1$prog)) ~ data1$imm)
    sign(reference$obs[2] - reference$exp[2]) * sqrt(reference$chisq)
  }, numeric(1))

  testthat::expect_false(fit$psimissing)
  testthat::expect_equal(fit$eval_z$Z, expected, tolerance = 1e-7)
})

testthat::test_that("rpsftm: control-only modifier is used in bootstrap fits", {
  data1 <- transform(immdef, rx = ifelse(imm == 1, 0.75, 0))
  fit <- function(modifier) {
    rpsftm(
      data1, id = "id", time = "progyrs", event = "prog", treat = "imm",
      rx = "rx", censor_time = "censyrs", treat_modifier = modifier,
      recensor = FALSE, low_psi = -4, hi_psi = 4,
      gridsearch = FALSE, n_eval_z = 11, boot = TRUE,
      n_boot = 100, seed = 123, nthreads = 1)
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
})

testthat::test_that("rpsftm retains the bootstrap p-value label", {
  data <- transform(immdef, rx = 1 - xoyrs / progyrs)
  fit <- rpsftm(
    data, id = "id", time = "progyrs", event = "prog", treat = "imm",
    rx = "rx", censor_time = "censyrs", boot = TRUE, n_boot = 100,
    n_eval_z = 21, seed = 123, nthreads = 1)
  testthat::expect_identical(fit$pvalue_type, "bootstrap")
  testthat::expect_identical(summary(fit)$pvalue_type, "bootstrap")
  testthat::expect_true(any(grepl(
    "P-value (bootstrap)", capture.output(print(fit)), fixed = TRUE)))
  testthat::expect_identical(fit$hr_CI_type, "bootstrap")
  testthat::expect_true(any(grepl(
    "Hazard ratio (HR; bootstrap)", capture.output(print(fit)), fixed = TRUE)))
})

testthat::test_that("rpsftm: control to active switch", {
  data1 <- immdef %>% mutate(rx = 1-xoyrs/progyrs)
  
  fit1 <- rpsftm(
    data1, id = "id", time = "progyrs", event = "prog", treat = "imm", 
    rx = "rx", censor_time = "censyrs", gridsearch = FALSE, boot = FALSE)
  testthat::expect_identical(fit1$pvalue_type, "ITT log-rank")
  testthat::expect_true(any(grepl(
    "P-value (ITT log-rank)", capture.output(print(fit1)), fixed = TRUE)))
  testthat::expect_identical(fit1$hr_CI_type, "ITT log-rank p-value")
  testthat::expect_true(any(grepl(
    "Hazard ratio (HR; ITT log-rank p-value)",
    capture.output(print(fit1)), fixed = TRUE)))

  # log-rank for ITT
  fit_lr <- survdiff(Surv(progyrs, prog) ~ imm, data = data1)
  z_lr <- sqrt(fit_lr$chisq)
  if (fit_lr$obs[2] < fit_lr$exp[2]) z_lr <- -z_lr
  
  f <- function(psi) {
    data2 <- data1 %>%
      mutate(u_star = xoyrs + (progyrs - xoyrs)*exp(psi),
             c_star = ifelse(imm == 0, pmin(censyrs, censyrs*exp(psi)), 1e10),
             t_star = pmin(u_star, c_star),
             d_star = ifelse(c_star < u_star, 0, prog))
    fit_lr <- survdiff(Surv(t_star, d_star) ~ imm, data = data2)
    z_lr <- sqrt(fit_lr$chisq)
    if (fit_lr$obs[2] < fit_lr$exp[2]) z_lr <- -z_lr
    z_lr
  }
  
  # psi based on log-rank test
  psi <- uniroot(f, c(-2,2), tol = 1e-6)$root
  
  data2 <- data1 %>%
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
  
  fit <- coxph(Surv(t_star, d_star) ~ imm, data = data2)
  beta <- as.numeric(fit$coefficients[1])
  se <- beta/z_lr
  
  zcrit <- qnorm(0.975)
  hr1 <- exp(c(beta, beta - zcrit*se, beta + zcrit*se))
  testthat::expect_equal(hr1, c(fit1$hr, fit1$hr_CI))

  s <- summary(fit1)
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
  testthat::expect_s3_class(s, "summary.rpsftm")
  testthat::expect_true(is.call(fit1$call))
  testthat::expect_identical(s$call, fit1$call)
  testthat::expect_equal(
    s$estimates$estimate,
    c(fit1$psi, exp(-fit1$psi))
  )
  testthat::expect_identical(
    s$estimation$value[s$estimation$item == "Zero-crossings"],
    paste(formatC(fit1$psi_roots[is.finite(fit1$psi_roots)],
                  format = "f", digits = 3), collapse = ", ")
  )
  testthat::expect_identical(
    s$estimation$value[s$estimation$item == "Selected root"],
    formatC(fit1$psi, format = "f", digits = 3)
  )
  testthat::expect_equal(nrow(s$population), 2L)
  testthat::expect_true(all(c(
    "estimation", "estimates", "outcome_estimates", "reporting"
  ) %in% names(s)))
  testthat::expect_identical(
    names(s$outcome_estimates),
    c("param", "coef", "exp(coef)", "se(coef)", "z", "p")
  )
  testthat::expect_identical(s$reporting$item, paste0("RPSFTM", 1:10))
  testthat::expect_match(s$reporting$information[10], "^Sensitivity to")
  testthat::expect_match(
    s$reporting$information[3], "stratification variables: None\\."
  )
  testthat::expect_false(grepl(
    "baseline covariates", s$reporting$information[3], fixed = TRUE
  ))
  testthat::expect_match(
    s$reporting$information[8], "stratification variables: None"
  )
  testthat::expect_match(s$reporting$information[8], "ties method: efron\\.")
  testthat::expect_match(
    s$reporting$information[5],
    "Inspect p_z and p_kmstar from plot\\(object\\)"
  )
  testthat::expect_match(
    s$reporting$information[7],
    "Inspect p_km from plot\\(object\\) for the Kaplan-Meier plot of "
  )
  testthat::expect_identical(s$pvalue_type, "ITT log-rank")
  testthat::expect_null(s$bootstrap)

  printed <- capture.output(print(s))
  population_output <- printed[
    seq_len(match(TRUE, grepl("RPSFTM reporting checklist", printed)) - 1L)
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
  boundary_summary <- s
  boundary_summary$pvalue <- 0
  testthat::expect_true(any(grepl(
    "P-value (ITT log-rank): <.0001",
    capture.output(print(boundary_summary)), fixed = TRUE
  )))
  boundary_summary$pvalue <- 1
  testthat::expect_true(any(grepl(
    "P-value (ITT log-rank): >.9999",
    capture.output(print(boundary_summary)), fixed = TRUE
  )))
  hr_ci <- paste0(
    formatC(fit1$hr, format = "f", digits = 3), " (",
    formatC(fit1$hr_CI[1], format = "f", digits = 3), ", ",
    formatC(fit1$hr_CI[2], format = "f", digits = 3), ")"
  )
  testthat::expect_true(any(grepl(hr_ci, printed, fixed = TRUE)))
  testthat::expect_true(any(grepl("RPSFTM reporting checklist", printed)))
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
  headings <- c("Analysis population", "RPSFTM1:", "RPSFTM4:",
                "Estimation procedure", "RPSFTM6:",
                "Causal parameter estimates (", "RPSFTM8:",
                "Outcome model parameter estimates")
  heading_positions <- vapply(headings, function(heading) {
    match(TRUE, grepl(heading, printed, fixed = TRUE))
  }, integer(1))
  testthat::expect_true(all(diff(heading_positions) > 0L))
  testthat::expect_true(
    match(TRUE, grepl("Adjusted hazard ratio", printed, fixed = TRUE)) >
      match(TRUE, grepl("RPSFTM8:", printed, fixed = TRUE))
  )
  testthat::expect_equal(
    match(TRUE, grepl("RPSFTM2:", printed, fixed = TRUE)) -
      match(TRUE, grepl("RPSFTM1:", printed, fixed = TRUE)),
    2L
  )
  testthat::expect_true(all(vapply(
    unlist(s$outcome_estimates[c("coef", "exp(coef)", "se(coef)")]),
    function(value) any(grepl(formatC(value, format = "f", digits = 4), printed,
                               fixed = TRUE)), logical(1)
  )))
  testthat::expect_true(all(vapply(s$outcome_estimates$z, function(value) {
    any(grepl(formatC(value, format = "f", digits = 3), printed, fixed = TRUE))
  }, logical(1))))
  format_pvalue <- function(value) {
      ifelse(value < 1e-4, "<.0001",
        ifelse(value > 0.9999, ">.9999",
          formatC(value, format = "f", digits = 4)))
  }
  testthat::expect_true(all(vapply(s$outcome_estimates$p, function(value) {
    any(grepl(format_pvalue(value), printed, fixed = TRUE))
  }, logical(1))))
  extreme_summary <- s
  extreme_summary$outcome_estimates <- extreme_summary$outcome_estimates[
    rep(1L, 2L), , drop = FALSE
  ]
  extreme_summary$outcome_estimates$p <- c(0, 1)
  extreme_printed <- capture.output(print(extreme_summary))
  testthat::expect_true(any(grepl("<.0001", extreme_printed, fixed = TRUE)))
  testthat::expect_true(any(grepl(">.9999", extreme_printed, fixed = TRUE)))

  plots <- plot(fit1, show_hr = FALSE, show_risk = FALSE)
  testthat::expect_named(plots, c("p_z", "p_kmstar", "p_km"))
  testthat::expect_s3_class(plots$p_kmstar, "ggplot")
  testthat::expect_identical(
    plots$p_kmstar$labels$title,
    "Kaplan-Meier Curves for Counterfactual Untreated Outcomes"
  )
  testthat::expect_equal(nrow(plots$p_kmstar$data), nrow(fit1$kmstar))
  testthat::expect_equal(
    plots$p_kmstar$data$month,
    plots$p_kmstar$data$time / 30.4375
  )
  testthat::expect_identical(plots$p_kmstar$labels$x, "Months")
  built_kmstar <- ggplot2::ggplot_build(plots$p_kmstar)
  testthat::expect_length(unique(built_kmstar$data[[1]]$group), 2L)
  testthat::expect_length(unique(built_kmstar$data[[1]]$colour), 2L)
  testthat::expect_identical(unique(built_kmstar$data[[1]]$linetype), 1L)

  min_surv_star <- data.table::data.table(plots$p_kmstar$data)[
    , min(get("surv")), by = "randomized_arm"][, get("V1")]
  expected_legend_position <- if (max(min_surv_star) < 0.5) {
    c(0.7, 0.85)
  } else {
    c(0.15, 0.25)
  }
  testthat::expect_equal(
    plots$p_kmstar$theme$legend.position.inside,
    expected_legend_position
  )
})
