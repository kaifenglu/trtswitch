testthat::test_that("weighting summaries count overlapping missing observations and shared filtering", {
  data <- as.data.frame(shilong)
  data$cov_a <- as.integer(data$agerand)
  data$cov_b <- as.numeric(data$tt_Lnum)
  end <- ave(data$tstop, data$id, FUN = max)
  eligible <- with(data, bras.f == "CT" & co == 0 & tstop < end)
  candidates <- which(eligible)
  candidates <- candidates[!duplicated(data$id[candidates])]
  selected <- candidates[1:2]
  data$cov_a[selected[1]] <- NA_integer_
  data$cov_b[selected] <- NA_real_
  total <- sum(with(data, bras.f == "CT" &
                      ((co == 1 & tstart < dco) |
                       (co == 0 & tstop < end))), na.rm = TRUE)

  for (method in c("ipcw", "msm")) {
    args <- list(
      data = data, id = "id", tstart = "tstart", tstop = "tstop",
      event = "event", treat = "bras.f", swtrt = "co", swtrt_time = "dco",
      base_cov = "cov_a", numerator = "cov_a", denominator = c("cov_a", "cov_b"),
      ns_df = 0, swtrt_control_only = TRUE, boot = FALSE)
    if (method == "ipcw") args$logistic_switching_model <- TRUE
    fit <- do.call(method, args)
    tab <- fit$switch_missing_summary
    counts <- function(model, predictor) {
      tab$missing[tab$model == model & tab$predictor == predictor]
    }
    testthat::expect_equal(unique(tab$total), total)
    testthat::expect_equal(counts("Denominator", "cov_a"), 1)
    testthat::expect_equal(counts("Denominator", "cov_b"), 2)
    testthat::expect_equal(counts("Denominator", "Any covariates missing"), 2)
    testthat::expect_equal(counts("Numerator", "Any covariates missing"), 1)
    testthat::expect_equal(counts("Denominator", "Included in model"), total - 2)
    testthat::expect_equal(counts("Numerator", "Included in model"), total - 2)
    summary_fit <- summary(fit)
    printed <- capture.output(print(summary_fit))
    testthat::expect_true(any(grepl(
      "bras.f\\s+model\\s+predictor\\s+total\\s+Observations, n \\(%\\)",
      printed)))

    args$swtrt_control_only <- FALSE
    two_arms <- summary(do.call(method, args))
    testthat::expect_identical(as.character(two_arms$weight_summary$bras.f),
                               c("CT", "MTA"))
    expected_weights <- two_arms$weight_summary[, c(
      "bras.f", "N", "Min", "Q1", "Median", "Mean", "Q3", "Max"
    )]
    weight_lines <- capture.output(print(expected_weights, row.names = FALSE,
                                         digits = 3))
    original_weights <- two_arms$weight_summary
    printed <- capture.output(print(two_arms, digits = 3))
    weight_start <- match("Weight distribution", printed)
    testthat::expect_identical(printed[weight_start + seq_along(weight_lines)],
                               weight_lines)
    testthat::expect_identical(two_arms$weight_summary, original_weights)
  }

  empty_fit <- ipcw(
    data, id = "id", tstart = "tstart", tstop = "tstop",
    event = "event", treat = "bras.f", swtrt = "co", swtrt_time = "dco",
    denominator = "cov_b",
    logistic_switching_model = TRUE, stabilized_weights = FALSE,
    swtrt_control_only = TRUE, boot = FALSE)
  empty_tab <- empty_fit$switch_missing_summary
  testthat::expect_identical(unique(empty_tab$model), "Denominator")
  testthat::expect_identical(empty_tab$predictor,
                             c("cov_b", "Any covariates missing", "Included in model"))
  testthat::expect_equal(empty_tab$missing,
                         c(2, 2, empty_tab$total[1] - 2))
  no_numerator_fit <- ipcw(
    data, id = "id", tstart = "tstart", tstop = "tstop",
    event = "event", treat = "bras.f", swtrt = "co", swtrt_time = "dco",
    denominator = "cov_b", logistic_switching_model = TRUE,
    swtrt_control_only = TRUE, boot = FALSE)
  no_numerator_tab <- no_numerator_fit$switch_missing_summary
  no_numerator_tab <- no_numerator_tab[no_numerator_tab$model == "Numerator", ]
  testthat::expect_identical(no_numerator_tab$predictor,
                             c("Any covariates missing", "Included in model"))
  testthat::expect_equal(no_numerator_tab$missing,
                         c(0, no_numerator_tab$total[1] - 2))

  cox_fit <- ipcw(
    data, id = "id", tstart = "tstart", tstop = "tstop",
    event = "event", treat = "bras.f", swtrt = "co", swtrt_time = "dco",
    base_cov = "cov_a", denominator = "cov_a",
    logistic_switching_model = FALSE, stabilized_weights = FALSE,
    swtrt_control_only = TRUE, boot = FALSE)
  cox_tab <- cox_fit$switch_missing_summary
  cox_total <- sum(with(data, bras.f == "CT" & (co == 0 | tstart < dco)),
                   na.rm = TRUE)
  testthat::expect_equal(unique(cox_tab$total), cox_total)
  testthat::expect_equal(cox_tab$missing[cox_tab$predictor == "Included in model"],
                         cox_total - 1)
})

testthat::test_that("two-stage summaries distinguish displayed missingness from inclusion", {
  data <- as.data.frame(shilong)
  data <- data[order(data$id, data$tstop), ]
  data <- data[!duplicated(data$id, fromLast = TRUE), ]
  data$cov_a <- as.integer(data$agerand)
  data$cov_b <- as.numeric(data$tt_Lnum)
  data$baseline <- as.numeric(data$rmh_alea.c)
  selected <- which(data$bras.f == "CT" & (data$pd == 1 | data$co == 1))[1:3]
  data$cov_a[selected[1]] <- NA_integer_
  data$cov_b[selected[1:2]] <- NA_real_
  data$baseline[selected[3]] <- NA_real_
  total <- sum(data$bras.f == "CT" & (data$pd == 1 | data$co == 1))

  fit <- tsesimp(
    data, id = "id", time = "tstop", event = "event", treat = "bras.f",
    censor_time = "dcut", pd = "pd", pd_time = "dpd",
    swtrt = "co", swtrt_time = "dco", base_cov = "baseline",
    base2_cov = c("cov_a", "cov_b"), offset = 1,
    swtrt_control_only = TRUE, boot = FALSE)
  tab <- fit$aft_missing_summary
  counts <- function(predictor) tab$missing[tab$predictor == predictor]
  testthat::expect_equal(unique(tab$total), total)
  testthat::expect_equal(counts("cov_a"), 1)
  testthat::expect_equal(counts("cov_b"), 2)
  testthat::expect_equal(counts("Any covariates missing"), 2)
  testthat::expect_equal(counts("Included in model"), total - 3)
  printed <- capture.output(print(summary(fit)))
  section <- printed[
    (grep("^TSEs5:", printed) + 1L):(grep("^TSEs6:", printed) - 1L)]
  testthat::expect_true(any(grepl(
    "bras.f\\s+predictor\\s+total\\s+Observations, n \\(%\\)", section)))
  testthat::expect_true(any(grepl(
    sprintf("%d (%.1f%%)", 2, 200 / total), section, fixed = TRUE)))

  empty_fit <- tsesimp(
    data, id = "id", time = "tstop", event = "event", treat = "bras.f",
    censor_time = "dcut", pd = "pd", pd_time = "dpd",
    swtrt = "co", swtrt_time = "dco", offset = 1,
    swtrt_control_only = TRUE, boot = FALSE)
  empty_tab <- empty_fit$aft_missing_summary
  testthat::expect_identical(empty_tab$predictor,
                             c("Any covariates missing", "Included in model"))
  testthat::expect_equal(empty_tab$missing, c(0, total))
})

testthat::test_that("empty observation denominators print an unavailable percentage", {
  table <- data.frame(arm = "Control", predictor = "Any covariates missing",
                      missing = 0L, total = 0L, missing_pct = NaN)
  printed <- capture.output(print_missing_observations(table))
  testthat::expect_true(any(grepl("0 (NA%)", printed, fixed = TRUE)))
})
