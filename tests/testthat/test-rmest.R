library(dplyr, warn.conflicts = FALSE)

testthat::test_that("rmest: valid milestone time works", {
  df1 <- rmest(aml %>% filter(x == "Maintained"), time = "time",
               event = "status", milestone = 161)

  # the following estimates can be obtained from SAS PROC LIFETEST
  #   proc lifetest data = aml rmst(tau = 161);
  #     where x = "Maintained";
  #     time time*status(0);
  #   run;
  rmst <- 52.64545
  stderr <- 19.8286

  testthat::expect_equal(round(df1$rmst, 5), rmst)
  testthat::expect_equal(round(df1$stderr, 4), stderr)
})


testthat::test_that("rmest: bias correction for variance estimate", {
  df1 <- rmest(aml %>% filter(x == "Maintained"), time = "time",
               event = "status", milestone = 161, biascorrection = TRUE)

  # the following estimates can be obtained from SAS PROC LIFETEST
  #   proc lifetest data = aml rmst(bc tau = 161);
  #     where x = "Maintained";
  #     time time*status(0);
  #   run;
  stderr <- 21.4173

  testthat::expect_equal(round(df1$stderr, 4), stderr)
})


testthat::test_that("rmest: milestone should be <= largest observed time", {
  testthat::expect_error(
    rmest(aml %>% filter(x == "Nonmaintained"),
          time = "time", event = "status", milestone = 161),
    "The milestone is larger than the largest observed time")
  testthat::expect_warning(
    rmest(aml %>% filter(x == "Maintained"),
          time = "time", event = "status", milestone = 161), NA)
})

testthat::test_that("rmest: reports skipped strata when others are estimable", {
  data <- data.frame(group = c("short", "short", "long", "long"),
                     time = c(1, 2, 2, 4), event = c(1, 0, 1, 0))
  console <- capture.output(
    testthat::expect_warning(
      result <- rmest(data, stratum = "group", time = "time", event = "event",
                      milestone = 3),
      "The milestone is larger than the largest observed time"),
    type = "message")
  testthat::expect_true(any(grepl("The milestone is larger", console,
                                  fixed = TRUE)))
  testthat::expect_equal(result$group, "long")
})

testthat::test_that("rmest: failed bias correction does not leak a warning", {
  data <- data.frame(time = c(1, 2, 3), event = c(1, 0, 0))
  testthat::expect_error(
    rmest(data, time = "time", event = "event", milestone = 2,
          biascorrection = TRUE),
    "Bias correction is not done")
  testthat::expect_warning(
    rmest(data, time = "time", event = "event", milestone = 2), NA)
})
