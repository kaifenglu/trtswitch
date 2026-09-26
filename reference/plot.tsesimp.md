# Plot method for tsesimp objects

Generate box plot for AFT model deviance residuals and Kaplan-Meier (KM)
plots for a tsesimp object.

## Usage

``` r
# S3 method for class 'tsesimp'
plot(x, time_unit = "day", show_hr = TRUE, show_risk = TRUE, ...)
```

## Arguments

- x:

  An object of class `tsesimp`.

- time_unit:

  The time unit used in the input data. Options are "day" (default),
  "week", "month", or "year".

- show_hr:

  Logical; whether to show hazard ratio on the KM plot. Default is TRUE.

- show_risk:

  Logical; whether to show number at risk table below the KM plot.
  Default is TRUE.

- ...:

  Ensures that all arguments starting from "..." are named.

## Value

A list of ggplot2 objects: `p_res` for box plot for AFT model deviance
residuals, `p_km_switch` for KM plot for time from secondary baseline to
switch, and `p_km` for KM plot for counterfactual unswitched survival
times.

## Author

Kaifeng Lu, <kaifenglu@gmail.com>
