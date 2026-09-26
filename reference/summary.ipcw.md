# Summary method for ipcw objects

Summarizes reporting items, switching-model estimates, weight
distribution, and final outcome-model estimates from an inverse
probability of censoring weights (IPCW) fit.

## Usage

``` r
# S3 method for class 'ipcw'
summary(object, ...)
```

## Arguments

- object:

  An object of class `ipcw`.

- ...:

  Additional arguments passed to or from other methods.

## Value

An object of class `summary.ipcw` containing the analysis population,
reporting checklist, covariate balance and positivity diagnostics,
switching-model parameter estimates, weight distribution, and final
outcome-model estimates.

## Author

Kaifeng Lu, <kaifenglu@gmail.com>
