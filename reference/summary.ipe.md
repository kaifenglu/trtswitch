# Summary method for ipe objects

Summarizes reporting items and treatment effect estimates from an
iterative parameter estimation fit.

## Usage

``` r
# S3 method for class 'ipe'
summary(object, ...)
```

## Arguments

- object:

  An object of class `ipe`.

- ...:

  Additional arguments passed to or from other methods.

## Value

An object of class `summary.ipe` containing the analysis population,
reporting checklist, treatment effect estimates, outcome-model parameter
estimates, and bootstrap summary.

## Details

The `model_missingness` component reports distinct subjects by treatment
arm and model, with columns `predictor`, `n`, `total`, and `pct`. It
includes each covariate (including stratification variables),
`Any covariate missing`, and `Included in model`. Percentages use
subjects with eligible input records as the denominator, before
covariate complete-case filtering. Missingness means that at least one
eligible record has a missing value; inclusion counts distinct IDs in
the retained model input data. Other model requirements may also exclude
subjects. With longitudinal data, subjects with both missing and
retained complete records can appear in both counts. This component is
not printed as part of the summary.

## Author

Kaifeng Lu, <kaifenglu@gmail.com>
