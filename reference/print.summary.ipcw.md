# Print method for summary.ipcw objects

Prints a detailed summary of an IPCW fit organized to align with the
reporting recommendations of NICE DSU TSD 24.

## Usage

``` r
# S3 method for class 'summary.ipcw'
print(x, digits = max(3L, getOption("digits") - 3L), ...)
```

## Arguments

- x:

  An object of class `summary.ipcw`.

- digits:

  The number of significant digits to print.

- ...:

  Additional arguments passed to `print.data.frame`.

## Value

The input object, invisibly.
