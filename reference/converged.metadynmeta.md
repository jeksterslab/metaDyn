# Convergence of a Fitted Meta-Analysis

Returns whether the Stage 2 model in an object of class `metadynmeta`
converged: an acceptable status code, a small gradient, a positive
definite Hessian, and no parameter at a bound other than the lower bound
of the heterogeneity variances.

## Usage

``` r
# S3 method for class 'metadynmeta'
converged(object, prop = FALSE, ...)
```

## Arguments

- object:

  An object of class `metadynmeta`.

- prop:

  Logical. If `TRUE`, return the proportion (0 or 1 for a single fit),
  as in the `varmxid` method.

- ...:

  further arguments.

## Value

Returns a logical value, or a number if `prop = TRUE`. `NA` for objects
created with metaDyn 1.0.4 or earlier.

## Author

Ivan Jacob Agaloos Pesigan
