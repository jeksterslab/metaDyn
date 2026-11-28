# Extract Method for an Object of Class `metadynmeta`

Extract Method for an Object of Class `metadynmeta`

## Usage

``` r
# S3 method for class 'metadynmeta'
extract(object, what = NULL)
```

## Arguments

- object:

  an object of class `metadynmeta`.

- what:

  Character string. What specific matrix to extract: one of `"alpha"`,
  `"beta"`, `"gamma"`, `"mu_x"`, `"sigma_x"`, `"kappa"`, `"phi"`,
  `"omega"`, `"psi"`, `"tau_sqr"`, or `"i_sqr"`. Matrices not in the
  model are `NULL`. If `what = NULL`, extract all matrices.

## Value

Returns a list of estimates.

## Author

Ivan Jacob Agaloos Pesigan
