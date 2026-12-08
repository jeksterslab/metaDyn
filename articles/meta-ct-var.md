# Meta-Analysis of Continuous-Time Vector Autoregressive Model Estimates

## Dynamics Description

The *Stable Reciprocal Regulation* process is modeled as a
continuous-time bivariate dynamic system in which two latent
psychological constructs (e.g., negative and positive affect) mutually
influence each other through their instantaneous rates of change. The
dynamics are governed by the continuous-time drift matrix whose negative
diagonal elements indicate substantial self-regulation: deviations from
a person’s equilibrium are pulled back toward baseline at a
moderate-to-strong rate. The negative off-diagonal elements reflect
reciprocal inhibition: higher levels of one construct are associated
with an increased instantaneous tendency for the other construct to
decline. Because the cross-effects are modest relative to the
self-regulatory terms, the system exhibits stable, non-oscillatory
relaxation back toward person-specific equilibrium points.

Individuals are allowed to differ in both their self-regulatory rates
and the strength of these antagonistic couplings. Stochastic
disturbances enter through the process-noise covariance, permitting
small (potentially correlated) departures from the deterministic drift,
while measurement errors are assumed to be minimal and comparable across
indicators. Overall, this pattern captures a psychologically plausible
mechanism of reciprocal inhibition in which short-term perturbations in
one component (e.g., negative affect) are naturally counteracted by
compensatory adjustment in the other (e.g., positive affect), supporting
emotional homeostasis over time.

## Model

The measurement model is given by
``` math
\begin{equation}
  \mathbf{y}_{i, t} = \boldsymbol{\eta}_{i, t}
\end{equation}
```
where $`\mathbf{y}_{i, t}`$ and $`\boldsymbol{\eta}_{i, t}`$ are random
variables.

The dynamic structure is given by
``` math
\begin{equation}
  \mathrm{d} \boldsymbol{\eta}_{i, t} = \left( \boldsymbol{\alpha}_{i} + \boldsymbol{\beta}_{i} \boldsymbol{\eta}_{i, t} \right) \mathrm{d} t + \boldsymbol{\Psi}^{\frac{1}{2}} \mathrm{d} \mathbf{W}_{i, t}
\end{equation}
```
where $`\mathrm{d}\boldsymbol{W}_{i, t}`$ is a Wiener process or
Brownian motion, which represents random fluctuations,
$`\boldsymbol{\eta}_{i, t}`$ is a random variable, and
$`\boldsymbol{\beta}_{i}`$, and $`\boldsymbol{\Psi}`$ are model
parameters. Here, $`\boldsymbol{\eta}_{i, t}`$ is a vector of latent
variables at time $`t`$ and individual $`i`$. $`\boldsymbol{\beta}_{i}`$
is a matrix of auto and cross effect coefficients for individual $`i`$,
and $`\boldsymbol{\Psi}`$ the covariance matrix of the process noise.

### Alternative Parameterization

An alternative parameterization of the dynamic structure that directly
estimates the set point vector $`\boldsymbol{\mu}_{i}`$ is given by
``` math
\begin{equation}
  \mathrm{d} \boldsymbol{\eta}_{i, t} = \boldsymbol{\beta}_{i} \left( \boldsymbol{\eta}_{i, t} - \boldsymbol{\mu}_{i} \right) \mathrm{d} t + \boldsymbol{\Psi}^{\frac{1}{2}} \mathrm{d} \mathbf{W}_{i, t} .
\end{equation}
```

Algebraic manipulation of the equation results in the following
``` math
\begin{equation}
  \mathrm{d} \boldsymbol{\eta}_{i, t} =  \left( - \boldsymbol{\beta}_{i} \boldsymbol{\mu}_{i} + \boldsymbol{\beta}_{i} \boldsymbol{\eta}_{i, t} \right) \mathrm{d} t + \boldsymbol{\Psi}^{\frac{1}{2}} \mathrm{d} \mathbf{W}_{i, t}
\end{equation}
```
where we can see that the intercept vector $`\boldsymbol{\alpha}_{i}`$
is implied by $`- \boldsymbol{\beta}_{i} \boldsymbol{\mu}_{i}`$.

## Data Generation

### Notation

Let $`t = 1000`$ be the number of time points and $`n = 100`$ be the
number of individuals.

Let the initial condition $`\boldsymbol{\eta}_{0}`$ be given by
``` math
\begin{equation}
  \boldsymbol{\eta}_{0} \sim \mathcal{N} \left( \boldsymbol{\mu}_{\boldsymbol{\eta} \mid 0}, \boldsymbol{\Sigma}_{\boldsymbol{\eta} \mid 0} \right) .
\end{equation}
```
$`\boldsymbol{\mu}_{\boldsymbol{\eta} \mid 0}`$ and
$`\boldsymbol{\Sigma}_{\boldsymbol{\eta} \mid 0}`$ are functions of
$`\boldsymbol{\alpha}`$ and $`\boldsymbol{\beta}`$.

Let the set point vector $`\boldsymbol{\mu}`$ be normally distributed
with the following means
``` math
\begin{equation}
  \left(
    \begin{array}{c}
      2.87 \\
      2.04 \\
    \end{array}
  \right)
\end{equation}
```
and covariance matrix
``` math
\begin{equation}
  \left(
    \begin{array}{cc}
      1.2 & 0.46 \\
      0.46 & 1.1 \\
    \end{array}
  \right) .
\end{equation}
```

Let the drift matrix $`\boldsymbol{\beta}`$ be normally distributed with
the following means
``` math
\begin{equation}
  \left(
    \begin{array}{cc}
      -1.2843504 & -0.1792463 \\
      -0.1307004 & -1.3590363 \\
    \end{array}
  \right)
\end{equation}
```
and covariance matrix
``` math
\begin{equation}
  \left(
    \begin{array}{cccc}
      0.017 & 0.005 & 0.001 & 0.008 \\
      0.005 & 0.008 & 0.001 & 0.006 \\
      0.001 & 0.001 & 0.001 & 0.002 \\
      0.008 & 0.006 & 0.002 & 0.026 \\
    \end{array}
  \right) .
\end{equation}
```

The `SimMuN` and `SimPhiN` functions from the `simStateSpace` package
generate random set point vectors and drift matrices from the
multivariate normal distribution. Note that the `SimPhiN` function
generates drift matrices that are weakly stationary with an option to
set lower and upper bounds.

Let the dynamic process noise $`\boldsymbol{\Psi}`$ be given by
``` math
\begin{equation}
  \boldsymbol{\Psi}
  =
  \left(
    \begin{array}{cc}
      1.3 & 0.57 \\
      0.57 & 1.56 \\
    \end{array}
  \right) .
\end{equation}
```

### R Function Arguments

\
`n`\
`#> [1] 100`\
`time`\
`#> [1] 1000`\
`# first mu0 in the list of length n`\
`mu0``[[``1``]``]`\
`#> [1] 2.287769 2.606098`\
`# first sigma0 in the list of length n`\
`sigma0``[[``1``]``]`\
`#>           [,1]      [,2]`\
`#> [1,] 0.5037766 0.1478276`\
`#> [2,] 0.1478276 0.5694164`\
`# first sigma0_l in the list of length n`\
`sigma0_l``[[``1``]``]`` ``# sigma0_l <- t(chol(sigma0))`\
`#>           [,1]      [,2]`\
`#> [1,] 0.7097722 0.0000000`\
`#> [2,] 0.2082747 0.7252848`\
`# first alpha in the list of length n`\
`alpha``[[``1``]``]`\
`#> [1] 3.312112 3.842713`\
`# first beta in the list of length n`\
`beta``[[``1``]``]`\
`#>           [,1]      [,2]`\
`#> [1,] -1.235608 -0.186227`\
`#> [2,] -0.169327 -1.325864`\
`# first psi in the list of length n`\
`psi``[[``1``]``]`\
`#>      [,1] [,2]`\
`#> [1,] 1.30 0.57`\
`#> [2,] 0.57 1.56`\
`psi_l``[[``1``]``]`` ``# psi_l <- t(chol(psi))`\
`#>           [,1]     [,2]`\
`#> [1,] 1.1401754 0.000000`\
`#> [2,] 0.4999231 1.144586`\
`# first mu (set point) in the list of length n`\
`mu``[[``1``]``]`\
`#> [1] 2.287769 2.606098`

### Visualizing the Dynamics Without Process Noise and Measurement Error (n = 5 with Different Initial Condition)

![](fig-vignettes-meta-ct-var-no-error-1.png)![](fig-vignettes-meta-ct-var-no-error-2.png)

### Using the `SimSSMLinSDEFixed` Function from the `simStateSpace` Package to Simulate Data

> **Note:** The `SimSSMLinSDEFixed` function uses a different set of
> parameter names. See
> [`help(SimSSMLinSDEFixed)`](https://jeksterslab.github.io/simStateSpace//reference/SimSSMLinSDEFixed.html)
> for more details.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`simStateSpace`](https://github.com/jeksterslab/simStateSpace)`)`\
`sim`` ``<-`` `[`SimSSMLinSDEIVary`](https://jeksterslab.github.io/simStateSpace//reference/SimSSMLinSDEIVary.html)`(`\
`  n ``=`` ``n``,`\
`  time ``=`` ``time``,`\
`  delta_t ``=`` ``0.1``,`\
`  mu0 ``=`` ``mu0``,`\
`  sigma0_l ``=`` ``sigma0_l``,`\
`  iota ``=`` ``alpha``,`\
`  phi ``=`` ``beta``,`\
`  sigma_l ``=`` ``psi_l``,`\
`  nu ``=`` ``nu``,`\
`  lambda ``=`` ``lambda``,`\
`  theta_l ``=`` ``theta_l`\
`)`\
`data`` ``<-`` `[`as.data.frame`](https://rdrr.io/r/base/as.data.frame.html)`(``sim``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``data``)`\
`#>   id time       y1       y2`\
`#> 1  1  0.0 2.523315 3.353060`\
`#> 2  1  0.1 2.309397 3.020899`\
`#> 3  1  0.2 2.600318 3.078564`\
`#> 4  1  0.3 2.698363 2.929001`\
`#> 5  1  0.4 2.444623 2.861375`\
`#> 6  1  0.5 3.190602 2.891174`\
[`summary`](https://rdrr.io/r/base/summary.html)`(``data``)`\
`#>        id              time             y1               y2        `\
`#>  Min.   :  1.00   Min.   : 0.00   Min.   :-2.335   Min.   :-1.951  `\
`#>  1st Qu.: 25.75   1st Qu.:24.98   1st Qu.: 2.093   1st Qu.: 1.261  `\
`#>  Median : 50.50   Median :49.95   Median : 2.990   Median : 2.187  `\
`#>  Mean   : 50.50   Mean   :49.95   Mean   : 2.975   Mean   : 2.185  `\
`#>  3rd Qu.: 75.25   3rd Qu.:74.92   3rd Qu.: 3.873   3rd Qu.: 3.081  `\
`#>  Max.   :100.00   Max.   :99.90   Max.   : 8.893   Max.   : 6.970`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim``)`

![](fig-vignettes-meta-ct-var-error-1.png)![](fig-vignettes-meta-ct-var-error-2.png)

## Stage 1: Person-Specific VAR Model

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`OpenMx`](https://openmx.ssri.psu.edu/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`fitVARMxID`](https://github.com/jeksterslab/fitVARMxID)`)`

The `FitVARMxID` function fits a VAR model on each individual $`i`$.

> **Note:** Consider using the argument `ncores` to use multiple cores
> for parallel processing.

\
`fit`` ``<-`` `[`FitVARMxID`](https://jeksterslab.github.io/fitVARMxID//reference/FitVARMxID.html)`(`\
`  data ``=`` ``data``,`\
`  observed ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"y1"``, ``"y2"``)``,`\
`  id ``=`` ``"id"``,`\
`  ct ``=`` ``TRUE``,`\
`  time ``=`` ``"time"``,`\
`  center ``=`` ``TRUE``,`\
`  ncores ``=`` ``parallel``::`[`detectCores`](https://rdrr.io/r/parallel/detectCores.html)`(``)`\
`)`

\
[`summary`](https://rdrr.io/r/base/summary.html)`(`\
`  ``fit``,`\
`  means ``=`` ``TRUE`\
`)`\
`#> Call:`\
`#> FitVARMxID(data = data, observed = c("y1", "y2"), id = "id", `\
`#>     time = "time", ct = TRUE, center = TRUE, ncores = parallel::detectCores())`\
`#> `\
`#> Convergence:`\
`#> 29.0%`\
`#> `\
`#> Cases with the following IDs did not converge:`\
`#> 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 24 25 26 27 28 30 31 35 39 41 43 45 46 52 53 57 58 59 64 65 66 67 68 69 70 71 72 73 74 75 76 77 78 79 80 81 82 83 84 85 86 88 89 90 91 92 94 95 99`\
`#> `\
`#> Means of the estimated paramaters per individual.`\
`#>   mu[1,1]   mu[2,1] beta[1,1] beta[2,1] beta[1,2] beta[2,2]  psi[1,1]  psi[2,1] `\
`#>    3.1164    2.3496   -1.3515   -0.1302   -0.1601   -1.3895    1.3006    0.5668 `\
`#>  psi[2,2] `\
`#>    1.5591`

## Stage 2: Random-Effects Meta-Analysis of Person-Specific Set Points and Dynamics

We synthesize the person-specific estimates to recover population-level
effects and their between-person variability. We use a random-effects
model so the pooled mean reflects both within-person estimation
uncertainty and between-person heterogeneity.

All available parameters are meta-analyzed by default. Setting
`cov_dyn = FALSE`, meta-analyzes only the set points and drift matrix.
Setting `tau_sqr_l_free`, such that covariances between `mu` and `beta`
are constained to zero, simplifies the random effects.

\
`tau_sqr_l_free`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``FALSE``, ``FALSE``, ``FALSE``, ``FALSE``, ``FALSE``, ``FALSE``,`\
`    ``TRUE``, ``FALSE``, ``FALSE``, ``FALSE``, ``FALSE``, ``FALSE``,`\
`    ``FALSE``, ``FALSE``, ``FALSE``, ``FALSE``, ``FALSE``, ``FALSE``,`\
`    ``FALSE``, ``FALSE``, ``TRUE``, ``FALSE``, ``FALSE``, ``FALSE``,`\
`    ``FALSE``, ``FALSE``, ``TRUE``, ``TRUE``, ``FALSE``, ``FALSE``,`\
`    ``FALSE``, ``FALSE``, ``TRUE``, ``TRUE``, ``TRUE``, ``FALSE`\
`  ``)``,`\
`  byrow ``=`` ``TRUE``,`\
`  nrow ``=`` ``6``,`\
`  ncol ``=`` ``6`\
`)`\
`# FALSE values in tau_sqr_l_free will be treated as fixed values.`\
`# TRUE values in tau_sqr_l_free will be treated as starting values.`\
`tau_sqr_l_values`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` ``0``,`\
`  nrow ``=`` ``6``,`\
`  ncol ``=`` ``6`\
`)`

> **Note:** Consider using the argument `ncores` to use multiple cores
> for parallel processing.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`metaDyn`](https://github.com/jeksterslab/metaDyn)`)`\
`metavar`` ``<-`` `[`MetaVARMx`](https://jeksterslab.github.io/metaDyn/reference/MetaVARMx.md)`(`\
`  object ``=`` ``fit``,`\
`  tau_sqr_l_free ``=`` ``tau_sqr_l_free``,`\
`  tau_sqr_l_values ``=`` ``tau_sqr_l_values``,`\
`  cov_dyn ``=`` ``FALSE``,`\
`  ncores ``=`` ``parallel``::`[`detectCores`](https://rdrr.io/r/parallel/detectCores.html)`(``)`\
`)`\
`` #> Error in `model$algebras`: ``\
`#> ! $ operator is invalid for atomic vectors`

\
[`summary`](https://rdrr.io/r/base/summary.html)`(``metavar``)`\
`#> Error:`\
`#> ! object 'metavar' not found`

### Normal Theory Confidence Intervals

\
[`confint`](https://rdrr.io/r/stats/confint.html)`(``metavar``, level ``=`` ``0.95``)`\
`#> Error:`\
`#> ! object 'metavar' not found`

\
[`confint`](https://rdrr.io/r/stats/confint.html)`(``metavar``, level ``=`` ``0.99``)`\
`#> Error:`\
`#> ! object 'metavar' not found`

### Robust Confidence Intervals

\
[`confint`](https://rdrr.io/r/stats/confint.html)`(``metavar``, level ``=`` ``0.95``, robust ``=`` ``TRUE``)`\
`#> Error:`\
`#> ! object 'metavar' not found`

\
[`confint`](https://rdrr.io/r/stats/confint.html)`(``metavar``, level ``=`` ``0.99``, robust ``=`` ``TRUE``)`\
`#> Error:`\
`#> ! object 'metavar' not found`

- The fixed part of the random-effects model gives pooled means
  $`\boldsymbol{\alpha} = \mathbb{E} \left[ \mathrm{Vec} \left( \boldsymbol{\mu}, \boldsymbol{\beta} \right)  \right]`$.
- The random part yields between-person covariances
  ($`\boldsymbol{\tau}^{2}`$) quantifying heterogeneity in set point
  ($`\boldsymbol{\mu}`$) and dynamics ($`\boldsymbol{\beta}`$) across
  individuals.

\
`means`` ``<-`` `[`extract`](https://jeksterslab.github.io/metaDyn/reference/extract.md)`(``metavar``, what ``=`` ``"alpha"``)`\
`#> Error:`\
`#> ! object 'metavar' not found`\
`means`\
`#> Error:`\
`#> ! object 'means' not found`\
`covariances`` ``<-`` `[`extract`](https://jeksterslab.github.io/metaDyn/reference/extract.md)`(``metavar``, what ``=`` ``"tau_sqr"``)`\
`#> Error:`\
`#> ! object 'metavar' not found`\
`covariances`\
`#> Error:`\
`#> ! object 'covariances' not found`

## Summary

This vignette demonstrates a two-stage hierarchical estimation approach
for dynamic systems: 1. individual-level CT-VAR estimation, and\
2\. population-level meta-analysis of person-specific set points and
dynamics.

## References

Cheung, M. W.-L. (2015). *Meta-analysis: A structural equation modeling
approach*. Wiley. <https://doi.org/10.1002/9781118957813>

R Core Team. (2026). *R: A language and environment for statistical
computing*. R Foundation for Statistical Computing.
<https://www.R-project.org/>
