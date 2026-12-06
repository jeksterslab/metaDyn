# Meta-Analysis of Discrete-Time Vector Autoregressive Model Estimates

## Dynamics Description

The *Stable Reciprocal Regulation* process represents a bivariate
dynamic system in which two latent psychological constructs—such as
negative and positive affect—mutually influence each other over time.
Each construct shows moderate self-regulation (autoregressive effects)
and mild opposing cross-effects, reflecting an equilibrium-seeking
mechanism characteristic of emotional balance.

Individuals vary in their self-regulatory tendencies and in the strength
of these antagonistic couplings. At the population level, the transition
matrix indicates that increases in one construct are followed by slight
decreases in the other, producing a stable, damped oscillatory pattern
around individual equilibrium points. The process noise covariance
allows for small correlated disturbances, while measurement errors are
assumed to be minimal and symmetric across indicators.

This dynamic pattern captures a psychologically plausible process of
*reciprocal inhibition*—where short-term fluctuations in one system
component (e.g., negative affect) are naturally counteracted by
adjustments in its counterpart (e.g., positive affect), leading to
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
  \boldsymbol{\eta}_{i, t} = \boldsymbol{\alpha}_{i} + \boldsymbol{\beta}_{i} \boldsymbol{\eta}_{i, t - 1} + \boldsymbol{\zeta}_{i, t}, \quad \mathrm{with} \quad \boldsymbol{\zeta}_{i, t} \sim \mathcal{N}   \left( \mathbf{0}, \boldsymbol{\Psi} \right)
\end{equation}
```
where $`\boldsymbol{\eta}_{i, t}`$, $`\boldsymbol{\eta}_{i, t - 1}`$,
and $`\boldsymbol{\zeta}_{i, t}`$ are random variables, and
$`\boldsymbol{\beta}_{i}`$, and $`\boldsymbol{\Psi}`$ are model
parameters. Here, $`\boldsymbol{\eta}_{i, t}`$ is a vector of latent
variables at time $`t`$ and individual $`i`$,
$`\boldsymbol{\eta}_{i, t - 1}`$ represents a vector of latent variables
at time $`t - 1`$ and individual $`i`$, and
$`\boldsymbol{\zeta}_{i, t}`$ represents a vector of dynamic noise at
time $`t`$ and individual $`i`$. $`\boldsymbol{\beta}_{i}`$ is a matrix
of autoregression and cross regression coefficients for individual
$`i`$, and $`\boldsymbol{\Psi}`$ the covariance matrix of
$`\boldsymbol{\zeta}_{i, t}`$ that is invariant across all individuals.
In this model, $`\boldsymbol{\Psi}`$ is a symmetric matrix.

### Alternative Parameterization

An alternative parameterization of the dynamic structure that directly
estimates the set point vector $`\boldsymbol{\mu}_{i}`$ is given by
``` math
\begin{equation}
  \boldsymbol{\eta}_{i, t} = \boldsymbol{\mu}_{i} + \boldsymbol{\beta}_{i} \left( \boldsymbol{\eta}_{i, t - 1} - \boldsymbol{\mu}_{i} \right) + \boldsymbol{\zeta}_{i, t} .
\end{equation}
```

Algebraic manipulation of the equation results in the following
``` math
\begin{equation}
  \boldsymbol{\eta}_{i, t} = \boldsymbol{\mu}_{i} - \boldsymbol{\beta}_{i} \boldsymbol{\mu}_{i} + \boldsymbol{\beta}_{i} \boldsymbol{\eta}_{i, t - 1} + \boldsymbol{\zeta}_{i, t} ,
\end{equation}
```
where we can see that the intercept vector $`\boldsymbol{\alpha}_{i}`$
is implied by
$`\boldsymbol{\mu}_{i} - \boldsymbol{\beta}_{i} \boldsymbol{\mu}_{i}`$.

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

Let the transition matrix $`\boldsymbol{\beta}`$ be normally distributed
with the following means
``` math
\begin{equation}
  \left(
    \begin{array}{cc}
      0.28 & -0.048 \\
      -0.035 & 0.26 \\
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

The `SimMuN` and `SimBetaN` functions from the `simStateSpace` package
generate random set point vectors and transition matrices from the
multivariate normal distribution. Note that the `SimBetaN` function
generates transition matrices that are weakly stationary with an option
to set lower and upper bounds.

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
`#> [1,] 1.4403549 0.5646226`\
`#> [2,] 0.5646226 1.6885649`\
`# first sigma0_l in the list of length n`\
`sigma0_l``[[``1``]``]`` ``# sigma0_l <- t(chol(sigma0))`\
`#>           [,1]     [,2]`\
`#> [1,] 1.2001479 0.000000`\
`#> [2,] 0.4704608 1.211293`\
`# first alpha in the list of length n`\
`alpha``[[``1``]``]`\
`#> [1] 1.678968 2.010503`\
`# first beta in the list of length n`\
`beta``[[``1``]``]`\
`#>             [,1]        [,2]`\
`#> [1,]  0.32874206 -0.05498069`\
`#> [2,] -0.07362662  0.29317209`\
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

![](fig-vignettes-meta-dt-var-no-error-1.png)![](fig-vignettes-meta-dt-var-no-error-2.png)

### Using the `SimSSMVARIVary` Function from the `simStateSpace` Package to Simulate Data

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`simStateSpace`](https://github.com/jeksterslab/simStateSpace)`)`\
`sim`` ``<-`` `[`SimSSMVARIVary`](https://jeksterslab.github.io/simStateSpace//reference/SimSSMVARIVary.html)`(`\
`  n ``=`` ``n``,`\
`  time ``=`` ``time``,`\
`  mu0 ``=`` ``mu0``,`\
`  sigma0_l ``=`` ``sigma0_l``,`\
`  alpha ``=`` ``alpha``,`\
`  beta ``=`` ``beta``,`\
`  psi_l ``=`` ``psi_l`\
`)`\
`data`` ``<-`` `[`as.data.frame`](https://rdrr.io/r/base/as.data.frame.html)`(``sim``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``data``)`\
`#>   id time        y1       y2`\
`#> 1  1    0 2.2494783 1.541912`\
`#> 2  1    1 2.8646254 2.346091`\
`#> 3  1    2 0.8218736 3.348071`\
`#> 4  1    3 2.4900816 2.282659`\
`#> 5  1    4 2.7074414 3.944741`\
`#> 6  1    5 2.9755157 2.667683`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim``)`

![](fig-vignettes-meta-dt-var-error-1.png)![](fig-vignettes-meta-dt-var-error-2.png)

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
`#>     center = TRUE, ncores = parallel::detectCores())`\
`#> `\
`#> Convergence:`\
`#> 100.0%`\
`#> `\
`#> Means of the estimated parameters over the ids.`\
`#>     block parameter to from     est`\
`#>  setpoint   mu[1,1] y1 <NA>  2.9733`\
`#>  setpoint   mu[2,1] y2 <NA>  2.1842`\
`#>   effects beta[1,1] y1   y1  0.2711`\
`#>   effects beta[2,1] y2   y1 -0.0659`\
`#>   effects beta[1,2] y1   y2 -0.0543`\
`#>   effects beta[2,2] y2   y2  0.2394`\
`#>     noise  psi[1,1] y1   y1  1.2932`\
`#>     noise  psi[2,1] y2   y1  0.5612`\
`#>     noise  psi[2,2] y2   y2  1.5390`

## Stage 2: Random-Effects Meta-Analysis of Person-Specific Set Points and Dynamics

We synthesize the person-specific estimates to recover population-level
effects and their between-person variability. We use a random-effects
model so the pooled mean reflects both within-person estimation
uncertainty and between-person heterogeneity.

All available parameters are meta-analyzed by default. Setting
`cov_dyn = FALSE`, meta-analyzes only the set points and transition
matrix. Setting `tau_sqr_l_free`, such that covariances between `mu` and
`beta` are constained to zero, simplifies the random effects.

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
for dynamic systems: 1. individual-level DT-VAR estimation, and\
2\. population-level meta-analysis of person-specific set points and
dynamics.

## References

Cheung, M. W.-L. (2015). *Meta-analysis: A structural equation modeling
approach*. Wiley. <https://doi.org/10.1002/9781118957813>

R Core Team. (2026). *R: A language and environment for statistical
computing*. R Foundation for Statistical Computing.
<https://www.R-project.org/>
