library(testthat)
library(OpenMx)
if (requireNamespace("metaSEM")) {
  library(metaSEM)
}
library(metaDyn)
# CRAN: at most two cores.
OpenMx::mxOption(key = "Number of Threads", value = 1L)
test_check("metaDyn")
