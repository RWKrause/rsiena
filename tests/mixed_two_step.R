## Two-step effects with direction codes (F forward, E either,
## R reciprocated): transTrip.FR, .FE, .EE, WWX.EE, .FR, WXX.FE, .ER,
## XWX.ER, .FE.
## The statistic for ego i is sum_j x_ij sum_h A_ih B_hj, where A is the
## first step (in the first network) and B the second step (in the second
## network). A first step "either" was computed as "reciprocated", so the
## EE and ER effects counted the wrong two-paths.
library(RSiena)
setwd(tempdir())

xnet <- as_dependent_rsiena(array(c(s501, s502), dim = c(50, 50, 2)))
wnet <- as_dependent_rsiena(array(c(s503, s501), dim = c(50, 50, 2)))
dat <- make_data_rsiena(xnet, wnet)
eff <- make_specification(dat)
eff <- set_effect(eff, list(transTrip.FR, transTrip.FE, transTrip.EE),
  depvar = "xnet")
eff <- set_effect(eff,
  list(WWX.EE, WWX.FR, WXX.FE, WXX.ER, XWX.ER, XWX.FE),
  depvar = "xnet", covar1 = "wnet")
alg <- set_algorithm_saom(seed = 1, n3 = 5, nsub = 0, simOnly = TRUE)
fit <- siena(dat, eff, control_algo = alg, batch = TRUE, silent = TRUE)

target <- function(name) {
  fit$targets[fit$effects$shortName == name & fit$effects$name == "xnet"]
}

## Evaluation targets are computed with the own network at the end of the
## period and the other network at its start.
x <- s502
w <- s503
diag(x) <- 0
diag(w) <- 0
either <- function(a) pmax(a, t(a))
recip <- function(a) a * t(a)
stat <- function(a, b) sum(x * (a %*% b))

expected <- c(
  transTrip.FR = stat(x, recip(x)),
  transTrip.FE = stat(x, either(x)),
  transTrip.EE = stat(either(x), either(x)),
  WWX.EE = stat(either(w), either(w)),
  WWX.FR = stat(w, recip(w)),
  WXX.FE = stat(w, either(x)),
  WXX.ER = stat(either(w), recip(x)),
  XWX.ER = stat(either(x), recip(w)),
  XWX.FE = stat(x, either(w))
)
found <- vapply(names(expected), target, numeric(1))
print(cbind(found, expected))
stopifnot(isTRUE(all.equal(unname(found), unname(expected))))
