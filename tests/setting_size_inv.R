## settingSizeActInv: the statistic was log(size) (chosen by the effect
## parameter, which is 0, before the inverse version was considered), and
## the inverse version itself was 1/(size + 1) in integer arithmetic, so 0.
## Now it is the sum of 1/(size + 1) over the actors, as the contributions:
## positive, at most n/2, and not the statistic of settingSizeActLog.
library(RSiena)
setwd(tempdir())

mynet <- as_dependent_rsiena(array(c(s501, s502), dim = c(50, 50, 2)))
dat <- RSiena:::createSettings(make_data_rsiena(mynet), "mynet")
eff <- make_specification(dat)
eff <- includeEffects(eff, settingSizeActInv, settingSizeActLog)
alg <- set_algorithm_saom(seed = 1, n3 = 5, nsub = 0, simOnly = TRUE)
fit <- siena(dat, eff, control_algo = alg, batch = TRUE, silent = TRUE)

target <- function(name) {
  fit$targets[fit$effects$shortName == name]
}
inv <- target("settingSizeActInv")
logged <- target("settingSizeActLog")
stopifnot(
  length(inv) == 1, length(logged) == 1,
  inv > 0, inv <= 50 / 2,
  abs(inv - logged) > 1e-6
)
