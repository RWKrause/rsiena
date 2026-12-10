## avDeg as endowment and creation effect. s_i = sum_j x_ij (T / n - c),
## T the total out-degree; as for outAct, the endowment target is minus the
## sum over the lost ties of the tie statistic T / n - c of the start
## network, the creation target the sum over the gained ties of that of
## the end network. T was taken from the network of lost (gained) ties.
library(RSiena)
setwd(tempdir())

net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
dat <- sienaDataCreate(net)
eff <- getEffects(dat)
eff <- includeEffects(eff, avDeg, verbose = FALSE)
eff <- includeEffects(eff, avDeg, type = "endow", verbose = FALSE)
eff <- includeEffects(eff, avDeg, type = "creation", verbose = FALSE)
cpar <- eff$parm[eff$shortName == "avDeg" & eff$type == "eval"]
alg <- sienaAlgorithmCreate(nsub = 0, n3 = 5, simOnly = TRUE, seed = 1,
  projname = NULL)
fit <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
target <- function(type) {
  fit$targets[fit$effects$shortName == "avDeg" & fit$effects$type == type]
}

n <- 50
x1 <- s501
x2 <- s502
tie_sum <- function(x, ties) {
  sum(ties) * (sum(x) / n - cpar)
}
expected <- c(
  eval = sum(rowSums(x2) * (sum(x2) / n - cpar)),
  endow = -tie_sum(x1, x1 == 1 & x2 == 0),
  creation = tie_sum(x2, x1 == 0 & x2 == 1)
)
found <- vapply(names(expected), target, numeric(1))
print(cbind(found, expected))
stopifnot(isTRUE(all.equal(unname(found), unname(expected))))
