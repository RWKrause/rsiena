## Endowment statistic of threshold: as for linear, the sum over the actors
## i whose behavior decreased of s_i(end) - s_i(start), with
## s_i = I{z_i >= p} (uncentered z); so minus the number of decreases that
## crossed the threshold. Before RSiena 1.7.2 it was the number of decreases
## that ended at or above p.
library(RSiena)
setwd(tempdir())

beh <- s50a[, 1:2]
net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
drink <- sienaDependent(beh, type = "behavior")
dat <- sienaDataCreate(net, drink)
start <- beh[, 1]
end <- beh[, 2]
alg <- sienaAlgorithmCreate(nsub = 0, n3 = 2, simOnly = TRUE, seed = 1,
  projname = NULL)
eff0 <- getEffects(dat)
row <- which(eff0$shortName == "threshold" & eff0$type == "endow" &
  eff0$name == "drink")
stopifnot(length(row) == 1)
for (p in 2:4) {
  decreased <- start > end
  expected <- sum((end >= p)[decreased]) - sum((start >= p)[decreased])
  eff <- eff0
  eff$include[row] <- TRUE
  eff$parm[row] <- p
  fit <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
  found <- fit$targets[fit$effects$shortName == "threshold" &
    fit$effects$type == "endow"]
  if (!isTRUE(all.equal(unname(found), expected))) {
    stop(sprintf("threshold, p = %d: found %g, expected %g", p, found,
      expected))
  }
}
