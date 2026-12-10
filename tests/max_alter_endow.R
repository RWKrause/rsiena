## Endowment statistic of maxAlt and minAlt: as for avAlt, the sum over
## the actors i whose behavior decreased of
## z_i(end) max_j z_j(end) - z_i(start) max_j z_j(start),
## over the alters j of i in the start network, with centered values.
## Before RSiena 1.7.2 the factors z_i were missing.
library(RSiena)
setwd(tempdir())

x0 <- s501
beh <- s50a[, 1:2]
net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
drink <- sienaDependent(beh, type = "behavior")
dat <- sienaDataCreate(net, drink)
centered <- beh - mean(beh)
start <- centered[, 1]
end <- centered[, 2]

expected_endow <- function(alter_stat) {
  total <- 0
  for (i in which(start > end & rowSums(x0) > 0)) {
    alters <- which(x0[i, ] == 1)
    total <- total + end[i] * alter_stat(end[alters]) -
      start[i] * alter_stat(start[alters])
  }
  total
}

eff0 <- getEffects(dat)
alg <- sienaAlgorithmCreate(nsub = 0, n3 = 2, simOnly = TRUE, seed = 1,
  projname = NULL)
stats <- list(avAlt = mean, maxAlt = max, minAlt = min)
for (sn in names(stats)) {
  eff <- eff0
  row <- which(eff$shortName == sn & eff$type == "endow" &
    eff$name == "drink")
  stopifnot(length(row) == 1)
  eff$include[row] <- TRUE
  fit <- siena07(alg, data = dat, effects = eff, batch = TRUE,
    silent = TRUE)
  found <- fit$targets[fit$effects$shortName == sn &
    fit$effects$type == "endow"]
  expected <- expected_endow(stats[[sn]])
  if (!isTRUE(all.equal(unname(found), unname(expected)))) {
    stop(sprintf("%s: found %.10g, expected %.10g", sn, found, expected))
  }
}
