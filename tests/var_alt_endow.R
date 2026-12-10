## Endowment statistic of varAlt: the sum over the actors i whose behavior
## decreased, with alters in the start network, of
## z_i(end) (v_i(end) - v) - z_i(start) (v_i(start) - v),
## where v_i is the variance of the alters' values (0 for one alter), v the
## overall variance and z centered. Before RSiena 1.7.2 the term with v was
## also added for actors whose behavior increased.
library(RSiena)
setwd(tempdir())

x0 <- s501
beh <- s50a[, 1:2]
net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
drink <- sienaDependent(beh, type = "behavior")
dat <- sienaDataCreate(net, drink)
v <- attr(dat$depvars$drink, "variance")
stopifnot(is.numeric(v), length(v) == 1)
centered <- beh - mean(beh)
start <- centered[, 1]
end <- centered[, 2]
stopifnot(any(end > start & rowSums(x0) > 0))

alter_var <- function(values) {
  if (length(values) < 2) {
    return(0)
  }
  mean(values^2) - mean(values)^2
}
expected <- 0
for (i in which(start > end & rowSums(x0) > 0)) {
  alters <- which(x0[i, ] == 1)
  expected <- expected + end[i] * (alter_var(end[alters]) - v) -
    start[i] * (alter_var(start[alters]) - v)
}

eff <- getEffects(dat)
row <- which(eff$shortName == "varAlt" & eff$type == "endow" &
  eff$name == "drink")
stopifnot(length(row) == 1)
eff$include[row] <- TRUE
alg <- sienaAlgorithmCreate(nsub = 0, n3 = 2, simOnly = TRUE, seed = 1,
  projname = NULL)
fit <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
found <- fit$targets[fit$effects$shortName == "varAlt" &
  fit$effects$type == "endow"]
if (!isTRUE(all.equal(unname(found), unname(expected)))) {
  stop(sprintf("varAlt: found %.10g, expected %.10g", found, expected))
}
