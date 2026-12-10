## Endowment statistics.
library(RSiena)

## outAct.c: the endowment statistic is sum_i (outdegree_i - mean) * lost_i,
## with the out-degree at the start of the period. The code cut
## outdegree - mean to an integer: -19 instead of -39.76 (network endowment
## targets are negated).
dat <- sienaDataCreate(friends = sienaDependent(array(c(s501, s502),
	dim = c(50, 50, 2))))
eff <- setEffect(getEffects(dat), outAct.c, type = "endow", verbose = FALSE)
tg <- RSiena:::getTargets(dat, eff)
lost <- rowSums(s501 == 1 & s502 == 0)
centering <- mean(c(rowSums(s501), rowSums(s502)))
expected <- -sum((rowSums(s501) - centering) * lost)
stopifnot(isTRUE(all.equal(tg[nrow(tg), 1], expected)),
	abs(expected + 39.76) < 1e-8)
act <- RSiena:::getTheActorStatistics(dat, eff)[[1]][[2]]
stopifnot(isTRUE(all.equal(sum(act[[length(act)]]), -expected)))