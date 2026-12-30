## Binary rate effects of zero degrees: outIsoRate (outdegree 0), inIsoRate
## (indegree 0) and isoRate (both 0). Checked are: the effects that are
## available for each kind of network, the targets, the simulated rates and
## scores (method of moments), and the scores for maximum likelihood.
library(RSiena)

iso <- c("outIsoRate", "inIsoRate", "isoRate")
x1 <- s501
x2 <- s502
## the friendship data have few isolates: make some of each kind
x1[1:8, ] <- 0
x1[, 5:14] <- 0
zero <- list(outIsoRate = rowSums(x1) == 0, inIsoRate = colSums(x1) == 0,
	isoRate = rowSums(x1) == 0 & colSums(x1) == 0)
stopifnot(sapply(zero, sum) > 0, !identical(zero[[1]], zero[[3]]))
net <- sienaDependent(array(c(x1, x2), dim = c(50, 50, 2)))
beh <- sienaDependent(s50a[, 1:2], type = "behavior")
dat <- sienaDataCreate(net, beh)

available <- function(eff, name)
{
	intersect(iso, eff$shortName[eff$name == name & eff$type == "rate"])
}
addRates <- function(eff, effects, ...)
{
	for (e in effects)
	{
		eff <- includeEffects(eff, e, character = TRUE, type = "rate",
			verbose = FALSE, ...)
	}
	eff
}

## targets: amount of change of the actors with zero degrees at the start
eff <- getEffects(dat)
stopifnot(identical(available(eff, "net"), iso),
	identical(available(eff, "beh"), iso))
effAll <- addRates(eff, iso)
effAll <- addRates(effAll, iso, name = "beh", interaction1 = "net")
inc <- effAll[effAll$include, ]
targets <- RSiena:::getTargets(dat, effAll)[, 1]
netChange <- rowSums(abs(x1 - x2))
behChange <- abs(s50a[, 2] - s50a[, 1])
for (e in iso)
{
	stopifnot(
		targets[inc$name == "net" & inc$shortName == e] ==
			sum(netChange[zero[[e]]]),
		targets[inc$name == "beh" & inc$shortName == e] ==
			sum(behChange[zero[[e]]]))
}

## symmetric and two-mode networks
sym <- array(c(pmax(x1, t(x1)), pmax(x2, t(x2))), dim = c(50, 50, 2))
symnet <- sienaDependent(sym)
datSym <- sienaDataCreate(symnet, beh)
effSym <- getEffects(datSym)
stopifnot(available(effSym, "symnet") == "isoRate",
	available(effSym, "beh") == "isoRate")
effSym <- addRates(effSym, "isoRate")
effSym <- addRates(effSym, "isoRate", name = "beh", interaction1 = "symnet")
actors <- sienaNodeSet(50, "actors")
clubs <- sienaNodeSet(20, "clubs")
two <- array(c(x1[, 1:20], x2[, 1:20]), dim = c(50, 20, 2))
twonet <- sienaDependent(two, type = "bipartite",
	nodeSet = c("actors", "clubs"))
beh2 <- sienaDependent(s50a[, 1:2], type = "behavior", nodeSet = "actors")
datTwo <- sienaDataCreate(twonet, beh2, nodeSets = list(actors, clubs))
effTwo <- getEffects(datTwo)
stopifnot(available(effTwo, "twonet") == "outIsoRate",
	available(effTwo, "beh2") == "outIsoRate")
effTwo <- addRates(effTwo, "outIsoRate")
effTwo <- addRates(effTwo, "outIsoRate", name = "beh2",
	interaction1 = "twonet")
tgTwo <- RSiena:::getTargets(datTwo, effTwo)[, 1]
incTwo <- effTwo[effTwo$include, ]
out0 <- rowSums(two[, , 1]) == 0
stopifnot(tgTwo[incTwo$shortName == "outIsoRate"] ==
	c(sum(abs(two[, , 1] - two[, , 2])[out0, ]), sum(behChange[out0])))

simulate <- function(data, effects, n3, simOnly, ...)
{
	alg <- sienaAlgorithmCreate(projname = NULL, seed = 123, n3 = n3,
		nsub = 0, simOnly = simOnly, cond = FALSE, ...)
	siena07(alg, data = data, effects = effects, batch = TRUE, silent = TRUE,
		returnDeps = simOnly)
}
setValues <- function(eff, values, fix = FALSE)
{
	eff$initialValue[eff$include] <- values
	eff$fix[eff$include] <- fix
	eff
}

## Simulated rates for a behavior variable. The network hardly changes (rate
## 0.01), and with a strong negative parameter the actors whose degree is
## still zero at the end do not change their behavior, while the actors
## with other degrees do.
for (e in iso)
{
	effOne <- addRates(eff, e, name = "beh", interaction1 = "net")
	vals <- effOne$initialValue[effOne$include]
	incOne <- effOne[effOne$include, ]
	vals[incOne$name == "net" & incOne$shortName == "Rate"] <- 0.01
	vals[incOne$name == "beh" & incOne$shortName == "Rate"] <- 5
	vals[incOne$shortName == e] <- -12
	fit <- simulate(dat, setValues(effOne, vals, TRUE), 30, TRUE)
	changed <- sapply(fit$sims, function(s) s[[1]]$beh[[1]] != s50a[, 1])
	stillZero <- sapply(fit$sims, function(s)
	{
		ties <- s[[1]]$net[[1]]
		out0 <- !(1:50 %in% ties[, 1])
		in0 <- !(1:50 %in% ties[, 2])
		zero[[e]] & switch(e, outIsoRate = out0, inIsoRate = in0,
			isoRate = out0 & in0)
	})
	stopifnot(sum(stillZero) > 50, !any(changed[stillZero]),
		mean(changed[!zero[[e]], ]) > 0.3)
}

## Scores of the method of moments. Their mean must be 0 for simulations at
## the same parameters; this fails if the score uses the degrees after the
## ministep instead of those that determined the rate. The derivative from the
## scores must agree with a central difference of simulated means. Both
## within 4 Monte Carlo standard errors.
checkScores <- function(data, eff, short, n3 = 1500, h = 0.25)
{
	inc <- eff[eff$include, ]
	vals <- inc$initialValue
	k <- which(inc$shortName %in% short)
	vals[k] <- 0.3
	fit <- simulate(data, setValues(eff, vals), n3, FALSE, findiff = FALSE)
	for (r in k)
	{
		score <- fit$ssc[, 1, r]
		z <- mean(score) / (sd(score) / sqrt(n3))
		up <- down <- vals
		up[r] <- up[r] + h
		down[r] <- down[r] - h
		sfUp <- simulate(data, setValues(eff, up, TRUE), n3, TRUE)$sf[, r]
		sfDown <- simulate(data, setValues(eff, down, TRUE), n3, TRUE)$sf[, r]
		numerical <- (mean(sfUp) - mean(sfDown)) / (2 * h)
		products <- (fit$sf[, r] - mean(fit$sf[, r])) * (score - mean(score))
		se <- sqrt(var(products) / n3 +
			(var(sfUp) + var(sfDown)) / n3 / (2 * h)^2)
		cat(inc$name[r], inc$shortName[r], "mean score z", round(z, 2),
			"derivative", mean(products), "differences", numerical, "se", se,
			"\n")
		stopifnot(abs(z) < 4, abs(mean(products) - numerical) < 4 * se)
	}
}
checkScores(dat, effAll, iso)
checkScores(datSym, effSym, "isoRate")
checkScores(datTwo, effTwo, "outIsoRate")
## Maximum likelihood: scores of a chain against numerical derivatives of
## its log likelihood (as in ml_rate_effects.R).
datMl <- sienaDataCreate(net)
effMl <- addRates(getEffects(datMl), iso)
keep <- new.env()
origTerminate <- RSiena:::terminateFRAN
assignInNamespace("terminateFRAN", function(z, x)
{
	keep$f <- RSiena:::FRANstore()
	keep$z <- z
	origTerminate(z, x)
}, "RSiena")
fit <- siena07(sienaAlgorithmCreate(projname = NULL, seed = 2, maxlike = TRUE,
	nsub = 1, n3 = 20), data = datMl, effects = effMl, batch = TRUE,
	silent = TRUE)
assignInNamespace("terminateFRAN", origTerminate, "RSiena")
stopifnot(all(is.finite(fit$theta)))
rates <- which(keep$z$requestedEffects$type == "rate")
chainLoglik <- function(th)
{
	.Call(RSiena:::C_getChainProbabilities, keep$f$pData, keep$f$pModel,
		1L, 1L, 1L, keep$f$myeffects, th, TRUE)
}
score <- chainLoglik(fit$theta)[[2]][rates]
h <- 1e-5
numScore <- sapply(rates, function(k)
{
	step <- replace(numeric(length(fit$theta)), k, h)
	(chainLoglik(fit$theta + step)[[1]] -
		chainLoglik(fit$theta - step)[[1]]) / (2 * h)
})
print(rbind(analytic = score, numerical = numScore))
stopifnot(length(rates) == 4,
	all(abs(score - numScore) <= 1e-5 * pmax(1, abs(numScore))))
