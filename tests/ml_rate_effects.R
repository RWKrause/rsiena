## Maximum likelihood with rate effects other than the basic rates.
## The complete-data log likelihood of a chain (calculateLikelihood, eq. (21)
## of Snijders, Koskinen and Schweinberger, 2010) is differentiated
## numerically with respect to the rate parameters, and compared with the
## scores and the derivative matrix that the C++ code gives for that chain.
## Before, rate effects other than the basic rates stopped ML estimation.
library(RSiena)
net <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
alc <- coCovar(s50a[, 1])
dat <- sienaDataCreate(net, alc)
eff <- getEffects(dat)
eff <- includeEffects(eff, RateX, type = "rate", interaction1 = "alc")
eff <- includeEffects(eff, outRate, type = "rate")
eff <- includeEffects(eff, transTrip)
alg <- sienaAlgorithmCreate(projname = NULL, seed = 2, maxlike = TRUE,
	nsub = 1, n3 = 20)

## keep the stored chains of the estimation
keep <- new.env()
origTerminate <- RSiena:::terminateFRAN
assignInNamespace("terminateFRAN", function(z, x)
{
	keep$f <- RSiena:::FRANstore()
	keep$z <- z
	origTerminate(z, x)
}, "RSiena")
fit <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
assignInNamespace("terminateFRAN", origTerminate, "RSiena")
stopifnot(all(is.finite(fit$theta)), all(is.finite(fit$se)))

f <- keep$f
z <- keep$z
theta <- fit$theta
rates <- which(z$requestedEffects$type == "rate")

for (period in 1:2)
{
	chainLoglik <- function(th)
	{
		.Call(RSiena:::C_getChainProbabilities, f$pData, f$pModel,
			1L, as.integer(period), 1L, f$myeffects, th, TRUE)
	}
	ans <- chainLoglik(theta)
	score <- ans[[2]]
	h <- 1e-5
	numScore <- sapply(rates, function(k)
	{
		up <- theta
		up[k] <- up[k] + h
		down <- theta
		down[k] <- down[k] - h
		(chainLoglik(up)[[1]] - chainLoglik(down)[[1]]) / (2 * h)
	})
	print(rbind(analytic = score[rates], numerical = numScore))
	stopifnot(all(abs(score[rates] - numScore) <=
		1e-5 * pmax(1, abs(numScore))))

	## second derivatives: numerical derivatives of the scores, and the
	## derivative matrix of the same chain (no MH steps)
	ml <- .Call(RSiena:::C_mlPeriod, TRUE, f$pData, f$pModel, f$myeffects,
		theta, 1L, as.integer(period), 0L, FALSE, FALSE, FALSE, FALSE, FALSE)
	dff <- as.matrix(RSiena:::reformatDerivs(z, f, list(ml[[7]]))[[1]])
	stopifnot(isTRUE(all.equal(ml[[1]][rates], score[rates])))
	numHessian <- sapply(rates, function(k)
	{
		up <- theta
		up[k] <- up[k] + h
		down <- theta
		down[k] <- down[k] - h
		(chainLoglik(up)[[2]][rates] - chainLoglik(down)[[2]][rates]) / (2 * h)
	})
	print(round(rbind(analytic = -dff[rates, rates], numerical = numHessian),
		4))
	stopifnot(all(abs(-dff[rates, rates] - numHessian) <=
		1e-4 * pmax(1, abs(numHessian))))
}

## The rate effects for both kinds of rate statistics are estimated.
print(cbind(theta = round(fit$theta, 3), se = round(fit$se, 3)))

## multi_siena with a random rate effect and stored scores (the scores
## stopped with the same error)
setwd(tempdir())
groupData <- function(idx)
{
	net <- as_dependent_rsiena(array(c(s501[idx, idx], s502[idx, idx],
		s503[idx, idx]), dim = c(length(idx), length(idx), 3)))
	alc <- as_covariate_rsiena(s50a[idx, 1])
	make_data_rsiena(net, alc)
}
gd <- make_group_rsiena(list(groupData(1:25), groupData(26:50)))
effg <- make_specification(gd)
effg <- set_effect(effg, RateX, type = "rate", covar1 = "alc", random = TRUE)
mc <- set_algorithm_mcmc(nprewarm = 5, nwarm = 5, nmain = 10,
	nrunMHBatches = 5)
res <- suppressMessages(multi_siena(data = gd, effects = effg,
	control_algo = set_algorithm_saom(seed = 1), control_mcmc = mc,
	saveFreq = 0, storeScores = TRUE))
stopifnot(inherits(res, "sienaBayesFit"),
	all(is.finite(res$ThinnedScores)),
	all(is.finite(res$ThinPosteriorMu)))
