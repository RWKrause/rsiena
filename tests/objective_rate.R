## The objective-dependent rate (rate effect objRate).
## rate_i = rho * exp(alpha * (V_i - c)), V_i = log(mean(exp(D_ij))) over all
## options j of actor i, D_ij the change of the objective function.
library(RSiena)
net <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
dat <- sienaDataCreate(net)
base <- includeEffects(getEffects(dat), transTrip)
eff <- setEffect(base, objRate, type = "rate", parameter = -165)

## 1. With alpha = 0 the simulations are those of the usual model.
simulate <- function(effects)
{
	siena07(sienaAlgorithmCreate(projname = NULL, simOnly = TRUE, nsub = 0,
		n3 = 20, cond = FALSE, seed = 1), data = dat, effects = effects,
		batch = TRUE, silent = TRUE, returnChains = TRUE)
}
old <- simulate(base)
new <- simulate(eff)
stopifnot(isTRUE(all.equal(old$sf, new$sf[, -3], check.attributes = FALSE)))

## 2. The probabilities of the chosen actors in a simulated chain are those of
## the definition.
theta <- c(6, 5, 0.7, -2.4, 2.1, 0.5)
eff$initialValue[eff$include] <- theta
chain <- simulate(eff)$chain[[1]][[1]][[1]]
x <- s501
for (step in chain)
{
	contribution <- theta[4] + theta[5] * t(x) +
		theta[6] * (x %*% x + x %*% t(x))
	D <- (1 - 2 * x) * contribution
	diag(D) <- 0
	rate <- theta[1] * exp(theta[3] * (log(rowMeans(exp(D))) + 1.65))
	ego <- step[[4]] + 1
	alter <- step[[5]] + 1
	stopifnot(abs(step[[8]] - log(rate[ego] / sum(rate))) < 1e-8,
		abs(step[[7]] - 1 / sum(rate)) < 1e-8)
	if (ego != alter)
	{
		x[ego, alter] <- 1 - x[ego, alter]
	}
}

## 3. Maximum likelihood: scores and derivatives of a chain are equal to
## numerical derivatives (see also ml_rate_effects.R).
keep <- new.env()
origTerminate <- RSiena:::terminateFRAN
assignInNamespace("terminateFRAN", function(z, x)
{
	keep$f <- RSiena:::FRANstore()
	keep$z <- z
	origTerminate(z, x)
}, "RSiena")
checkDerivatives <- function(eff, theta)
{
	eff$initialValue[eff$include] <- theta
	siena07(sienaAlgorithmCreate(projname = NULL, seed = 2, maxlike = TRUE,
		nsub = 0, n1 = 10, n3 = 10), data = dat, effects = eff, batch = TRUE,
		silent = TRUE)
	f <- keep$f
	chainLoglik <- function(th)
	{
		.Call(RSiena:::C_getChainProbabilities, f$pData, f$pModel, 1L, 1L, 1L,
			f$myeffects, th, TRUE)
	}
	h <- 1e-5
	shifted <- function(k, by) chainLoglik(replace(theta, k, theta[k] + by))
	k <- seq_along(theta)
	numScore <- sapply(k, function(k)
		(shifted(k, h)[[1]] - shifted(k, -h)[[1]]) / (2 * h))
	numHessian <- sapply(k, function(k)
		(shifted(k, h)[[2]] - shifted(k, -h)[[2]]) / (2 * h))
	stopifnot(all(abs(chainLoglik(theta)[[2]] - numScore) <=
		1e-5 * pmax(1, abs(numScore))))
	ml <- .Call(RSiena:::C_mlPeriod, TRUE, f$pData, f$pModel, f$myeffects,
		theta, 1L, 1L, 0L, FALSE, FALSE, FALSE, FALSE, FALSE)
	dff <- as.matrix(RSiena:::reformatDerivs(keep$z, f, list(ml[[7]]))[[1]])
	stopifnot(all(abs(-dff - numHessian) <= 1e-4 * pmax(1, abs(numHessian))),
		any(numScore != 0))
	numScore
}
checkDerivatives(eff, theta)
## Also together with another rate effect (here for outdegree 0).
effIso <- includeEffects(eff, outIsoRate, type = "rate")
thetaIso <- replace(rep(0, 7), effIso$shortName[effIso$include] == "outIsoRate",
	0.6)
thetaIso[effIso$shortName[effIso$include] != "outIsoRate"] <- theta
stopifnot(checkDerivatives(effIso, thetaIso)[3] != 0)
assignInNamespace("terminateFRAN", origTerminate, "RSiena")

## 4. localML stops with an error.
res <- try(siena07(sienaAlgorithmCreate(projname = NULL, seed = 2,
	maxlike = TRUE, localML = TRUE, nsub = 0, n3 = 10), data = dat,
	effects = eff, batch = TRUE, silent = TRUE), silent = TRUE)
stopifnot(inherits(res, "try-error"))

## 5. The centre is determined by siena07 if the internal parameter is 0: it is
## the mean of V_i at the starting values, over the first two waves.
auto <- siena07(sienaAlgorithmCreate(projname = NULL, nsub = 1, n3 = 20,
	n1 = 20, cond = FALSE, seed = 1), data = dat, effects = setEffect(base,
	objRate, type = "rate"), batch = TRUE, silent = TRUE)
e <- auto$requestedEffects
b <- e$initialValue[4:6]
V <- sapply(list(s501, s502), function(x)
{
	D <- (1 - 2 * x) * (b[1] + b[2] * t(x) + b[3] * (x %*% x + x %*% t(x)))
	diag(D) <- 0
	log(rowMeans(exp(D)))
})
stopifnot(e$parm[3] == round(100 * mean(V)))
stopifnot(grepl(paste0("centre ", e$parm[3], "/100"), e$effectName[3],
	fixed = TRUE), any(grepl(paste0("centre ", e$parm[3], "/100"),
	capture.output(print(auto)), fixed = TRUE)))
again <- updateTheta(setEffect(base, objRate, type = "rate"), auto)
stopifnot(again$parm[again$shortName == "objRate" & again$include] == e$parm[3])
stopifnot(grepl(paste0("centre ", e$parm[3], "/100"),
	again$effectName[again$shortName == "objRate" & again$include], fixed = TRUE))

## 6. A warning if phase 1 is short, not with a longer phase 1 or prevAns.
short <- function(n1, ...)
{
	found <- FALSE
	withCallingHandlers(siena07(sienaAlgorithmCreate(projname = NULL, nsub = 1,
		n3 = 10, n1 = n1, cond = FALSE, seed = 1), data = dat, effects = again,
		batch = TRUE, silent = TRUE, ...), warning = function(w)
	{
		found <<- found || grepl("n1 = 300", conditionMessage(w))
		invokeRestart("muffleWarning")
	})
	found
}
stopifnot(short(NULL), short(20), !short(100), !short(20, prevAns = auto))
