#/******************************************************************************
# * SIENA: Simulation Investigation for Empirical Network Analysis
# *
# * File: objRate.r
# *
# * Description: This module contains the functions for the centre c of the
# * objective-dependent rate (effects objRate and objRateSq),
# * rate_i = rho * exp(alpha * (V_i - c)). c is the internal effect parameter
# * divided by 100.
# *****************************************************************************/

##@isObjRate objRate Included objective-dependent rate effects
isObjRate <- function(effects)
{
	effects$type == "rate" & effects$shortName %in% c("objRate", "objRateSq")
}

##@setCentresObjRate objRate Put centres (named by variable) in an effects object
setCentresObjRate <- function(effects, centres)
{
	use <- which(isObjRate(effects) & effects$name %in% names(centres))
	effects$parm[use] <- as.integer(round(100 * centres[effects$name[use]]))
	renameCentresObjRate(effects, use)
}

##@renameCentresObjRate objRate Put the centre in effect names for rows "use"
## For the names in which "#" was already replaced by the former parameter.
renameCentresObjRate <- function(effects, use)
{
	if (length(use) == 0)
	{
		return(effects)
	}
	effects$effectName[use] <- mapply(sub, "\\(centre -?[0-9]+/100",
		paste0("(centre ", effects$parm[use], "/100"), effects$effectName[use],
		USE.NAMES = FALSE)
	effects
}

##@autoCentreObjRate objRate Should siena07 determine the centre itself?
## Yes, if an included effect objRate has internal effect parameter 0 (the
## default) and parameters are to be estimated; with prevAns, the centre of
## prevAns is used. x$centreObjRate = FALSE switches this off.
autoCentreObjRate <- function(effects, prevAns, x)
{
	inherits(effects, "data.frame") && is.null(prevAns) &&
		is.null(x$centreObjRate) && !isTRUE(x$simOnly) &&
		is.numeric(x$nsub) && x$nsub > 0 &&
		any(isObjRate(effects) & effects$include & effects$parm == 0)
}

##@startObjRate objRate Starting values from a short estimation with alpha = 0
## With alpha = 0 the model is the usual one, and c plays no role: a short
## method of moments estimation without the effect. Returns effects with the
## results as starting values; c is calculated from these in initializeFRAN.
startObjRate <- function(data, effects, x, nbrNodes = 1)
{
	start <- effects
	start$include[isObjRate(start)] <- FALSE
	if (x$maxlike)
	{
		x$maxlike <- FALSE
		x$FRANname <- "simstats0c"
		x$dolby <- TRUE
		x$diagonalize <- 0.2
	}
	x$nsub <- if (is.null(x$startNsub)) 2 else x$startNsub
	x$n3 <- if (is.null(x$startN3)) 10 else x$startN3
	x["n1"] <- list(NULL)
	x["n2start"] <- list(NULL)
	x["targets"] <- list(NULL)
	x["thetaValues"] <- list(NULL)
	x$projname <- x$outputName <- tempfile("objRateStart")
	class(x) <- "sienaAlgorithm"
	fit <- tryCatch(suppressWarnings(suppressMessages(siena07(x, data = data,
		effects = start, batch = TRUE, silent = TRUE,
		useCluster = nbrNodes >= 2, nbrNodes = max(nbrNodes, 2)))),
		error = function(e) e)
	if (inherits(fit, "error") || !all(is.finite(fit$theta)))
	{
		warning("The short estimation without effect objRate was not ",
			"successful; the given starting values are used.")
		return(effects)
	}
	## (without the note that objRate was not estimated)
	suppressMessages(updateTheta(effects, fit))
}

##@warnPhase1ObjRate objRate Warning for a short phase 1
## Not if phase 1 is skipped (prevAns, or only phase 3), and not for the
## estimations per group in multi_siena, after the one for all groups.
warnPhase1ObjRate <- function(z, x)
{
	if (any(isObjRate(z$requestedEffects)) && z$n1 < 100 && !z$haveDfra &&
		x$nsub > 0 && !all(z$fixed) && !isTRUE(x$fromBayes))
	{
		warning("When using objRate, the first phase should be set larger to ",
			"avoid divergence. \nSet set_algorithm_saom(..., n1 = 300) or ",
			"higher.", call. = FALSE)
	}
}

##@recentreObjRate objRate Move the centres in phase 2 (x$centreEvery, for tests)
## The model does not change: rho becomes rho * exp(alpha * (cnew - cold)). The
## weights of the statistics stay the same. J is the derivative of the new with
## respect to the old parameters.
recentreObjRate <- function(z, x)
{
	f <- FRANstore()
	centres <- .Call(C_objectiveRateMeans, PACKAGE=pkgname, f$pData, f$pModel,
		f$myeffects, z$theta)
	eff <- z$requestedEffects
	if (is.null(z$centres))
	{
		k <- which(isObjRate(eff))
		z$centres <- setNames(eff$parm[k] / 100, eff$name[k])
	}
	centres <- round(centres[names(z$centres)], 2)
	J <- diag(z$pp)
	theta <- z$theta
	mean <- z$thav / z$thavn
	for (v in names(centres))
	{
		a <- which(isObjRate(eff) & eff$name == v)
		r <- which(eff$basicRate & eff$name == v)
		delta <- centres[[v]] - z$centres[[v]]
		z$theta[r] <- theta[r] * exp(theta[a] * delta)
		mean[r] <- mean[r] * exp(mean[a] * delta)
		J[cbind(r, r)] <- exp(theta[a] * delta)
		J[r, a] <- delta * z$theta[r]
	}
	z$thav <- mean * z$thavn
	Jinv <- solve(J)
	if (x$maxlike)
	{
		## the statistics are scores, and change with the parameters
		z$dinvv <- J %*% z$dinvv %*% t(J)
		z$sf <- z$sf %*% Jinv
		z$sd <- apply(z$sf, 2, sd)
		z$sd[z$fixed] <- 0
		z$sf.invcov <- solve(cov(z$sf)[!z$fixed, !z$fixed] +
			0.0001 * diag(z$pp - sum(z$fixed)))
	}
	else
	{
		z$dinvv <- J %*% z$dinvv
	}
	z$standardization <- 1 / sqrt(pmax(diag(z$dinvv %*% cov(z$sf) %*%
		t(z$dinvv)), 0))
	.Call(C_setObjectiveRateCentres, PACKAGE=pkgname, f$pModel, centres, FALSE)
	z$centres <- centres
	z$requestedEffects <- setCentresObjRate(eff, centres)
	z$centreLog <- rbind(z$centreLog, centres)
	z
}
