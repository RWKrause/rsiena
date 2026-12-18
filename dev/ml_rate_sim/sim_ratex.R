## Simulation study: RateX with method of moments (MoM) and maximum likelihood
## (ML). Data are simulated from the s50 design (50 actors, 3 waves, wave 1 =
## s501, covariate alcohol) with parameters near the MoM estimates for s50,
## and each data set is estimated with MoM and with ML.
## Usage: Rscript sim_ratex.R <library> <nrep> <workers> <outfile>
args <- commandArgs(TRUE)
lib <- args[1]
nrep <- as.integer(args[2])
workers <- as.integer(args[3])
outfile <- args[4]
.libPaths(c(lib, .libPaths()))
library(RSiena)
library(parallel)

## true parameters: rates (periods 1, 2), RateX, density, reciprocity,
## transitive triplets
truth <- c(rate1 = 6, rate2 = 5, RateX = 0.4, density = -2.6, recip = 2.4,
	transTrip = 0.6)

makeEffects <- function(dat, values = NULL)
{
	eff <- getEffects(dat)
	eff <- includeEffects(eff, transTrip, verbose = FALSE)
	eff <- includeEffects(eff, RateX, type = "rate", interaction1 = "alc",
		verbose = FALSE)
	if (!is.null(values))
	{
		## a data set of one period: one basic rate
		set <- function(eff, shortName, type, value)
		{
			rows <- eff$shortName == shortName & eff$type == type & eff$include
			stopifnot(sum(rows) == 1)
			eff$initialValue[rows] <- value
			eff
		}
		eff <- set(eff, "Rate", "rate", values[1])
		eff <- set(eff, "RateX", "rate", values[3])
		eff <- set(eff, "density", "eval", values[4])
		eff <- set(eff, "recip", "eval", values[5])
		eff <- set(eff, "transTrip", "eval", values[6])
	}
	eff
}

## one period simulated from start network w0 with basic rate rate
simulatePeriod <- function(w0, wEnd, rate, seed)
{
	net <- sienaDependent(array(c(w0, wEnd), dim = c(50, 50, 2)))
	alc <- coCovar(s50a[, 1])
	dat <- sienaDataCreate(net, alc)
	values <- truth
	values[1] <- rate
	eff <- makeEffects(dat, values)
	alg <- sienaAlgorithmCreate(projname = NULL, simOnly = TRUE, nsub = 0,
		n3 = 1, cond = FALSE, seed = seed)
	ans <- siena07(alg, data = dat, effects = eff, batch = TRUE,
		silent = TRUE, returnDeps = TRUE)
	el <- ans$sims[[1]][[1]][[1]][[1]]
	w <- matrix(0, 50, 50)
	w[el[, 1:2, drop = FALSE]] <- el[, 3]
	w
}

simulateData <- function(r)
{
	w2 <- simulatePeriod(s501, s502, truth["rate1"], 1000 + r)
	w3 <- simulatePeriod(w2, s503, truth["rate2"], 2000 + r)
	list(w1 = s501, w2 = w2, w3 = w3)
}

fit <- function(dat, eff, alg)
{
	t0 <- proc.time()[3]
	ans <- tryCatch(siena07(alg, data = dat, effects = eff, batch = TRUE,
		silent = TRUE), error = function(e) e)
	if (!inherits(ans, "error") &&
		(ans$tconv.max > 0.25 || max(abs(ans$tconv)) > 0.1))
	{
		ans2 <- tryCatch(siena07(alg, data = dat, effects = eff, batch = TRUE,
			silent = TRUE, prevAns = ans), error = function(e) e)
		if (!inherits(ans2, "error"))
		{
			ans <- ans2
		}
	}
	time <- proc.time()[3] - t0
	if (inherits(ans, "error"))
	{
		return(list(theta = rep(NA, 6), se = rep(NA, 6), tconv = rep(NA, 6),
			tconv.max = NA,
			time = time, error = conditionMessage(ans)))
	}
	list(theta = ans$theta, se = ans$se, tconv = ans$tconv,
		tconv.max = ans$tconv.max,
		time = time, error = "")
}

oneReplicate <- function(r)
{
	waves <- simulateData(r)
	net <- sienaDependent(array(c(waves$w1, waves$w2, waves$w3),
		dim = c(50, 50, 3)))
	alc <- coCovar(s50a[, 1])
	dat <- sienaDataCreate(net, alc)
	eff <- makeEffects(dat)
	mom <- fit(dat, eff, sienaAlgorithmCreate(projname = NULL, seed = r,
		n3 = 1000, cond = FALSE))
	ml <- fit(dat, eff, sienaAlgorithmCreate(projname = NULL, seed = r,
		maxlike = TRUE, n3 = 500))
	list(r = r, distance = c(sum(waves$w1 != waves$w2),
		sum(waves$w2 != waves$w3)), mom = mom, ml = ml)
}

cl <- makeCluster(workers)
clusterExport(cl, c("lib", "truth", "makeEffects", "simulatePeriod",
	"simulateData", "fit", "oneReplicate"))
invisible(clusterEvalQ(cl, {
	.libPaths(c(lib, .libPaths()))
	suppressPackageStartupMessages(library(RSiena))
	NULL
}))
t0 <- Sys.time()
results <- parLapplyLB(cl, seq_len(nrep), function(r)
	suppressMessages(oneReplicate(r)))
stopCluster(cl)
attr(results, "truth") <- truth
attr(results, "elapsed") <- Sys.time() - t0
saveRDS(results, outfile)
cat("done", nrep, "replicates in", format(Sys.time() - t0), "\n")
