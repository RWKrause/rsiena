## multi_siena(priorSigmaFromPrewarm = TRUE): the prior scale matrix of the
## varying non-rate parameters from the pre-warming phase; the rates keep
## their prior from the data (priorRatesFromData = 2).
library(RSiena)
setwd(tempdir())

mk <- function(idx, w1, w2)
{
	nets <- list(s501, s502, s503)
	net <- as_dependent_rsiena(array(c(nets[[w1]][idx, idx],
		nets[[w2]][idx, idx]), dim = c(25, 25, 2)))
	make_data_rsiena(net)
}
multiData <- make_group_rsiena(list(mk(1:25, 1, 2), mk(26:50, 1, 2),
	mk(1:25, 2, 3), mk(26:50, 2, 3)))
eff <- make_specification(multiData)
eff <- set_effect(eff, density, random = TRUE, verbose = FALSE)
eff <- set_effect(eff, recip, verbose = FALSE)

runFit <- function(fromPrewarm)
{
	set.seed(4)
	suppressMessages(multi_siena(multiData, eff,
		control_algo = set_algorithm_saom(seed = 1),
		control_mcmc = set_algorithm_mcmc(nprewarm = 3, nwarm = 4, nmain = 5,
			nrunMHBatches = 4, initgainGroupwise = 0),
		priorSigmaFromPrewarm = fromPrewarm, saveFreq = 0))
}
fit0 <- runFit(FALSE)
fitS <- runFit(TRUE)
rates <- fitS$ratesInVarying
stopifnot(is.null(fit0$priorSigmaFromPrewarm),
	isTRUE(fitS$priorSigmaFromPrewarm),
	isTRUE(all.equal(fitS$priorSigma[rates, rates], fit0$priorSigma[rates, rates])),
	all(fitS$priorSigma[rates, !rates] == 0),
	fit0$priorSigma[!rates, !rates] == 1,
	fitS$priorSigma[!rates, !rates] != 1,
	fitS$priorSigma[!rates, !rates] > 0.01)

## with priorSigma given, the option is not used (a warning)
stopifnot(inherits(tryCatch(multi_siena(multiData, eff,
	priorSigma = diag(2), priorSigmaFromPrewarm = TRUE, saveFreq = 0),
	warning = function(w) w), "warning"))
