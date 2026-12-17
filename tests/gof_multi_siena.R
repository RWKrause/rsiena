## sienaGOF() / test_gof() for a sienaBayesFit object (multi_siena): the
## simulations are made from random draws of the posterior sample,
## nsim[1] draws with nsim[2] simulations each.
library(RSiena)
setwd(tempdir())

mData <- list()
for (i in 1:6)
{
	net <- as_dependent_rsiena(array(c(smallNetworks[[1]],
		smallNetworks[[4*i+1]]), dim = c(5, 5, 2)), allowOnly = FALSE)
	mData[[i]] <- make_data_rsiena(net)
}
multiData <- make_group_rsiena(mData)
eff.p <- make_specification(multiData)
eff.p <- set_effect(eff.p, density, random = TRUE, verbose = FALSE)
eff.p <- set_effect(eff.p, recip, random = TRUE, verbose = FALSE)
fit <- suppressMessages(multi_siena(data = multiData, effects = eff.p,
	control_algo = set_algorithm_saom(seed = 123, prML = 2),
	control_mcmc = set_algorithm_mcmc(nprewarm = 2, nwarm = 3, nmain = 10,
		nrunMHBatches = 5, nImproveMH = 2, initgainGroupwise = 0),
	priorMu = c(1, -1, 0.5), priorSigma = diag(0.09, 3), priorKappa = 0.09,
	reductionFactor = 0.1, saveFreq = 0, silentstart = TRUE))

## nsim = c(20, 3): 20 draws with 3 simulations each; with replacement,
## as there are only 10 posterior draws. All rows are after the warming.
set.seed(1)
g1 <- test_gof(fit, IndegreeDistribution, varName = "net",
	data = multiData, nsim = c(20, 3))
stopifnot(inherits(g1, "sienaGOF"), length(g1) == 1,
	nrow(g1$Joint$Simulations) == 60,
	identical(attr(g1, "nsim"), c(20, 3)),
	length(attr(g1, "posteriorRows")) == 60,
	all(attr(g1, "posteriorRows") > fit$nwarm),
	all(attr(g1, "posteriorRows") <= fit$nwarm + fit$nmain),
	## each draw is used for 3 consecutive simulations
	all(diff(attr(g1, "posteriorRows"))[-(3 * (1:19))] == 0),
	g1$Joint$p >= 0, g1$Joint$p <= 1)
## the joint statistics are the sums over the groups of join = FALSE
set.seed(1)
g1s <- test_gof(fit, IndegreeDistribution, varName = "net",
	data = multiData, nsim = c(20, 3), join = FALSE)
stopifnot(length(g1s) == 6,
	isTRUE(all.equal(g1$Joint$Observations,
		Reduce("+", lapply(g1s, function(x) x$Observations)))),
	isTRUE(all.equal(g1$Joint$Simulations,
		Reduce("+", lapply(g1s, function(x) x$Simulations)))))
invisible(capture.output(print(g1), summary(g1)))
pdf(NULL)
plot(g1)
invisible(dev.off())

## set.seed makes it reproducible; sienaGOF gives the same as test_gof
set.seed(1)
g1b <- sienaGOF(fit, IndegreeDistribution, varName = "net",
	data = multiData, nsim = c(20, 3))
stopifnot(identical(g1$Joint$Simulations, g1b$Joint$Simulations))

## nsim = 8: 8 draws without replacement, one simulation each;
## join = FALSE gives a test for each group (one period each);
## groupName selects groups
set.seed(2)
g2 <- test_gof(fit, OutdegreeDistribution, varName = "net",
	data = multiData, nsim = 8, join = FALSE,
	groupName = c("Data2", "Data5"))
stopifnot(length(g2) == 2,
	identical(names(g2), c("Data2 period 1", "Data5 period 1")),
	nrow(g2[[1]]$Simulations) == 8,
	!anyDuplicated(attr(g2, "posteriorRows")))

## errors
msg <- function(expr) tryCatch({expr; ""},
	error = function(e) conditionMessage(e))
stopifnot(grepl("data", msg(test_gof(fit, IndegreeDistribution,
	varName = "net"))))
stopifnot(grepl("nsim", msg(test_gof(fit, IndegreeDistribution,
	varName = "net", data = multiData, nsim = c(0, 1)))))
stopifnot(grepl("groupName", msg(test_gof(fit, IndegreeDistribution,
	varName = "net", data = multiData, groupName = "Data9"))))
