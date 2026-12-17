##/*****************************************************************************
## * SIENA: Simulation Investigation for Empirical Network Analysis
## *
## * Web: https://www.stats.ox.ac.uk/~snijders/siena
## *
## * File: multiGOF.r
## *
## * Description: This file contains the code to run forward simulations.
## * for sienaBayesFit objects.
## *
## ****************************************************************************/

simulate.sienaBayesFit <- function(object, nsim = 1, seed = NULL, data, 
				groups=seq_along(data), nstart=object$nwarm, nbrNodes=1, ...){
# object is a sienaBayesFit object
# groups is a vector of group numbers
# data the corresponding multigroup data set.
# This function takes groupwise simulated parameter values from object for group g
# and simulates group g in data for these parameters.
# Output is a list of sienaFit objects ans with simulated data,
# to which the number of actors is added as ans$nact.
    if (max(groups) > length(data))
    {
        stop('group numbers should not be larger than number of groups in data')
    }
    if (max(groups) > dim(object$ThinParameters)[2])
    {
        stop('largest group number larger than number of groups in object')
    }
	if (is.null(seed))
	{
		seed <- as.integer(runif(1, 0, .Machine$integer.max))
	}
	nm <- sum(!is.na(object$ThinParameters[,1,1])) - nstart
    if (nsim > nm)
    {
        stop('nsim larger than number of simulated draws in object')
    }
    thin <- nm %/% nsim # integer division
	anslist <- list()
	i <- 0
    flush.console()
	for (g in groups){
		sienaMessage('.')
		if ((i %% 10)==0){
			sienaMessage(g,'\n')
		}
		i <- i+1
		anslist[[i]] <- bayesSimulateGroup(object, data, g,
			nstart + (1:nsim)*thin, seed, nbrNodes)
	}
	sienaMessage('\n')
    anslist
}

##@bayesSimulateGroup internal simulate.sienaBayesFit, sienaGOF: simulates
## group g of data once for each row in rows of object$ThinParameters (in
## this order; a row may occur more than once), by siena() with only
## Phase 3. Returns the sienaFit object, with the simulations in $sims and
## the number of actors in $nact.
bayesSimulateGroup <- function(object, data, g, rows, seed, nbrNodes=1)
{
	xd1 <- data[[g]]
# Project the effects in object down to xd1.
	reff <- object$requestedEffects
	effs1 <- make_specification(xd1)
	reff[reff$groupName == reff$groupName[1], 'groupName'] <- effs1$groupName[1]
	effs1 <- update_specification(effs1, reff, object$effects)
# Construct matrix of parameter values for simulations
	# (Step 28) only the periods this group has;
	# matrix(): with one row the row was dropped to a vector
	keep <- !is.na(bayesGroupSlots(object, g))
	thetaValues.g <- matrix(object$ThinParameters[rows, g, keep],
			length(rows), sum(keep))
	sim_algo <- set_algorithm_saom(cond=FALSE, simOnly=TRUE, seed=seed,
							nsub=0, n3=length(rows), thetaValues=thetaValues.g)
	ans <- siena(data=xd1, effects=effs1, control_algo=sim_algo,
		nbrNodes=nbrNodes, batch=TRUE, silent=TRUE, returnDeps=TRUE)
	ans$nact <- length(xd1$nodeSets[[1]])
	ans
}

##@bayesGofSimulate internal sienaGOF: simulations for the goodness of fit
## of a sienaBayesFit object. Draws nsim[1] rows at random from the
## posterior sample (the rows after the warming phase) and simulates each
## group nsim[2] times for each row; the same rows for all groups, so that
## simulation i of every group comes from one draw of the joint posterior.
## Returns the list of sienaFit objects of the groups, with the rows drawn
## as attribute "rows".
bayesGofSimulate <- function(object, data, groups, nsim, verbose=FALSE)
{
	if (!inherits(data, "sienaGroup"))
	{
		if (!inherits(data, c("sienadata", "siena")))
		{
			stop("data must be the data set used in multi_siena ",
				"(made by make_group_rsiena or make_data_rsiena).")
		}
		data <- sienaGroupCreate(list(data), singleOK=TRUE)
	}
	if (max(groups) > length(data))
	{
		stop("data has ", length(data), " groups, but object has ",
			object$nGroup, "; give the data set used in multi_siena.")
	}
	available <- which(apply(!is.na(object$ThinParameters), 1, any))
	available <- available[available > object$nwarm]
	if (length(available) < 1)
	{
		stop("object has no posterior draws after the warming phase.")
	}
	## sample() of a single number n would sample from 1:n
	drawn <- available[sample.int(length(available), nsim[1],
		replace=(nsim[1] > length(available)))]
	rows <- rep(drawn, each=nsim[2])
	seeds <- sample.int(.Machine$integer.max, length(groups))
	if (verbose)
	{
		message("Simulating ", length(groups), " groups, ", nsim[1],
			" posterior draws with ", nsim[2], " simulations each.")
	}
	fits <- lapply(seq_along(groups), function(k)
	{
		if (verbose)
		{
			sienaMessage("  group ", groups[k], "\r")
			flush.console()
		}
		bayesSimulateGroup(object, data, groups[k], rows, seeds[k])
	})
	if (verbose)
	{
		sienaMessage("\n")
	}
	attr(fits, "rows") <- rows
	fits
}


