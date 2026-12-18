## Squared centered degree effects: outAct2, inAct2, inPop2, outPop2,
## reciAct2, reciPop2 (network) and outdeg2, indeg2, recipDeg2 (behavior).
## The targets and change contributions of the C++ code are compared with
## the definitions computed in R.
library(RSiena)
x1 <- s501
x2 <- s502
z <- s50a[, 1:2]
dat <- sienaDataCreate(friends = sienaDependent(array(c(x1, x2),
	dim = c(50, 50, 2))), drink = sienaDependent(z, type = "behavior"))
n <- 50
net <- c("outAct2", "inAct2", "inPop2", "outPop2", "reciAct2", "reciPop2")
beh <- c("outdeg2", "indeg2", "recipDeg2")

rdeg <- function(x) rowSums(x * t(x))
## centering: the average degree over all waves
cent <- list(out = mean(c(rowSums(x1), rowSums(x2))),
	inn = mean(c(colSums(x1), colSums(x2))),
	rec = mean(c(rdeg(x1), rdeg(x2))))
sq <- function(v, centering) (v - centering)^2

## s_i(x) of the network effects
egoStat <- function(x, i, e) {
	od <- rowSums(x)
	id <- colSums(x)
	r <- rdeg(x)
	switch(e,
		outAct2 = od[i] * sq(od[i], cent$out),
		inAct2 = od[i] * sq(id[i], cent$inn),
		inPop2 = sum(x[i, ] * sq(id, cent$inn)),
		outPop2 = sum(x[i, ] * sq(od, cent$out)),
		reciAct2 = od[i] * sq(r[i], cent$rec),
		reciPop2 = sum(x[i, ] * sq(r, cent$rec)))
}
## the contribution of tie i -> j to the statistic (endowment, creation)
tieStat <- function(x, i, j, e) {
	od <- rowSums(x)
	id <- colSums(x)
	r <- rdeg(x)
	switch(e,
		outAct2 = sq(od[i], cent$out), inAct2 = sq(id[i], cent$inn),
		inPop2 = sq(id[j], cent$inn), outPop2 = sq(od[j], cent$out),
		reciAct2 = sq(r[i], cent$rec), reciPop2 = sq(r[j], cent$rec))
}
sumTies <- function(ties, x, e) {
	w <- which(ties, arr.ind = TRUE)
	sum(apply(w, 1, function(ij) tieStat(x, ij[1], ij[2], e)))
}
behDegree <- function(x, e) {
	switch(e,
		outdeg2 = sq(rowSums(x), cent$out),
		indeg2 = sq(colSums(x), cent$inn),
		recipDeg2 = sq(rdeg(x), cent$rec))
}

## evaluation targets
eff <- getEffects(dat)
for (e in net) {
	eff <- setEffect(eff, e, character = TRUE, verbose = FALSE)
}
eff <- includeEffects(eff, beh, character = TRUE, name = "drink",
	interaction1 = "friends", verbose = FALSE)
inc <- eff[eff$include, ]
tg <- RSiena:::getTargets(dat, eff)[, 1]
zc <- z[, 2] - mean(z)
for (e in net) {
	expected <- sum(sapply(1:n, function(i) egoStat(x2, i, e)))
	stopifnot(isTRUE(all.equal(tg[inc$shortName == e], expected)))
}
for (e in beh) {
	## the behavior statistic uses the network at the start of the period
	expected <- sum(zc * behDegree(x1, e))
	stopifnot(isTRUE(all.equal(tg[inc$shortName == e], expected)))
}

## change contributions at the start of the period: the change in s_i(x)
## when the tie i -> j is toggled
cc <- RSiena:::getChangeContributions(dat, eff)[[1]][[1]]
ccNames <- attr(RSiena:::getChangeContributions(dat, eff), "effectNames")
for (e in net) {
	k <- which(ccNames == e)
	for (i in 1:n) {
		expected <- sapply(1:n, function(j) {
			if (i == j) return(0)
			y <- x1
			y[i, j] <- 1 - y[i, j]
			egoStat(y, i, e) - egoStat(x1, i, e)
		})
		stopifnot(isTRUE(all.equal(cc[[k]][[i]], unname(expected))))
	}
}

## endowment and creation targets (endowment targets are negated)
lost <- (x1 == 1) & (x2 == 0)
gained <- (x1 == 0) & (x2 == 1)
dat1 <- sienaDataCreate(friends = sienaDependent(array(c(x1, x2),
	dim = c(50, 50, 2))))
for (type in c("endow", "creation")) {
	eff1 <- getEffects(dat1)
	for (e in net) {
		eff1 <- setEffect(eff1, e, character = TRUE, type = type,
			verbose = FALSE)
	}
	inc1 <- eff1[eff1$include, ]
	tg1 <- RSiena:::getTargets(dat1, eff1)[, 1]
	for (e in net) {
		expected <- if (type == "endow") {
			-sumTies(lost, x1, e)
		} else {
			sumTies(gained, x2, e)
		}
		got <- tg1[inc1$shortName == e & inc1$type == type]
		stopifnot(isTRUE(all.equal(got, expected)))
	}
}

## the effects for symmetric and two-mode networks and for behavior
## endowment and creation give targets and can be estimated
sym <- sienaDataCreate(friends = sienaDependent(array(c(
	pmax(x1, t(x1)), pmax(x2, t(x2))), dim = c(50, 50, 2))),
	drink = sienaDependent(z, type = "behavior"))
effs <- getEffects(sym)
effs <- setEffect(effs, inPop2, verbose = FALSE)
effs <- setEffect(effs, outAct2, verbose = FALSE)
effs <- setEffect(effs, outdeg2, name = "drink", interaction1 = "friends",
	verbose = FALSE)
effs <- setEffect(effs, outdeg2, name = "drink", interaction1 = "friends",
	type = "endow", verbose = FALSE)
effs <- setEffect(effs, outdeg2, name = "drink", interaction1 = "friends",
	type = "creation", verbose = FALSE)
stopifnot(all(is.finite(RSiena:::getTargets(sym, effs))))
bip <- sienaDataCreate(aff = sienaDependent(array(c(x1[, 1:20], x2[, 1:20]),
	dim = c(50, 20, 2)), type = "bipartite", nodeSet = c("actors", "clubs")),
	drink = sienaDependent(z, type = "behavior", nodeSet = "actors"),
	nodeSets = list(sienaNodeSet(50, "actors"), sienaNodeSet(20, "clubs")))
effb <- getEffects(bip)
effb <- setEffect(effb, inPop2, verbose = FALSE)
effb <- setEffect(effb, outAct2, type = "endow", verbose = FALSE)
effb <- setEffect(effb, outdeg2, name = "drink", interaction1 = "aff",
	verbose = FALSE)
stopifnot(all(is.finite(RSiena:::getTargets(bip, effb))))

eff2 <- getEffects(dat)
eff2 <- setEffect(eff2, outAct2, verbose = FALSE)
eff2 <- setEffect(eff2, reciPop2, type = "endow", verbose = FALSE)
eff2 <- setEffect(eff2, outdeg2, name = "drink", interaction1 = "friends",
	verbose = FALSE)
alg <- sienaAlgorithmCreate(nsub = 1, n3 = 50, seed = 123, projname = NULL)
ans <- siena07(alg, data = dat, effects = eff2, batch = TRUE, silent = TRUE)
stopifnot(all(is.finite(ans$theta)))
