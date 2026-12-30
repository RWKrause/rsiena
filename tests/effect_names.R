## effectName starts with "<dependent variable>: " for all effects except the
## basic rates, whatever the number and types of the dependent variables.
## (Before: for networks only if there were several networks; for behavior
## variables with or without the colon; never for rate effects.)
## All effects of an effects object have different names. (Before, for example
## outTrunc and outTrunc2, and the evaluation, endowment and creation effects,
## had the same name.)
library(RSiena)

checkUnique <- function(eff)
{
	stopifnot(!anyDuplicated(eff$effectName))
	## also when "#" is replaced by the parameter, for equal parameters
	eff$parm <- 1
	stopifnot(!anyDuplicated(RSiena:::fixUpEffectNames(eff)$effectName))
}

checkNames <- function(eff)
{
	basic <- eff$shortName %in% c("Rate", "scale")
	prefix <- paste0(eff$name, ": ")
	rest <- substring(eff$effectName, nchar(prefix) + 1)
	stopifnot(any(basic), any(!basic),
		all(startsWith(eff$effectName, prefix)[!basic]),
		!any(startsWith(eff$effectName, prefix)[basic]),
		## the name is there only once
		!any(startsWith(rest, prefix)[!basic]))
	checkUnique(eff)
}
nameOf <- function(eff, sn, dep, type = "eval")
{
	unique(eff$effectName[eff$shortName == sn & eff$name == dep &
		eff$type == type])
}

arr <- array(c(s501, s502, s503), dim = c(50, 50, 3))
friends <- sienaDependent(arr)
advice <- sienaDependent(arr[50:1, 50:1, ])
## (names with "behavior" were changed for endowment and creation effects)
mybehavior <- sienaDependent(s50a, type = "behavior")
smoke <- coCovar(s50s[, 1])

## one network
eff1 <- getEffects(sienaDataCreate(friends, smoke))
checkNames(eff1)
stopifnot(
	nameOf(eff1, "density", "friends") == "friends: outdegree (density)",
	nameOf(eff1, "outRate", "friends", "rate") ==
		"friends: outdegree effect on rate",
	nameOf(eff1, "RateX", "friends", "rate") ==
		"friends: effect smoke on rate")

## a network with settings
checkNames(getEffects(RSiena:::createSettings(sienaDataCreate(friends),
	"friends")))

## a network and a behavior variable, also as a group
dat <- sienaDataCreate(friends, mybehavior, smoke)
eff <- getEffects(dat)
checkNames(eff)
checkNames(getEffects(sienaGroupCreate(list(a = dat, b = dat))))
stopifnot(
	nameOf(eff, "linear", "mybehavior") == "mybehavior: linear shape",
	nameOf(eff, "avAlt", "mybehavior", "endow") ==
		"mybehavior: average alter (endow)",
	nameOf(eff, "effFrom", "mybehavior") == "mybehavior: effect from smoke")

## two networks: the same names, with the network added to effects on behavior
eff2 <- getEffects(sienaDataCreate(friends, advice, mybehavior, smoke))
checkNames(eff2)
stopifnot(
	nameOf(eff2, "density", "friends") == nameOf(eff1, "density", "friends"),
	setequal(nameOf(eff2, "avAlt", "mybehavior"),
		paste0("mybehavior: average alter (", c("friends", "advice"), ")")))

## many kinds of variables: symmetric and two-mode networks, two behavior
## variables, covariates of both node sets, and dyadic covariates
sym <- arr
for (i in 1:3)
{
	sym[, , i] <- pmax(arr[, , i], t(arr[, , i]))
}
actors <- sienaNodeSet(50, "Actors")
places <- sienaNodeSet(20, "Places")
symnet <- sienaDependent(sym)
symnet2 <- sienaDependent(sym[50:1, 50:1, ])
club <- sienaDependent(arr[, 1:20, ], "bipartite",
	nodeSet = c("Actors", "Places"))
club2 <- sienaDependent(arr[, 21:40, ], "bipartite",
	nodeSet = c("Actors", "Places"))
drinking <- sienaDependent(s50s, type = "behavior")
group1 <- coCovar(rep(1:2, 25), centered = FALSE)
group2 <- coCovar(rep(1:5, 10), centered = FALSE)
kind <- coCovar(rep(1:4, 5), centered = FALSE, nodeSet = "Places")
varying <- varCovar(s50s, centered = FALSE)
dyad1 <- coDyadCovar(s501)
dyad2 <- varDyadCovar(arr[, , 1:2])
near <- coDyadCovar(s501[1:20, 1:20], nodeSets = c("Places", "Places"))
dyad3 <- coDyadCovar(s502[, 1:20], nodeSets = c("Actors", "Places"),
	type = "bipartite")
effm <- getEffects(sienaDataCreate(friends, advice, symnet, symnet2, club,
	club2, mybehavior, drinking, group1, group2, varying, kind, dyad1, dyad2,
	near, dyad3, nodeSets = list(actors, places)))
checkNames(effm)
stopifnot("sameXVInPop2" %in% effm$shortName, "WXZX" %in% effm$shortName)
## one symmetric or two-mode network with a behavior variable
effs <- getEffects(sienaDataCreate(symnet, mybehavior, group1, group2))
checkNames(effs)
checkNames(getEffects(sienaDataCreate(club, mybehavior, group1, kind,
	nodeSets = list(actors, places))))
## (gwdist2XFF_nc was there twice for symmetric networks, and then could not
## be selected by setEffect)
effs <- setEffect(effs, gwdist2XFF_nc, interaction1 = "group1",
	verbose = FALSE)
stopifnot(sum(effs$shortName == "gwdist2XFF_nc" & effs$include) == 1)

## a continuous variable
set.seed(1)
cont <- sienaDependent(matrix(s50a + rnorm(150), 50, 3), type = "continuous")
effc <- suppressMessages(getEffects(sienaDataCreate(friends, cont, smoke)))
checkNames(effc)
stopifnot(nameOf(effc, "effFrom", "cont") == "cont: effect from smoke",
	nameOf(effc, "feedback", "cont") == "cont: feedback from cont")

## interactions: the variable name once, at the start
eff <- includeInteraction(eff, recip, egoX, interaction1 = c("", "smoke"),
	verbose = FALSE)
eff <- includeInteraction(eff, recip, egoX, interaction1 = c("", "smoke"),
	type = "endow", verbose = FALSE)
eff <- includeInteraction(eff, avAlt, effFrom, name = "mybehavior",
	interaction1 = c("friends", "smoke"), verbose = FALSE)
eff <- includeInteraction(eff, quad, avAlt, effFrom, name = "mybehavior",
	interaction1 = c("", "friends", "smoke"), verbose = FALSE)
checkNames(eff)
stopifnot(
	"friends: smoke ego x reciprocity" %in% eff$effectName,
	"friends: smoke ego x reciprocity (endow)" %in% eff$effectName,
	"mybehavior: int. average alter x effect from smoke" %in% eff$effectName,
	"mybehavior: i3. quadratic shape x average alter x effect from smoke" %in%
		eff$effectName)

## Labels of tests with several dependent variables: the name once, also for
## the basic rates and for results of earlier versions (without the prefix).
old <- data.frame(name = c("friends", "friends", "mybehavior"), type = "eval",
	effectName = c("constant friends rate (period 1)", "reciprocity",
		"mybehavior: linear shape"))
stopifnot(identical(RSiena:::theEfNames(list(requestedEffects = old)),
	c("friends: constant friends rate (period 1)", "friends: reciprocity",
		"mybehavior: linear shape")))

## where the type is added anyway, it is given once
old$type <- c("rate", "endow", "eval")
old$effectName[2] <- "friends: reciprocity (endow)"
stopifnot(identical(RSiena:::theEfNames(list(requestedEffects = old))[2:3],
	c("friends: reciprocity endow", "mybehavior: linear shape eval")))
