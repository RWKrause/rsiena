## updateTheta() and update_theta() copy the estimates of user-specified
## interactions, also if the interacting effects have other effect numbers or
## another sequence. (Before, the effect numbers were compared.)
library(RSiena)

net <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
alc <- coCovar(s50a[, 1])
smo <- coCovar(s50s[, 1])
data1 <- sienaDataCreate(net, alc)
data2 <- sienaDataCreate(net, alc, smo)

makeEffects <- function(data, ...)
{
	eff <- includeEffects(getEffects(data, ...), transTrip, verbose = FALSE)
	includeEffects(eff, altX, interaction1 = "alc", verbose = FALSE)
}
addInteraction <- function(eff, ...)
{
	includeInteraction(eff, ..., verbose = FALSE)
}
## the initial value of the only included interaction with this name
valueOf <- function(eff, name)
{
	use <- eff$include & eff$shortName == "unspInt" &
		grepl(name, eff$effectName, fixed = TRUE)
	stopifnot(sum(use) == 1)
	eff$initialValue[use]
}

## egoX is not included itself: it is in ans$effects only
eff1 <- addInteraction(makeEffects(data1), egoX, recip,
	interaction1 = c("alc", ""))
eff1 <- addInteraction(eff1, egoX, altX, recip,
	interaction1 = c("alc", "alc", ""))
algo <- sienaAlgorithmCreate(projname = NULL, nsub = 1, n3 = 50, seed = 1)
ans <- siena07(algo, data = data1, effects = eff1, batch = TRUE, silent = TRUE)
isInt <- ans$requestedEffects$shortName == "unspInt"
two <- ans$theta[isInt & ans$requestedEffects$effect3 == 0]
three <- ans$theta[isInt & ans$requestedEffects$effect3 > 0]
stopifnot(length(two) == 1, length(three) == 1, two != 0, three != 0)

## the same effects object
new <- updateTheta(eff1, ans)
stopifnot(all.equal(new$initialValue[new$include], c(ans$rate, ans$theta)))

## another data set and another nintn: other effect numbers; other sequence
eff2 <- addInteraction(makeEffects(data2, nintn = 5), recip, altX, egoX,
	interaction1 = c("", "alc", "alc"))
eff2 <- addInteraction(eff2, recip, egoX, interaction1 = c("", "alc"))
## not in ans: these keep their initial value
eff2 <- addInteraction(eff2, egoX, recip, interaction1 = c("smo", ""),
	initialValue = 0.123)
stopifnot(!any(eff2$effect1[eff2$include & eff2$effect1 > 0] %in%
		eff1$effect1[eff1$include & eff1$effect1 > 0]))
for (new in list(updateTheta(eff2, ans), update_theta(eff2, ans)))
{
	stopifnot(
		all.equal(sort(new$initialValue[new$include]),
			sort(c(ans$rate, ans$theta, 0.123))),
		all.equal(new$initialValue[new$include & new$effect3 > 0], three),
		all.equal(new$initialValue[new$include & new$effect1 > 0 &
				new$effect3 == 0], c(two, 0.123)),
		valueOf(new, "smo") == 0.123,
		identical(new$include, eff2$include))
}

## equal effect numbers for different effects: nothing is copied
eff3 <- eff2
row <- which(eff3$include & eff3$initialValue == 0.123)
old <- which(eff1$include & eff1$effect1 > 0 & eff1$effect3 == 0)
eff3[row, c("effect1", "effect2")] <- eff1[old, c("effect1", "effect2")]
stopifnot(updateTheta(eff3, ans)$initialValue[row] == 0.123)

## a note lists the included effects that were not estimated in ans
notes <- function(expr)
{
	text <- character(0)
	withCallingHandlers(expr, message = function(m)
		{
			text <<- c(text, conditionMessage(m))
			invokeRestart("muffleMessage")
		})
	paste(text, collapse = "")
}
options(RSiena.color = FALSE)
stopifnot(notes(updateTheta(eff1, ans)) == "")
eff4 <- includeEffects(eff2, outAct, verbose = FALSE)
missed <- eff4$effectName[eff4$include & (eff4$shortName == "outAct" |
		eff4$initialValue == 0.123)]
note <- notes(updateTheta(eff4, ans))
lines <- strsplit(note, "\n")[[1]]
stopifnot(length(missed) == 2, startsWith(lines[1], "Note: "),
	setequal(lines[-1], paste0("  ", missed)),
	notes(updateTheta(eff4, ans, varName = "net")) == note,
	notes(updateTheta(eff4, ans, varName = "other")) == "")
## also the effects that were fixed at 0 in ans, but not those fixed at
## another value, or those that get a one-step estimate
eff5 <- setEffect(makeEffects(data1), outAct, fix = TRUE, test = TRUE,
	verbose = FALSE)
eff5 <- setEffect(eff5, inPop, fix = TRUE, initialValue = 0.01,
	verbose = FALSE)
eff5 <- addInteraction(eff5, egoX, recip, interaction1 = c("alc", ""),
	fix = TRUE, test = TRUE)
ans5 <- siena07(algo, data = data1, effects = eff5, batch = TRUE,
	silent = TRUE)
eff6 <- eff5
eff6$fix <- FALSE
missed <- eff6$effectName[eff6$include &
	eff6$shortName %in% c("outAct", "unspInt")]
lines <- strsplit(notes(updateTheta(eff6, ans5)), "\n")[[1]]
stopifnot(length(missed) == 2, setequal(lines[-1], paste0("  ", missed)),
	notes(update_theta(eff5, ans5, onestep = TRUE)) == "",
	identical(strsplit(notes(update_theta(eff5, ans5, onestep = TRUE,
		keepUnchanged = which(ans5$fixed))), "\n")[[1]], lines))
## in the color of the effects that were not found
options(RSiena.color = TRUE)
stopifnot(startsWith(notes(updateTheta(eff4, ans)), "\033[1;38;5;166m"))
options(RSiena.color = NULL)

## without ans$effects the effect numbers are used, as before
ans0 <- ans
ans0$effects <- NULL
new <- updateTheta(eff1, ans0)
stopifnot(all.equal(new$initialValue[new$include], c(ans$rate, ans$theta)))

## no interaction in ans, and none in the effects object
new <- updateTheta(makeEffects(data2), ans)
stopifnot(!any(new$include & new$shortName == "unspInt"),
	all(new$initialValue[new$include] %in% c(ans$rate, ans$theta)))
