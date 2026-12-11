## altDist2, totDist2 (parameter 2), altInDist2, totInDist2 with missing
## covariate values. The statistic of actor i is sum_j x_ij f_i(j), with f_i(j)
## the average (total) of the centered covariate over the observed out-alters
## (in-alters) of j, leaving out i itself. Before RSiena 1.7.2, i was
## subtracted also when its value was missing (and so not in the average or
## total), and the average was divided by the degree of j instead of the
## number of observed alters.
library(RSiena)

v <- s50a[, 1]
v[c(3, 7, 12, 20, 33, 41)] <- NA
vc <- v - mean(v, na.rm = TRUE)
x <- s502
net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
cv <- coCovar(v)
dat <- sienaDataCreate(net, cv)

f <- function(i, j, outgoing, total) {
  alters <- if (outgoing) which(x[j, ] == 1) else which(x[, j] == 1)
  observed <- alters[!is.na(v[alters])]
  if (length(alters) > 0 && length(observed) == 0) {
    return(0)  # based on missing values only
  }
  observed <- setdiff(observed, i)
  if (total) {
    sum(vc[observed])
  } else if (length(observed) == 0) {
    0
  } else {
    mean(vc[observed])
  }
}

effs <- list(
  altDist2 = c(outgoing = TRUE, total = FALSE),
  totDist2 = c(outgoing = TRUE, total = TRUE),
  altInDist2 = c(outgoing = FALSE, total = FALSE),
  totInDist2 = c(outgoing = FALSE, total = TRUE))
for (sn in names(effs)) {
  eff <- getEffects(dat)
  row <- which(eff$shortName == sn & eff$name == "net" &
    eff$type == "eval" & eff$interaction1 == "cv")
  stopifnot(length(row) == 1)
  eff$include[row] <- TRUE
  if (sn %in% c("altDist2", "totDist2")) {
    eff$parm[row] <- 2  # out-alters: leave out i only for parameter 2
  }
  st <- RSiena:::getTheActorStatistics(dat, eff)
  found <- st[[1]][[2]][[sum(eff$include[eff$type == "eval"])]]
  for (i in 1:50) {
    js <- which(x[i, ] == 1)
    if (effs[[sn]][["outgoing"]]) {
      # for out-alters, i is an alter of j only if x_ji = 1
      expected <- sum(vapply(js, function(j) {
        if (x[j, i] == 1) {
          f(i, j, TRUE, effs[[sn]][["total"]])
        } else {
          f(-1, j, TRUE, effs[[sn]][["total"]])
        }
      }, numeric(1)))
    } else {
      expected <- sum(vapply(js, function(j) {
        f(i, j, FALSE, effs[[sn]][["total"]])
      }, numeric(1)))
    }
    if (!isTRUE(all.equal(unname(found[i]), expected))) {
      stop(sprintf("%s, actor %d: found %g, expected %g", sn, i, found[i],
        expected))
    }
  }
}
