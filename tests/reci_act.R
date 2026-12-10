## reciAct: s_i = x_i+ r_i (parameter 1) or x_i+ sqrt(r_i) (parameter 2),
## with r_i the number of reciprocated ties of i. Change statistic of the
## tie i -> j: s_i with the tie minus s_i without it. Before RSiena 1.7.2
## the sqrt version took r_i - 1 for an existing tie that is not
## reciprocated.
## reciPop, reciPopSqrt: s_i = sum_j x_ij f(r_j); for an existing
## reciprocated tie the change statistic used r_j + 1.
library(RSiena)

x <- s501
s_i <- function(x, i, root) {
  r <- sum(x[i, ] * x[, i])
  sum(x[i, ]) * (if (root) sqrt(r) else r)
}
net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
dat <- sienaDataCreate(net)
for (p in 1:2) {
  eff <- getEffects(dat)
  eff <- if (p == 1) {
    includeEffects(eff, reciAct, verbose = FALSE)
  } else {
    setEffect(eff, reciAct, parameter = 2, verbose = FALSE)
  }
  cc <- RSiena:::getChangeContributions(dat, eff)
  k <- which(attr(cc, "effectNames") == "reciAct")
  stopifnot(length(k) == 1)
  for (i in 1:50) {
    found <- cc[[1]][[1]][[k]][[i]]
    for (j in setdiff(1:50, i)) {
      with <- x
      with[i, j] <- 1
      without <- x
      without[i, j] <- 0
      change <- s_i(with, i, p == 2) - s_i(without, i, p == 2)
      ## existing ties: the toggle removes the tie
      expected <- if (x[i, j] == 1) -change else change
      if (!isTRUE(all.equal(unname(found[j]), expected))) {
        stop(sprintf("p = %d, tie %d -> %d (x = %d): found %g, expected %g",
          p, i, j, x[i, j], found[j], expected))
      }
    }
  }
}

s_pop <- function(x, i, root) {
  r <- colSums(x * t(x))
  f <- if (root) sqrt(r) else r
  sum(x[i, ] * f)
}
for (sn in c("reciPop", "reciPopSqrt")) {
  eff <- getEffects(dat)
  eff <- if (sn == "reciPop") {
    includeEffects(eff, reciPop, verbose = FALSE)
  } else {
    includeEffects(eff, reciPopSqrt, verbose = FALSE)
  }
  cc <- RSiena:::getChangeContributions(dat, eff)
  k <- which(attr(cc, "effectNames") == sn)
  stopifnot(length(k) == 1)
  for (i in 1:50) {
    found <- cc[[1]][[1]][[k]][[i]]
    for (j in setdiff(1:50, i)) {
      with <- x
      with[i, j] <- 1
      without <- x
      without[i, j] <- 0
      ## the term of alter j only: the other terms do not depend on x_ij
      ## through r (r_i is not in s_i)
      change <- s_pop(with, i, sn == "reciPopSqrt") -
        s_pop(without, i, sn == "reciPopSqrt")
      expected <- if (x[i, j] == 1) -change else change
      if (!isTRUE(all.equal(unname(found[j]), expected))) {
        stop(sprintf("%s, tie %d -> %d (x = %d): found %g, expected %g",
          sn, i, j, x[i, j], found[j], expected))
      }
    }
  }
}