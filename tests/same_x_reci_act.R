## sameXOutAct, diffXOutAct: s_i = S_i^2 (parameter 1) or S_i sqrt(S_i)
## (parameter 2), with S_i the number of ties of i to alters with the same
## (different) covariate value.
## sameXReciAct, diffXReciAct: s_i = x_i+ R_i (parameter 1) or
## x_i+ sqrt(R_i) (parameter 2), with R_i the number of reciprocated ties of
## i to alters with the same (different) value (manual). Before RSiena
## 1.7.2 the change statistics of the ReciAct effects were those of R_i^2
## (or R_i sqrt(R_i)), also for ties that do not count in R_i.
library(RSiena)

x <- s501
v <- s50s[, 1]
net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
cov <- coCovar(v)
dat <- sienaDataCreate(net, cov)
s_i <- function(x, i, sn, p) {
  match <- if (startsWith(sn, "same")) v == v[i] else v != v[i]
  match[i] <- FALSE
  f <- if (p == 2) function(a) sqrt(a) else function(a) a
  if (grepl("OutAct", sn)) {
    s <- sum(x[i, ] * match)
    s * f(s)
  } else {
    sum(x[i, ]) * f(sum(x[i, ] * x[, i] * match))
  }
}
for (sn in c("sameXOutAct", "diffXOutAct", "sameXReciAct", "diffXReciAct")) {
  for (p in 1:2) {
    eff <- getEffects(dat)
    eff <- switch(sn,
      sameXOutAct = setEffect(eff, sameXOutAct, interaction1 = "cov",
        parameter = p, verbose = FALSE),
      diffXOutAct = setEffect(eff, diffXOutAct, interaction1 = "cov",
        parameter = p, verbose = FALSE),
      sameXReciAct = setEffect(eff, sameXReciAct, interaction1 = "cov",
        parameter = p, verbose = FALSE),
      diffXReciAct = setEffect(eff, diffXReciAct, interaction1 = "cov",
        parameter = p, verbose = FALSE))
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
        change <- s_i(with, i, sn, p) - s_i(without, i, sn, p)
        expected <- if (x[i, j] == 1) -change else change
        if (!isTRUE(all.equal(unname(found[j]), expected))) {
          stop(sprintf("%s p = %d, tie %d -> %d (x = %d): found %g, expected %g",
            sn, p, i, j, x[i, j], found[j], expected))
        }
      }
    }
  }
}
