## sameXInPop and diffXInPop with parameter 3 (average) and a behavior
## variable as the covariate: the tie i -> j contributes the number of
## in-ties of j from actors h with the same (different) value as i, plus 1
## for a new tie (sameXInPop), divided by the number of actors with the same
## (a different) value as i. Before RSiena 1.7.2 these numbers were counted
## over the first T actors only (T the number of waves).
library(RSiena)

x <- s501
z <- s50a[, 1]
net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
drink <- sienaDependent(s50a[, 1:2], type = "behavior")
dat <- sienaDataCreate(net, drink)

for (sn in c("sameXInPop", "diffXInPop")) {
  eff <- getEffects(dat)
  row <- which(eff$shortName == sn & eff$name == "net" &
    eff$type == "eval" & eff$interaction1 == "drink")
  stopifnot(length(row) == 1)
  eff$include[row] <- TRUE
  eff$parm[row] <- 3
  cc <- RSiena:::getChangeContributions(dat, eff)
  k <- which(attr(cc, "effectNames") == sn)
  for (i in 1:50) {
    found <- cc[[1]][[1]][[k]][[i]]
    same <- z == z[i]
    for (j in setdiff(1:50, i)) {
      senders <- setdiff(which(x[, j] == 1), i)
      if (sn == "sameXInPop") {
        expected <- (sum(same[senders]) + 1) / sum(same)
      } else {
        expected <- sum(!same[senders]) / sum(!same)
      }
      if (x[i, j] == 1) {
        expected <- -expected
      }
      if (!isTRUE(all.equal(unname(found[j]), expected))) {
        stop(sprintf("%s, tie %d -> %d (x = %d): found %g, expected %g",
          sn, i, j, x[i, j], found[j], expected))
      }
    }
  }
}
