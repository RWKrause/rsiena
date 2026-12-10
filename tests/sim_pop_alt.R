## Change statistics of the similarity effects on behavior.
## s_i = sum_j x_ij w_j (sim(z_i, z_j) - simMean) (divided by sum_j x_ij for
## the av versions), with w_j = 1 or the indegree of j (PopAlt versions).
## Before RSiena 1.7.2:
## - totSim and totSimPopAlt subtracted x_i+ simMean from the change, though
##   the centering does not depend on z_i;
## - for totSimPopAlt and avSimPopAlt, alters with the same value as ego
##   were counted as alters with a higher value for a step up.
library(RSiena)

x <- s501
z <- s50a[, 1]
net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
drink <- sienaDependent(s50a[, 1:2], type = "behavior")
dat <- sienaDataCreate(net, drink)
eff <- getEffects(dat)
eff <- includeEffects(eff, avSim, totSim, totSimPopAlt, avSimPopAlt,
  interaction1 = "net", name = "drink", verbose = FALSE)
cc <- RSiena:::getChangeContributions(dat, eff)
names_cc <- attr(cc, "effectNames")
range_z <- diff(range(s50a[, 1:2]))
indeg <- colSums(x)

## change of sum_j x_ij w_j sim(z_i, z_j) when z_i changes by d
sim_change <- function(i, w, d) {
  alters <- which(x[i, ] == 1)
  sum(w[alters] * (abs(z[i] - z[alters]) - abs(z[i] + d - z[alters]))) /
    range_z
}
for (sn in c("avSim", "totSim", "totSimPopAlt", "avSimPopAlt")) {
  k <- which(names_cc == sn)
  stopifnot(length(k) == 1)
  w <- if (grepl("PopAlt", sn)) indeg else rep(1, 50)
  for (i in which(rowSums(x) > 0)) {
    for (d in c(-1, 1)) {
      found <- cc[[1]][[1]][[k]][[i]][d + 2]
      if (is.na(found)) next
      expected <- sim_change(i, w, d)
      if (startsWith(sn, "av")) expected <- expected / sum(x[i, ])
      if (!isTRUE(all.equal(unname(found), expected))) {
        stop(sprintf("%s actor %d step %d: found %g, expected %g", sn, i, d,
          found, expected))
      }
    }
  }
}
