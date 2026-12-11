## nDist2ActIntn (manual): s_i = x_i+ N_i, with N_i the number of actors h
## at out-in distance 2 from i in the network W (i -> k <- h), not counting
## i and, for one-mode W, not counting the h with a direct tie i -> h; for
## parameter 2 the square root of N_i. The change statistic of a tie i -> j
## is N_i (or its root). Before RSiena 1.7.2 the direct ties were not
## subtracted (the loop that should do it reused an exhausted iterator).
library(RSiena)

w <- s502
net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
wnet <- sienaDependent(array(c(s502, s503), dim = c(50, 50, 2)))
dat <- sienaDataCreate(net, wnet)
x <- s501

n_dist2 <- function(i) {
  shared <- as.vector(w %*% w[i, ]) > 0  # h with some k: i -> k <- h
  shared[i] <- FALSE
  sum(shared & w[i, ] == 0)
}
for (p in 1:2) {
  eff <- getEffects(dat)
  row <- which(eff$shortName == "nDist2ActIntn" & eff$name == "net" &
    eff$type == "eval" & eff$interaction1 == "wnet")
  stopifnot(length(row) == 1)
  eff$include[row] <- TRUE
  eff$parm[row] <- p
  cc <- RSiena:::getChangeContributions(dat, eff)
  k <- which(attr(cc, "effectNames") == "nDist2ActIntn")
  for (i in 1:50) {
    found <- cc[[1]][[1]][[k]][[i]]
    expected <- n_dist2(i)
    if (p == 2) {
      expected <- sqrt(expected)
    }
    for (j in setdiff(1:50, i)) {
      e <- if (x[i, j] == 1) -expected else expected
      if (!isTRUE(all.equal(unname(found[j]), e))) {
        stop(sprintf("p = %d, tie %d -> %d: found %g, expected %g", p, i, j,
          found[j], e))
      }
    }
  }
}
