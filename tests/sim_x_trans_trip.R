## simXTransTrip (manual): s_i = sum_{j, h} x_ij x_ih x_hj (sim_ij - simMean).
## For a tie i -> h the change statistic must count the j with i -> j and
## h -> j (weight sim_ij). Before RSiena 1.7.2 it counted j -> h.
library(RSiena)

x <- s501
v <- s50s[, 1]
net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
cov <- coCovar(v)
dat <- sienaDataCreate(net, cov)
sim_mean <- attr(dat$cCovars$cov, "simMean")
stopifnot(is.numeric(sim_mean))
range_v <- diff(range(v))
sim <- 1 - abs(outer(v, v, "-")) / range_v - sim_mean
s_i <- function(x, i) {
  two_paths <- as.vector(x[i, ] %*% x)
  sum(x[i, ] * two_paths * sim[i, ])
}
eff <- getEffects(dat)
eff <- includeEffects(eff, simXTransTrip, interaction1 = "cov",
  verbose = FALSE)
cc <- RSiena:::getChangeContributions(dat, eff)
k <- which(attr(cc, "effectNames") == "simXTransTrip")
stopifnot(length(k) == 1)
for (i in 1:50) {
  found <- cc[[1]][[1]][[k]][[i]]
  for (j in setdiff(1:50, i)) {
    with <- x
    with[i, j] <- 1
    without <- x
    without[i, j] <- 0
    change <- s_i(with, i) - s_i(without, i)
    expected <- if (x[i, j] == 1) -change else change
    if (!isTRUE(all.equal(unname(found[j]), expected))) {
      stop(sprintf("tie %d -> %d (x = %d): found %g, expected %g",
        i, j, x[i, j], found[j], expected))
    }
  }
}
