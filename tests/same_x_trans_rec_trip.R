## sameXTransRecTrip, diffXTransRecTrip (manual):
## s_i = sum_{j, h} x_ij x_ji x_ih x_hj I{v_i = v_j} (or v_i != v_j).
## For a tie i -> h the change statistic counts the j with i <-> j and
## h -> j. Before RSiena 1.7.2 it counted j -> h. sameXTransTrip and
## diffXTransTrip are checked as well.
library(RSiena)

x <- s501
v <- s50s[, 1]
net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
cov <- coCovar(v)
dat <- sienaDataCreate(net, cov)
s_i <- function(x, i, sn) {
  match <- if (startsWith(sn, "same")) v == v[i] else v != v[i]
  match[i] <- FALSE
  two_paths <- as.vector(x[i, ] %*% x)  # sum_h x_ih x_hj, for each j
  recip <- if (grepl("Rec", sn)) x[, i] else rep(1, 50)
  sum(x[i, ] * recip * two_paths * match)
}
for (sn in c("sameXTransTrip", "diffXTransTrip", "sameXTransRecTrip",
  "diffXTransRecTrip")) {
  eff <- getEffects(dat)
  eff <- switch(sn,
    sameXTransTrip = includeEffects(eff, sameXTransTrip, interaction1 = "cov",
      verbose = FALSE),
    diffXTransTrip = includeEffects(eff, diffXTransTrip, interaction1 = "cov",
      verbose = FALSE),
    sameXTransRecTrip = includeEffects(eff, sameXTransRecTrip,
      interaction1 = "cov", verbose = FALSE),
    diffXTransRecTrip = includeEffects(eff, diffXTransRecTrip,
      interaction1 = "cov", verbose = FALSE))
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
      change <- s_i(with, i, sn) - s_i(without, i, sn)
      expected <- if (x[i, j] == 1) -change else change
      if (!isTRUE(all.equal(unname(found[j]), expected))) {
        stop(sprintf("%s, tie %d -> %d (x = %d): found %g, expected %g",
          sn, i, j, x[i, j], found[j], expected))
      }
    }
  }
}
