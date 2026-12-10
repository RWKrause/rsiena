## quad_cc: s_i = (z_i - m)^2 with m the contemporaneous mean of z. The
## change statistic of a step d (m held fixed, as for the other _cc
## effects) is (2 (z_i - m) + d) d. Before RSiena 1.7.2 it was
## (2 z_i - m + d) d, which adds m d: a linear shape term.
library(RSiena)

net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
drink <- sienaDependent(s50a[, 1:2], type = "behavior")
dat <- sienaDataCreate(net, drink)
eff <- getEffects(dat)
eff <- includeEffects(eff, quad_cc, name = "drink", verbose = FALSE)
cc <- RSiena:::getChangeContributions(dat, eff)
k <- which(attr(cc, "effectNames") == "quad_cc")
stopifnot(length(k) == 1)
z <- s50a[, 1]
m <- mean(z)
for (i in seq_along(z)) {
  for (d in c(-1, 1)) {
    found <- cc[[1]][[1]][[k]][[i]][d + 2]
    if (is.na(found)) next
    expected <- (2 * (z[i] - m) + d) * d
    if (!isTRUE(all.equal(unname(found), unname(expected)))) {
      stop(sprintf("actor %d step %d: found %g, expected %g", i, d, found,
        expected))
    }
  }
}
