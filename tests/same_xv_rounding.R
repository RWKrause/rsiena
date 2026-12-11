## sameXV: the ego's value of V was rounded to an integer and compared with
## the alter's value of U without rounding, so equal values that are
## integers only up to the tolerance of sienaDataCreate (1e-6) did not count
## as equal. Since RSiena 1.7.2 neither value is rounded.
library(RSiena)

net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
v <- s50a[, 1]

sameXV_total <- function(values) {
  x <- coCovar(values, centered = FALSE)
  y <- coCovar(values, centered = FALSE)
  dat <- sienaDataCreate(net, x, y)
  eff <- getEffects(dat)
  eff <- setEffect(eff, sameXV, interaction1 = "x", interaction2 = "y")
  stats <- RSiena:::getTheActorStatistics(dat, eff)
  k <- match("sameXV", eff$shortName[eff$include & eff$type == "eval"])
  sum(stats[[1]][[2]][[k]])
}

exact <- sameXV_total(v)
nearly <- sameXV_total(v + 4e-7)
stopifnot(exact > 0)
if (!isTRUE(all.equal(exact, nearly))) {
  stop(sprintf("sameXV: found %g, expected %g", nearly, exact))
}
