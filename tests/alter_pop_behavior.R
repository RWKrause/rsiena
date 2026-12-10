## avAltPop and totAltPop: s_i = z_i sum_j x_ij x_+j z_j (divided by x_i+
## for avAltPop). The change contribution of a step d is
## d * sum_j x_ij x_+j z_j (/ x_i+). It was the sum of z_j plus that sum,
## without the factor d, so a step down got the value of a step up.
library(RSiena)

net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
beh <- sienaDependent(s50a[, 1:2], type = "behavior")
dat <- sienaDataCreate(net, beh)
eff <- getEffects(dat)
eff <- includeEffects(eff, avAltPop, totAltPop, name = "beh",
  interaction1 = "net", verbose = FALSE)
cc <- RSiena:::getChangeContributions(dat, eff)
effect_names <- attr(cc, "effectNames")

x <- s501
z <- s50a[, 1] - mean(s50a[, 1:2])  # centered at the overall mean
indeg <- colSums(x)
outdeg <- rowSums(x)
total <- as.vector(x %*% (indeg * z))
for (nm in c("avAltPop", "totAltPop")) {
  conts <- cc[[1]][[1]][[which(effect_names == nm)]]
  down <- vapply(conts, function(a) a[1], numeric(1))
  up <- vapply(conts, function(a) a[3], numeric(1))
  expected <- if (nm == "avAltPop") {
    ifelse(outdeg > 0, total / pmax(outdeg, 1), 0)
  } else {
    total
  }
  ok_up <- !is.na(up)
  ok_down <- !is.na(down)
  stopifnot(
    isTRUE(all.equal(unname(up[ok_up]), unname(expected[ok_up]))),
    isTRUE(all.equal(unname(down[ok_down]), -unname(expected[ok_down])))
  )
}
