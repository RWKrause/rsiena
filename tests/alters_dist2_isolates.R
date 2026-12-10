## avXAltDist2 and avXInAltDist2 for an ego without out-ties: the average
## over the alters is replaced by the covariate mean (0 for a centered
## covariate), so the statistic is z_i * mean and the change contribution
## difference * mean. For a non-centered covariate the contribution was
## +mean for a step down as well as up.
library(RSiena)

x1 <- s501
stopifnot(any(rowSums(x1) == 0))
net <- sienaDependent(array(c(x1, s502), dim = c(50, 50, 2)))
beh <- sienaDependent(s50a[, 1:2], type = "behavior")
v <- coCovar(s50s[, 1], centered = FALSE)
dat <- sienaDataCreate(net, beh, v)
eff <- getEffects(dat)
eff <- includeEffects(eff, avXAltDist2, avXInAltDist2, name = "beh",
  interaction1 = "v", interaction2 = "net", verbose = FALSE)
cc <- RSiena:::getChangeContributions(dat, eff)
effect_names <- attr(cc, "effectNames")
isolates <- which(rowSums(x1) == 0)
for (nm in c("avXAltDist2", "avXInAltDist2")) {
  conts <- cc[[1]][[1]][[which(effect_names == nm)]][isolates]
  down <- vapply(conts, function(a) a[1], numeric(1))
  up <- vapply(conts, function(a) a[3], numeric(1))
  m <- mean(s50s[, 1])
  print(cbind(down, up))
  stopifnot(all(is.na(down) | abs(down + m) < 1e-8),
    all(is.na(up) | abs(up - m) < 1e-8))
}
