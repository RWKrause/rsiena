## avXInAlt, totXInAlt, avSameXInAlt, totSameXInAlt: the change
## contribution of ego i for a step up is the average (av) or sum (tot) of
## the centered covariate, or the number of alters with the same value
## (Same), over the in-alters j of i (x_ji = 1). It was 0 for actors with
## in-ties but no out-ties, because the code checked the out-degree.
library(RSiena)

net <- as_dependent_rsiena(array(c(s501, s502), dim = c(50, 50, 2)))
beh <- as_dependent_rsiena(s50a[, 1:2], type = "behavior")
v <- as_covariate_rsiena(s50s[, 1])
dat <- make_data_rsiena(net, beh, v)
names <- c("avXInAlt", "totXInAlt", "avSameXInAlt", "totSameXInAlt")
eff <- make_specification(dat)
for (nm in names) {
  eff <- set_effect(eff, nm, depvar = "beh", covar1 = "v", covar2 = "net",
    verbose = FALSE)
}
cc <- RSiena:::getChangeContributions(dat, eff)
effect_names <- attr(cc, "effectNames")

x <- s501
vc <- s50s[, 1] - mean(s50s[, 1])
indeg <- colSums(x)
stopifnot(any(indeg > 0 & rowSums(x) == 0))  # the actors that were wrong
for (nm in names) {
  up <- vapply(cc[[1]][[1]][[which(effect_names == nm)]],
    function(a) a[3], numeric(1))
  expected <- vapply(seq_len(50), function(i) {
    alters <- which(x[, i] == 1)
    if (length(alters) == 0) {
      return(0)
    }
    values <- if (grepl("Same", nm)) {
      as.numeric(s50s[alters, 1] == s50s[i, 1])
    } else {
      vc[alters]
    }
    if (startsWith(nm, "av")) mean(values) else sum(values)
  }, numeric(1))
  ok <- !is.na(up)  # NaN at the boundary of the behavior scale
  cat(nm, "max difference", max(abs(up[ok] - expected[ok])), "\n")
  stopifnot(isTRUE(all.equal(up[ok], expected[ok])))
}
