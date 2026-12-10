## Endowment statistics of avAltW, totAltW, avInAltW, totInAltW. For an
## actor i whose behavior decreased (d_i = start - end > 0) the statistic
## is s_i(z) - s_i(z + d), with s_i(z) = z_i sum_j x_ij w_ij z_j (divided
## by sum_j x_ij w_ij for the av versions with parameter 2; in-versions
## with x_ji), x the network at the start of the period, z the centered end
## values, w the centered dyadic covariate. The code multiplied this by
## z_i once more, and the in-versions required an outgoing tie.
library(RSiena)
setwd(tempdir())
set.seed(2)

w <- matrix(rbinom(2500, 1, 0.3), 50, 50)
diag(w) <- 0
net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
beh <- sienaDependent(s50a[, 1:2], type = "behavior")
wc <- coDyadCovar(w)
dat <- sienaDataCreate(net, beh, wc)
names <- c("avAltW", "totAltW", "avInAltW", "totInAltW")
eff <- getEffects(dat)
eff <- includeEffects(eff, avAltW, totAltW, avInAltW, totInAltW,
  name = "beh", interaction1 = "net", interaction2 = "wc", type = "endow",
  verbose = FALSE)
alg <- sienaAlgorithmCreate(nsub = 0, n3 = 5, simOnly = TRUE, seed = 1,
  projname = NULL)
fit <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
target <- function(nm) {
  fit$targets[fit$effects$shortName == nm & fit$effects$type == "endow"]
}

x <- s501
wcen <- w - attr(dat$dycCovars$wc, "mean")
z <- s50a[, 2] - mean(s50a[, 1:2])
d <- s50a[, 1] - s50a[, 2]
endow <- function(average, incoming) {
  total <- 0
  for (i in 1:50) {
    ties <- if (incoming) x[, i] else x[i, ]
    weights <- ties * wcen[i, ]  # the code uses w_ij also for in-ties
    if (d[i] > 0 && sum(ties) > 0) {
      value <- z[i] * sum(weights * z) -
        (z[i] + d[i]) * sum(weights * (z + d))
      den <- sum(weights)
      if (average && abs(den) > 1e-15) {
        value <- value / den
      }
      total <- total + value
    }
  }
  total
}
expected <- c(
  avAltW = endow(TRUE, FALSE), totAltW = endow(FALSE, FALSE),
  avInAltW = endow(TRUE, TRUE), totInAltW = endow(FALSE, TRUE)
)
found <- vapply(names, target, numeric(1))
print(cbind(found, expected))
stopifnot(isTRUE(all.equal(unname(found), unname(expected))))
