## sameXInPop with parameter 3 and a behavior variable as the covariate:
## the change statistic divides by the number of actors with the ego's
## value, which must be counted from the current behavior, not from that at
## the start of the period (before RSiena 1.7.2 the numbers were counted once
## per period). Checked along a simulated chain: before each network
## ministep, the change contributions of all alters j are compared with
##   +-(sum_{h != i} x_hj I(v_h = v_i) + [1 for a new tie]) / sum_h I(v_h = v_i)
## for the current network x and behavior v.
library(RSiena)

net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
drink <- sienaDependent(s50a[, 1:2], type = "behavior")
dat <- sienaDataCreate(net, drink)
eff <- getEffects(dat)
eff <- setEffect(eff, sameXInPop, interaction1 = "drink", parameter = 3,
  verbose = FALSE)
alg <- sienaAlgorithmCreate(nsub = 0, n3 = 1, simOnly = TRUE, seed = 7,
  projname = NULL)
ans <- siena07(alg, data = dat, effects = eff, returnChains = TRUE,
  returnChangeContributions = TRUE, batch = TRUE, silent = TRUE)
chain <- ans$chain[[1]][[1]][[1]]
contributions <- ans$changeContributions[[1]][[1]][[1]]

x <- s501
v <- s50a[, 1]
checked <- 0
for (s in seq_along(chain)) {
  step <- chain[[s]]
  ego <- step[[4]] + 1
  if (step[[1]] == "Network") {
    cc <- contributions[[s]]
    row <- which(attr(cc, "effectNames") == "sameXInPop")
    same <- v == v[ego]
    if (any(table(factor(v, 1:5)) != table(factor(s50a[, 1], 1:5)))) {
      for (j in setdiff(1:50, ego)) {
        senders <- setdiff(which(x[, j] == 1), ego)
        expected <- (sum(same[senders]) + 1) / sum(same)
        if (x[ego, j] == 1) {
          expected <- -expected
        }
        if (!isTRUE(all.equal(unname(cc[row, j]), expected))) {
          stop(sprintf(paste("sameXInPop, ministep %d, tie %d -> %d:",
            "found %g, expected %g"), s, ego, j, cc[row, j], expected))
        }
      }
      checked <- checked + 1
    }
    alter <- step[[5]] + 1
    if (alter != ego) {
      x[ego, alter] <- 1 - x[ego, alter]
    }
  } else {
    v[ego] <- v[ego] + step[[6]]
  }
}
stopifnot(checked > 0)
