## Endowment and creation statistics of effects that have no tie statistic
## (outTrunc, outMore, outIso, outInv, outSqInv, antiIso, degPosDiffX,
## outXMore and others). The endowment target is minus the sum over the
## lost ties of the change statistic in the start network; the creation
## target is the sum over the gained ties of the change statistic in the
## end network. Before RSiena 1.7.2 these effects summed the ego statistic
## over all egos, also when nothing was lost or gained; degPosDiffX stopped
## with an error.
library(RSiena)
setwd(tempdir())

v <- s50s[, 1] - 1  # 0, 1, 2: positive for drinkers

ego_stats <- list(
  outTrunc = function(x, i) min(sum(x[i, ]), 1),
  outMore = function(x, i) max(sum(x[i, ]) - 1, 0),
  outIso = function(x, i) as.numeric(sum(x[i, ]) == 0),
  outInv = function(x, i) 1 / (sum(x[i, ]) + 1),
  outSqInv = function(x, i) {
    d <- sum(x[i, ]) + 1
    1 / (d * (d + 1))
  },
  antiIso = function(x, i) {
    ties <- x[i, ] == 1
    sum(colSums(x)[ties] == 1 & rowSums(x)[ties] == 0)
  },
  degPosDiffX = function(x, i) max(sum(x[i, ]) - floor(v[i]), 0),
  outXMore = function(x, i) max(sum(x[i, v > 0]) - 1, 0)
)

summed_change <- function(f, x, ties) {
  total <- 0
  for (k in seq_len(nrow(ties))) {
    i <- ties[k, 1]
    j <- ties[k, 2]
    without <- x
    without[i, j] <- 0
    total <- total + f(x, i) - f(without, i)
  }
  total
}

check_targets <- function(x0, x1, names) {
  net <- sienaDependent(array(c(x0, x1), dim = c(50, 50, 2)))
  cov <- coCovar(v, centered = FALSE)
  dat <- sienaDataCreate(net, cov)
  lost <- which(x0 == 1 & x1 == 0, arr.ind = TRUE)
  gained <- which(x0 == 0 & x1 == 1, arr.ind = TRUE)
  eff0 <- getEffects(dat)
  alg <- sienaAlgorithmCreate(nsub = 0, n3 = 2, simOnly = TRUE, seed = 1,
    projname = NULL)
  for (sn in names) {
    for (type in c("endow", "creation")) {
      eff <- eff0
      row <- which(eff$shortName == sn & eff$type == type)
      stopifnot(length(row) == 1)
      eff$include[row] <- TRUE
      fit <- siena07(alg, data = dat, effects = eff, batch = TRUE,
        silent = TRUE)
      found <- fit$targets[fit$effects$shortName == sn &
        fit$effects$type == type]
      expected <- if (type == "endow") {
        -summed_change(ego_stats[[sn]], x0, lost)
      } else {
        summed_change(ego_stats[[sn]], x1, gained)
      }
      if (!isTRUE(all.equal(found, expected))) {
        stop(sprintf("%s %s: found %g, expected %g", sn, type, found,
          expected))
      }
    }
  }
}

check_targets(s501, s502, c("outTrunc", "outMore", "outIso", "antiIso",
  "degPosDiffX", "outXMore"))
check_targets(pmax(s501, t(s501)), pmax(s502, t(s502)),
  c("outTrunc", "outMore", "outIso", "outInv", "outSqInv", "outXMore"))