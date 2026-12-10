## inAct.c and outPop.c need internal effect parameter >= 1 (parameters 0
## and -1 change the estimation statistic, which is not defined for the centered
## version). For inAct.c the check tested the centering value, which is still
## 0 in the constructor, so it never stopped; outPop.c had no check.
library(RSiena)
setwd(tempdir())

net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
dat <- sienaDataCreate(net)
alg <- sienaAlgorithmCreate(nsub = 0, n3 = 5, simOnly = TRUE, seed = 1,
  projname = NULL)
for (centered in c("inAct.c", "outPop.c")) {
  eff <- getEffects(dat)
  eff <- if (centered == "inAct.c") {
    setEffect(eff, inAct.c, parameter = 0, verbose = FALSE)
  } else {
    setEffect(eff, outPop.c, parameter = 0, verbose = FALSE)
  }
  res <- tryCatch(
    siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE),
    error = function(e) conditionMessage(e)
  )
  stopifnot(is.character(res), grepl("parameter at least 1", res))
}