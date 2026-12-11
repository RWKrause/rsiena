## sharedToU with parameter 4 (square root, tie i -> h weighted by u_ih):
## with a dyadic covariate that has negative values, the sum under the root
## can be negative; sqrt gave NaN. Since RSiena 1.7.2 the signed square root
## sign(v) sqrt(|v|) is used. Checked against the definition
##   sum_i sum_j x_ij sum_{k != i} x_kj ssqrt(sum_h w_ih w_kh u_ih)
## with X at the end of the period and W at its start (the target of the
## effect).
library(RSiena)

set.seed(4321)
n <- 20
m <- 8
two_mode <- function(p) matrix(rbinom(n * m, 1, p), n, m)
w1 <- two_mode(0.35)
w2 <- two_mode(0.35)
x1 <- two_mode(0.3)
x2 <- two_mode(0.3)
u <- matrix(sample(-3:3, n * m, replace = TRUE), n, m)

actors <- sienaNodeSet(n, "actors")
nodes <- sienaNodeSet(m, "nodes")
W <- sienaDependent(array(c(w1, w2), dim = c(n, m, 2)), type = "bipartite",
  nodeSet = c("actors", "nodes"))
X <- sienaDependent(array(c(x1, x2), dim = c(n, m, 2)), type = "bipartite",
  nodeSet = c("actors", "nodes"))
U <- coDyadCovar(u, nodeSets = c("actors", "nodes"), type = "bipartite",
  centered = FALSE)
dat <- sienaDataCreate(W, X, U, nodeSets = list(actors, nodes))
eff <- getEffects(dat)
eff <- setEffect(eff, sharedToU, name = "X", interaction1 = "W",
  interaction2 = "U", parameter = 4)
alg <- sienaAlgorithmCreate(nsub = 0, n3 = 2, simOnly = TRUE, seed = 1,
  projname = NULL)
ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
found <- ans$targets[eff$shortName[eff$include] == "sharedToU"]
stopifnot(length(found) == 1, is.finite(found))

ssqrt <- function(v) sign(v) * sqrt(abs(v))
expected <- 0
for (i in 1:n) {
  for (j in which(x2[i, ] == 1)) {
    for (kk in setdiff(which(x2[, j] == 1), i)) {
      expected <- expected + ssqrt(sum(w1[i, ] * w1[kk, ] * u[i, ]))
    }
  }
}
if (!isTRUE(all.equal(unname(found), expected))) {
  stop(sprintf("sharedToU: target %g, expected %g", found, expected))
}