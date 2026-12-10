## crossXOutAct: with S the number of i's out-ties to alters with the same
## covariate value as i and D to alters with a different value,
## s_i = S D (p = 1), S sqrt(D) (p = 2), D sqrt(S) (p = 3).
## The change statistics were those of S^2 D-like products (for p = 1:
## (2 S + 1) D instead of D for a tie to an alter with the same value).
## getChangeContributions gives the change of the toggle (minus for
## existing ties).
library(RSiena)

net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
v <- coCovar(s50s[, 1])
dat <- sienaDataCreate(net, v)
x <- s501
vv <- s50s[, 1]
stat <- function(s, d, p) {
  switch(p, s * d, s * sqrt(d), d * sqrt(s))
}
for (p in 1:3) {
  eff <- getEffects(dat)
  eff <- setEffect(eff, crossXOutAct, interaction1 = "v", parameter = p,
    verbose = FALSE)
  cc <- RSiena:::getChangeContributions(dat, eff)
  conts <- cc[[1]][[1]][[which(attr(cc, "effectNames") == "crossXOutAct")]]
  found <- t(vapply(conts, function(a) a, numeric(50)))
  expected <- matrix(0, 50, 50)
  for (i in 1:50) {
    same <- vv == vv[i]
    same[i] <- FALSE
    for (j in (1:50)[-i]) {
      y <- x[i, ]
      y[i] <- 0
      y[j] <- 1
      with_tie <- stat(sum(y[same]), sum(y[!same & seq_len(50) != i]), p)
      y[j] <- 0
      without <- stat(sum(y[same]), sum(y[!same & seq_len(50) != i]), p)
      expected[i, j] <- if (x[i, j] == 1) without - with_tie else
        with_tie - without
    }
  }
  diag(found) <- 0
  cat("p =", p, "max difference", max(abs(found - expected)), "\n")
  stopifnot(isTRUE(all.equal(unname(found), expected)))
}
