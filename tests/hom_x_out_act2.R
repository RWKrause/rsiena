## homXOutAct2 (parameter 1): s_i = sum_j x_ij n_i(v_j), where n_i(b) is
## the number of i's out-ties to alters with covariate value b > 0; so
## s_i = sum_b n_i(b)^2. The change statistic of the tie i -> j is
## 2 n + 1 without the tie and 2 n - 1 with it (n = n_i(v_j) including the
## tie); getChangeContributions gives the change of the toggle, so minus
## that for existing ties. For existing ties it was 2 n - 3.
library(RSiena)

net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
v <- coCovar(s50s[, 1], centered = FALSE)  # values 1, 2, 3
dat <- sienaDataCreate(net, v)
eff <- getEffects(dat)
eff <- setEffect(eff, homXOutAct2, interaction1 = "v", parameter = 1,
  verbose = FALSE)
cc <- RSiena:::getChangeContributions(dat, eff)
conts <- cc[[1]][[1]][[which(attr(cc, "effectNames") == "homXOutAct2")]]

x <- s501
vv <- s50s[, 1]
found <- t(vapply(conts, function(a) a, numeric(50)))
expected <- matrix(0, 50, 50)
for (i in 1:50) {
  for (j in (1:50)[-i]) {
    n <- sum(x[i, ] == 1 & vv == vv[j])
    expected[i, j] <- if (x[i, j] == 1) -(2 * n - 1) else 2 * n + 1
  }
}
diag(found) <- 0
stopifnot(isTRUE(all.equal(unname(found), expected)))
