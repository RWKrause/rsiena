## Change statistics of the covNetNet family (manual):
##   out versions: s_i = sum_{j,h} x_ij w_ih w_jh I{...}  (agreement about W)
##   in versions:  s_i = sum_{j,h} x_ij w_hi w_hj I{...}  (shared incoming W)
## with I{v_i = v_j} (covNetNet), I{v_i = v_j = v_h} (hom), I{v_i = v_j != v_h}
## (contrast) and I{v_i, v_j, v_h all different} (allDif). The statistic is
## linear in x_ij, so the change of a tie i -> j is the inner sum (negative
## for an existing tie). Before RSiena 1.7.2, contrastCovNetNetIn and
## allDifCovNetNetIn used the two-path j -> h -> i instead of h -> i, h -> j,
## and allDifCovNetNetIn was a copy of contrastCovNetNetIn.
library(RSiena)

x <- s501
w <- s502
v <- s50s[, 1]
net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
wnet <- sienaDependent(array(c(s502, s503), dim = c(50, 50, 2)))
cov <- coCovar(v, centered = FALSE)
dat <- sienaDataCreate(net, wnet, cov)

indicator <- list(
  covNetNet = function(vi, vj, vh) vi == vj,
  homCovNetNet = function(vi, vj, vh) vi == vj & vj == vh,
  contrastCovNetNet = function(vi, vj, vh) vi == vj & vj != vh,
  allDifCovNetNet = function(vi, vj, vh) vi != vj & vj != vh & vi != vh)
expected_change <- function(sn, i, j) {
  incoming <- grepl("In$", sn)
  base <- sub("In$", "", sn)
  h <- setdiff(seq_along(v), c(i, j))
  star <- if (incoming) w[h, i] * w[h, j] else w[i, h] * w[j, h]
  sum(star * indicator[[base]](v[i], v[j], v[h]))
}

for (sn in c(names(indicator), paste0(names(indicator), "In"))) {
  eff <- getEffects(dat)
  row <- which(eff$shortName == sn & eff$name == "net" & eff$type == "eval" &
    eff$interaction1 == "wnet" & eff$interaction2 == "cov")
  stopifnot(length(row) == 1)
  eff$include[row] <- TRUE
  cc <- RSiena:::getChangeContributions(dat, eff)
  k <- which(attr(cc, "effectNames") == sn)
  stopifnot(length(k) == 1)
  for (i in 1:50) {
    found <- cc[[1]][[1]][[k]][[i]]
    for (j in setdiff(1:50, i)) {
      expected <- expected_change(sn, i, j)
      if (x[i, j] == 1) {
        expected <- -expected
      }
      if (!isTRUE(all.equal(unname(found[j]), expected))) {
        stop(sprintf("%s, tie %d -> %d (x = %d): found %g, expected %g",
          sn, i, j, x[i, j], found[j], expected))
      }
    }
  }
}
