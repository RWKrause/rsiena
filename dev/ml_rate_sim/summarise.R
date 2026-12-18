## Summary of sim_ratex.R results: per parameter and method the mean
## estimate, bias, SD, RMSE, mean SE, coverage of the 95% interval, and the
## comparison between MoM and ML on the same data sets.
## Usage: Rscript summarise.R <results.rds>
args <- commandArgs(TRUE)
res <- readRDS(args[1])
## convergence threshold for max |t conv|: MoM, ML
thr <- if (length(args) >= 3) as.numeric(args[2:3]) else c(0.15, 0.15)
truth <- attr(res, "truth")
get <- function(method, what)
{
	t(sapply(res, function(x) as.numeric(x[[method]][[what]])))
}
ok <- function(method, threshold)
{
	sapply(res, function(x) x[[method]]$error == "" &&
		max(abs(x[[method]]$tconv)) < threshold)
}
okMom <- ok("mom", thr[1])
okMl <- ok("ml", thr[2])
cat("replicates:", length(res), "\n")
cat("errors: MoM", sum(sapply(res, function(x) x$mom$error != "")),
	" ML", sum(sapply(res, function(x) x$ml$error != "")), "\n")
cat("converged (max |t conv| <", thr, "): MoM", sum(okMom), " ML", sum(okMl),
	" both", sum(okMom & okMl), "\n")
cat("mean time (s): MoM", round(mean(sapply(res, function(x) x$mom$time))),
	" ML", round(mean(sapply(res, function(x) x$ml$time))), "\n")
cat("mean distances:", round(colMeans(t(sapply(res, "[[", "distance")))),
	"\n\n")
use <- okMom & okMl
stats <- function(method)
{
	th <- get(method, "theta")[use, , drop = FALSE]
	se <- get(method, "se")[use, , drop = FALSE]
	se[!is.finite(se)] <- NA
	tr <- matrix(truth, nrow(th), length(truth), byrow = TRUE)
	data.frame(truth = truth,
		mean = colMeans(th),
		bias = colMeans(th) - truth,
		sd = apply(th, 2, sd),
		rmse = sqrt(colMeans((th - tr)^2)),
		meanSE = colMeans(se, na.rm = TRUE),
		coverage = colMeans(abs(th - tr) <= 1.96 * se, na.rm = TRUE),
		nSE = colSums(is.finite(se)),
		row.names = names(truth))
}
mom <- stats("mom")
ml <- stats("ml")
cat("Method of moments (", sum(use), "data sets )\n")
print(round(mom, 3))
cat("\nMaximum likelihood\n")
print(round(ml, 3))
thMom <- get("mom", "theta")[use, , drop = FALSE]
thMl <- get("ml", "theta")[use, , drop = FALSE]
seMom <- get("mom", "se")[use, , drop = FALSE]
cmp <- data.frame(
	corr = sapply(seq_along(truth), function(k) cor(thMom[, k], thMl[, k])),
	meanDiff = colMeans(thMl - thMom),
	sdDiff = apply(thMl - thMom, 2, sd),
	meanAbsDiffInMomSE = colMeans(abs(thMl - thMom) / seMom),
	relEffMoMvsML = mom$rmse^2 / ml$rmse^2,
	row.names = names(truth))
cat("\nML compared with MoM on the same data sets\n")
print(round(cmp, 3))
