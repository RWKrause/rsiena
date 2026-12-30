## Maximum likelihood against the exact likelihood.
## For 3 actors all 64 networks can be enumerated, so the probability of the
## second wave given the first, and its derivatives (the scores), can be
## calculated exactly. The mean over the Metropolis-Hastings chains of the
## complete-data scores must be equal to them. Before, insertPermute() did
## not insert a canceling pair directly before a ministep of the same actor,
## although deletePermute() deletes such pairs; the chains were too short.
library(RSiena)

n <- 3
x0 <- matrix(c(0, 1, 0, 0, 0, 0, 1, 0, 0), n, n, byrow = TRUE)
x1 <- matrix(c(0, 0, 0, 1, 0, 0, 1, 0, 0), n, n, byrow = TRUE)
theta <- c(rate = 3, density = -0.7, recip = 0.8)

cells <- which(row(x0) != col(x0))
states <- as.matrix(expand.grid(rep(list(0:1), length(cells))))
index <- function(x) 1 + sum(x[cells] * 2^(seq_along(cells) - 1))
objective <- function(x, i, th)
{
	th[["density"]] * sum(x[i, ]) + th[["recip"]] * sum(x[i, ] * x[, i])
}
exactLoglik <- function(th)
{
	## transition matrix of one ministep, then the sum over the number of
	## ministeps, which has a Poisson distribution
	P <- matrix(0, nrow(states), nrow(states))
	for (s in seq_len(nrow(states)))
	{
		x <- matrix(0, n, n)
		x[cells] <- states[s, ]
		for (i in 1:n)
		{
			to <- rep(s, n)
			f <- rep(objective(x, i, th), n)
			for (j in setdiff(1:n, i))
			{
				y <- x
				y[i, j] <- 1 - y[i, j]
				to[j] <- index(y)
				f[j] <- objective(y, i, th)
			}
			p <- exp(f) / sum(exp(f)) / n
			for (j in 1:n)
			{
				P[s, to[j]] <- P[s, to[j]] + p[j]
			}
		}
	}
	v <- numeric(nrow(states))
	v[index(x0)] <- 1
	total <- 0
	for (k in 0:100)
	{
		total <- total + dpois(k, n * th[["rate"]]) * v[index(x1)]
		v <- drop(v %*% P)
	}
	log(total)
}
exact <- sapply(names(theta), function(k)
{
	h <- replace(0 * theta, k, 1e-4)
	(exactLoglik(theta + h) - exactLoglik(theta - h)) / 2e-4
})

dat <- sienaDataCreate(net = sienaDependent(array(c(x0, x1), c(n, n, 2)),
	allowOnly = FALSE))
eff <- getEffects(dat)
eff$initialValue[eff$include] <- theta
alg <- sienaAlgorithmCreate(projname = NULL, maxlike = TRUE, seed = 1,
	nsub = 0, n3 = 10000, mult = 10)
ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)

## sf has the scores with the opposite sign; Monte Carlo standard errors
## from the means of 20 batches
batch <- cut(seq_len(nrow(ans$sf)), 20, labels = FALSE)
means <- apply(-ans$sf, 2, function(v) tapply(v, batch, mean))
result <- rbind(exact = exact, ML = colMeans(means),
	se = apply(means, 2, sd) / sqrt(20))
print(round(result, 3))
stopifnot(all(abs(result["ML", ] - exact) < 4 * result["se", ] + 0.02))
