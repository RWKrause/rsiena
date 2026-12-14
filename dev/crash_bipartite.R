## Reproduces the intermittent crash of TODO_robert.md section 4: run this
## script several times (Rscript); about 3 in 8 sessions crash.
## Networks given as lists of sparse matrices. sienaDataCreate() stopped
## (base colSums and isSymmetric got the sparse matrices: the Matrix versions
## were not imported); checkImpossibleChanges() skipped sparse networks and
## checkZeroChanges() stopped for them (used for maximum likelihood).
library(RSiena)
library(Matrix)
toSparse <- function(x)
{
	i <- which(is.na(x) | x != 0, arr.ind = TRUE)
	sparseMatrix(i = i[, 1], j = i[, 2], x = x[i], dims = dim(x), repr = "T")
}
for (rep in 1:40) {
## Structural zeros of a sparse two-mode network were not structural in the
## C++ data (the edge list of structural values had value 0, not 1), so the
## simulations changed them.
set.seed(1)
wb <- array(rbinom(30 * 12 * 3, 1, 0.2), dim = c(30, 12, 3))
for (k in 2:3)
{
	wb[, , k] <- abs(wb[, , k - 1] - matrix(rbinom(30 * 12, 1, 0.15), 30, 12))
}
#nostruct
bip <- sienaDependent(wb,
	type = "bipartite", nodeSet = c("A", "E"))
db <- sienaDataCreate(net = bip,
	nodeSets = list(sienaNodeSet(30, "A"), sienaNodeSet(12, "E")))
algb <- sienaAlgorithmCreate(simOnly = TRUE, nsub = 0, n3 = 10, seed = 3,
	projname = NULL)
sb <- siena07(algb, data = db, effects = getEffects(db), batch = TRUE,
	silent = TRUE, returnDeps = TRUE)
invisible(NULL)

}
cat("bip ok\n")
