# Deterministic reference for issue #6: repeated cells from related donors.
library(CASTIE)
library(Matrix)
ids <- rep(1:3, each = 3)
Z <- diag(3)[ids, ]
E <- as.numeric(scale(c(-1, 0, 2, -2, 1, .5, .3, -.4, 1.2)))
b <- c(1, 2, -1, -2, .5, -1, .2, .1, 1)
W <- seq(.7, 1.5, length.out = length(b))
K <- diag(3)
K[1, 2] <- K[2, 1] <- .4
V <- Z %*% K %*% t(Z)
VE <- V * tcrossprod(E)
D <- diag(1 / W)
check <- function(x, y) {
  stopifnot(length(x) == length(y), max(abs(as.numeric(x) - as.numeric(y))) < 2e-5)
}
init <- CASTIE:::.step1_tau_init
stopifnot(identical(init(c(0, 0), 3), numeric(3)),
          identical(init(c(1, .1, 0), 3), c(1, .1, 0)),
          inherits(try(init(c(1, NA, 0), 3), silent = TRUE), "try-error"))
set_I_mat_inR(ids)
set_EMat(matrix(E))
setupSparseGRM_new(as(Matrix(K, sparse = TRUE), "generalMatrix"))
set_useGRMtoFitNULL(TRUE)
set_isSparseGRM(TRUE)
set_store_sigma(FALSE)
set_num_Kmat(3L)
set_usePCG(FALSE)  # GRM must route correctly even without an explicit flag.
for (slope in c(0, .4)) {
  tau <- c(1, .6, slope)
  S <- D + tau[2] * V + slope * VE
  check(getPCG1ofSigmaAndVector_multiV(W, tau, b, 500L, 1e-12, FALSE), solve(S, b))
  check(as.matrix(gettI_Sigma_I_multiV(W, tau, 500L, 1e-12, FALSE)),
        crossprod(Z, solve(S, Z)))
  stopifnot(!prepareSigmaInvSMW_multiV(W, tau))
  check(getSigma_G_noV(W, tau, b, 500L, 1e-12, FALSE), solve(D + .6 * V, b))
}
X <- cbind(1, E)
iX <- solve(S, X)
cov <- solve(crossprod(X, iX))
P <- solve(S) - iX %*% cov %*% t(iX)
py <- drop(P %*% b)
a <- getAIScore_multiV_eMat(b, X, W, tau, c(1L, 0L, 0L), drop(solve(S, b)),
                            iX, cov, 8L, 500L, 1e-12, 1, FALSE)
check(a$PY, py)
check(a$YPAPY, c(crossprod(py, V %*% py), crossprod(py, VE %*% py)))
derivatives <- cbind(V %*% py, VE %*% py)
check(a$AI, crossprod(derivatives, P %*% derivatives))
stopifnot(all(is.finite(a$Trace)))
# The identity-donor fast path must still work without a GRM.
set_useGRMtoFitNULL(FALSE)
set_isSparseGRM(FALSE)
V0 <- tcrossprod(Z)
ref0 <- solve(D + .6 * V0 + .4 * V0 * tcrossprod(E), b)
check(getPCG1ofSigmaAndVector_multiV(W, tau, b, 500L, 1e-12, FALSE), ref0)
stopifnot(prepareSigmaInvSMW_multiV(W, tau))
check(applySigmaInvSMW_multiV(b), ref0)
clearSigmaInvSMWcache()
cat("PASS: sparse-GRM Step 1 and no-GRM control against dense reference\n")
