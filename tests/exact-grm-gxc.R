# Direct reference for the coupled-donor Woodbury correction. Include irregular,
# interleaved cells, rank-deficient K, collinear E, and variance boundaries.
library(CASTIE)
library(Matrix)
set.seed(61)
d <- c(1, 2, 1, 3, 4, 2, 3, 3, 4, 2, 2, 4)
E <- cbind(rnorm(length(d)), as.numeric(d %% 2))
E <- cbind(E, E[, 1])
W <- exp(rnorm(length(d)))
rhs <- rnorm(length(d))
K <- diag(4)
K[1, 2] <- K[2, 1] <- 1
K[3, 4] <- K[4, 3] <- .35
for (intercept in c(0, .2)) {
  for (slope in c(0, .4)) {
    tau <- c(1.3, intercept, slope)
    Z <- if (slope > 0) cbind(1, E) else matrix(1, length(d), 1)
    JZ <- do.call(rbind, lapply(seq_along(d), function(i) as.vector(t(outer(diag(4)[d[i], ], Z[i, ])))))
    H <- CASTIE:::.gxe_grm_solver(Matrix(K, sparse = TRUE), d, E, W, tau)
    w <- W / tau[1]
    u <- w * rhs
    got <- u - w * drop(JZ %*% H(crossprod(JZ, u)))
    V <- diag(1 / w) + K[d, d] * (intercept + slope * tcrossprod(E))
    stopifnot(max(abs(got - solve(V, rhs))) < 1e-10)
    rhs_matrix <- cbind(rhs, rhs * E, rev(rhs))
    u_matrix <- w * rhs_matrix
    got_matrix <- u_matrix - w * as.matrix(JZ %*% H(crossprod(JZ, u_matrix)))
    stopifnot(max(abs(got_matrix - solve(V, rhs_matrix))) < 1e-10)
  }
}
cat("PASS: single and batched RHS agree with dense solve, including singular GRM and variance boundaries\n")
