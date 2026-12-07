# Save the donor kernel actually used by the non-LOCO Step 1 operator, not the
# compressed static-score matrix Z' Sigma^-1 Z ("spSigma"), which is not K.
.gxe_fitted_kernel <- function(ids, sparse) {
  d <- length(ids)
  if (sparse) {
    K <- getSparseSigma_new()
  } else {
    # Same packed, QC-passing standardized markers and divisor as parallelCrossProd.
    m <- getMsub_MAFge_minMAFtoConstructGRM()
    if (m < 1L) stop("No fitted-GRM markers available for exact GxC")
    K <- matrix(0, d, d)
    for (j in seq.int(0L, m - 1L, by = 128L)) {
      S <- vapply(j:min(j + 127L, m - 1L), function(i) {
        as.numeric(Get_OneSNP_StdGeno(i))
      }, numeric(d))
      K <- K + tcrossprod(S)
    }
    K <- K / m
  }
  stopifnot(all(dim(K) == d))
  dimnames(K) <- list(as.character(ids), as.character(ids))
  K
}

.gxe_kernel_for_model <- function(m, file, idfile, cutoff) {
  ids <- unique(as.character(m$sampleID))
  K <- m$gxeDonorGRM
  if (is.null(K)) {
    if (!nzchar(file) || !nzchar(idfile)) {
      stop("Exact GxC needs the fitted donor GRM. For an older sparse fit supply the original --sparseGRMFile, --sparseGRMSampleIDFile and Step 1 --relatednessCutoff; do not supply a substitute for a full GRM.")
    }
    K <- Matrix::drop0(Matrix::readMM(file) * 1, tol = cutoff)
    donor <- scan(idfile, what = character(), quiet = TRUE)
    if (length(donor) != nrow(K) || nrow(K) != ncol(K) || anyDuplicated(donor)) {
      stop("Invalid donor IDs or dimensions in supplied sparse GRM")
    }
    dimnames(K) <- list(donor, donor)
  }
  if (is.null(rownames(K)) || !identical(rownames(K), colnames(K)) ||
    anyDuplicated(rownames(K)) || anyNA(match(ids, rownames(K)))) {
    stop("Cannot align fitted GRM to Step 1 donor IDs")
  }
  K <- K[ids, ids, drop = FALSE]
  values <- if (inherits(K, "sparseMatrix")) K@x else K
  if (!isTRUE(isSymmetric(K)) || any(!is.finite(values)) || any(diag(K) <= 0)) {
    stop("Invalid fitted donor GRM: must be finite and symmetric with positive diagonal")
  }
  Matrix::forceSymmetric(Matrix::Matrix(K, sparse = TRUE))
}

# Woodbury on donor x random-effect coordinates; no cell-by-cell covariance
# and no inverse of K. Write A=Z'WZ/tau0=L L', J=K (x) diag(tau), B=J L.
# Then H=J-B (I+L'JL)^-1 B'. Factor once per model; use also for singular K,
# zero variance components or a rank-deficient within-donor context design.
.gxe_grm_solver <- function(K, donor, E, W, tau) {
  Z <- if (length(tau) == 3L && tau[3L] > 0) cbind(1, E) else matrix(1, length(W), 1L)
  q <- ncol(Z)
  D <- nrow(K)
  blocks <- split(seq_along(donor), factor(donor, levels = seq_len(D)))
  wt <- W / tau[1L]
  L <- Matrix::bdiag(lapply(blocks, function(ix) {
    z <- Z[ix, , drop = FALSE] * sqrt(wt[ix])
    e <- eigen(crossprod(z), symmetric = TRUE)
    sweep(e$vectors, 2L, sqrt(pmax(0, e$values)), "*")
  }))
  J <- kronecker(K, Matrix::Diagonal(q, c(tau[2L], rep(tau[3L], q - 1L))))
  B <- J %*% L
  F <- Matrix::Cholesky(Matrix::forceSymmetric(Matrix::Diagonal(q * D) + crossprod(L, B)),
    LDL = FALSE
  )
  .gxe_factor_apply(J, B, F)
}
.gxe_factor_apply <- function(J, B, F) {
  force(J)
  force(B)
  force(F)
  function(b) {
    x <- J %*% b - B %*% Matrix::solve(F, crossprod(B, b), system = "A")
    if (NCOL(b) > 1L) as.matrix(x) else as.numeric(x)
  }
}
