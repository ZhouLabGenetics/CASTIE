# Independent dense reference for a repeated-cell, static full-GRM fit.
# Check both chromosome exclusion and the boundary where kinship variance is
# zero but the within-donor random intercept still contributes covariance.
library(CASTIE)
library(Matrix)
set.seed(516L)
nd <- 9L
nm <- 48L
chr <- rep(1:2, each = nm / 2)
G <- matrix(rbinom(nd * nm, 2, .37), nd, nm)
G[1, ] <- 0L
G[2, ] <- 2L
p <- tempfile()
tab <- function(d, f) write.table(d, f, sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
tab(data.frame(1:nd, 1:nd, 0, 0, 0, -9), paste0(p, ".fam"))
tab(data.frame(chr, seq_len(nm), 0, seq_len(nm), "A", "G"), paste0(p, ".bim"))
codes <- rbind(matrix(c(0L, 2L, 3L)[G + 1L], nrow = nd), matrix(0L, 3L, nm))
writeBin(as.raw(c(108L, 27L, 1L, drop(c(1, 4, 16, 64) %*% matrix(codes, nrow = 4)))), paste0(p, ".bed"))
id <- rep(seq_len(nd), rep(c(2, 4, 3), 3))
Z <- diag(nd)[id, ]
w <- seq(.7, 1.6, length.out = length(id))
b <- cos(seq_along(id) / 5)
setgenoNULL()
set_I_mat_inR(id)
set_dup_sample_index(id)
set_useGRMtoFitNULL(TRUE)
set_isSparseGRM(FALSE)
set_store_sigma(FALSE)
set_usePCG(TRUE)
set_num_Kmat(3L)
setminMAFforGRM(.01)
setmaxMissingRateforGRM(.15)
setminMAC_VarianceRatio(20L, -1L, FALSE)
setgeno(paste0(p, ".bed"), paste0(p, ".bim"), paste0(p, ".fam"), seq_len(nd), rep(TRUE, nd), 2, FALSE)
keep <- as.logical(getQCdMarkerIndex())
stopifnot(length(keep) == nm, all(keep))
map <- CASTIE:::updateChrStartEndIndexVec(chr[keep])
set_Diagof_StdGeno_LOCO()
for (ch in 0:2) {
  loco <- ch != 0L
  if (loco) setStartEndIndex(map$chromosomeStartIndexVec[ch], map$chromosomeEndIndexVec[ch], ch - 1L)
  A <- G[, keep & (chr != ch), drop = FALSE]
  af <- colMeans(A) / 2
  U <- sweep(sweep(A, 2, 2 * af), 2, sqrt(2 * af * (1 - af)), "/")
  K <- tcrossprod(U) / ncol(U)
  for (kin in c(0, .5)) {
    V <- diag(1 / w) + Z %*% (kin * K + .4 * diag(nd)) %*% t(Z)
    actual <- getPCG1ofSigmaAndVector_multiV(w, c(1, kin, .4), b, 500L, 1e-12, loco)
    stopifnot(max(abs(as.numeric(actual) - solve(V, b))) < 2e-5)
  }
}
closeGenoFile_plink()
cat("PASS: full-GRM static solver and both LOCO kernels match dense covariance, including zero kinship variance\n")
