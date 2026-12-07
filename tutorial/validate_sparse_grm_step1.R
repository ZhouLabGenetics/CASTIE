# Run from the checkout root with the patched CASTIE package installed:
# Rscript --vanilla tutorial/validate_sparse_grm_step1.R
library(Matrix)
root <- normalizePath(".")
data_dir <- file.path(root, "tutorial", "data")
tmp <- tempfile("castie-step1-")
dir.create(tmp)
ids <- read.table(file.path(data_dir, "grm_variants.fam"))[[2]]
K <- diag(length(ids))
K[1, 2] <- K[2, 1] <- .4
writeMM(Matrix(K, sparse = TRUE), file.path(tmp, "K.mtx"))
writeLines(as.character(ids), file.path(tmp, "ids"))
ph <- read.delim(file.path(data_dir, "phenotypes.tsv"))
ph$pf1[2] <- NA
write.table(ph, file.path(tmp, "ph.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
for (mode in c("sparse", "sparse_vr", "no_grm", "forced_pcg")) {
  prefix <- file.path(tmp, mode)
  grm <- mode %in% c("sparse", "sparse_vr")
  pcg <- mode == "forced_pcg"
  flags <- c(
    file.path(root, "extdata", "step1_fitNULLGLMM_qtl.R"),
    paste0("--phenoFile=", tmp, "/ph.tsv"), "--phenoCol=gene_1",
    "--sampleIDColinphenoFile=IND_ID", "--traitType=count",
    "--dynamicCovarColList=pf1", "--covarColList=X1,X2,pf1",
    "--sampleCovarColList=X1,X2", "--isRemoveZerosinPheno=FALSE",
    "--isCovariateOffset=FALSE", "--isStoreSigma=TRUE", "--isWriteReport=TRUE",
    "--skipVarianceRatioEstimation=FALSE", "--LOCO=FALSE",
    paste0("--usePCG=", pcg), paste0("--useGRMtoFitNULL=", grm),
    paste0("--useSparseGRMtoFitNULL=", grm),
    paste0("--useSparseGRMforVarRatio=", mode == "sparse_vr"),
    if (grm) c(paste0("--sparseGRMFile=", tmp, "/K.mtx"),
               paste0("--sparseGRMSampleIDFile=", tmp, "/ids")),
    paste0("--plinkFile=", data_dir, "/grm_variants"), paste0("--outputPrefix=", prefix))
  # Leave tauInit unspecified: this exercises the original CLI default.
  log <- paste0(prefix, ".log")
  status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(flags)),
                    stdout = log, stderr = log)
  txt <- readLines(log)
  if (status != 0L || any(grepl("Initial model failed|Fit failed:", txt))) {
    cat(tail(txt, 50), sep = "\n")
    stop("Step 1 failed in ", mode)
  }
  report <- readLines(file.path(tmp, "report", paste0(mode, ".step1_report.txt")))
  vr <- read.table(paste0(prefix, ".varianceRatio.txt"))
  model <- new.env()
  load(paste0(prefix, ".rda"), envir = model)
  expected_solver <- if (grm || pcg) "PCG" else "SMW"
  stopifnot(any(grepl("^Status +: SUCCESS$", report)),
            any(grepl(paste0("^Solver used +: ", expected_solver, "$"), report)),
            length(model$modglmm$sampleID) == nrow(ph) - 1L,
            length(unique(model$modglmm$sampleID)) == length(ids),
            length(model$modglmm$theta) == 3L, all(is.finite(model$modglmm$theta)),
            nrow(vr) > 0L, all(is.finite(vr[[1]])), all(vr[[1]] > 0))
  if (grm) stopifnot(any(grepl(paste0(length(ids), " +samples will be used"), txt)))
  cat("PASS:", mode, expected_solver, length(ids), "donors;", nrow(vr), "finite variance ratios\n")
}
