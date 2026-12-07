# From the checkout root, with the development CASTIE library first in R_LIBS_USER:
# Rscript --vanilla tutorial/validate_exact_grm_gxc.R
# All data and outputs are synthetic. The reference directly inverts the dense
# cell covariance and never uses the production factorization or variance ratios.
library(Matrix)
root <- normalizePath("."); pfx <- file.path(root,"tutorial/data/genotypes")
tmp <- tempfile("exact-grm-"); dir.create(tmp)
ids <- read.table(paste0(pfx,".fam"))[[2]]
bim <- read.table(paste0(pfx,".bim")); D <- length(ids); M <- nrow(bim)
bytes <- ceiling(D/4)
raw <- as.integer(readBin(paste0(pfx,".bed"),"raw",3+bytes*M))[-(1:3)]
G <- vapply(seq_len(M),function(j) {
  b <- raw[(j-1)*bytes+seq_len(bytes)]
  u <- as.vector(vapply(b,function(v) bitwAnd(bitwShiftR(v,c(0,2,4,6)),3L),integer(4)))
  c(0,NA,1,2)[u[seq_len(D)]+1L]
}, numeric(D))
stopifnot(!anyNA(G))
K <- diag(D); K[cbind(seq(1,D,2),seq(2,D,2))] <- .5; K <- K+t(K)-diag(D)
dimnames(K) <- list(ids,ids)
o <- rev(seq_len(D)); writeMM(Matrix(K[o,o],sparse=TRUE),file.path(tmp,"K"))
writeLines(ids[o],file.path(tmp,"ids"))
run <- function(stage,flags,name,expect=NULL) {
  lf <- file.path(tmp,paste0(name,".log"))
  script <- file.path(root,"extdata",if(stage==1) "step1_fitNULLGLMM_qtl.R" else "step2_tests_qtl.R")
  # Read only the fitted marker mask for the full-GRM reference: the fitting
  # code excludes a random set reserved for static variance-ratio estimation.
  # The independent reference computes K from the original BED bytes.
  invoke <- shQuote(script)
  if(stage==1 && name=="full") {
    expr <- sprintf(paste0("library(CASTIE); trace('.gxe_fitted_kernel',where=asNamespace('CASTIE'),",
      "tracer=quote(saveRDS(CASTIE::getQCdMarkerIndex(), %s)),print=FALSE); source(%s)"),
      deparse(file.path(tmp,"fitted-mask.rds")),deparse(script))
    invoke <- c("-e",shQuote(expr))
  }
  rc <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",invoke,shQuote(flags)),stdout=lf,stderr=lf)
  msg <- readLines(lf)
  if(is.null(expect) && rc!=0 || !is.null(expect) && (rc==0 || !any(grepl(expect,msg,fixed=TRUE))))
    stop(name,": ",paste(tail(msg,18),collapse="\n"))
  msg
}
modes <- commandArgs(TRUE)
if (!length(modes)) modes <- c("sparse","full","independent")
stopifnot(all(modes %in% c("sparse","full","independent")))
for(mode in modes) {
  f <- file.path(tmp,mode); kfit <- mode!="independent"
  run(1,c(paste0("--phenoFile=",root,"/tutorial/data/phenotypes.tsv"),"--phenoCol=gene_1",
    "--traitType=count","--sampleIDColinphenoFile=IND_ID","--dynamicCovarColList=pf1,pf2",
    "--covarColList=X1,X2,pf1,pf2","--sampleCovarColList=X1,X2","--isRemoveZerosinPheno=FALSE",
    "--isCovariateOffset=FALSE","--isStoreSigma=TRUE","--isWriteReport=TRUE","--LOCO=FALSE","--nThreads=1",
    paste0("--useGRMtoFitNULL=",kfit),paste0("--useSparseGRMtoFitNULL=",mode=="sparse"),
    if(mode=="sparse") c(paste0("--sparseGRMFile=",tmp,"/K"),paste0("--sparseGRMSampleIDFile=",tmp,"/ids")),
    paste0("--plinkFile=",root,"/tutorial/data/grm_variants"),paste0("--outputPrefix=",f)),mode)
  report <- readLines(file.path(tmp,"report",paste0(mode,".step1_report.txt")))
  if (!any(grepl("^Status +: SUCCESS",report))) {
    txt <- readLines(file.path(tmp,paste0(mode,".log")))
    stop(paste(c(mode, grep("error|failed|invalid|singular|bounds|not found",txt,
      value=TRUE,ignore.case=TRUE),tail(report,12)),collapse="\n"))
  }
  load(paste0(f,".rda"))
  stopifnot(identical(modglmm$useGRMtoFitNULL,kfit))
  d <- match(modglmm$sampleID,unique(modglmm$sampleID)); ix <- match(unique(modglmm$sampleID),ids)
  gram <- if (mode=="sparse") K[ix,ix] else if (mode=="full") {
    # Tutorial grm_variants is the same genotype panel; full GRM uses standardized SNPs.
    af <- colMeans(G)/2; ok <- as.logical(readRDS(file.path(tmp,"fitted-mask.rds")))
    stopifnot(length(ok)==M,any(ok), all(af[ok]>0 & af[ok]<1))
    S <- sweep(sweep(G[,ok,drop=FALSE],2L,2*af[ok]),2L,sqrt(2*af[ok]*(1-af[ok])),"/")
    tcrossprod(S[ix,,drop=FALSE])/sum(ok)
  } else diag(D)
  if(kfit) stopifnot(max(abs(as.matrix(modglmm$gxeDonorGRM)-gram))<2e-5)
  vr <- paste0(f,".varianceRatio.txt")
  if (!file.exists(vr) || !file.size(vr)) {
    msg <- readLines(file.path(tmp,paste0(mode,".log")))
    stop(paste(c("Missing static variance-ratio table", grep("error|fail|invalid|bounds|markers available|marker.*estimation|singular|vector size|non-conform|too few|warning", msg, ignore.case=TRUE, value=TRUE),tail(msg,20)),collapse="\n"))
  }
  vt <- read.table(vr)
  vt[vt[[3L]]==0L,1L] <- 12345; vr2 <- paste0(vr,".stress")
  write.table(vt,vr2,quote=FALSE,row.names=FALSE,col.names=FALSE)
  model <- modglmm
  scan <- function(tag,rat=vr,opts=character(),err=NULL) {
    path <- file.path(tmp,paste0(mode,"-",tag))
    save(modglmm,file=paste0(path,".rda"))
    msg <- run(2,c(paste0("--bedFile=",pfx,".bed"),paste0("--bimFile=",pfx,".bim"),paste0("--famFile=",pfx,".fam"),
      "--AlleleOrder=ref-first","--chrom=1","--minMAF=0.05","--minMAC=5","--LOCO=FALSE","--output_format=txt",
      "--pval_cutoff_for_gxe=1","--pval_cutoff_for_fastTest=1",
      paste0("--GMMATmodelFile=",path,".rda"),paste0("--varianceRatioFile=",rat),
      paste0("--SAIGEOutputFile=",path,".txt"),opts),paste0(mode,tag),err)
    if(!is.null(err)) return(invisible(NULL))
    stopifnot(any(grepl("exact fitted-model covariance",msg,fixed=TRUE)))
    a <- read.delim(paste0(path,".txt"),check.names=FALSE)
    stopifnot(nrow(a)>0, !anyDuplicated(a$MarkerID),all(a$Allele2=="G"))
    a
  }
  fields <- c("MarkerID","Beta_ge","seBeta_ge","pval_ge","pval_ge_CCT")
  dense <- function(a) {
    E <- as.matrix(modglmm$eMat); tau <- modglmm$theta
    W <- as.numeric(modglmm$fitted.values*modglmm$varWeights)
    V <- gram[d,d]*(tau[2]+tau[3]*tcrossprod(E))+diag(tau[1]/W)
    iV <- chol2inv(chol(V))
    X <- t(modglmm$obj.noK$XV)/as.numeric(modglmm$obj.noK$V)
    iX <- iV %*% X; P <- iV-iX%*%solve(crossprod(X,iX),t(iX))
    adj <- function(v) v-modglmm$obj.noK$XXVX_inv%*%(modglmm$obj.noK$XV%*%v)
    v <- G[ix,match(a$MarkerID,bim$V2),drop=FALSE]; g <- v[d,,drop=FALSE]
    gt <- adj(g); iG <- P%*%gt; I11 <- colSums(gt*iG)
    residual <- as.numeric(modglmm$residuals*modglmm$varWeights)/tau[1]
    parts <- function(v) t(vapply(strsplit(v,",",fixed=TRUE),as.numeric,numeric(ncol(E))))
    errors <- c(beta=0,se=0,p=0)
    for(k in seq_len(ncol(E))) {
      et <- adj(E[,k]*g); c <- colSums(et*iG)/I11
      u <- et-sweep(gt,2,c,"*"); A <- colSums(u*(P%*%u))
      s <- u*residual; U <- colSums(s); Q <- rowsum(s,d,reorder=FALSE)
      B <- if (isTRUE(as.logical(modglmm$use_sandwich[k])))
        colSums(sweep(Q,2,colMeans(Q))^2)*D/(D-ncol(X)) else A
      ref <- cbind(U/A,sqrt(B)/A,pchisq(U^2/B,1,lower.tail=FALSE))
      got <- cbind(parts(a$Beta_ge)[,k],parts(a$seBeta_ge)[,k],parts(a$pval_ge)[,k])
      errors <- pmax(errors,apply(abs(ref-got),2,max))
    }
    stopifnot(all(is.finite(errors)),max(errors)<1e-5)
    cat(mode,":",nrow(a)*ncol(E),"tests; max absolute errors beta/SE/p =",format(errors,digits=3),"\n")
  }
  a <- scan("as-fitted"); dense(a)
  # Guarantee both variance branches are tested even when the small fixture
  # selects the same policy for both contexts or fits a boundary variance.
  modglmm$theta[] <- c(1,.18,.09)
  modglmm$use_sandwich <- c(FALSE,TRUE)
  a <- scan("mixed"); dense(a)
  if (kfit) {
    # Use both paths explicitly, regardless of the caller's environment.
    with_batch <- function(value, tag) {
      old <- Sys.getenv("CASTIE_GXC_GRM_BATCH", unset=NA_character_)
      on.exit(if (is.na(old)) Sys.unsetenv("CASTIE_GXC_GRM_BATCH") else
        Sys.setenv(CASTIE_GXC_GRM_BATCH=old))
      Sys.setenv(CASTIE_GXC_GRM_BATCH=value)
      scan(tag)
    }
    scalar <- with_batch("0", "mixed-scalar")
    batch <- with_batch("1", "mixed-batch")
    dense(scalar); dense(batch)
    stopifnot(identical(scalar$MarkerID,batch$MarkerID))
    # CCT can magnify differences in the final printed digit near a tail;
    # compare the separately tested omnibus output with a relative tolerance.
    stopifnot(isTRUE(all.equal(scalar$pval_ge_CCT,batch$pval_ge_CCT,tolerance=1e-6)))
  }
  stopifnot(identical(a[fields],scan("vr-stress",vr2)[fields]))
  cat(mode,": changing all GxC variance ratios leaves reported interactions identical\n")
  if (mode=="sparse") {
    static_only <- paste0(vr,".static-only")
    write.table(vt[vt[[3L]]!=0L,,drop=FALSE],static_only,quote=FALSE,row.names=FALSE,col.names=FALSE)
    stopifnot(identical(a[fields],scan("vr-omitted",static_only)[fields]))
    cat("sparse: removing all GxC ratio rows also leaves interactions identical\n")
  }
  if(mode=="independent") {
    modglmm$useGRMtoFitNULL <- TRUE
    I <- diag(D); dimnames(I) <- list(ids[ix],ids[ix]); modglmm$gxeDonorGRM <- I
    b <- scan("identity"); dense(b); stopifnot(identical(a[fields],b[fields]))
    cat("identity GRM and no GRM: identical interaction output on the same fit and flags\n")
    scan("reject-vr",opts="--gxe_conditioning=varratio",err="not supported")
  } else if(mode=="sparse") {
    modglmm$gxeDonorGRM <- NULL
    scan("missing-K",err="needs the fitted donor GRM")
    b <- scan("legacy-file",opts=c(paste0("--sparseGRMFile=",tmp,"/K"),
                                    paste0("--sparseGRMSampleIDFile=",tmp,"/ids"),"--relatednessCutoff=0"))
    stopifnot(identical(a[fields],b[fields]))
  }
}
cat("PASS:", paste(modes, collapse=", "), "validation\n")
