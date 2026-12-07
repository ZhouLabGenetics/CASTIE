# From the repository root, with the development CASTIE library first in R_LIBS_USER:
# Rscript --vanilla tutorial/validate_static_full_grm.R
# Independent, synthetic test for full-GRM static Poisson Step 1 and its Step 2 outputs.
root <- normalizePath(".")
tmp <- tempfile("static-full-grm-"); dir.create(tmp)
tab <- function(x,p,header=FALSE) write.table(x,p,sep="\t",quote=FALSE,row.names=FALSE,col.names=header)
set.seed(260121)
D <- 41L; ids <- sprintf("D%03d",seq_len(D)); sib <- ceiling(seq_len(D)/2)
panel <- function(name,m) {
  p <- file.path(tmp,name)
  G <- vapply(seq_len(m),function(j) {
    af <- runif(1,.22,.43)
    a <- rbinom(max(sib),2,af)/2; b <- rbinom(max(sib),2,af)/2
    rbinom(D,1,a[sib])+rbinom(D,1,b[sib])
  },integer(D))
  tab(data.frame(sib,ids,0,0,0,-9),paste0(p,".fam"))
  tab(data.frame(rep(1:2,each=m/2),paste0(name,seq_len(m)),0,rep(seq_len(m/2)*1000,2),"A","G"),paste0(p,".bim"))
  codes <- rbind(matrix(c(0L,2L,3L)[G+1L],nrow=D),matrix(0L,(4L-D%%4L)%%4L,m))
  writeBin(as.raw(c(108L,27L,1L,drop(c(1,4,16,64)%*%matrix(codes,nrow=4)))),paste0(p,".bed"))
  G
}
G <- panel("test",64L); invisible(panel("grm",1600L))
don <- rep(seq_len(D),sample(4:8,D,replace=TRUE))
x <- as.numeric(scale(rnorm(length(don)))); z <- rnorm(D)
K <- .5*outer(sib,sib,"==")+.5*diag(D)
re <- function(v) drop(sqrt(v)*t(chol(K))%*%rnorm(D))[don]
eta <- .5+.13*z[don]+.2*x+.12*(G[don,1]-mean(G[,1]))+re(.16)+re(.09)*x
ph <- data.frame(id=ids[don],z=z[don],x=x,gene=rpois(length(x),exp(eta)))
tab(ph,file.path(tmp,"pheno"),TRUE)
model <- function(path) { e <- new.env(); load(path,envir=e); e$modglmm }
run <- function(script,args,log) {
  rc <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(file.path(root,"extdata",script)),shQuote(args)),
                stdout=log,stderr=log)
  if(rc!=0L) stop(paste(tail(readLines(log,warn=FALSE),18),collapse="\n"))
}
check <- function(mode) {
  p <- file.path(tmp,mode); loco <- mode!="whole"; split <- mode=="split"
  run("step1_fitNULLGLMM_qtl.R",c(paste0("--phenoFile=",tmp,"/pheno"),"--phenoCol=gene",
    "--traitType=count","--sampleIDColinphenoFile=id","--covarColList=z,x","--sampleCovarColList=z",
    "--useGRMtoFitNULL=TRUE","--useSparseGRMtoFitNULL=FALSE","--useSparseGRMforVarRatio=FALSE",
    "--isStoreSigma=TRUE","--isShrinkModelOutput=FALSE","--isRemoveZerosinPheno=FALSE","--isCovariateOffset=FALSE",
    "--isWriteReport=TRUE","--tauInit=0,0","--nThreads=1","--tolPCG=1e-8",paste0("--LOCO=",loco),
    paste0("--isLowMemLOCO=",split),paste0("--plinkFile=",tmp,"/grm"),paste0("--outputPrefix=",p)),paste0(p,".log"))
  report <- readLines(file.path(tmp,"report",paste0(mode,".step1_report.txt")))
  if(!any(grepl("^Status +: SUCCESS",report))) stop(paste(report,collapse="\n"))
  stopifnot(any(grepl("^Stage 1 fit +: OK",report)))
  mf <- paste0(p,if(split)"_noLOCO.rda" else ".rda"); m <- model(mf)
  stopifnot(isTRUE(m$converged),identical(as.character(m$sampleID),as.character(ph$id)),is.null(m$eMat),
            all(is.finite(m$theta)),m$theta[2]>0,isTRUE(m$LOCO)==(loco && !split))
  vr <- paste0(p,".varianceRatio.txt"); v <- read.table(vr)[[1]]; stopifnot(all(is.finite(v)&v>0))
  fitted <- scans <- list()
  for(ch in 1:2) {
    mfile <- if(split) paste0(p,"_chr",ch,".rda") else mf
    cm <- if(split) model(mfile) else m
    if(loco){
      l <- cm$LOCOResult[[ch]]; stopifnot(isTRUE(l$isLOCO),all(is.finite(l$fitted.values)),
          length(l$fitted.values)==nrow(ph)); fitted[[ch]] <- as.numeric(l$fitted.values)
    }
    rg <- paste0(p,".range",ch); tab(data.frame(ch,1,100000),rg)
    op <- paste0(p,".results",ch)
    run("step2_tests_qtl.R",c(paste0("--bedFile=",tmp,"/test.bed"),paste0("--bimFile=",tmp,"/test.bim"),
      paste0("--famFile=",tmp,"/test.fam"),"--AlleleOrder=ref-first",paste0("--chrom=",ch),paste0("--LOCO=",loco),
      paste0("--GMMATmodelFile=",mfile),paste0("--varianceRatioFile=",vr),paste0("--rangestoIncludeFile=",rg),
      "--minMAF=0.05","--minMAC=5",paste0("--SAIGEOutputFile=",op),"--output_format=txt"),paste0(p,".scan",ch,".log"))
    s <- read.delim(op)
    stopifnot(identical(as.character(s$MarkerID),paste0("test",seq_len(32)+(ch-1L)*32L)),
      all(is.finite(s$BETA)),all(is.finite(s$SE)&s$SE>0),all(is.finite(s$p.value)&s$p.value>0&s$p.value<=1))
    scans[[ch]] <- as.matrix(s[,c("BETA","SE","p.value")])
  }
  if(loco) stopifnot(max(abs(fitted[[1]]-fitted[[2]]))>1e-4)
  cat(mode,": converged on",D,"donors and",length(don),"cells; 64/64 static SNPs\n")
  list(fitted=unlist(fitted),scans=unlist(scans))
}
whole <- check("whole"); ordinary <- check("ordinary"); split <- check("split")
stopifnot(max(abs(ordinary$fitted-split$fitted))<1e-4,max(abs(ordinary$scans-split$scans))<1e-4)
cat("PASS: distinct chromosome fits; ordinary and low-memory LOCO agree\n")
