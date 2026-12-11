# Joint LD score regression on a common panel; delta method on the entire
# sampling covariance, including estimated SNP heritabilities.
if (dir.exists(Sys.getenv("FLT_R_LIBRARY"))) .libPaths(c(Sys.getenv("FLT_R_LIBRARY"),.libPaths()))
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 4:5); target <- if (length(args)==5L) args[5] else ""
out <- args[1]; root <- args[2]; ld <- args[3]; cache <- args[4]
library(data.table);library(GenomicSEM)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
ids <- c("G738","G855","Cog","NonCog")
groups <- c("flt","flt","edu","edu")
repn <- c(NA,NA,257700,510795)
hm <- fread(file.path(ld,"w_hm3.snplist"),select=c("SNP","A1","A2"))
setnames(hm,c("A1","A2"),c("R1","R2"));stopifnot(!anyDuplicated(hm$SNP))
write_input <- function(path, writer) {
  staging <- tempfile("partial-", tmpdir = dirname(path))
  on.exit(unlink(staging), add = TRUE)
  writer(staging)
  if (!file.rename(staging, path)) stop("Cannot publish ", path)
  path
}
munge_data <- function(d, trait, path, ldsc_ref) {
  d <- d[SNP %in% ldsc_ref$SNP]  # 先缩小到 HM3，再转换和合并，减少内存开销
  for (v in c("BETA", "SE", "P", "N")) set(d, j = v, value = as.numeric(d[[v]]))
  d[, `:=`(EA = toupper(trimws(EA)), NEA = toupper(trimws(NEA)))]
  d <- d[is.finite(BETA) & is.finite(P) & P >= 0 & P <= 1 & is.finite(N) & N > 0]
  if (!nrow(d)) stop("No HM3 SNPs with usable N, beta and P for ", trait)
  d <- d[N >= (as.numeric(stats::quantile(N, .9)) / 1.5)]
  d <- merge(d, ldsc_ref, by = "SNP")
  d <- d[EA %in% c("A", "C", "G", "T") & NEA %in% c("A", "C", "G", "T") & EA != NEA &
         !paste0(EA, NEA) %in% c("AT", "TA", "CG", "GC")]
  complement <- c(A = "T", T = "A", C = "G", G = "C")
  flip <- which(!((d$EA == d$R1 & d$NEA == d$R2) | (d$EA == d$R2 & d$NEA == d$R1)))
  d[flip, `:=`(EA = unname(complement[EA]), NEA = unname(complement[NEA]))]
  d <- d[(EA == R1 & NEA == R2) | (EA == R2 & NEA == R1)]
  d[, Z := fifelse(is.finite(SE) & SE>0,BETA/SE,NA_real_)]
  d[EA != R1, Z := -Z]
  d <- d[is.finite(Z) & !duplicated(SNP) & !duplicated(SNP, fromLast = TRUE)]
  if (!nrow(d)) stop("没有可用 SNP，请检查列名、逐 SNP N 和 HM3 匹配：", trait)
  write_input(path, function(dest) fwrite(d[, .(SNP, N, Z, A1 = R1, A2 = R2)], dest, sep = "\t", compress = "gzip"))
  message(trait, "：保留 ", nrow(d), " 个 SNP")
  nrow(d)
}

resolve <- function(j) {
  id <- ids[j]
  override <- Sys.getenv(paste0("SWEET_SUMSTATS_",toupper(id)))
  if(nzchar(override)){if(!file.exists(override))stop("Missing ",override);return(override)}
  if(j<=2){
    z <- file.path(cache,paste0("flt-",id,"-ldsc.sumstats.gz"))
    if(file.exists(z))return(z)
  }
  path <- file.path(root,groups[j],"common",id,"gwas",paste0(id,".gz"))
  if(!file.exists(path))stop("Missing ",path,". Alternatively set SWEET_SUMSTATS_",toupper(id)," to munged HapMap3 summary statistics.")
  d <- fread(path)
  if(!"N" %in% names(d))d[,N:=NA_real_]
  if(is.finite(repn[j]))d[is.na(N)|N<=0,N:=repn[j]]
  dest <- file.path(out,paste0(id,".sumstats.gz"))
  munge_data(d,id,dest,hm);dest
}
if (nzchar(target)) {
  ids <- c("G738","G855",target)
  group <- if (file.exists(file.path(cache,paste0("brain-",target,"-ldsc.sumstats.gz")))) "brain" else "covs"
  paths <- file.path(cache,paste0(c("flt-","flt-",paste0(group,"-")),ids,"-ldsc.sumstats.gz"))
  if (!all(file.exists(paths))) stop("Missing prepared HM3 inputs: ",paste(paths[!file.exists(paths)],collapse=", "))
} else paths <- vapply(seq_along(ids),resolve,character(1))
dd <- Sys.getenv("SWEET_DISCOUNT")
if(!nzchar(target) && nzchar(dd)){
  stopifnot(file.exists(dd),Sys.getenv("SWEET_DISCOUNT_DIRECTION") %in% c("higher_impulsive","higher_patient"))
  ea<-Sys.getenv("SWEET_SUMSTATS_EA",file.path(cache,"brain-edu-ldsc.sumstats.gz"))
  if(!file.exists(ea)) {
    g<-fread(file.path(Sys.getenv("FLT_OUTCOME_COMMON",file.path(root,"main","common")),"edu","gwas","edu.gz"))
    ea<-file.path(out,"EA.sumstats.gz");munge_data(g,"EA",ea,hm)
  }
  ids <- c(ids,"EA","Discount");paths<-c(paths,ea,dd)
}
fwrite(data.frame(trait=ids,source=paths),file.path(out,"trait_manifest.csv"))
k<-length(ids);ld<-paste0(sub("/$","",ld),"/")
v<-GenomicSEM::ldsc(traits=unname(paths),sample.prev=rep(NA_real_,k),population.prev=rep(NA_real_,k),
 ld=ld,wld=ld,trait.names=ids,n.blocks=200,ldsc.log=file.path(out,"joint"))
saveRDS(v,file.path(out,"ldsc_sampling.rds"))
S<-v$S; V<-v$V
if(nzchar(target) && (any(!is.finite(diag(S))) || any(diag(S)<=0) || any(!is.finite(V)))) {
  fwrite(data.table(outcome=target,drink=c("coffee","tea","coffee_minus_tea"),contrast=c("target_rg","target_rg","difference_rg"),
    estimate=NA_real_,se=NA_real_,lower=NA_real_,upper=NA_real_,p=NA_real_,p_holm_family=NA_real_,status="non_estimable_heritability_or_covariance"),
    file.path(out,"target_rg.csv"));quit(status=0)
}
stopifnot(all(is.finite(diag(S))), all(diag(S)>0), all(is.finite(V)), isTRUE(all.equal(V,t(V),tolerance=1e-7)))
vech<-which(lower.tri(S,diag=TRUE),arr.ind=TRUE)
idx<-function(i,j) which(vech[,1]==max(i,j)&vech[,2]==min(i,j))
rho<-function(i,j){
  r<-S[i,j]/sqrt(S[i,i]*S[j,j]);g<-numeric(nrow(V))
  g[idx(i,j)]<-1/sqrt(S[i,i]*S[j,j]);g[idx(i,i)]<- -r/(2*S[i,i]);g[idx(j,j)]<- -r/(2*S[j,j])
  list(r=r,g=g)
}
test<-function(label,drug,r,g) {
  variance<-as.numeric(crossprod(g,V%*%g))
  if(!is.finite(variance)||variance<=0){
    if(nzchar(target))return(data.frame(drink=drug,contrast=label,estimate=NA_real_,se=NA_real_,
      lower=NA_real_,upper=NA_real_,p=NA_real_))
    stop("Undefined covariance for ",label)
  }
  se<-sqrt(variance)
  data.frame(drink=drug,contrast=label,estimate=r,se=se,lower=r-qnorm(.975)*se,upper=r+qnorm(.975)*se,p=2*pnorm(-abs(r/se)))
}
if(nzchar(target)) {
  a <- rho(1,3); b <- rho(2,3)
  z <- rbindlist(list(test("target_rg","coffee",-a$r,-a$g),
       test("target_rg","tea",-b$r,-b$g),
       test("difference_rg","coffee_minus_tea",b$r-a$r,b$g-a$g)))
  z[,outcome:=target];z[,status:=ifelse(is.finite(se),"ok","non_estimable_sampling_variance")]
  z[,p_holm_family:=p.adjust(p,"holm"),by=contrast]
  fwrite(z,file.path(out,"target_rg.csv"))
  writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
  quit(status=0)
}
res<-list()
for(i in 1:2){
  a<-rho(i,3);b<-rho(i,4);drug<-c("coffee","tea")[i]
  res<-c(res,list(test("Cog",drug,-a$r,-a$g),test("NonCog",drug,-b$r,-b$g),
      test("NonCog_minus_Cog",drug,a$r-b$r,a$g-b$g)))
  if(k==6) {
    x<-rho(i,6)
    # Orient both variables toward unsweetened and patience respectively.
    flip<-if(Sys.getenv("SWEET_DISCOUNT_DIRECTION")=="higher_impulsive") 1 else -1
    res<-c(res,list(test("lower_discounting",drug,flip*x$r,flip*x$g)))
  }
}
if(k==6){
  x<-rho(5,6);flip<-if(Sys.getenv("SWEET_DISCOUNT_DIRECTION")=="higher_impulsive") -1 else 1
  res<-c(res,list(test("lower_discounting","education",flip*x$r,flip*x$g)))
}
tbl<-rbindlist(res);tbl[,p_holm_family:=p.adjust(p,"holm"),by=contrast]
fwrite(tbl,file.path(out,"joint_rg.csv"))
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
