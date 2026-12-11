# Non-overlapping EA discovery -> food-liking MR. No EA4 discovery or weight enters.
library(data.table)
options(uvmr.skip_main=TRUE)
source(file.path(Sys.getenv("FLT_CODE"),"s2_1_uvmr.R"))
dict <- as.data.table(flt_manifest())
leads <- fread(file.path(Sys.getenv("FLT_REFERENCE_CACHE"),"education-discovery-leads.tsv"))
stopifnot(nrow(leads)>0L,!anyDuplicated(leads$SNP),all(leads$P<5e-8))
ld_prefix <- Sys.getenv("FLT_MR_LD_PREFIX")
plink <- Sys.getenv("FLT_PLINK")
bim <- fread(paste0(ld_prefix,".bim"),header=FALSE,select=c(1,2,5,6),
             col.names=c("ref_chr","SNP","A1","A2"))
bim <- bim[SNP %chin% leads$SNP & !duplicated(SNP) & !duplicated(SNP,fromLast=TRUE)]
leads <- merge(leads,bim,by="SNP",all.x=TRUE,sort=FALSE)
leads[, `:=`(ref_ea=EA, F_stat=(BETA/SE)^2, status="eligible")]
bases <- c("A","C","G","T")
leads[is.na(ref_chr) | ref_chr!=CHR | !A1 %in% bases | !A2 %in% bases | A1==A2,
      status:="missing_or_ambiguous_in_EUR_reference"]
leads[status=="eligible" & paste0(A1,A2) %in% c("AT","TA","CG","GC"),status:="palindromic"]
leads[status=="eligible" & ref_ea!=A1 & ref_ea!=A2,ref_ea:=chartr("ACGT","TGCA",EA)]
leads[status=="eligible" & ref_ea!=A1 & ref_ea!=A2,status:="allele_mismatch"]
leads[status=="eligible" & F_stat<10,status:="weak"]
leads[,ref_nea:=fifelse(ref_ea==A1,A2,A1)]
selected <- flt_clump(leads[status=="eligible"], plink, ld_prefix, p_cut, clump_kb, clump_r2)
leads[status=="eligible",status:=fifelse(SNP %chin% selected,"selected","removed_by_LD_clumping")]
outcome_id <- Sys.getenv("FLT_OUTCOME")
out <- file.path(flt_root,"education-discovery",outcome_id)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
fwrite(leads,file.path(out,"discovery-instruments.csv"))
iv <- leads[status=="selected",.(SNP,CHR,ea=ref_ea,nea=ref_nea,bx=BETA,sx=SE,F_stat)]


fit_discovery <- function(stats,id) {
  d <- merge(iv,stats,by=c("SNP","CHR"),sort=FALSE)
  n_match <- nrow(d)
  d[, `:=`(EA=toupper(EA),NEA=toupper(NEA))]
  direct <- (d$EA==d$ea & d$NEA==d$nea) | (d$EA==d$nea & d$NEA==d$ea)
  d[!direct, `:=`(EA=chartr("ACGT","TGCA",EA),NEA=chartr("ACGT","TGCA",NEA))]
  d <- d[(EA==ea & NEA==nea) | (EA==nea & NEA==ea)]
  d[,by_aligned:=fifelse(EA==ea,BETA,-BETA)]
  n <- nrow(d)
  row <- data.table(gwas_id=id,outcome=outcome_id,release="EA2 discovery only",PMID=27225129L,discovery_N=293723L,
    n_published=nrow(leads),n_after_clump=nrow(iv),n_matched=n_match,n_harmonised=n,
    mean_F=if(n) mean(d$F_stat) else NA_real_,min_F=if(n) min(d$F_stat) else NA_real_,
    beta=NA_real_,se=NA_real_,lower=NA_real_,upper=NA_real_,p=NA_real_,Q=NA_real_,Q_p=NA_real_,
    status="insufficient_instruments")
  if (n>=2L) {
    w <- 1/d$SE^2
    precision <- sum(w*d$bx^2)
    beta_ivw <- sum(w*d$bx*d$by_aligned)/precision
    heterogeneity <- sum(w*(d$by_aligned-beta_ivw*d$bx)^2)
    se_ivw <- sqrt(max(1,heterogeneity/(n-1L))/precision)
    row[, `:=`(beta=beta_ivw,se=se_ivw,lower=beta_ivw-qnorm(.975)*se_ivw,
      upper=beta_ivw+qnorm(.975)*se_ivw,p=2*pnorm(-abs(beta_ivw/se_ivw)),
      Q=heterogeneity,Q_p=pchisq(heterogeneity,n-1L,lower.tail=FALSE),status="ok")]
  }
  list(result=row,variants=d[,.(gwas_id=rep(id,.N),SNP,CHR,EA_aligned=ea,NEA_aligned=nea,
                               beta_education=bx,se_education=sx,beta_food=by_aligned,se_food=SE,F_stat)])
}
run_food <- function(id) {
  path <- flt_gwas_file("flt",id)
  fit_discovery(read_gwas(path,snps=iv$SNP),id)
}
data.table::setDTthreads(1L)
cores <- if (.Platform$OS.type == "unix") flt_cores() else 1L
res <- parallel::mclapply(dict$gwas_id, run_food, mc.cores=cores)
if (any(vapply(res, inherits, logical(1), "try-error"))) stop("An EA2 discovery worker failed")
result <- rbindlist(lapply(res,`[[`,"result"))
result[,q:=p.adjust(p,"BH",n=nrow(dict))]
fwrite(result,file.path(out,"discovery-ivw.csv"))
fwrite(rbindlist(lapply(res,`[[`,"variants")),file.path(out,"discovery-harmonised.csv"))
