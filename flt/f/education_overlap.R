# MRlap corrects overlapping-sample IVW using genome-wide data from both traits.
source(file.path(Sys.getenv("FLT_CODE"),"runtime.R"))
library(data.table)
if (!flt_package_ready("MRlap")) stop("Install MRlap with ./install.sh run")
ld <- normalizePath(Sys.getenv("FLT_LDSC_REF",file.path(Sys.getenv("FLT_LDREF"),"ldsc/hm3")),mustWork=TRUE)
hm3 <- normalizePath(file.path(ld,"w_hm3.snplist"),mustWork=TRUE)
plink <- Sys.which(Sys.getenv("FLT_PLINK"))
panel <- Sys.getenv("FLT_MR_LD_PREFIX")
if (!nzchar(plink) || !all(file.exists(paste0(panel,c(".bim",".bed",".fam"))))) stop("Local PLINK and EUR reference required")
dict <- as.data.table(flt_manifest())
focus <- dict[gwas_id==Sys.getenv("FLT_PAIR_FLT")]
stopifnot(nrow(focus)==1L)
read_full <- function(group,id) {
  f <- flt_gwas_file(group,id)
  z <- fread(f,select=c("SNP","CHR","EA","NEA","BETA","SE","N"))
  stopifnot(all(c("SNP","CHR","EA","NEA","BETA","SE","N") %in% names(z)))
  setnames(z,names(z),tolower(names(z)))
  z[,chr:=suppressWarnings(as.integer(sub("^chr","",as.character(chr),ignore.case=TRUE)))]
  z[, `:=`(ea=toupper(ea),nea=toupper(nea))]
  z <- z[chr %in% 1:22 & grepl("^rs[0-9]+$",snp) & !duplicated(snp) & !duplicated(snp,fromLast=TRUE) &
         is.finite(beta) & is.finite(se) & se>0 & is.finite(n) & n>2 &
         ea %chin% c("A","C","G","T") & nea %chin% c("A","C","G","T") & ea!=nea &
         !paste0(ea,nea) %chin% c("AT","TA","CG","GC")]
  if (!nrow(z)) stop("No autosomal non-palindromic variants with usable N in ",f)
  # Place complementary strands onto the same alphabet for the MRlap join.
  plain <- paste0(pmin(z$ea,z$nea),pmax(z$ea,z$nea))
  opposite <- chartr("ACGT","TGCA",plain)
  flip <- plain > paste0(substr(opposite,2,2),substr(opposite,1,1))
  z[flip,`:=`(ea=chartr("ACGT","TGCA",ea),nea=chartr("ACGT","TGCA",nea))]
  as.data.frame(z[,.(rsid=snp,alt=ea,ref=nea,z=beta/se,N=n)])
}
fit_overlap <- function(x,y,exp_id,out_id,food_id,seed) {
  sandbox <- tempfile("mrlap-",tmpdir=tempdir())
  dir.create(sandbox)
  prev <- setwd(sandbox)
  on.exit({setwd(prev);unlink(sandbox,recursive=TRUE)},add=TRUE)
  set.seed(seed)
  row <- data.table(gwas_id=food_id,exposure=exp_id,outcome=out_id,
                    direction=if(exp_id==Sys.getenv("FLT_PAIR_BRAIN")) "reverse" else "forward",
                    n_exposure_variants=nrow(x),n_outcome_variants=nrow(y),seed=seed,
                    version=as.character(packageVersion("MRlap")),status="ok",detail="")
  numeric_fields <- c("observed_effect","observed_effect_se","observed_effect_p","corrected_effect",
                      "corrected_effect_se","corrected_effect_p","p_difference","m_IVs","mean_F",
                      "h2_exp","h2_exp_se","h2_out","h2_out_se","int_crosstrait","int_crosstrait_se")
  for (nm in numeric_fields) set(row,j=nm,value=NA_real_)
  tryCatch({
    fit <- MRlap::MRlap(exposure=x,outcome=y,exposure_name=exp_id,outcome_name=out_id,
        ld=ld,hm3=hm3,MR_threshold=5e-8,MR_pruning_LD=.001,MR_pruning_dist=10000,
        MR_plink=unname(plink),MR_bfile=panel,MR_reverse=NULL,verbose=TRUE)
    vals <- c(fit$MRcorrection,fit$LDSC)
    for (nm in intersect(numeric_fields,names(vals)))
      if (length(vals[[nm]])==1L) set(row,j=nm,value=as.numeric(vals[[nm]]))
    iv <- fit$harmonised_mr_data
    if (nrow(iv)) row[,mean_F:=mean((iv$std_beta.exp/iv$std_SE.exp)^2)]
    if (!is.finite(row$corrected_effect) || !is.finite(row$corrected_effect_se) ||
        row$corrected_effect_se<=0 || !is.finite(row$corrected_effect_p))
      row[, `:=`(status="unavailable",detail="MRlap returned an unestimable corrected effect or uncertainty")]
  },error=function(e) row[, `:=`(status="unavailable",detail=conditionMessage(e))])
  row[]
}
outcome_id <- Sys.getenv("FLT_PAIR_BRAIN")
edu <- read_full("brain",outcome_id)
result <- rbindlist(lapply(seq_len(nrow(focus)),function(i) {
  id <- focus$gwas_id[i]
  food <- read_full("flt",id)
  rbind(fit_overlap(edu,food,outcome_id,id,id,3270L+2L*i),
        fit_overlap(food,edu,id,outcome_id,id,3271L+2L*i))
}))
for (effect in c("observed_effect","corrected_effect")) {
  for (side in c("lower","upper")) {
    sign <- if (side=="lower") -1 else 1
    result[, (paste0(effect,"_",side)) := get(effect)+sign*qnorm(.975)*get(paste0(effect,"_se"))]
  }
}
result[,corrected_q:=p.adjust(ifelse(status=="ok",corrected_effect_p,NA_real_),"BH",n=nrow(dict)),by=direction]
result[,difference_q:=p.adjust(ifelse(status=="ok",p_difference,NA_real_),"BH",n=nrow(dict)),by=direction]
dest <- file.path(flt_root,"overlap")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
fwrite(result,file.path(dest,"overlap-mrlap.csv"))

