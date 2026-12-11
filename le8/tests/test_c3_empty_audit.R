# Isolated C3 regression tests: no analysis inputs or published outputs are modified.
suppressPackageStartupMessages(library(dplyr))
options(warn=2)
args <- commandArgs(TRUE)
root <- if(length(args)) args[1] else "/work/sph-huangj/scripts/le8"
load_function <- function(file, name) {
  xs <- parse(file)
  for(x in xs) if(is.call(x) && identical(x[[1]],as.name("<-")) && identical(x[[2]],as.name(name))) {
    eval(x,envir=.GlobalEnv); return(invisible(NULL))
  }
  stop("Function not found: ",name)
}
load_function(file.path(root,"f/c3.coloc.R"),"credible_set_audit")
load_function(file.path(root,"f/0.common.R"),"le8_coloc_pass")
le8_evidence_policy <- function() list(hash="test",posterior=.8,level="locus")
empty <- tibble(feature=character(),locus=character(),status=character(),n_snps=integer(),
 PP.H4=numeric(),PP.H4_robust_min=numeric(),lead_shared_pp=numeric(),credible_set_n=integer())
a <- credible_set_audit(empty,tibble())
stopifnot(nrow(a$by_locus)==0,a$overall$value[1]==0)
failed <- tibble(feature="PCSK9",locus="chr1:1-2",status="failed",n_snps=0L,
 PP.H4=NA_real_,PP.H4_robust_min=NA_real_,lead_shared_pp=NA_real_,credible_set_n=NA_integer_)
stopifnot(nrow(credible_set_audit(failed,tibble())$by_locus)==0)
ok <- mutate(failed,status="ok",n_snps=2L,PP.H4=.95,PP.H4_robust_min=.9,
 lead_shared_pp=.6,credible_set_n=2L,prior_complete=TRUE,prior_status="complete")
v <- tibble(feature=c("PCSK9","PCSK9"),locus="chr1:1-2",SNP.PP.H4=c(.6,.4))
a <- credible_set_audit(bind_rows(ok,mutate(failed,feature="other")),v)
stopifnot(nrow(a$by_locus)==1,a$by_locus$robust,a$by_locus$variant_rows==2,
 abs(a$by_locus$posterior_sum-1)<1e-12)
stopifnot(!credible_set_audit(mutate(ok,prior_complete=FALSE),v)$by_locus$robust)
a <- credible_set_audit(ok,tibble())
stopifnot(nrow(a$by_locus)==1,is.na(a$by_locus$variant_rows))
# Replay actual failed protein locus summaries, without rerunning analyses.
for(trait in c("cvd_cad","cvd_pad","cvd_afib","cvd_hfail","mi")) {
cache <- file.path("/work/sph-huangj/analysis/le8/tmp/dx_views/icd_ref_masked",trait,"prot/tmp/cache")
fs <- list.files(cache,pattern="rds$",recursive=TRUE,full.names=TRUE)
fs <- fs[grepl("mr_selected_v1",fs)]
if(length(fs)) {
 records <- lapply(fs,function(f) readRDS(f)$data)
 res <- bind_rows(lapply(records,`[[`,"summary"))
 variants <- bind_rows(lapply(records,`[[`,"variants"))
 a <- credible_set_audit(res,variants)
 stopifnot(nrow(a$by_locus)==sum(res$status=="ok"))
 cat("PASS actual cached protein loci:",trait,nrow(res),"\n")
}
}
cat("PASS empty, failed, mixed, valid, incomplete-prior and missing-posterior C3 audit cases\n")
