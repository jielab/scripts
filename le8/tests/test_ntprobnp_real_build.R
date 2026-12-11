suppressPackageStartupMessages({library(dplyr);library(tidyr);library(stringr);library(data.table)})
root <- "/work/sph-huangj/scripts/le8"
for(file in c("0.common.R","c3.coloc.R")) for(x in parse(file.path(root,"f",file))) {
 if(is.call(x) && identical(x[[1]],as.name("<-")) && is.call(x[[3]]) && identical(x[[3]][[1]],as.name("function"))) eval(x)
}
`%||%` <- function(x,y) if(is.null(x)) y else x
.le8_sumstat_qc <- new.env(); .le8_sumstat_qc$rows <- list()
WINDOW_BP <- 5e5; MIN_SNPS <- 50; H4_STRONG <- .7
C3_P12 <- c(conservative=1e-6,default=1e-5,liberal=1e-4)
Sys.setenv(C3_RUN_SUSIE="FALSE")

Y <- "cvd_cad"
q <- find_qtl_files("NTproBNP", "/work/sph-huangj/data/gwas/prot", "protein")$full
stopifnot(grepl("/NTPROBNP/gwas/NTPROBNP.gz$",q),le8_assay_genes("NTPROBNP")[[1]]=="NPPB")
results<-list()
for(Y in c("cvd_cad","cvd_pad","cvd_afib","cvd_hfail","mi")) {
 y<-file.path("/work/sph-huangj/data/gwas/main/common",Y,"gwas",paste0(Y,".gz"))
 stopifnot(le8_gwas_metadata(q)$build=="38",le8_gwas_metadata(y)$build=="38")
 z<-coloc_one_locus("NTPROBNP","protein",q,"1",11858204,y,"cc",NA_real_,locus_class="cis")
 print(as.data.frame(z$summary)[,c("feature","status","n_snps","PP.H4","message")])
 stopifnot(z$summary$status=="ok",nrow(z$variants)>0,is.finite(z$summary$PP.H4))
 results[[Y]]<-mutate(z$summary,outcome=Y)
 cat("PASS real NTPROBNP/",Y," colocalization\n",sep="");flush.console()
}
write.csv(bind_rows(results),file.path(tempdir(),"c3-real-validation.csv"),row.names=FALSE)
cat("PASS all five outcome GWAS: real aligned variants and finite colocalization posterior\n")

print(warnings())
