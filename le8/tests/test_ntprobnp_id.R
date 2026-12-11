suppressPackageStartupMessages({library(dplyr);library(stringr)})
options(warn=2)
args<-commandArgs(TRUE);root<-if(length(args)) args[1] else "/work/sph-huangj/scripts/le8"
for(x in parse(file.path(root,"f/0.common.R"))) if(is.call(x)&&identical(x[[1]],as.name("<-"))&&is.call(x[[3]])&&identical(x[[3]][[1]],as.name("function"))) eval(x)
stopifnot(identical(le8_protein_id(c("NTproBNP","ntprobnp","NT-proBNP","NTPROBNP",NA,"NPPB","PCSK9")),c(rep("NTPROBNP",4),NA,"NPPB","PCSK9")))
local({
 tmp<-tempfile();dir.create(tmp);on.exit(unlink(tmp,recursive=TRUE))
 dir.create(file.path(tmp,"common/NTPROBNP/gwas"),recursive=TRUE)
 f<-file.path(tmp,"common/NTPROBNP/gwas/NTPROBNP.gz");writeLines("fixture",f)
 for(n in c("NTproBNP","ntprobnp","NTPROBNP")) {
  z<-find_qtl_files(n,tmp,"protein");stopifnot(z$feature=="NTPROBNP",z$qtl_name=="NTPROBNP",file.exists(z$full))
 }
 stopifnot(is.na(find_qtl_files("NPPB",tmp,"protein")$full))
 prot_bed_file<<-file.path(tmp,"pheno.bed");writeLines("1\t11857464\t11858945\tNTproBNP\tCardiometabolic",prot_bed_file)
 a<-read_prot_bed("NTPROBNP");stopifnot(a$protein=="NTPROBNP",a$start==11857464,is.finite(a$pos))
 stopifnot(unname(le8_assay_genes("NTPROBNP"))=="NPPB")
})
cat("PASS canonical assay ID, QTL filenames, annotation coordinates and distinct NPPB assay\n")
