suppressPackageStartupMessages({library(dplyr);library(tidyr);library(stringr);library(data.table)})
root <- '/work/sph-huangj/scripts/le8'
for(file in c('0.common.R','c2.cause.R')) for(x in parse(file.path(root,'f',file))) {
 if(is.call(x) && identical(x[[1]],as.name('<-')) && is.call(x[[3]]) && identical(x[[3]][[1]],as.name('function'))) eval(x)
}
N_CORES<-2L;SEED<-2026L
.le8_sumstat_qc<-new.env();.le8_sumstat_qc$rows<-list()
Sys.setenv(LE8_C2_IO_WORKERS='2',LE8_C2_MR_WORKERS='2')
f<-function(id) { .le8_sumstat_qc$rows[[length(.le8_sumstat_qc$rows)+1L]]<-id; list(id=id,value=runif(1)) }
x<-paste0('feature',1:12)
a<-le8_c2_map(x,f,'instruments');stopifnot(length(.le8_sumstat_qc$rows)==12L,identical(unlist(.le8_sumstat_qc$rows),x))
.le8_sumstat_qc$rows<-list();Sys.setenv(LE8_C2_IO_WORKERS='1')
b<-le8_c2_map(x,f,'instruments');stopifnot(identical(a,b),length(.le8_sumstat_qc$rows)==12L)
Sys.setenv(LE8_C2_IO_WORKERS='2');failed<-try(le8_c2_map(x,function(id) {if(id=='feature5') stop('injected failure');id}),silent=TRUE)
stopifnot(inherits(failed,'try-error'))
# A supplied marginal table must avoid another source scan and preserve allele alignment.
.le8_sumstat_qc$rows<-list()
Y<-'cvd_cad'
q<-find_qtl_files('NTproBNP','/work/sph-huangj/data/gwas/prot','protein')
j<-read_sumstat(q$joint,joint=TRUE);full<-read_sumstat_snps(q$full,j$SNP)
a<-read_qtl_alleles(j,q$full)
saved<-read_sumstat_snps;read_sumstat_snps<-function(...) stop('unexpected reread')
b<-read_qtl_alleles(j,q$full,full=full);stopifnot(identical(a,b));read_sumstat_snps<-saved
cat('PASS C2 serial/parallel equality, seeded order, QC retention, worker failure and real QTL reuse\n')
