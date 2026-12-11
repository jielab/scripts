# End-to-end coloc fixture, including an empty expression-gene set.
suppressPackageStartupMessages(library(data.table))
entry <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE))
base <- dirname(dirname(normalizePath(entry)))
root <- tempfile('coloc-regression-');dir.create(root)
Sys.setenv(FLT_CODE=file.path(base,'f'),FLT_CONFIG=file.path(base,'config'),FLT_OUT=root,
 FLT_NATIVE=file.path(root,'native'),FLT_GWAS=root,FLT_PAIR_FLT='G738',FLT_PAIR_BRAIN='bald0',
 FLT_OUTCOME_TYPE='binary',FLT_SMR_TISSUES='',FLT_BRAINMETA='',FLT_OUTCOMES=file.path(base,'config/panels.tsv'))
dir.create(Sys.getenv('FLT_NATIVE'))
for(pair in list(c('flt','G738'),c('main','bald0'))) {
 d<-file.path(root,pair[1],'common',pair[2],'gwas');dir.create(d,recursive=TRUE)
 z<-data.table(SNP=paste0('rs',1:4),CHR=1L,POS=101:104,EA='A',NEA='C',EAF=.3,N=10000,BETA=c(.1,.2,.3,.1),SE=.03,P=c(1e-4,1e-8,1e-12,1e-4))
 fwrite(z,file.path(d,paste0(pair[2],'.gz')),sep='\t')
}
fwrite(data.table(chr=1L,start=100L,end=110L,anchors='rs3'),file.path(root,'native/coloc-windows.tsv'),sep='\t')
fwrite(data.table(rsID='rs3',GenomicLocus=1L),file.path(root,'native/leadSNPs.txt'),sep='\t')
fwrite(data.table(GenomicLocus=integer(),ensg=character(),symbol=character()),file.path(root,'native/genes.txt'),sep='\t')
Sys.unsetenv(c('FLT_OUTCOME_COMMON','FLT_EXPOSURE_COMMON'))
source(file.path(base,'f/coloc.R'))
z<-fread(file.path(root,'03placo/coloc-results.csv'));stopifnot(nrow(z)==3,all(z$status=='ok'),all(is.finite(z$PP_H4)))
unlink(root,recursive=TRUE);cat('PASS coloc complete and empty expression genes\n')
