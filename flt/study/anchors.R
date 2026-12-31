source(file.path(Sys.getenv("FLT_CODE"), "runtime.R"))
library(data.table)
# Positive allele fixed before reading the eight GWAS. Retain raw S-U here.
labels <- c(eduNcog="NonCogEA",eduYcog="CogEA",G741="Unsweetened coffee",G740="Sweetened coffee",
            G858="Unsweetened tea",G857="Sweetened tea",G738="Coffee difference",G855="Tea difference")
ref <- c(rs6452792="G",rs6882046="A")
z <- rbindlist(lapply(names(labels),function(id){
  path <- flt_gwas_file(if(startsWith(id,"G"))"flt" else "brain",id)
  d <- fread(cmd=paste("gzip -dc",shQuote(path)),select=c("SNP","CHR","POS","EA","NEA","BETA","SE","P"))
  d <- d[SNP %chin% names(ref)][order(match(SNP,names(ref)))]
  stopifnot(nrow(d)==2L,!anyDuplicated(d$SNP),all(d$SE>0),all(d$CHR==5))
  a <- unname(ref[d$SNP])
  stopifnot(all(d$EA %chin% c("A","C","G","T")),all(d$NEA %chin% c("A","C","G","T")),
            all(d$EA!=d$NEA),all(is.finite(d$BETA)),all(d$P>=0 & d$P<=1))
  flip <- a!=d$EA & a!=d$NEA
  d[flip, `:=`(EA=chartr("ACGT","TGCA",EA),NEA=chartr("ACGT","TGCA",NEA))]
  stopifnot(all(a==d$EA | a==d$NEA))
  d[,.(SNP, `Effect allele`=a,Trait=unname(labels[id]),Beta=ifelse(a==EA,BETA,-BETA),SE,P,POS,Partner=ifelse(a==EA,NEA,EA))]
}))
stopifnot(all(z[,uniqueN(POS),by=SNP]$V1==1L),all(z[,uniqueN(Partner),by=SNP]$V1==1L))
z[,':='(`Lower 95% CI`=Beta-1.96*SE,`Upper 95% CI`=Beta+1.96*SE,`Holm P`=p.adjust(P,"holm"))]
fwrite(z,commandArgs(TRUE)[1])
