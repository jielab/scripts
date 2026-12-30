# Use merged GRCh38 windows from locally determined leads plus the focal expression locus.
# Positions for all expression comparisons are obtained from matched GWAS rsIDs.
source(file.path(Sys.getenv("FLT_CODE"),"runtime.R"))
library(data.table)
plan <- fread(file.path(Sys.getenv("FLT_NATIVE"),"coloc-windows.tsv"))
out <- file.path(flt_root,"03placo")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
read_regions <- function(file, columns) {
  tabix <- Sys.which("tabix")
  index <- c(paste0(file,".tbi"), paste0(file,".csi"))
  if (!nzchar(tabix) || !any(file.exists(index))) return(fread(file,select=columns))
  contigs <- system2(tabix, c("-l",shQuote(file)), stdout=TRUE, stderr=TRUE)
  if (!is.null(attr(contigs,"status"))) stop("Cannot list indexed chromosomes: ", file)
  canonical <- sub("^chr","",contigs,ignore.case=TRUE)
  if (anyDuplicated(canonical)) stop("Ambiguous chromosomes in tabix index: ", file)
  reference <- contigs[match(plan$chr,canonical)]
  ranges <- sprintf("%s:%d-%d",reference,plan$start,plan$end)[!is.na(reference)]
  connection <- gzfile(file, "rt")
  header <- tryCatch(readLines(connection, n=1L, warn=FALSE), finally=close(connection))
  if (length(header) != 1L) stop("Missing header: ", file)
  labels <- strsplit(header,"[[:space:]]+")[[1L]]
  if (!all(columns %in% labels)) stop("Missing coloc columns: ", file)
  if (!length(ranges)) return(fread(text=paste0(header,"\n"),select=columns))
  path <- tempfile("coloc-indexed-")
  on.exit(unlink(path),add=TRUE)
  status <- system2(tabix, shQuote(c(file,ranges)), stdout=path)
  if (status != 0L) stop("Tabix extraction failed: ",file)
  if (!file.info(path)$size) return(fread(text=paste0(header,"\n"),select=columns))
  message("Regional indexed GWAS extraction: ", file)
  z <- fread(path, header=FALSE, select=match(columns,labels))
  setnames(z,columns)
  z
}

read_trait <- function(group,id) {
  file <- flt_gwas_file(group,id)
  z <- read_regions(file, c("SNP","CHR","POS","EA","NEA","EAF","N","BETA","SE","P"))
  z[, CHR:=suppressWarnings(as.integer(sub("^chr","",CHR,ignore.case=TRUE)))]
  z <- z[CHR %in% plan$chr & nzchar(SNP) & !is.na(SNP) & is.finite(SE) & SE>0 & is.finite(BETA) & is.finite(P) & P>=0 & P<=1]
  z <- z[!duplicated(SNP) & !duplicated(SNP,fromLast=TRUE)]
  z[, locus:=NA_integer_]
  for (i in seq_len(nrow(plan))) z[CHR==plan$chr[i] & between(POS,plan$start[i],plan$end[i]),locus:=i]
  z[!is.na(locus)]
}
ids <- c(Sys.getenv("FLT_PAIR_FLT"),Sys.getenv("FLT_PAIR_BRAIN"))
g <- setNames(list(read_trait("flt",ids[1]),read_trait("brain",ids[2])),ids)
comparison_label <- paste(ids,collapse=" / ")
# Complementary strands and swapped alleles have identical two-sided ABFs.
allele_key <- function(a,b) {
  # ifelse(logical(0), ...) otherwise creates a logical join column.
  if (!length(a)) return(character())
  a <- toupper(a); b <- toupper(b)
  ac <- chartr("ACGT","TGCA",a); bc <- chartr("ACGT","TGCA",b)
  ifelse(a %chin% c("A","C","G","T") & b %chin% c("A","C","G","T") & a!=b,
         pmin(paste0(pmin(a,b),pmax(a,b)),paste0(pmin(ac,bc),pmax(ac,bc))),NA_character_)
}
for (z in g) z[, alleles:=allele_key(EA,NEA)]
logsum <- function(x) {m<-max(x); if (!is.finite(m)) return(m); m+log(sum(exp(x-m)))}
abf <- function(b,se,w) {r<-w^2/(w^2+se^2); .5*(log(se^2/(w^2+se^2))+r*(b/se)^2)}
# coloc::sdY.est regression, with intercept fixed at zero.
quant_sd <- function(se,af,n) {
  ok<-is.finite(se)&se>0 & is.finite(af)&af>0&af<1 & is.finite(n)&n>0
  if (sum(ok)<2) stop("Quantitative trait SD requires AF, N and SE or an explicit FLT_COLOC_FOOD_SD")
  x<-1/se[ok]^2; sqrt(sum(x*2*n[ok]*af[ok]*(1-af[ok]))/sum(x^2))
}
summaries <- list(); credible <- list(); tracks <- list()
priors <- c(1e-6,5e-6,1e-5)
pair <- function(a,b,i,name,tissue="",gene="",expression_sd=NA_real_) {
  if (!nrow(a) || !nrow(b)) {
    z <- data.table()
  } else {
    z <- merge(a[!is.na(alleles)],b[!is.na(alleles)],by=c("SNP","alleles"),suffixes=c(".a",".b"))
    if (!nzchar(tissue)) z <- z[POS.a==POS.b & CHR.a==CHR.b]
  }
  record <- data.table(lead=paste0("chr",plan$chr[i],":",plan$start[i],"-",plan$end[i]),
       chr=plan$chr[i],start=plan$start[i],end=plan$end[i],comparison=name,tissue,gene,
       expression_sd,n_shared=nrow(z))
  if (nrow(z)<2) return(cbind(record,data.table(status="insufficient_coverage",p12=priors)))
  food_sd <- as.numeric(Sys.getenv("FLT_COLOC_FOOD_SD",NA_character_))
  a_sd <- if (startsWith(name,paste0(ids[1]," /")) || Sys.getenv("FLT_OUTCOME_TYPE")=="continuous") {
    if (is.finite(food_sd) && food_sd>0) food_sd else quant_sd(z$SE.a,z$EAF.a,z$N.a)
  } else NA_real_
  x <- abf(z$BETA.a,z$SE.a,if(is.na(a_sd)) .20 else .15*a_sd)
  y <- abf(z$BETA.b,z$SE.b,if(is.finite(expression_sd)) .15*expression_sd else if(Sys.getenv("FLT_OUTCOME_TYPE")=="continuous") .15*quant_sd(z$SE.b,z$EAF.b,z$N.b) else .20)
  xy <- x+y; norm <- logsum(xy); top <- which.max(xy)
  # Sum over distinct causal variants without catastrophic cancellation.
  iy<-which.max(y); ly<-logsum(y); others<-ly+log1p(-exp(pmin(0,y-ly))); others[iy]<-logsum(y[-iy])
  h <- c(0,log(1e-4)+logsum(x),log(1e-4)+ly,log(1e-8)+logsum(x+others))
  prob <- exp(xy-norm); ord<-order(prob,decreasing=TRUE)
  cs <- ord[seq_len(which(cumsum(prob[ord])>=.95)[1L])]
  credible[[length(credible)+1L]] <<- cbind(record,data.table(SNP=z$SNP[cs],posterior_H4=prob[cs],rank=seq_along(cs)))
  rbindlist(lapply(priors,function(p) {
    lp<-c(h,log(p)+norm); pp<-as.list(exp(lp-logsum(lp))); names(pp)<-paste0("PP_H",0:4)
    pp_h4_given_h3_h4 <- exp(lp[5L] - logsum(lp[4:5]))
    cbind(record,data.table(p12=p,status="ok",food_sd=a_sd,shared_lead=z$SNP[top],
          PP_H4_given_H3_H4=pp_h4_given_h3_h4, PP_SNP_given_H4=prob[top],
          credible_set_size=length(cs)),as.data.table(pp))
  }))
}
for (i in seq_len(nrow(plan))) summaries[[i]] <- pair(g[[1]][locus==i],g[[2]][locus==i],i,comparison_label)
regional <- rbindlist(summaries,fill=TRUE)
fwrite(regional,file.path(out,"coloc-results.csv"))
# Choose the best-supported tested region at the primary prior; ties resolve by coordinates.
if (!any(regional$status=="ok")) quit(status=0)
top <- regional[status=="ok" & p12==1e-5][order(-PP_H4,chr,start)][1]
focal <- which(plan$chr==top$chr & plan$start==top$start)
stopifnot(length(focal)==1)
region_map <- function(index) {
  map <- unique(rbindlist(lapply(g,function(z) z[locus==index,.(SNP,alleles,POS,CHR)])))
  map[!duplicated(SNP) & !duplicated(SNP,fromLast=TRUE)]
}
snpmap <- region_map(focal)
for (nm in names(g)) tracks[[nm]] <- g[[nm]][locus==focal,.(track=nm,SNP,POS,P)]
expression <- list()
native <- Sys.getenv("FLT_NATIVE")
leads <- fread(file.path(native,"leadSNPs.txt"))
regions <- leads[rsID %in% unlist(strsplit(plan$anchors[focal],",",fixed=TRUE)),GenomicLocus]
mapped <- fread(file.path(native,"genes.txt"))
mapped <- mapped[vapply(strsplit(as.character(GenomicLocus),"[,;:]"),function(v) any(v %in% as.character(regions)),logical(1))]
genes <- setNames(mapped$ensg,make.unique(as.character(mapped$symbol)))
query <- function(prefix,symbol,gene_id) {
  if (!all(file.exists(paste0(prefix,c(".esi",".epi",".besd"))))) return(NULL)
  epi<-fread(paste0(prefix,".epi"),header=FALSE)
  probes<-unique(epi$V2[sub("[.].*$","",epi$V2)==sub("[.].*$","",gene_id)])
  if (!length(probes) && "V5" %in% names(epi)) probes<-unique(epi$V2[epi$V5==symbol])
  if (length(probes)!=1L) return(NULL)
  pref<-tempfile("probe-")
  log<-system2(Sys.getenv("FLT_SMR"),shQuote(c("--beqtl-summary",prefix,"--query","1","--probe",probes,"--out",pref)),stdout=TRUE,stderr=TRUE)
  if (!is.null(attr(log,"status")) || !file.exists(paste0(pref,".txt"))) stop(paste(tail(log,12),collapse="\n"))
  fread(paste0(pref,".txt"))
}

panel_env <- c(eQTLGen="FLT_EQTLGEN",Whole_Blood="FLT_GTEX")
if(nzchar(Sys.getenv("FLT_BRAINMETA"))) panel_env["BrainMeta_Cortex"] <- "FLT_BRAINMETA"
configured_tissues <- names(panel_env)
available_tissues <- strsplit(Sys.getenv("FLT_SMR_TISSUES"), " ", fixed=TRUE)[[1L]]
brain_directory <- Sys.getenv("FLT_BRAINMETA_CHR_DIR")
test_expression <- function(tissue,symbol,gene_id,index,map) {
  prefix <- Sys.getenv(unname(panel_env[tissue]))
  if (tissue == "BrainMeta_Cortex" && nzchar(brain_directory))
    prefix <- file.path(brain_directory, paste0("BrainMeta_cis_eQTL_chr", plan$chr[index]))
  eq <- if (tissue %in% available_tissues && nzchar(Sys.which(Sys.getenv("FLT_SMR")))) query(prefix,symbol,gene_id) else NULL
  record <- function(status) data.table(tissue,gene=symbol,chr=plan$chr[index],start=plan$start[index],end=plan$end[index],status)
  if (is.null(eq)) {
    expression[[length(expression)+1L]] <<- record("source_or_unique_probe_unavailable")
    return()
  }
  stopifnot(all(c("SNP","A1","A2","b","SE","p") %in% names(eq)) || all(c("SNP","A1","A2","b","se","p") %in% names(eq)))
  if ("se" %in% names(eq)) setnames(eq,"se","SE")
  eq<-eq[is.finite(b)&is.finite(SE)&SE>0 & is.finite(p)&p>=0&p<=1,.(SNP,alleles=allele_key(A1,A2),BETA=b,SE,P=p)]
  eq<-eq[!duplicated(SNP) & !duplicated(SNP,fromLast=TRUE)]
  eq<-merge(eq,map,by=c("SNP","alleles"))
  if (!nrow(eq)) {expression[[length(expression)+1L]] <<- record("no_shared_variants"); return()}
  eq[, ':='(EAF=NA_real_,N=NA_real_)]
  if (index == focal) tracks[[paste(tissue,symbol)]] <<- eq[,.(track=paste(tissue,symbol),SNP,POS,P)]
  for (nm in names(g)) for (s in c(.5,1,2))
    expression[[length(expression)+1L]] <<- pair(g[[nm]][locus==index],eq,index,paste(nm,"/ expression"),tissue,symbol,s)
}
for (tissue in configured_tissues) for (symbol in names(genes))
  test_expression(tissue,symbol,genes[[symbol]],focal,snpmap)

windows <- which(plan$chr==1L & plan$start<=72263459L & plan$end>=72263459L)
if (length(windows)>1L) stop("Overlapping focal windows for rs1620977")
if ("BrainMeta_Cortex" %in% configured_tissues && ids[1] %in% c("G738","G855") && ids[2]=="edu") {
  if (!length(windows)) {
    expression[[length(expression)+1L]] <- data.table(tissue="BrainMeta_Cortex",gene="NEGR1",status="focal_window_unavailable")
  } else if (windows != focal || !("NEGR1" %in% names(genes))) {
    test_expression("BrainMeta_Cortex","NEGR1","ENSG00000172260",windows,region_map(windows))
  }
}
# Focal hypothesis defined by the behavioural lead. SingleBrain uses GRCh38 positions.
cell_inputs <- c(SingleBrain_OPC=Sys.getenv("FLT_SINGLEBRAIN_OPC"),
                 SingleBrain_Astrocytes=Sys.getenv("FLT_SINGLEBRAIN_AST"))
cell_inputs <- cell_inputs[nzchar(cell_inputs)]
if (length(cell_inputs) && ids[1] %in% c("G738","G855") && ids[2]=="edu") {
  for (tissue in names(cell_inputs)) {
    if (!length(windows)) {
      expression[[length(expression)+1L]] <- data.table(tissue,gene="NEGR1",status="focal_window_unavailable")
      next
    }
    j <- windows[1]
    eq <- fread(cell_inputs[[tissue]])
    stopifnot(all(c("CHR","POS","EA","NEA","BETA","SE","P") %in% names(eq)))
    eq <- eq[CHR==1L & between(POS,plan$start[j],plan$end[j]) & is.finite(BETA) & SE>0]
    eq[, alleles:=allele_key(EA,NEA)]
    eq <- eq[!duplicated(eq,by=c("CHR","POS","alleles")) & !duplicated(eq,by=c("CHR","POS","alleles"),fromLast=TRUE)]
    for (nm in ids) {
      a <- g[[nm]][locus==j]
      mapped <- merge(eq, a[,.(CHR,POS,alleles,SNP)], by=c("CHR","POS","alleles"))
      mapped[, ':='(EAF=NA_real_,N=NA_real_)]
      for (s in c(.5,1,2)) {
        expression[[length(expression)+1L]] <- pair(a,mapped,j,paste(nm,"/ expression"),tissue,"NEGR1",s)
      }
    }
  }
}
expr_result <- rbindlist(expression,fill=TRUE)
if (!ncol(expr_result)) expr_result <- data.table(tissue=character(),gene=character(),status=character())
fwrite(expr_result,file.path(out,"expression-coloc.csv"))
members <- rbindlist(credible,fill=TRUE)
if (!nrow(members)) members <- data.table(chr=integer(),tissue=character(),gene=character(),comparison=character(),expression_sd=numeric(),SNP=character(),rank=integer(),posterior_H4=numeric())
fwrite(members,file.path(out,"credible-sets.csv"))
reference <- members[chr==plan$chr[focal] & start==plan$start[focal] & comparison==comparison_label][order(rank),SNP]
overlap <- rbindlist(lapply(configured_tissues,function(t) {
  rbindlist(lapply(names(genes),function(symbol) {
    primary <- members[chr==plan$chr[focal] & start==plan$start[focal] & end==plan$end[focal] & tissue==t & gene==symbol & expression_sd==1][order(rank)]
    a <- primary[comparison==paste(ids[1],"/ expression"), SNP]
    b <- primary[comparison==paste(ids[2],"/ expression"), SNP]
    complete <- min(length(a),length(b),length(reference))>0L
    joint <- Reduce(intersect,list(reference,a,b))
    data.table(tissue=t,gene=symbol,expression_sd=1,status=if(complete) "ok" else "insufficient_coverage",
      n_gwas=length(reference),n_food_expression=length(a),n_outcome_expression=length(b),
      shared_in_all_three=if(complete) length(joint) else NA_integer_,
      overlapping_rsids=if(complete) paste(joint,collapse=";") else NA_character_,
      top_gwas=reference[1],top_food_expression=a[1],top_outcome_expression=b[1],
      same_top_variant=if(complete) reference[1]==a[1] && a[1]==b[1] else NA)
  }))
}))
if (!ncol(overlap)) overlap <- data.table(tissue=character(),gene=character(),status=character())
fwrite(overlap,file.path(out,"credible-overlap.csv"))
fwrite(rbindlist(tracks),file.path(out,"regional-tracks.csv"))
