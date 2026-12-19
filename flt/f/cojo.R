# Optional GCTA-COJO on a fresh MA file for this run. Match GRCh38 rsID LD panels only.
# With no FLT_GCTA, use the existing marginal GWAS + PLINK path uniformly.
library(data.table)
flt_cojo <- function(gwas_path, audit_path, p_cut=5e-8, clump_kb=10000, clump_r2=.001, min_f=10) {
gcta <- Sys.getenv("FLT_GCTA")
if (!nzchar(gcta)) return(NULL)
ref <- Sys.getenv("FLT_COJO_LD38")
if (!nzchar(ref) || !all(file.exists(paste0(ref,c(".bed",".bim",".fam")))))
    stop("FLT_GCTA requires a GRCh38 rsID PLINK panel in FLT_COJO_LD38")
dir.create(dirname(audit_path),recursive=TRUE,showWarnings=FALSE)
work <- tempfile("gcta-",tmpdir=dirname(audit_path));dir.create(work)
ma <- file.path(work,"input.ma")
on.exit(unlink(ma),add=TRUE)
raw <- fread(gwas_path,select=c("SNP","CHR","POS","EA","NEA","EAF","BETA","SE","P","N"))
raw <- raw[!duplicated(SNP) & !duplicated(SNP,fromLast=TRUE) & grepl("^rs[0-9]+$",SNP)]
raw[,CHR:=suppressWarnings(as.integer(sub("^chr","",CHR,ignore.case=TRUE)))]
raw <- raw[CHR %in% 1:22 & EA %in% c("A","C","G","T") & NEA %in% c("A","C","G","T") & EA!=NEA &
    is.finite(BETA) & is.finite(SE) & SE>0 & EAF>0 & EAF<1 & P>=0 & P<=1 & is.finite(N) & N>2]
if (!nrow(raw)) stop("No complete rows for COJO: ",gwas_path)
if (!any(raw$P<p_cut)) return(NULL)
b <- fread(paste0(ref,".bim"),header=FALSE,select=c(1,2,4,5,6),col.names=c("CHR","SNP","POS","A1","A2"))
b <- b[!duplicated(SNP)&!duplicated(SNP,fromLast=TRUE)]
b[,CHR:=suppressWarnings(as.integer(sub("^chr","",CHR,ignore.case=TRUE)))]
raw <- merge(raw,b,by=c("SNP","CHR","POS"))
raw <- raw[(EA==A1 & NEA==A2)|(EA==A2 & NEA==A1)]
if (!nrow(raw) || !any(raw$P<p_cut)) stop("No usable significant rows in FLT_COJO_LD38 for ",gwas_path)
fwrite(raw[,.(SNP,A1=EA,A2=NEA,freq=EAF,b=BETA,se=SE,p=pmax(P,1e-300),N)],ma,sep="\t")
rm(raw,b);invisible(gc())
prefix <- file.path(work,"selection")
status <- system2(gcta,c("--bfile",shQuote(ref),"--cojo-file",shQuote(ma),"--cojo-slct","--cojo-p",p_cut,
    "--cojo-wind",clump_kb,"--thread-num",1,"--out",shQuote(prefix)),stdout=file.path(work,"stdout"),stderr=file.path(work,"stderr"))
if (status!=0L) stop("GCTA failed. See ",work)
file <- paste0(prefix,".jma.cojo")
if (!file.exists(file)) stop("GCTA produced no joint-selection file. See ",work)
fields <- c(Chr="CHR", SNP="cojo_id", bp="POS", refA="cojo_refA", p="cojo_marginal_p", pJ="cojo_joint_p")
cojo <- fread(file, select=names(fields))
if (!all(names(fields) %in% names(cojo))) stop("Invalid GCTA joint selection header in ",file)
if (!nrow(cojo)) stop("Empty GCTA output in ",work)
setnames(cojo,names(fields),unname(fields))
cojo_chr <- toupper(sub("^chr","",cojo$CHR,ignore.case=TRUE))
cojo_chr[cojo_chr == "X"] <- "23"
cojo_chr[cojo_chr == "Y"] <- "24"
cojo_chr[cojo_chr %in% c("M","MT")] <- "26"
cojo[, CHR := suppressWarnings(as.integer(cojo_chr))]
if (anyNA(cojo$CHR) || anyNA(cojo$cojo_id) || anyDuplicated(cojo$cojo_id))
    stop("Invalid chromosome or duplicate/missing COJO SNP ID in ",file)
cojo[, joint_significant := is.finite(cojo_joint_p) & cojo_joint_p>=0 & cojo_joint_p<p_cut]
cojo[, cojo_refA := toupper(cojo_refA)]
# format.sh generally writes chr:pos:allele:allele IDs from the LD reference.
# Some LD references use rsIDs. Both forms must agree with the same-build location.
parts <- tstrsplit(as.character(cojo$cojo_id),":",fixed=TRUE)
is_rsid <- grepl("^rs[0-9]+$",cojo$cojo_id)
coord <- rep(FALSE,nrow(cojo))
cojo[, coordinate_conflict := FALSE]
if (length(parts)>=4L) {
    coordinate_id <- grepl("^(chr)?[0-9]+:[0-9]+:[ACGT]:[ACGT]$",cojo$cojo_id,ignore.case=TRUE)
    location_agrees <- sub("^chr","",parts[[1]],ignore.case=TRUE)==cojo$CHR & parts[[2]]==cojo$POS
    cojo[, coordinate_conflict := coordinate_id & !location_agrees]
    coord <- coordinate_id & location_agrees
    a <- toupper(parts[[3]]); b <- toupper(parts[[4]])
    coord <- coord & a!=b & (cojo$cojo_refA==a | cojo$cojo_refA==b)
    cojo[, allele_pair := paste0(pmin(a,b),pmax(a,b))]
} else cojo[, allele_pair := NA_character_]
cojo[, valid_id := is_rsid | (coord %in% TRUE)]

cols <- c("SNP","CHR","POS","EA","NEA","BETA","SE","P","EAF","N")
gwas <- fread(gwas_path,select=cols,showProgress=FALSE)
if (!all(cols %in% names(gwas))) stop("Missing GWAS columns: ",paste(setdiff(cols,names(gwas)),collapse=", "))
# rsIDs duplicated anywhere in the full GWAS cannot be used as outcome join keys.
gwas <- gwas[!duplicated(SNP) & !duplicated(SNP,fromLast=TRUE) & POS %in% cojo$POS]
gwas[, CHR := as.integer(sub("^chr","",CHR,ignore.case=TRUE))]
gwas[, `:=`(EA=toupper(EA),NEA=toupper(NEA))]
gwas <- gwas[grepl("^rs[0-9]+$",SNP) & CHR %in% 1:22 &
             EA %chin% c("A","C","G","T") & NEA %chin% c("A","C","G","T") & EA!=NEA]
matches <- merge(cojo[valid_id==TRUE],gwas,by=c("CHR","POS"),allow.cartesian=TRUE)
pair <- function(a,b) paste0(pmin(a,b),pmax(a,b))
strand <- function(x) chartr("ACGT","TGCA",x)
exact_alleles <- matches$allele_pair==pair(matches$EA,matches$NEA)
rev_alleles <- matches$allele_pair==pair(strand(matches$EA),strand(matches$NEA))
rs <- grepl("^rs",matches$cojo_id)
valid_ref <- matches$cojo_refA==matches$EA | matches$cojo_refA==matches$NEA |
             matches$cojo_refA==strand(matches$EA) | matches$cojo_refA==strand(matches$NEA)
matches <- matches[(rs & cojo_id==SNP & valid_ref) | (!rs & (exact_alleles | rev_alleles))]
# Ambiguous multiallelic or many-to-one mappings are excluded, not collapsed.
ambiguous <- unique(matches[duplicated(cojo_id) | duplicated(cojo_id,fromLast=TRUE) |
                            duplicated(SNP) | duplicated(SNP,fromLast=TRUE),cojo_id])
matches <- matches[!cojo_id %chin% ambiguous, c("cojo_id",setdiff(cols,c("CHR","POS"))), with=FALSE]
audit <- merge(cojo,matches,by="cojo_id",all.x=TRUE,sort=FALSE)
audit[, marginal_significant := is.finite(P) & P>=0 & P<p_cut]
audit[, F_stat := fifelse(is.finite(SE) & SE>0,(BETA / SE)^2,NA_real_)]
audit[, status := fcase(!CHR %in% 1:22,"nonautosomal",coordinate_conflict,"cojo_coordinate_disagreement",!valid_id,"unsupported_variant_id",!joint_significant,"joint_p_above_threshold",
                        cojo_id %chin% ambiguous,"ambiguous_match",is.na(SNP),"no_unique_GWAS_match",
                        !marginal_significant,"marginal_p_above_threshold",!is.finite(F_stat),"invalid_effect_or_SE",
                        default="eligible")]
audit[!is.finite(EAF) | EAF<=0 | EAF>=1,EAF:=NA_real_]
audit[!is.finite(N) | N<=2,N:=NA_real_]
panel <- Sys.getenv("FLT_MR_LD_PREFIX")
bim <- fread(paste0(panel,".bim"), header=FALSE, select=c(1L,2L,5L,6L),
             col.names=c("LD_CHR","SNP","LD_A1","LD_A2"))
bim <- bim[!duplicated(SNP) & !duplicated(SNP,fromLast=TRUE) & SNP %chin% na.omit(audit$SNP)]
bim[, `:=`(LD_CHR=as.integer(sub("^chr","",LD_CHR,ignore.case=TRUE)),LD_A1=toupper(LD_A1),LD_A2=toupper(LD_A2))]
audit <- merge(audit,bim,by="SNP",all.x=TRUE,sort=FALSE)
audit[status=="eligible" & is.na(LD_CHR),status:="absent_or_duplicated_in_LD_reference"]
compatible <- with(audit, pair(EA,NEA) == pair(LD_A1,LD_A2) |
                          pair(strand(EA),strand(NEA)) == pair(LD_A1,LD_A2))
audit[status=="eligible" & (LD_CHR != CHR | !compatible %in% TRUE),status:="LD_chromosome_or_allele_mismatch"]
keep <- flt_clump(audit[status=="eligible",.(SNP,P=pmax(P,1e-300))],Sys.getenv("FLT_PLINK"),panel,
                  p_cut=p_cut,clump_kb=clump_kb,clump_r2=clump_r2)
audit[, ld_retained := status=="eligible" & SNP %chin% keep]
audit[status=="eligible",status:=fcase(!ld_retained,"removed_by_LD_clumping",F_stat<min_f,"weak_instrument",default="selected")]
audit[, cojo_source := file]
audit[, c("allele_pair","valid_id","coordinate_conflict") := NULL]
setorder(audit,CHR,POS,cojo_id)
dir.create(dirname(audit_path),recursive=TRUE,showWarnings=FALSE)
tmp <- tempfile(tmpdir=dirname(audit_path))
fwrite(audit,tmp,sep="\t",na="NA")
if (!file.rename(tmp,audit_path)) stop("Cannot publish ",audit_path)
print(audit[, .N,by=status])
fields <- c("SNP","CHR","EA","NEA","BETA","SE","P","EAF","N")
rows <- audit[status=="selected", ..fields]
rows[, P:=pmax(P,1e-300)]
list(n_significant=sum(audit$marginal_significant %in% TRUE & audit$joint_significant %in% TRUE),
     n_clumped=sum(audit$ld_retained), n_fpass=nrow(rows),snps=rows$SNP,data=rows)
}
