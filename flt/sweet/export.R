# Read the participant-level inputs in R and transfer observed numeric columns in
# feature order. Binary files are local to one run and contain restricted data.
if (dir.exists(Sys.getenv("FLT_R_LIBRARY"))) .libPaths(c(Sys.getenv("FLT_R_LIBRARY"),.libPaths()))
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 4:5)
dpath <- args[1]; ygb <- args[2]; out <- args[3]; dict <- args[4]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
read_unique <- function(path) {
  if (!file.exists(path)) stop("Missing input: ",path)
  d <- as.data.frame(readRDS(path))
  if (!"eid" %in% names(d) || anyDuplicated(names(d))) stop("Invalid schema: ",path)
  d$eid <- as.character(d$eid)
  if(anyNA(d$eid)||any(d$eid=="")||anyDuplicated(d$eid)) stop("Invalid eid: ",path)
  d
}
tsv <- function(d,file) write.table(d,file,sep="\t",quote=TRUE,row.names=FALSE,na="")
here <- dirname(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]))
source(file.path(here,"assays.R"))
cohort <- read_unique(dpath)
fields <- c("eid","edu","age","sex","center","inc","tdi","p20643","p20644","p20734","p20735")
stopifnot(all(fields %in% names(cohort)))
if (length(args)==5L) {
  registry <- read.delim(args[5],colClasses="character",na.strings=NULL,check.names=FALSE)
  source(file.path(here,"participants.R"))
  obs <- profile_outcomes(cohort,registry,ygb)
  tsv(obs$scores,file.path(out,"outcomes.tsv"))
  tsv(obs$manifest,file.path(out,"manifest.tsv"))
}
cohort <- cohort[fields]
if (!all(na.omit(as.character(cohort$edu)) %in% c("low","middle","high"))) stop("Expected FLT education coding")
rawdir <- file.path(ygb,"Rdata")
panel <- read.csv(dict,stringsAsFactors=FALSE)
img_path <- file.path(rawdir,"img.raw.rds")
vis_path <- file.path(rawdir,"img.visits.rds")
raw_img <- if (!all(file.exists(c(img_path,vis_path)))) read_image_fields(ygb,panel,cohort$eid) else NULL
vis <- if (file.exists(vis_path)) read_unique(vis_path) else raw_img$visits
stopifnot("p54_i2" %in% names(vis))
cohort$scan_site <- vis$p54_i2[match(cohort$eid,vis$eid)]
tsv(cohort,file.path(out,"cohort.tsv"))
stopifnot(all(c("field_id","family","label") %in% names(panel)), !anyDuplicated(panel$field_id), nrow(panel)==260)
tab <- table(panel$family)
counts <- c(FA27=27,MD27=27,ThicknessDK=66,Volume139=139,WMH=1)
stopifnot(identical(as.integer(tab[names(counts)]),as.integer(counts)))
for(layer in c("img","prot","met")) {
  message("Exporting measured ",layer," values")
  src <- file.path(rawdir,paste0(layer,".raw.rds"))
  m <- if (file.exists(src)) read_unique(src) else if(layer=="img") raw_img$img else read_observed_lab(ygb,layer,cohort$eid)
  message("Observed ",layer," source: ",if(file.exists(src)) src else "raw RAP export")
  m <- m[m$eid %in% cohort$eid,,drop=FALSE]
  if(!nrow(m))stop("No FLT participants in ",src)
  if(layer=="img") {
    ic <- "img_p26521";stopifnot(ic %in% names(m))
    tsv(data.frame(eid=m$eid,icv=m[[ic]]),file.path(out,"icv.tsv"))
    meta <- data.frame(field=paste0("img_p",panel$field_id),label=panel$label,family=panel$family)
  } else {
    f <- setdiff(names(m),"eid")
    meta <- data.frame(field=f,label=f,family=layer)
  }
  meta$available <- meta$field %in% names(m)
  tsv(meta,file.path(out,paste0(layer,".fields.tsv")))
  tsv(m["eid"],file.path(out,paste0(layer,".ids.tsv")))
  con <- file(file.path(out,paste0(layer,".bin")),"wb")
  tryCatch(for(j in seq_len(nrow(meta))) {
    v <- if(meta$available[j]) m[[meta$field[j]]] else rep(NA_real_,nrow(m))
    if(!is.numeric(v)) stop("Non-numeric assay: ",meta$field[j])
    v <- as.double(v); v[!is.finite(v)] <- NA_real_
    if(layer!="prot") v[v<0] <- NA_real_
    if(meta$family[j]=="ThicknessDK") v[v==0] <- NA_real_
    if(meta$family[j]=="FA27") v[v>1] <- NA_real_
    writeBin(v,con,size=8,endian="little")
  },finally=close(con))
  rm(m);gc()
}
# Read per-visit fields by stable UKB ID. Missing quantities are never zeros.
raw <- file.path(ygb,"rap","diet.tab.gz")
hdr <- read_rap_header(raw)
visits <- 0:4
getcols <- function(id) paste0("p",id,"_i",visits)
present <- intersect(unlist(lapply(c(26127,26002,100370,100490),getcols)),hdr)
if(!any(getcols(26127) %in% present))stop("Missing WebQ field 26127 in ",raw)
w <- as.data.frame(data.table::fread(raw,select=c("eid",present)))
w$eid <- as.character(w$eid)
stopifnot(!anyNA(w$eid),!anyDuplicated(w$eid))
w<-w[w$eid %in% cohort$eid,,drop=FALSE]
mat<-function(id) sapply(getcols(id),function(k) if(k %in% names(w)) as.numeric(w[[k]]) else rep(NA_real_,nrow(w)))
g<-mat(26127);energy<-mat(26002)
g[!is.finite(g)|g<0|!is.finite(energy)|energy<=0]<-NA_real_
wd<-data.frame(eid=w$eid,w.p26127=rowMeans(g,na.rm=TRUE),enroll=rowSums(is.finite(g)))
if(!any(wd$enroll>0))stop("No valid WebQ 26127 and energy measurements")
for(id in c(100370,100490)){
  a<-mat(id);b<-matrix(NA_real_,nrow(a),ncol(a))
  b[a %in% c(555,1)]<-0;b[a %in% c(2,300)]<-1
  wd[[if(id==100370)"coffee_dose" else "tea_dose"]]<-rowMeans(b,na.rm=TRUE)
}
tsv(wd,file.path(out,"webq.tsv"))
writeLines(capture.output(sessionInfo()), file.path(out,"R_session.txt"))
