# Run once per job. Export only baseline fields and requested outcome, in private scratch.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 6:7)
indir <- if (basename(dirname(args[1]))=="Rdata") dirname(dirname(args[1])) else dirname(args[1])
trait <- args[2]
source(file.path(args[4],"pheno.R"),local=TRUE)
source(file.path(args[4],"ygb_medication.R"),local=TRUE)
source(file.path(args[5],"health.R"),local=TRUE)
LE8_BASELINE_VERSION <- "i0-meds-dated-diabetes-v2"
d <- as.data.frame(readRDS(args[1]))
stopifnot("eid" %in% names(d),!anyNA(d$eid),!anyDuplicated(d$eid),!anyDuplicated(names(d)))
d$eid <- as.character(d$eid)
x <- d["eid"]
source_icd <- source_ref <- "not_applicable"
requested <- if(length(args)==7L) strsplit(args[7],",",fixed=TRUE)[[1]] else trait
rules <- NULL
infer <- function(y) {
    pair <- paste0(y,c(".t2e",".Yt2e")) %in% names(d)
    if(any(pair)) {
        if(!all(pair)) stop("Incomplete t2e/Yt2e pair for ",y)
        if(is.null(rules)) rules <<- ygb_read_icd10(file.path(indir,"common/icd10.lst"))
        code <- rules$pattern[rules$name==y]
        if(length(code)!=1L) stop("Missing ICD10 definition for ",y)
        return(code)
    }
    if(!y %in% names(d) || !is.numeric(d[[y]])) stop("No numeric target or disease pair for ",y)
    "-"
}
codes <- vapply(requested,infer,character(1))
write.table(data.frame(trait=requested,icd10=unname(codes)),file.path(args[3],"definitions.tsv"),
            quote=FALSE,sep="\t",row.names=FALSE)
pattern <- unname(codes[[trait]])
if (pattern=="-") {
    if (trait=="edu" && "edu.years" %in% names(d)) stop("Obsolete education coding. Rebuild edu from edu.raw.")
    x[[trait]] <- d[[trait]]
    source_icd <- trait
} else {
    fields <- c("date_attend","birth_date","date_lost","date_death")
    for (key in paste0(trait,c(".t2e",".Yt2e"))) x[[key]] <- d[[key]]
    source_icd <- paste0("all.rds:",trait,".t2e/",trait,".Yt2e")
    pair <- function(src) paste0(c("fod_","cnt_"),src,"_",trait)
    source_ref <- if(all(pair("ref") %in% names(d))) "all.rds" else "unavailable"
    if(!all(fields %in% names(d))) stop("Missing fields ",paste(setdiff(fields,names(d)),collapse=", "))
    optional <- c(pair("ref"),paste0("cnt_undated_",c("icd10","ref"),"_",trait),
                  paste0("fod_",c("icd9","gp","srd"),"_",trait))
    for(nm in c(fields,intersect(optional,names(d)))){
        v <- d[[nm]]
        if (startsWith(nm,"cnt_")) x[[nm]] <- v else {
            x[[nm]] <- .phenotype_date(v,special_to_na=TRUE)
            x[[paste0("invalid_",nm)]] <- !is.na(v)&is.na(x[[nm]])
        }
    }
}
write.csv(data.frame(trait,source_icd,source_ref,pattern),file.path(args[3],"endpoint_source.csv"),row.names=FALSE)
keep <- unique(c(vars.le8,"age","sex","tdi",paste0("PC",1:10),"ethnic.c","center","batch",
   "alcohol.pts","alcohol.c","alcohol_status","alcohol_days","alcohol_units","smoke.c","group","dm.baseline",
   "bmi","bb_LDL","sbp","dbp","hba1c_ngsp","nonhdl","sleep_duration","pa_mins","drug.dm"))
if (file.exists(file.path(args[3], "export_bbc"))) {
    bk <- grep("^(bb_|bc_)", names(d),value=TRUE)
    bk <- bk[vapply(d[bk],function(v) is.numeric(v) && !inherits(v,c("Date","POSIXt")),logical(1))]
    if(length(bk)) data.table::fwrite(d[c("eid",bk)], file.path(args[3],"fallback.tsv"),sep="\t",na="NA")
}
if(args[6]=="rebuild") {
    raw <- grep("^(fod_(srd|ref|icd10|gp|icd9)_(dm|t2dm|cvd_htn)$|drug[.]big3|p?(6153|6177)_i0|[sd]bp_.*_i0)",names(d),value=TRUE)
    selected <- trimws(strsplit(Sys.getenv("LE8_BASELINE_MED_COLUMNS",""),",",fixed=TRUE)[[1]])
    mapfile <- Sys.getenv("LE8_BASELINE_MAP","")
    extra <- if(nzchar(mapfile)) read.csv(mapfile,stringsAsFactors=FALSE)$column else character()
    needed <- unique(c(keep,raw,extra,selected,"eid","date_attend","bb_TC","bb_HDL","bb_HBA1C"))
    d <- le8_rebuild_baseline(d[,intersect(needed,names(d)),drop=FALSE])
    write.csv(attr(d,"baseline_audit"),file.path(args[3],"baseline_audit.csv"),row.names=FALSE)
    if(all(is.na(d$drug.lipid))) stop("No interpretable baseline medication data. Check LE8_BASELINE_MED_FILE.")
}
for(nm in intersect(names(d),keep)) x[[nm]] <- d[[nm]]
data.table::fwrite(x,file.path(args[3],"fields.tsv"),sep="\t",na="NA",dateTimeAs="ISO")
writeLines(as.character(date_follow_end),file.path(args[3],"followup.txt"))
