# Export the disease fields from the complete, linked phenotype roster.
args <- commandArgs(TRUE)
stopifnot(length(args) == 7L)
shared <- file.path(args[4],"pheno.R")
source(if (file.exists(shared)) shared else file.path(args[5],"dates.R"), local=TRUE)
d <- as.data.frame(readRDS(args[1]))
trait <- args[2]
# Older all.rds snapshots can predate a trait added to common/fod.lst.
# Rebuild only missing REF pairs from the complete raw reference export.
ref_fields <- paste0(c("fod_ref_", "cnt_ref_"), trait)
if (!all(ref_fields %in% names(d))) {
    root <- if (basename(dirname(args[1]))=="Rdata") dirname(dirname(args[1])) else dirname(args[1])
    mapping <- read.delim(file.path(root, "common/fod.lst"), header = FALSE,
                          colClasses = "character", check.names = FALSE)
    dictionary <- read.delim(file.path(root, "common/fod.each.lst"), header = FALSE,
                             colClasses = "character", check.names = FALSE)
    patterns <- mapping[[1]][mapping[[2]] == trait]
    if (!length(patterns)) stop("No official REF mapping for trait: ", trait)
    pattern <- paste(patterns, collapse = "|")
    expected <- unique(dictionary[[1]][grepl(paste0("^(?:", pattern, ")$"),
                                             dictionary[[1]], perl = TRUE)])
    if (!length(expected)) stop("REF mapping has no dictionary fields for: ", trait)
    raw_ref <- as.data.frame(readRDS(file.path(root, "Rdata/fod.date0.rds")))
    missing_ref <- setdiff(expected, sub("_.*$", "", names(raw_ref)))
    if (length(missing_ref)) stop("Incomplete raw REF export: ", paste(missing_ref, collapse = ", "))
    # get_fod aligns by eid and preserves undated/special-value evidence counts.
    # Remove a partial cached pair so its early return cannot skip reconstruction.
    d[intersect(ref_fields, names(d))] <- NULL
    d <- get_fod(raw_ref, d, pattern, trait)
    message("Rebuilt REF fields for ", trait, " from fod.date0.rds: ",
            paste(expected, collapse = ", "))
}
fields <- c("eid", "date_attend", "birth_date", "date_lost", "date_death",
    paste0(c("fod_icd10_", "cnt_icd10_", "fod_ref_", "cnt_ref_"), trait))
absent <- setdiff(fields, names(d))
if (length(absent)) stop("Missing ICD/REF phenotype fields: ", paste(absent, collapse = ", "))
x <- d[fields]
for (nm in setdiff(fields, c("eid", grep("^cnt_", fields, value=TRUE)))) {
    raw <- x[[nm]]
    x[[nm]] <- .phenotype_date(raw, special_to_na = TRUE)
    x[[paste0("invalid_", nm)]] <- !is.na(raw) & is.na(x[[nm]])
}

indir <- if (basename(dirname(args[1]))=="Rdata") dirname(dirname(args[1])) else dirname(args[1])
source(file.path(args[5],"..","..","0f","ygb_medication.R"))
source(file.path(args[5],"health.R"))
LE8_BASELINE_VERSION <- "i0-meds-and-dated-diabetes"
pgs <- paste0(strsplit(args[6],",",fixed=TRUE)[[1]],".pgs")
keep <- unique(c(vars.le8,pgs,"age","sex","tdi",paste0("PC",1:10),"ethnic.c","center","batch",
   "alcohol.c","alcohol_status","alcohol_days","alcohol_units","smoke.c",
   "bmi","sbp","dbp","hba1c_ngsp","nonhdl","sleep_duration","pa_mins"))
if(args[7]=="rebuild") {
  raw <- grep("^(fod_(srd|ref|icd10)_t2dm$|drug[.]big3|p?(6153|6177)_i0|[sd]bp_.*_i0)",names(d),value=TRUE)
  needed <- unique(c(keep,raw,"eid","date_attend","bb_TC","bb_HDL","bb_HBA1C"))
  if(!all(c("bb_TC","bb_HDL","bb_HBA1C") %in% names(d))) stop("Missing baseline blood measurements. Check the phenotype release or explicitly select validated stored scores.")
  d <- le8_rebuild_baseline(d[,intersect(needed,names(d)),drop=FALSE])
  write.csv(attr(d,"baseline_audit"),file.path(args[3],"baseline_audit.csv"),row.names=FALSE)
  if(all(is.na(d$drug.lipid))) stop("No interpretable baseline medication data. Set LE8_BASELINE_MED_FILE or verify scores before --scores stored.")
}
for(nm in intersect(names(d),keep)) x[[nm]] <- d[[nm]]
if(anyDuplicated(x$eid)) stop("Repeated IDs")
data.table::fwrite(x, file.path(args[3],"fields.tsv"),sep="\t",na="NA",dateTimeAs="ISO")
writeLines(as.character(date_follow_end),file.path(args[3],"followup.txt"))

