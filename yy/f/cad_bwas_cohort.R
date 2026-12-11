# Build the three nested risk sets once, before any assay is read.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
a <- commandArgs(TRUE)
root <- file.path(a[1], "Rdata")
private <- a[3]
output <- a[4]
trait <- a[6]
has_srd <- a[7]=="1"
strict <- length(a)>=8L && identical(a[8], "incident")
has_op <- a[5]!="not_applicable"
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
source(file.path(dirname(normalizePath(script)), "../../0f/phenotype_date_utils.R"))
read_gz <- function(path, ...) fread(cmd=paste("gzip -dc --", shQuote(path)), sep="\t",
    colClasses=list(character="eid"), na.strings=c("", "NA"), ...)
check_ids <- function(x) {
    if (!"eid" %in% names(x)) stop("Missing eid")
    x[, eid := as.character(eid)]
    if (anyNA(x$eid) || any(!nzchar(x$eid)) || anyDuplicated(x$eid)) stop("Missing or duplicate participant IDs")
}
fields <- c("icd_state", "icd_days", "any_followup_days", "src_gp_days", "src_raw_gp_days",
            "src_procedure_days", "baseline_lipid_i0", "age", "sex", "center",
            "bmi", "pa.pts", "smoke.pts", "sleep.pts")
d <- read_gz(a[2], select=c("eid", fields))
stopifnot(all(fields %in% names(d)))
check_ids(d)
all <- as.data.table(readRDS(file.path(root, "all.rds")))
check_ids(all)
x <- all[, .(eid, birth_date, date_attend, tdi, PC1, PC2)]
if (strict) {
    source(file.path(dirname(normalizePath(script)), "cad_incident_history.R"), local=TRUE)
    cache_audit <- cached_history(root, all, d$eid, x$date_attend[match(d$eid,x$eid)],
                                  x$birth_date[match(d$eid,x$eid)], trait, output)
}
rm(all); invisible(gc())
idx <- match(d$eid, x$eid)
if (anyNA(idx)) stop("AOD snapshot and all.rds use different participant rosters")
d <- cbind(d, x[idx, !"eid"]); rm(x)
d[, birth_date := as.Date(ygb_date_valid(birth_date))]
d[, date_attend := as.Date(ygb_date_valid(date_attend))]
if (has_srd) {
    s <- read_gz(file.path(private, "srd_LOCAL_ONLY.tsv.gz"))
    check_ids(s)
    d[, srd_row := eid %chin% s$eid]
    d[, c("srd_hit", "srd_code_present") := s[match(d$eid, eid), .(srd_hit, srd_code_present)]]
    if (!any(d$srd_row)) stop("No participant overlap with the baseline self-report extract")
} else {
    d[, `:=`(srd_row=FALSE, srd_hit=0L, srd_code_present=NA_integer_)]
}

# Read all participants in the same matched iN/dN pairs as the YGB icd stage.
summary_hit <- raw_hit <- rep(FALSE,nrow(d))
if (has_op) {
    op <- as.data.table(readRDS(file.path(root, "opcs4.code0.rds")))
    od <- as.data.table(readRDS(file.path(root, "opcs4.date0.rds")))
    check_ids(op); check_ids(od)
    ci <- grep("^i[0-9]+$", names(op), value=TRUE)
    di <- sub("^i", "d", ci)
    stopifnot(length(ci)>0, setequal(di,setdiff(names(od),"eid")), setequal(op$eid,od$eid))
    in_d <- match(op$eid, d$eid)
    in_date <- match(op$eid, od$eid)
    op_hit <- rep(FALSE, nrow(d))
    undated_op <- rep(FALSE,nrow(d))
    record_unknown <- function(rows, days) {
        which_bad <- !is.na(rows) & (is.na(days) | days < d$birth_date[rows])
        rows[which(which_bad)]
    }
    record_prior <- function(rows, dates) {
        valid <- !is.na(rows) & !is.na(dates) & dates >= d$birth_date[rows] & dates <= d$date_attend[rows]
        rows[which(valid)]
    }
    for (j in seq_along(ci)) {
        code <- toupper(gsub(".", "", trimws(as.character(op[[ci[j]]])), fixed=TRUE))
        hit <- which(!is.na(code) & grepl(paste0("^(?:", a[5], ")"), code, perl=TRUE))
        if (length(hit)) {
            prior <- record_prior(in_d[hit], ygb_date_valid(od[[di[j]]][in_date[hit]]))
            op_hit[prior] <- TRUE
            if (strict) undated_op[record_unknown(in_d[hit],ygb_date_valid(od[[di[j]]][in_date[hit]]))] <- TRUE
        }
    }
    summary_hit <- op_hit
    rm(op, od); invisible(gc())
    raw <- read_gz(file.path(private, "operations_LOCAL_ONLY.tsv.gz"))
    if (strict && nrow(raw)) undated_op[record_unknown(match(raw$eid,d$eid),ygb_date_valid(raw$day))] <- TRUE
    if (nrow(raw)) raw_hit[record_prior(match(raw$eid,d$eid), ygb_date_valid(raw$day))] <- TRUE
}
d[, proc := summary_hit | raw_hit]
# The snapshot's procedure field may combine ancillary coronary context with direct codes.
# For CAD this is the intended context. Other outcomes use only the explicit direct matches above.
if (trait=="cvd_cad" && has_op)
    d[, proc := proc | (!is.na(src_procedure_days) & src_procedure_days<=0)]
gp_observed <- any(is.finite(d$src_gp_days)) || any(is.finite(d$src_raw_gp_days))
d[, gp := (!is.na(src_gp_days) & src_gp_days<=0) | (!is.na(src_raw_gp_days) & src_raw_gp_days<=0)]
d[, event := as.integer(icd_state == "incident")]
d[, time := fifelse(event==1L, icd_days, any_followup_days)]
eligible <- d$icd_state %chin% c("incident","control")
if (any(eligible & d$event==1L & (!is.finite(d$time) | d$time<=0 | d$time>d$any_followup_days), na.rm=TRUE))
    stop("An incident hospital event conflicts with the recorded censoring time")
valid_time <- is.finite(d$time) & d$time>0 & is.finite(d$any_followup_days) & d$any_followup_days>0
arm_a <- eligible & valid_time & (!has_srd | d$srd_row)
if (any(arm_a & (is.na(d$date_attend) | is.na(d$birth_date)))) stop("Missing baseline/birth date in eligible risk set")
d[, B := srd_hit==0L]
d[, C := B & !gp & !proc]
summary_row <- function(label, keep) {
    data.table(group=label, N=sum(keep), incident_hospital_events=sum(d$event[keep], na.rm=TRUE))
}
audit <- list(summary_row("Snapshot (all states)", rep(TRUE,nrow(d))),
              summary_row("Hospital-eligible with valid time", eligible & valid_time),
              summary_row("Hospital-eligible missing self-report extract row", eligible & valid_time & has_srd & !d$srd_row),
              summary_row("A hospital only", arm_a),
              summary_row("A no positive numeric self-report code of any kind", arm_a & has_srd & !d$srd_code_present %in% 1L),
              summary_row("A baseline self-reported CAD", arm_a & d$srd_hit %in% 1L),
              summary_row("A dated prior GP CAD", arm_a & d$gp),
              summary_row("A dated prior coronary procedure", arm_a & d$proc),
              summary_row("A prior procedure in YGB OPCS4 slots", arm_a & summary_hit),
              summary_row("A prior procedure in raw HES operations", arm_a & raw_hit),
              summary_row("B hospital + i0 self-report", arm_a & d$B %in% TRUE),
              summary_row("B GP only exclusion", arm_a & d$B %in% TRUE & d$gp & !d$proc),
              summary_row("B procedure only exclusion", arm_a & d$B %in% TRUE & !d$gp & d$proc),
              summary_row("B both GP and procedure exclusion", arm_a & d$B %in% TRUE & d$gp & d$proc),
              summary_row("C hospital + i0 self-report + GP/procedure", arm_a & d$C %in% TRUE))
counts <- rbindlist(audit)
counts[, group := gsub("coronary procedure", "mapped procedure", gsub("CAD", trait, group, fixed=TRUE), fixed=TRUE)]
counts[, `:=`(trait=trait, mapped_srd=has_srd, mapped_procedure=has_op, any_dated_gp=gp_observed)]
fwrite(counts,file.path(output,"source_counts.tsv"),sep="\t")
covs <- c("age","sex","center","tdi","PC1","PC2","baseline_lipid_i0","bmi","pa.pts","smoke.pts","sleep.pts")
fwrite(d[arm_a, c("eid","time","event","B","C",covs), with=FALSE],
       file.path(private,"cohort_LOCAL_ONLY.tsv.gz"), sep="\t", na="NA", compress="gzip")

if (strict) {
    extra <- cbind(d[arm_a, .(eid)], cache_audit[arm_a])
    extra[, undated_procedure := undated_op[arm_a]]
    fwrite(extra, file.path(private,"strict_history_LOCAL_ONLY.tsv.gz"),sep="\t",compress="gzip")
}
