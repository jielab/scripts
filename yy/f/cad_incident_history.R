# Additional local CAD definitions outside the official first-occurrence union.
cached_history <- function(root, merged, ids, baseline, birth, trait, output) {
    baseline <- ygb_date_valid(baseline)
    birth <- ygb_date_valid(birth)
    flags <- data.table(row=seq_along(ids))
    audit <- list()
    for (src in c("ref","icd10","icd9","srd","gp","gp2","gp3","opcs4")) {
        nm <- paste0(c("fod_","cnt_","cnt_undated_"),src,"_",trait)
        prior <- unknown <- logical(length(ids))
        read_fields <- function(tab, origin) {
            present <- nm %in% names(tab)
            if (!any(present)) return(NULL)
            check_ids(tab)
            ix <- match(ids,tab$eid)
            field <- function(k) if (present[k]) tab[[nm[k]]][ix] else rep(NA,length(ix))
            raw <- field(1)
            day <- ygb_date_valid(raw)
            invalid <- is.na(day) | (!is.na(birth) & day < birth)
            count <- suppressWarnings(as.numeric(field(2)))
            undated_count <- suppressWarnings(as.numeric(field(3)))
            pos <- !invalid & !is.na(baseline) & day<=baseline
            bad <- (invalid & ((!is.na(raw) & nzchar(trimws(as.character(raw)))) |
                                 (present[1] & !is.na(count) & count>0))) |
                   (!is.na(undated_count) & undated_count>0)
            if (!present[1] && present[2]) bad <- bad | (!is.na(count) & count>0)
            list(prior=pos,unknown=bad,info=data.table(source=src,input=origin,
                 available_fields=paste(nm[present],collapse=","),prior=sum(pos),unknown=sum(bad)))
        }
        checked <- read_fields(merged,"all.rds")
        if (!is.null(checked)) {
            prior <- checked$prior; unknown <- checked$unknown
            audit[[length(audit)+1L]] <- checked$info
        }
        path <- file.path(root,paste0("fod.",src,".rds"))
        if (!file.exists(path) && src %in% c("gp2","gp3")) path <- file.path(root,"fod.gp.rds")
        if (file.exists(path)) {
            checked <- read_fields(as.data.table(readRDS(path)),basename(path))
            if (!is.null(checked)) {
                prior <- prior | checked$prior; unknown <- unknown | checked$unknown
                audit[[length(audit)+1L]] <- checked$info
            }
        }
        flags[,(paste0("cached_",src,"_prior")):=prior]
        flags[,(paste0("cached_",src,"_undated")):=unknown]
    }
    flags[,row:=NULL]
    if (length(audit)) fwrite(rbindlist(audit),file.path(output,"cached_sources.tsv"),sep="\t")
    flags
}
