# Cross-project contract. Match prefixes only after case and dot normalization.
ygb_panel_ids <- strsplit(paste(
    "t2dm dm dementia acd ad scz bipolar mdd anxiety epilepsy stroke_tia stroke0 eat",
    "sleep migraine cvd_htn primary_ahtn cvd_cad mi cvd_pe cvd_aosten cvd_cmyo carrest",
    "cvd_afib cvd_hfail stroke stroke_sh stroke_ih stroke_i stroke_o cvd_thaneu cvd_abaneu",
    "cvd_pad cvd_dvt copd asthma masld ra sle sle2 ckdmh ckdex ckd amr"), " ", fixed=TRUE)[[1L]]
ygb_check_names <- function(x, origin) {
    bad <- grep("(_clinical|stroke_i_raw|(^|_)depress)([.]|$)|❌", x, value=TRUE)
    if (length(bad)) stop(origin, " contains retired phenotypes. Replace the common tables and rebuild YGB. First example: ",bad[1L],call.=FALSE)
    invisible(TRUE)
}
ygb_panel <- function(root) {
    path <- file.path(root,"common","icd10.lst")
    d <- read.delim(path, header=FALSE, sep="\t", quote="", fill=TRUE, colClasses="character",
                    comment.char="", check.names=FALSE, stringsAsFactors=FALSE)
    if (ncol(d)<2L || nrow(d)!=length(ygb_panel_ids) || anyDuplicated(d[[2L]]) ||
        !setequal(d[[2L]],ygb_panel_ids) || anyNA(d[[1L]]) || any(!nzchar(d[[1L]])))
        stop("Expected 44 distinct current ICD-10 traits in ",path,call.=FALSE)
    label <- if (ncol(d)>=3L) d[[3L]] else d[[2L]]
    empty <- is.na(label) | !nzchar(label)
    label[empty] <- d[[2L]][empty]
    for (pat in d[[1L]]) {
        if (grepl(paste0("^(?:",pat,")"),"",perl=TRUE)) stop("Empty ICD-10 match: ",pat)
    }
    data.frame(pattern=d[[1L]],name=d[[2L]],label=label,stringsAsFactors=FALSE)
}
ygb_map_id <- function(root, keys) {
    p <- file.path(root,"common",paste0(keys,".lst"))
    if (any(!file.exists(p))) stop("Missing mapping: ",paste(p[!file.exists(p)],collapse=", "))
    setNames(unname(tools::md5sum(p)),keys)
}
ygb_maps <- c("vip","icd10","icd9","opcs4","srd","gp2","gp3","fod")
ygb_check_maps <- function(x, root, keys=ygb_maps, origin="all.rds") {
    ygb_check_names(names(x),origin)
    if (!identical(attr(x,"ygb_map_id",exact=TRUE),ygb_map_id(root,keys)))
        stop("Stale or unversioned ",origin,". Rebuild YGB before continuing.",call.=FALSE)
    if ("icd10" %in% keys) {
        need <- unlist(lapply(c("fod","lod","cnt","cnt_undated"),function(k) paste0(k,"_icd10_",ygb_panel_ids)))
        if (length(setdiff(need,names(x)))) stop("Incomplete ICD-10 data in ",origin)
    }
    invisible(TRUE)
}
