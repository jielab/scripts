# Identify baseline assays from the YGB biom step, keeping the canonical renal measurements.
bbc_inventory <- function(x) {
    nm <- names(x)
    numeric_measure <- vapply(x, function(v) is.numeric(v) && !inherits(v,c("Date","POSIXt")), logical(1))
    block <- rep("other", length(nm))
    block[startsWith(nm,"bc_")] <- "bc"
    block[startsWith(nm,"bb_")] <- "bb"
    block[nm %in% c("bb_UCRE","bb_UALB","bb_UACR","bb_UK","bb_UNA")] <- "urine"
    block[grepl("^bb_UACR_|_below_lod$|_assessed$|_interval_uncertain$|_category$|_flag$|_i[1-9]($|_)",nm)] <- "derived_or_QC"
    block[startsWith(nm,"date_")] <- "date"
    block[nm=="eid"] <- "ID"
    used <- block %in% c("bc","bb","urine") & numeric_measure
    data.frame(field=nm, block=block, numeric_measure=numeric_measure,
               use=ifelse(!used,"metadata",ifelse(block=="urine","renal sensitivity","primary blood")),
               stringsAsFactors=FALSE)
}
