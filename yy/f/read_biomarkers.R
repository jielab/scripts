# Write the case subset only, preserving exact participant IDs and assay names.
a <- commandArgs(TRUE)
stopifnot(length(a) == 4)
x <- readRDS(a[1])
ids <- readLines(a[2])
stopifnot(is.data.frame(x), !anyDuplicated(names(x)), "eid" %in% names(x),
          !anyNA(x$eid), !anyDuplicated(x$eid), !anyDuplicated(ids))
x <- as.data.frame(x)
cols <- setdiff(names(x), "eid")
if (a[4] == "bbc") {
    script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
    source(file.path(dirname(normalizePath(script)), "bbc_fields.R"))
    inv <- bbc_inventory(x)
    cols <- inv$field[inv$use == "primary blood"]
} else {
    cols <- cols[!grepl("(^|[. _:-])(plate|well|centre|center)([. _:-]|$)|_i[1-9]($|_)", cols, ignore.case=TRUE)]
}
cols <- cols[vapply(x[cols], function(v) is.numeric(v) && !inherits(v,c("Date","POSIXt")), logical(1))]
if (!length(cols)) stop("No eligible numeric assay fields in ",a[1])
rows <- match(ids, as.character(x$eid), nomatch=0L)
d <- as.data.frame(x)[rows,c("eid",cols),drop=FALSE]
data.table::fwrite(d,a[3],sep="\t",na="NA",quote=FALSE)
