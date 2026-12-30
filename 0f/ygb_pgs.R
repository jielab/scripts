# Read one method at a time. The filename identifies the method; phenotype
# column names remain Y.allele_cnt and Y.pgs for downstream analyses.
ygb_pgs_paths <- function(format = "csx", directory = file.path(os_path("DIR_GWAS"), "main", "common")) {
    if (length(format) != 1L || !format %in% c("csx", "top", "cojo"))
        stop("Expected PGS format csx, top or cojo")
    suffix <- paste0(".", format, ".pgs")
    # Accept either a common root or an explicit method directory.
    traits <- list.files(directory)
    nested <- file.path(directory, traits, "pgs", format, paste0(traits, suffix))
    direct <- file.path(directory, traits[endsWith(sub("[.]gz$", "", traits), suffix)])
    candidates <- c(nested, paste0(nested, ".gz"))
    paths <- sort(c(direct, candidates[file.exists(candidates)]))
    if (!length(paths)) stop("No completed *", suffix, " in ", directory)
    files <- sub("[.]gz$", "", basename(paths))
    labels <- substr(files, 1L, nchar(files) - nchar(suffix))
    if (anyDuplicated(labels) || any(!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", labels)))
        stop("Invalid or duplicate PGS names in ", directory)
    setNames(paths, labels)
}

ygb_read_pgs <- function(paths = ygb_pgs_paths()) {
    if (!length(paths) || is.null(names(paths))) stop("Expected named PGS paths")
    before <- file.info(paths)[c("size", "mtime")]
    out <- NULL
    for (label in names(paths)) {
        path <- paths[[label]]
        required <- c("#IID", paste0(label, c(".ALLELE_CT", ".SCORE_SUM")))
        tab <- data.table::fread(file = path, sep = "\t", header = TRUE,
            colClasses = c("character", "numeric", "numeric"), data.table = FALSE,
            na.strings = c("", "NA"), check.names = FALSE)
        if (!identical(names(tab), required)) stop("Invalid PGS columns in ", path)
        names(tab) <- c("eid", paste0(label, c(".allele_cnt", ".pgs")))
        if (!nrow(tab) || anyNA(tab$eid) || anyDuplicated(tab$eid) || any(!nzchar(tab$eid)) ||
            any(tab$eid == ".")) stop("Invalid or duplicate PGS IDs in ", path)
        if (!all(vapply(tab[-1L], function(v) is.numeric(v) && all(is.finite(v)), logical(1))) ||
            any(tab[[2L]] < 0 | tab[[2L]] != floor(tab[[2L]]))) stop("Invalid PGS values in ", path)
        if (is.null(out)) {
            out <- tab
        } else {
            idx <- match(out$eid, tab$eid)
            if (nrow(out) != nrow(tab) || anyNA(idx)) stop("PGS participant sets differ in ", path)
            out[names(tab)[-1L]] <- tab[idx, -1L, drop = FALSE]
        }
    }
    if (!identical(before, file.info(paths)[c("size", "mtime")])) stop("PGS files changed while reading")
    message("PGS traits included: ", paste(names(paths), collapse = ", "), " (", nrow(out), " participants)")
    out
}
