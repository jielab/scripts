# Export the disease fields from the complete, linked phenotype roster.
args <- commandArgs(TRUE)
stopifnot(length(args) == 4L)
source(file.path(args[4], "pheno.R"), local = TRUE)
d <- as.data.frame(readRDS(args[1]))
trait <- args[2]
# Older all.rds snapshots can predate a trait added to common/fod.lst.
# Rebuild only missing REF pairs from the complete raw reference export.
ref_fields <- paste0(c("fod_ref_", "cnt_ref_"), trait)
if (!all(ref_fields %in% names(d))) {
    root <- dirname(dirname(args[1]))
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
data.table::fwrite(x, file.path(args[3], "fields.tsv"), sep="\t", na="")
writeLines(as.character(date_follow_end), file.path(args[3], "followup.txt"))
