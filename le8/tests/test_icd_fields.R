# Run with the project's R wrapper: 0os.r.sh le8/tests/test_icd_fields.R
argv <- commandArgs(TRUE)
base <- if (length(argv)) argv[1] else "/work/sph-huangj/scripts"
root <- tempfile("le8-ref-test-")
dir.create(root)
dir.create(file.path(root, "Rdata")); dir.create(file.path(root, "common"))
dir.create(file.path(root, "out"))
writeLines("p131298|p131300\tmi", file.path(root, "common/fod.lst"))
writeLines(c("p131298\tI21", "p131300\tI22"), file.path(root, "common/fod.each.lst"))
d <- data.frame(eid = c("a", "b", "c", "missing"), date_attend = "2010-01-01",
    birth_date = "1970-01-01", date_lost = NA_character_, date_death = NA_character_,
    fod_icd10_mi = NA_character_, cnt_icd10_mi = 0)
raw <- data.frame(eid = c("c", "a", "b"), p131298 = c("1900-01-01", "2012-01-01", NA),
                  p131300 = c(NA, "2011-01-01", NA))
run <- function(dat = d, ref = raw) {
    saveRDS(dat, file.path(root, "Rdata/all.rds"))
    saveRDS(ref, file.path(root, "Rdata/fod.date0.rds"))
    e <- new.env(parent = globalenv())
    e$commandArgs <- function(...) c(file.path(root, "Rdata/all.rds"), "mi",
                                    file.path(root, "out"), file.path(base, "0f"))
    source(file.path(base, "le8/f/icd_fields.R"), local = e)
    read.delim(file.path(root, "out/fields.tsv"), colClasses = "character", na.strings = "")
}
x <- run()
stopifnot(identical(x$fod_ref_mi, c("2011-01-01", NA_character_, NA_character_, NA_character_)),
          identical(x$cnt_ref_mi, c("2", "0", "1", NA_character_)))
partial <- d; partial$fod_ref_mi <- "1999-01-01"
stopifnot(identical(run(partial), x))
complete <- d; complete$fod_ref_mi <- NA_character_; complete$cnt_ref_mi <- 0
stopifnot(all(run(complete, raw["eid"])$cnt_ref_mi == "0"))
err <- tryCatch({run(d, raw[c("eid", "p131298")]); ""}, error = conditionMessage)
stopifnot(grepl("Incomplete raw REF export: p131300", err, fixed = TRUE))
duplicate <- rbind(raw, raw[1, ])
err <- tryCatch({run(d, duplicate); ""}, error = conditionMessage)
stopifnot(grepl("unique non-missing eid", err, fixed = TRUE))
unlink(root, recursive = TRUE)
cat("PASS: REF fallback, eid alignment, negatives, undated/unknown evidence, partial cache, complete cache, missing fields, duplicate IDs\n")
