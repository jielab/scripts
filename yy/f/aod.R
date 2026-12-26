#!/usr/bin/env Rscript
# Read-only FOD/AOD evidence export for aod.sh.
# This script never rewrites Rdata or computes disease severity.
# Raw strings and invalid-date reasons remain in temporary evidence for audit.
suppressPackageStartupMessages(library(data.table))
argv <- commandArgs(trailingOnly = TRUE)
arg <- list()
if (length(argv) %% 2L) stop("Arguments must be --name value pairs")
if (length(argv)) for (i in seq(1L, length(argv), 2L)) {
    nm <- sub("^--", "", argv[i])
    if (!grepl("^--", argv[i]) || nm %in% names(arg)) stop("Invalid/duplicate argument: ", argv[i])
    arg[[nm]] <- argv[i + 1L]
}
unknown <- setdiff(names(arg), c("Y", "phenotype-dir", "output-dir", "as-of", "input-rds"))
if (length(unknown)) stop("Unknown argument(s): ", paste(unknown, collapse = ", "))
need <- function(nm) { x <- arg[[nm]]; if (is.null(x) || !nzchar(x)) stop("Missing --", nm); x }
trait <- need("Y"); indir <- need("phenotype-dir"); work <- need("output-dir")
if (!grepl("^[A-Za-z0-9_]+$", trait)) stop("Y must be a trait name from common/*.lst")
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
source(file.path(dirname(normalizePath(script_file)), "..", "..", "0f", "phenotype_date_utils.R"))
# Audit dates strictly: base as.Date(format=...) accepts a valid prefix followed
# by arbitrary text. Keep those raw strings for QC instead of silently truncating.
# The override is local to this standalone exporter; phe.R's parsing is unchanged.
ygb_date_parse_typed <- ygb_date_parse
ygb_date_parse <- function(x) {
    if (!is.character(x) && !is.factor(x)) return(ygb_date_parse_typed(x))
    z <- trimws(as.character(x))
    out <- as.Date(rep(NA_character_, length(z)))
    specifications <- list(
        c("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", "%Y-%m-%d"),
        c("^[0-9]{4}/[0-9]{2}/[0-9]{2}$", "%Y/%m/%d"),
        c("^[0-9]{2}/[0-9]{2}/[0-9]{4}$", "%d/%m/%Y"))
    for (spec in specifications) {
        ix <- which(!is.na(z) & grepl(spec[1L], z))
        if (!length(ix)) next
        parsed <- suppressWarnings(as.Date(z[ix], format = spec[2L]))
        valid <- !is.na(parsed) & format(parsed, spec[2L]) == z[ix]
        out[ix[valid]] <- parsed[valid]
    }
    # The shared linked-record reader also accepts these exact timestamp forms.
    # Round-trip the entire UTC datetime so invalid days/times or suffixes cannot
    # pass as a valid date prefix. Keep the written calendar day, without applying
    # a local timezone shift; date_raw remains unchanged in the evidence export.
    timestamp_specs <- list(
        c("^[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9]{2}:[0-9]{2}:[0-9]{2}$", "%Y-%m-%d %H:%M:%S"),
        c("^[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}$", "%Y-%m-%dT%H:%M:%S"))
    for (spec in timestamp_specs) {
        ix <- which(!is.na(z) & grepl(spec[1L], z))
        if (!length(ix)) next
        parsed <- suppressWarnings(as.POSIXct(strptime(z[ix], format = spec[2L], tz = "UTC"), tz = "UTC"))
        valid <- !is.na(parsed) & format(parsed, format = spec[2L], tz = "UTC", usetz = FALSE) == z[ix]
        out[ix[valid]] <- as.Date(substr(z[ix[valid]], 1L, 10L), format = "%Y-%m-%d")
    }
    out
}
# Aggregate input-date sanity checks. Never censor or alter the source values.
ygb_input_date_range <- function(x, variable, source) {
    flatten <- function(z) {
        if (is.list(z) && !inherits(z, "POSIXlt"))
            return(unlist(lapply(z, flatten), use.names = FALSE))
        if (inherits(z, "Date") || inherits(z, "POSIXt") || is.numeric(z))
            return(as.character(ygb_date_parse(z)))
        unlist(strsplit(as.character(z), "[;|,]+"), use.names = FALSE)
    }
    if (inherits(x, "Date") || inherits(x, "POSIXt") || is.numeric(x)) {
        parsed <- ygb_date_parse(x)
        present <- !is.na(x)
    } else {
        raw <- trimws(flatten(x))
        present <- !is.na(raw) & !raw %in% c("", "NA", "NaN", "NULL", ".")
        # Parse each distinct date once; large cached columns repeat dates often.
        unique_raw <- unique(raw)
        parsed <- ygb_date_parse(unique_raw)[match(raw, unique_raw)]
    }
    valid <- !is.na(parsed)
    special <- parsed %in% as.Date(c("1900-01-01", "1901-01-01", "1902-02-02", "1903-03-03", "1909-09-09", "2037-07-07"))
    list(variable = variable, source = basename(source), n_values = length(parsed),
         n_dates = sum(valid), n_missing = sum(!present), n_unparseable = sum(present & !valid),
         n_special = sum(special),
         min_date = if (any(valid)) as.character(min(parsed[valid])) else NULL,
         max_date = if (any(valid)) as.character(max(parsed[valid])) else NULL)
}
# The shared scalar defines clinical follow-up. as_of remains an input/audit
# snapshot and can be later, so valid late reference fields stay auditable.
shared_env <- new.env(parent = globalenv())
shared_source <- file.path(dirname(normalizePath(script_file)), "..", "..", "0f", "pheno.R")
invisible(capture.output(source(shared_source, local = shared_env, echo = FALSE)))
if (!trait %in% shared_env$ygb_panel(indir)$name) stop("Unknown current ICD-10 endpoint: ",trait)
date_follow_end <- shared_env$date_follow_end
if (!inherits(date_follow_end, "Date") || length(date_follow_end) != 1L || is.na(date_follow_end))
    stop("0f/pheno.R must define one non-missing date_follow_end")
date_ranges <- list()
record_range <- function(x, variable, source) {
    date_ranges[[length(date_ranges) + 1L]] <<- ygb_input_date_range(x, variable, source)
}
asof <- if (!is.null(arg[["as-of"]])) ygb_date_parse(arg[["as-of"]]) else Sys.Date()
if (length(asof) != 1L || is.na(asof) || (!is.null(arg[["as-of"]]) &&
    !identical(as.character(asof), arg[["as-of"]]))) stop("--as-of must be a valid YYYY-MM-DD date")
dir.create(work, showWarnings = FALSE, recursive = TRUE)
rdir <- file.path(indir, "Rdata")
defs <- fread(file.path(work, "definitions.tsv"), colClasses = "character", na.strings = c("", "NA"))
getdef <- function(src, type) unique(defs[source == src & kind == type & !is.na(value), value])
initial_meta <- if (file.exists(file.path(work, "metadata.tsv")))
    fread(file.path(work, "metadata.tsv"), colClasses = "character") else data.table(key = character(), value = character())
input_available <- function(key) any(initial_meta$key == key & tolower(initial_meta$value) == "true")
# Keep malformed/special raw strings visible. Conversion is only for validated
# calendar-date columns, never for the sole preserved copy of the evidence.
date_text <- function(x) {
    if (inherits(x, "Date") || inherits(x, "POSIXt") || is.numeric(x) || is.logical(x))
        return(as.character(ygb_date_parse(x)))
    z <- trimws(as.character(x)); z[z %in% c("", "NA", "NaN")] <- NA_character_; z
}
read_tab <- function(path) {
    if (grepl("\\.rds$", path, ignore.case = TRUE)) return(as.data.table(readRDS(path)))
    if (grepl("\\.gz$", path, ignore.case = TRUE)) {
        # fread's older gzip support requires R.utils; keep this audit's dependency
        # limited to data.table. Linked extracts are uncompressed staging files.
        return(as.data.table(read.delim(gzfile(path), check.names = FALSE,
            colClasses = "character", na.strings = c("", "NA"), quote = "", comment.char = "")))
    }
    fread(path, colClasses = "character", na.strings = c("", "NA"))
}
inputs <- list(); limitations <- character(); roster <- character()
register <- function(path, role, state = "used") {
    info <- file.info(path)
    inputs[[length(inputs) + 1L]] <<- list(role = role, path = normalizePath(path, winslash = "/", mustWork = FALSE),
        status = state, bytes = if (nrow(info) && !is.na(info$size)) unname(info$size) else NULL,
        modified = if (nrow(info) && !is.na(info$mtime)) format(info$mtime, tz = "UTC", usetz = TRUE) else NULL)
}
check_id <- function(x, label) {
    if (!"eid" %in% names(x)) stop(label, ": missing eid")
    x[, eid := as.character(eid)]
    if (anyNA(x$eid) || any(!nzchar(x$eid)) || anyDuplicated(x$eid)) stop(label, ": missing or duplicate eid")
    roster <<- union(roster, x$eid)
    x
}
json <- function(x) {
    esc <- function(s) {
        s <- gsub("\\", "\\\\", s, fixed = TRUE)
        s <- gsub('"', '\\"', s, fixed = TRUE)
        s <- gsub("\n", "\\n", s, fixed = TRUE); s <- gsub("\r", "\\r", s, fixed = TRUE)
        s <- gsub("\t", "\\t", s, fixed = TRUE)
        paste0('"', s, '"')
    }
    if (is.null(x)) return("null")
    if (is.list(x)) {
        y <- vapply(x, json, character(1))
        if (!is.null(names(x))) return(paste0("{", paste(paste0(esc(names(x)), ":", y), collapse = ","), "}"))
        return(paste0("[", paste(y, collapse = ","), "]"))
    }
    if (length(x) != 1L) return(paste0("[", paste(vapply(as.list(x), json, character(1)), collapse = ","), "]"))
    if (is.na(x)) return("null")
    if (is.logical(x)) return(if (x) "true" else "false")
    if (is.numeric(x)) return(if (is.finite(x)) as.character(x) else "null")
    esc(as.character(x))
}
meta_add <- function(key, value) {
    cat(key, "\t", json(value), "\n", file = file.path(work, "metadata.tsv"), append = TRUE, sep = "")
}
clean_code <- function(code, src) {
    z <- trimws(as.character(code))
    z[z %in% c("", "NA", "NaN", ".")] <- NA_character_
    if (src %in% c("icd10", "icd9", "opcs4", "death")) z <- toupper(gsub(".", "", z, fixed = TRUE))
    z
}
matches <- function(code, src, official = FALSE) {
    source <- if (src == "death") "icd10" else src
    code <- clean_code(code, src)
    defined <- getdef(source, if (official) "official_defined" else "local_defined")
    if (length(defined) && !any(tolower(defined) %in% c("1", "true"))) return(rep(NA, length(code)))
    if (official) {
        keys <- getdef(source, "official_code")
        if (!length(keys) && !length(defined)) return(rep(NA, length(code)))
        if (source == "icd10") return(!is.na(code) & substr(code, 1L, 3L) %in% keys)
        return(!is.na(code) & code %in% keys)
    }
    if (source %in% c("gp2", "gp3")) return(!is.na(code) & code %in% getdef(source, "local_code"))
    pats <- getdef(source, "local_pattern")
    if (!length(pats) && !length(defined)) return(rep(NA, length(code)))
    if (source %in% c("icd10", "icd9", "opcs4")) pats <- toupper(gsub(".", "", pats, fixed = TRUE))
    out <- rep(FALSE, length(code))
    for (pat in pats) out <- out | (!is.na(code) & grepl(paste0("^(?:", pat, ")", if (source == "srd") "$" else ""), code, perl = TRUE))
    out
}
empty_ev <- function() data.table(eid = character(), source = character(), code = character(), date_raw = character(),
    origin = character(), granularity = character(), match_local = logical(), match_official = logical())
parts <- list()
add_events <- function(x) {
    if (!nrow(x)) return(invisible(NULL))
    for (nm in names(empty_ev())) if (!nm %in% names(x)) x[, (nm) := NA_character_]
    x <- x[, names(empty_ev()), with = FALSE]
    x[, eid := as.character(eid)]
    x[, date_raw := as.character(date_raw)]
    if (anyNA(x$eid) || any(!nzchar(x$eid))) stop("Event evidence contains missing eid")
    parts[[length(parts) + 1L]] <<- x
}
# Loading the merged table is explicitly opt-in: all.rds can be very large.
# Project immediately to the requested trait and required context columns.
merged <- NULL
merged_path <- arg[["input-rds"]]
if (!is.null(merged_path)) {
    if (!file.exists(merged_path)) stop("Missing --input-rds: ", merged_path)
    merged <- check_id(read_tab(merged_path), merged_path)
    shared_env$ygb_check_maps(merged,indir,origin=merged_path)
    context_cols <- c("eid", "birth_date", "date_birth", "date_attend", "date_assess", "sex", "gender",
        "date_death", "date_lost", "date_lost_to_followup", paste0(trait, ".adu"))
    trait_cols <- grep(paste0("^(fod|lod|cnt|cnt_undated|aodtxt|aod)_[a-z0-9]+_", trait, "$"),
        names(merged), value = TRUE)
    if (!length(trait_cols)) stop("--input-rds has no FOD/AOD/count columns for ", trait,
        "; check --Y and the phenotype export")
    merged <- merged[, intersect(c(context_cols, trait_cols), names(merged)), with = FALSE]
    register(merged_path, "explicit_merged_fallback")
}
aod_granularity <- function(src) {
    if (src %in% c("gp", "gp2", "gp3")) "record_day_cached" else
    if (src %in% c("icd10", "icd9", "opcs4")) "code_first_aod" else
    if (src == "srd") "self_report_aod" else "official_ref_cache"
}
cache <- list(); source_state <- list()
sources <- c("icd10", "icd9", "opcs4", "srd", "gp2", "gp3", "gp", "ref")
message("Reading saved FOD/AOD for ", trait)
for (src in sources) {
    path <- file.path(rdir, paste0("fod.", src, ".rds"))
    if (!file.exists(path) && src %in% c("gp2", "gp3")) path <- file.path(rdir, "fod.gp.rds")
    col <- paste0("fod_", src, "_", trait)
    cc <- paste0("cnt_", src, "_", trait); uc <- paste0("cnt_undated_", src, "_", trait)
    ac <- paste0("aodtxt_", src, "_", trait); al <- paste0("aod_", src, "_", trait)
    x <- NULL
    if (file.exists(path)) {
        x <- readRDS(path)
        map_key <- switch(basename(path),"fod.gp.rds"=c("gp2","gp3"),"fod.ref.rds"="fod",src)
        shared_env$ygb_check_maps(x,indir,map_key,basename(path))
        x <- check_id(as.data.table(x),path)
        register(path, paste0("saved_", src))
    }
    if (is.null(x) || !any(c(col, cc, ac, al) %in% names(x))) {
        if (!is.null(merged) && any(c(col, cc, ac, al) %in% names(merged))) {
            x <- merged; path <- merged_path
        } else {
            source_state[[src]] <- list(source = src,
                status = if (is.null(x)) "file_missing" else "trait_column_missing", path = path)
            next
        }
    }
    for (nm in intersect(c(col, ac, al), names(x))) record_range(x[[nm]], nm, path)
    has_fod <- col %in% names(x)
    raw <- if (has_fod) date_text(x[[col]]) else rep(NA_character_, nrow(x))
    count <- if (cc %in% names(x)) suppressWarnings(as.numeric(x[[cc]])) else as.numeric(!is.na(raw))
    undated <- if (uc %in% names(x)) suppressWarnings(as.numeric(x[[uc]])) else rep(NA_real_, nrow(x))
    cache[[src]] <- data.table(eid = x$eid, raw = raw, count = count, undated = undated)
    ix <- which(!is.na(raw) | (!is.na(count) & count > 0))
    if (length(ix)) add_events(data.table(eid = x$eid[ix], source = src, code = col,
        date_raw = raw[ix], origin = basename(path),
        granularity = if (src == "ref") "official_ref_cache" else "fod_only",
        match_local = if (src == "ref") NA else TRUE, match_official = NA))
    # Distinguish record-day GP history from first-per-code hospital summaries.
    # Both kinds are retained, and neither implies complete source coverage.
    if (ac %in% names(x)) {
        ix <- which(!is.na(x[[ac]]) & nzchar(x[[ac]]))
        if (length(ix)) {
            vals <- strsplit(as.character(x[[ac]][ix]), "[;|,[:space:]]+")
            add_events(data.table(eid = rep(x$eid[ix], lengths(vals)), source = src, code = ac,
                date_raw = unlist(vals, use.names = FALSE), origin = basename(path),
                granularity = aod_granularity(src),
                match_local = if (src == "ref") NA else TRUE, match_official = NA))
        }
    } else if (al %in% names(x) && is.list(x[[al]])) {
        vals <- lapply(x[[al]], function(z) as.character(ygb_date_parse(z)))
        add_events(data.table(eid = rep(x$eid, lengths(vals)), source = src, code = al,
            date_raw = unlist(vals, use.names = FALSE), origin = basename(path),
            granularity = aod_granularity(src),
            match_local = if (src == "ref") NA else TRUE, match_official = NA))
    }
    source_state[[src]] <- list(source = src, status = if (has_fod) "saved_fod" else "aod_without_saved_fod",
        path = path, date_column = if (has_fod) col else NULL,
        aod_granularity = aod_granularity(src))
    rm(x); invisible(gc(FALSE))
}

message("Tracing code/date slots and reference provenance")
raw_available <- setNames(rep(FALSE, 7L), c("icd10", "icd9", "opcs4", "srd", "gp2", "gp3", "ref"))
for (src in c("icd10", "icd9", "opcs4", "srd")) {
    cp <- file.path(rdir, paste0(src, ".code0.rds")); dp <- file.path(rdir, paste0(src, ".date0.rds"))
    if (!file.exists(cp) || !file.exists(dp)) {
        limitations <- c(limitations, paste(src, "raw code/date RDS pair unavailable; saved AOD/FOD is used if present.")); next
    }
    c0 <- check_id(read_tab(cp), cp); d0 <- check_id(read_tab(dp), dp)
    if (!setequal(c0$eid, d0$eid)) stop(src, ": code/date participant sets differ")
    d0 <- d0[match(c0$eid, d0$eid)]
    cn <- grep("^i[0-9]+$", names(c0), value = TRUE)
    dn <- paste0("d", sub("^i", "", cn))
    if (!length(cn) || !setequal(dn, setdiff(names(d0), "eid"))) stop(src, ": mismatched labelled iN/dN slots; rebuild icd stage")
    register(cp, paste0(src, "_codes")); register(dp, paste0(src, "_dates")); raw_available[src] <- TRUE
    gran <- if (src == "srd") "self_report_approximate" else "summary_first_per_code"
    mp <- file.path(rdir, "srd.date.meta.rds")
    if (src == "srd" && file.exists(mp)) {
        m <- readRDS(mp); register(mp, "srd_date_method"); meta_add("srd_date_method", m)
        if (any(grepl("20008|interpol", unlist(m), ignore.case = TRUE))) gran <- "self_report_interpolated"
    }
    for (j in seq_along(cn)) {
        code <- clean_code(c0[[cn[j]]], src)
        lm <- matches(code, src); om <- matches(code, src, TRUE); ix <- which((lm %in% TRUE) | (om %in% TRUE))
        if (length(ix)) add_events(data.table(eid = c0$eid[ix], source = src, code = code[ix],
            date_raw = date_text(d0[[dn[j]]][ix]),
            origin = paste0(basename(cp), ":", cn[j], "/", dn[j]),
            granularity = gran, match_local = lm[ix], match_official = om[ix]))
        if (src == "opcs4") {
            context_patterns <- getdef("opcs4_context", "local_pattern")
            context_match <- rep(FALSE, length(code))
            for (pat in context_patterns) context_match <- context_match | (!is.na(code) & grepl(paste0("^(?:", pat, ")"), code, perl = TRUE))
            ix <- which(context_match)
            if (length(ix)) add_events(data.table(eid = c0$eid[ix], source = "opcs4_context", code = code[ix],
                date_raw = date_text(d0[[dn[j]]][ix]),
                origin = paste0(basename(cp), ":", cn[j], "/", dn[j]),
                granularity = "summary_first_per_code", match_local = TRUE, match_official = FALSE))
        }
    }
    rm(c0, d0); invisible(gc(FALSE))
}
meta_add("procedure_summary_available", isTRUE(raw_available["opcs4"]))

# Add complete, filtered GP and HES records from the streaming Python reader.
lp <- file.path(work, "linked-events.tsv")
if (file.exists(lp)) {
    x <- fread(lp, colClasses = "character", na.strings = c("", "NA"))
    if (nrow(x)) {
        bool_flag <- function(v) ifelse(is.na(v) | !nzchar(v), NA, tolower(v) %in% c("true", "1"))
        x[, match_local := bool_flag(match_local)]
        x[, match_official := bool_flag(match_official)]
        raw_available[intersect(unique(x$source), c("gp2", "gp3"))] <- TRUE
        add_events(x)
    }
    rm(x)
}
for (src in c("gp2", "gp3"))
    raw_available[src] <- raw_available[src] || input_available(paste0("raw_", src, "_available"))
# A diagnosis table without episode dates is evidence of disease, but cannot
# establish that a dated summary cache is wrong merely because its date is absent.
if (input_available("raw_hospital_episode_dates_available"))
    for (src in c("icd10", "icd9")) raw_available[src] <- raw_available[src] || input_available(paste0("raw_", src, "_available"))

# Raw reference preserves coding819 values and the companion source coding2171.
refs <- getdef("ref", "ref_field")
if (!length(refs)) refs <- getdef("ref", "field")
refs <- sub("^p?", "p", refs)
raw_ref <- NULL; raw_src <- NULL
for (path in c(file.path(rdir, "fod.date0.rds"), file.path(indir, "rap/fod.date.tab.gz"))) {
    if (file.exists(path)) { raw_ref <- check_id(read_tab(path), path); register(path, "raw_reference"); break }
}
for (path in c(file.path(rdir, "fod.ref.source0.rds"), file.path(indir, "rap/fod.source.tab.gz"))) {
    if (file.exists(path)) {
        candidate <- check_id(read_tab(path), path)
        if (ncol(candidate) > 1L) { raw_src <- candidate; register(path, "reference_source"); break }
        register(path, "reference_source", "no_source_columns")
    }
}
ref_rows <- list()
missing_ref_fields <- character()
if (!is.null(raw_ref) && length(refs)) {
    fids <- sub("_.*$", "", names(raw_ref))
    ref_cols <- names(raw_ref)[fids %in% refs]
    raw_available["ref"] <- length(ref_cols) > 0L
    missing_ref_fields <- setdiff(refs, fids)
    if (length(missing_ref_fields)) limitations <- c(limitations,
        paste("Some expected reference fields were not exported:", paste(missing_ref_fields, collapse = ", "), "; grouped reference dates use available fields only."))
    for (cc in ref_cols) {
        record_range(raw_ref[[cc]], cc, "fod.date0 / raw reference")
        r <- date_text(raw_ref[[cc]]); ix <- which(!is.na(r))
        if (!length(ix)) next
        srcfield <- paste0("p", as.integer(sub("^p", "", sub("_.*$", "", cc))) + 1L)
        sc <- rep(NA_character_, length(ix))
        scols <- if (!is.null(raw_src)) names(raw_src)[sub("_.*$", "", names(raw_src)) == srcfield] else character()
        exact_source <- sub("^p[0-9]+", srcfield, cc)
        if (exact_source %in% scols) scols <- exact_source
        if (length(scols) == 1L) sc <- as.character(raw_src[[scols]][match(raw_ref$eid[ix], raw_src$eid)])
        else if (length(scols) > 1L) limitations <- c(limitations, paste("Ambiguous source instance for", cc, "; source attribution left unavailable."))
        ref_rows[[length(ref_rows) + 1L]] <- data.table(eid = raw_ref$eid[ix], raw = r[ix], field = cc, source_code = sc)
        add_events(data.table(eid = raw_ref$eid[ix], source = "ref", code = cc, date_raw = r[ix],
            origin = paste0("YGB ", cc, "; ", srcfield, "=", ifelse(is.na(sc), "unavailable", sc)),
            granularity = "official_ref", match_local = NA, match_official = NA))
    }
}
meta_add("reference_fields_expected", as.list(refs))
meta_add("reference_fields_missing", as.list(missing_ref_fields))
meta_add("reference_input_mode", if (isTRUE(raw_available["ref"])) "raw" else if (!is.null(cache$ref)) "saved_only" else "unavailable")
if (is.null(raw_src)) limitations <- c(limitations, "Reference source fields are unavailable; date coincidences alone do not prove source attribution. Export the odd companion fields and rebuild fod_ref.")

# Disease-coded death records are separate from all-cause date_death. Both
# underlying and contributory causes are relevant to YGB first occurrence.
death_path <- file.path(indir, "rap/death.tab.gz")
death_context <- NULL
death_fields_available <- FALSE
if (file.exists(death_path)) {
    dt <- check_id(read_tab(death_path), death_path); register(death_path, "death_registrations")
    dcols <- grep("^p40000(?:_i[0-9]+)?$", names(dt), value = TRUE, perl = TRUE)
    death_fields_available <- length(dcols)>0L && any(grepl("^p4000[12](_|$)",names(dt)))
    if (length(dcols)) {
        death_context <- data.table(eid = dt$eid, date_death = do.call(ygb_date_min, lapply(dt[, ..dcols], ygb_date_parse)))
        for (dc in dcols) {
            record_range(dt[[dc]], dc, death_path)
            suffix <- sub("^p40000", "", dc)
            cc <- grep(paste0("^p4000[12]", suffix, "(?:_a[0-9]+)?$"), names(dt), value = TRUE, perl = TRUE)
            for (cx in cc) {
                vals <- strsplit(ifelse(is.na(dt[[cx]]), "", dt[[cx]]), "[|;[:space:]]+")
                code <- clean_code(unlist(vals, use.names = FALSE), "death")
                idx <- rep(seq_len(nrow(dt)), lengths(vals))
                lm <- matches(code, "death"); om <- matches(code, "death", TRUE); keep <- which((lm %in% TRUE) | (om %in% TRUE))
                if (length(keep)) add_events(data.table(eid = dt$eid[idx[keep]], source = "death", code = code[keep],
                    date_raw = date_text(dt[[dc]][idx[keep]]), origin = paste0("death.tab.gz:", cx, "/", dc),
                    granularity = "registration", match_local = lm[keep], match_official = om[keep]))
            }
        }
    }
    rm(dt)
} else {
    limitations <- c(limitations, "Raw death registration fields unavailable; disease-specific death dates cannot be reconstructed from all-cause death dates.")
    dp <- file.path(rdir, "death.rds")
    if (file.exists(dp)) {
        x <- check_id(read_tab(dp), dp); register(dp, "saved_death_context")
        if ("date_death" %in% names(x)) record_range(x$date_death, "date_death", dp)
        if ("date_death" %in% names(x)) death_context <- data.table(eid = x$eid, date_death = ygb_date_valid(x$date_death))
    }
}

ev <- if (length(parts)) rbindlist(parts, use.names = TRUE, fill = TRUE) else empty_ev()
rm(parts); invisible(gc(FALSE))
if (!nrow(ev) || !any(ev$source != "opcs4_context")) stop("No disease evidence found for ", trait, ". Check common/*.lst and the phenotype input paths.")
ev[, date_raw := fifelse(is.na(date_raw), "", date_raw)]
ev[, date := ygb_date_parse(date_raw)]
ev[, date_status := fifelse(!nzchar(date_raw), "unknown", fifelse(is.na(date), "unparseable", "valid"))]
special_names <- c("unknown_date", "before_birth_placeholder", "birth_date_placeholder", "birth_year_placeholder", "future_placeholder", "future_placeholder")
for (j in seq_along(ygb_special_dates)) ev[date == ygb_special_dates[j] & !is.na(date), date_status := special_names[j]]
ev[date_status != "valid", date := as.Date(NA)]
ev[!is.na(date) & date > asof, `:=`(date_status = "after_as_of", date = as.Date(NA))]
ev[, match_local := as.logical(match_local)]
ev[, match_official := as.logical(match_official)]

# No drop_na(ref): include the union of local, reference and official-map-only
# cases, even if every matched record has an unknown or protected date.
# Procedure context is restricted to the existing disease-evidence union.
# It must never create a new case or change any/ref.
case_ids <- unique(ev[source != "opcs4_context", eid])
ev <- ev[source != "opcs4_context" | eid %in% case_ids]
patients <- data.table(eid = sort(case_ids))
context <- file.path(rdir, "phe.rds")
patients[, `:=`(date_birth = as.Date(NA), date_assess = as.Date(NA), date_death = as.Date(NA), date_lost = as.Date(NA), sex = NA_character_)]
if (file.exists(context) || !is.null(merged)) {
    if (file.exists(context)) {
        x <- check_id(read_tab(context), context); register(context, "baseline_context")
    } else x <- merged
    for (pair in list(c("date_birth", "birth_date", "date_birth"), c("date_assess", "date_attend", "date_assess"),
                     c("date_lost", "date_lost", "date_lost_to_followup"))) {
        col <- intersect(pair[-1L], names(x))
        if (length(col)) set(patients, j = pair[1L], value = ygb_date_valid(x[[col[1L]]][match(patients$eid, x$eid)]))
    }
    sex_col <- intersect(c("sex", "gender"), names(x))
    if (length(sex_col)) patients[, sex := as.character(x[[sex_col[1L]]][match(eid, x$eid)])]
    rm(x)
}
if (!is.null(merged) && "date_death" %in% names(merged))
    patients[, date_death := ygb_date_valid(merged$date_death[match(eid, merged$eid)])]
if (!is.null(death_context)) {
    saved_death <- ygb_date_valid(death_context$date_death[match(patients$eid, death_context$eid)])
    patients[!is.na(saved_death), date_death := saved_death[!is.na(saved_death)]]
}
if (!is.null(merged) && paste0(trait, ".adu") %in% names(merged))
    patients[, adu := suppressWarnings(as.numeric(merged[[paste0(trait, ".adu")]][match(eid, merged$eid)]))]

# phe4gwas writes ADuLT to ygb.phe, usually only for its selected GWAS cohort.
# Read two columns from that file; do not load all.rds or recalculate ADuLT.
if (!"adu" %in% names(patients)) patients[, adu := NA_real_]
adu_source <- if (any(is.finite(patients$adu))) "explicit_input_rds" else "unavailable"
adu_col <- paste0(trait, ".adu")
adu_candidates <- c(file.path(indir, "ygb.phe"), file.path(indir, "common", "ygb.phe"))
for (adu_path in adu_candidates[file.exists(adu_candidates)]) {
    header <- names(fread(adu_path, nrows = 0L, fill = TRUE, showProgress = FALSE))
    id_col <- intersect(c("IID", "eid"), header)
    if (!adu_col %in% header || !length(id_col)) next
    au <- fread(adu_path, select = c(id_col[1L], adu_col),
                colClasses = c("character"), na.strings = c("", "NA", "NaN"), fill = TRUE, showProgress = FALSE)
    setnames(au, c("eid", "adu"))
    if (anyNA(au$eid) || any(!nzchar(au$eid)) || anyDuplicated(au$eid))
        stop("ADuLT input has missing or duplicate participant identifiers: ", adu_path)
    av <- suppressWarnings(as.numeric(au$adu[match(patients$eid, au$eid)]))
    fill <- which(!is.finite(patients$adu) & is.finite(av))
    if (length(fill)) set(patients, i = fill, j = "adu", value = av[fill])
    register(adu_path, "existing_adult_phenotype")
    if (length(fill)) adu_source <- if (adu_source == "unavailable") adu_path else paste(adu_source, adu_path, sep = "; ")
    rm(au, av)
    break
}

birth <- patients$date_birth[match(ev$eid, patients$eid)]
badbirth <- which(!is.na(ev$date) & !is.na(birth) & ev$date < birth)
if (length(badbirth)) ev[badbirth, `:=`(date_status = "before_birth", date = as.Date(NA))]
for (nm in intersect(c("date_birth", "date_assess", "date_death", "date_lost"), names(patients)))
    record_range(patients[[nm]], nm, "exported patient context")
meta_add("input_date_ranges", date_ranges)
dead <- patients$date_death[match(ev$eid, patients$eid)]
baddeath <- which(!is.na(ev$date) & !is.na(dead) & ev$date > dead)
if (length(baddeath)) ev[baddeath, `:=`(date_status = "after_death", date = as.Date(NA))]

# Recomputed raw minima are kept separate from saved FOD to expose stale
# caches, code-list changes, date alignment errors and extra HES episodes.
raw_gran <- !ev$granularity %in% c("fod_only", "cached_aod", "code_first_aod",
    "record_day_cached", "self_report_aod", "official_ref", "official_ref_cache")
recompute <- function(src, official = FALSE) {
    keep <- ev$source == src & raw_gran & !is.na(ev$date) & if (official) (ev$match_official %in% TRUE) else (ev$match_local %in% TRUE)
    if (official && src == "death") keep <- keep & (is.na(ev$date) | ev$date >= as.Date("2006-01-01"))
    if (official && src == "srd") keep <- keep & (is.na(ev$date) | ev$date >= as.Date("1930-01-01"))
    ix <- which(keep)
    if (!length(ix)) return(rep(as.Date(NA), nrow(patients)))
    xx <- ev[ix, .(first = min(date)), by = eid]
    xx$first[match(patients$eid, xx$eid)]
}
for (src in c("icd10", "icd9", "opcs4", "srd", "gp2", "gp3", "gp", "death", "ref")) {
    observed <- recompute(src)
    set(patients, j = paste0("computed_", src), value = observed)
    chosen <- observed
    if (!is.null(cache[[src]])) {
        cc <- cache[[src]]; ix <- match(patients$eid, cc$eid)
        chosen <- ygb_date_valid(cc$raw[ix])
        bad <- !is.na(chosen) & (chosen > asof | (!is.na(patients$date_birth) & chosen < patients$date_birth) |
            (!is.na(patients$date_death) & chosen > patients$date_death))
        chosen[bad] <- as.Date(NA)
        set(patients, j = paste0("cnt_", src), value = cc$count[ix])
        set(patients, j = paste0("cnt_undated_", src), value = cc$undated[ix])
    }
    set(patients, j = src, value = chosen)
    if (src %in% c("icd10", "icd9", "srd", "gp2", "gp3", "death"))
        set(patients, j = paste0("official_", src), value = recompute(src, TRUE))
}
# A coronary procedure can support the clinical history of an otherwise ascertained case.
# Its date is never an input to the reconstructed disease endpoint.
patients[, procedure_context_date := as.Date(NA)]
procedure_rows <- which(ev$source == "opcs4_context" & !is.na(ev$date))
if (length(procedure_rows)) {
    procedure <- ev[procedure_rows, .(first = min(date)), by = eid]
    patients[, procedure_context_date := procedure$first[match(eid, procedure$eid)]]
}
patients[, computed_gp := ygb_date_min(computed_gp2, computed_gp3)]
if (is.null(cache$gp)) patients[, gp := ygb_date_min(gp2, gp3)]
# Additional evidence minima are separate from saved FOD; never silently replace it.
valid_local <- ev[match_local %in% TRUE & source != "opcs4_context" & !is.na(date), .(aod_min = min(date)), by = eid]
patients[, aod_min := valid_local$aod_min[match(eid, valid_local$eid)]]
patients[, any := ygb_date_min(official_icd10, official_icd9, official_srd, official_gp2, official_gp3, official_death)]
# Only raw, mapped disease evidence can make independent timing unresolved.
for (src in c("icd10","icd9","gp2","gp3","srd","death")) {
    undated <- unique(ev$eid[ev$source == src & raw_gran & ev$match_official %in% TRUE &
        ev$date_status %in% c("unknown", "unparseable", special_names)])
    set(patients, j=paste0("undated_official_",src), value=patients$eid %in% undated)
}
patients[, reconstructed_source_code := NA_character_]
source_dates <- list(death = patients$official_death,
    gp = ygb_date_min(patients$official_gp2, patients$official_gp3),
    hospital = ygb_date_min(patients$official_icd10, patients$official_icd9), srd = patients$official_srd)
n_sources <- rowSums(do.call(cbind, lapply(source_dates, function(x) !is.na(x))))
for (j in seq_along(source_dates)) {
    take <- which(is.na(patients$reconstructed_source_code) & !is.na(source_dates[[j]]) & source_dates[[j]] == patients$any)
    patients$reconstructed_source_code[take] <- as.character(c(20L, 30L, 40L, 50L)[j] + as.integer(n_sources[take] > 1L))
}

# Collapse reference groups after preserving every component field as an event.
# saved_ref is retained separately: raw reference fields can be newer than the
# saved aggregate, or can expose an invalid date that the old aggregate accepted.
patients[, saved_ref := if (!is.null(cache$ref)) ref else as.Date(NA)]
patients[, `:=`(ref_raw = "", ref_source = "", ref_status = "missing", ref_expected_source = "", ref_source_match = "source_unavailable")]
if (isTRUE(raw_available["ref"])) {
    patients[, `:=`(ref = as.Date(NA), computed_ref = as.Date(NA), ref_status = "missing_in_raw_reference")]
}
if (length(ref_rows)) {
    rr <- rbindlist(ref_rows); rr[, clean := ygb_date_valid(raw)]
    rb <- patients$date_birth[match(rr$eid, patients$eid)]
    rd <- patients$date_death[match(rr$eid, patients$eid)]
    invalid <- which(!is.na(rr$clean) & (rr$clean > asof | (!is.na(rb) & rr$clean < rb) |
        (!is.na(rd) & rr$clean > rd)))
    if (length(invalid)) rr[invalid, clean := as.Date(NA)]
    collapsed <- rr[, {
        dated <- which(!is.na(clean))
        md <- if (length(dated)) min(clean[dated]) else as.Date(NA)
        min_sources <- source_code[which(!is.na(clean) & clean == md)]
        min_sources <- min_sources[!is.na(min_sources) & nzchar(min_sources)]
        list(ref = md, ref_raw = paste(unique(paste0(field, "=", raw)), collapse = ";"),
             ref_source = paste(sort(unique(min_sources)), collapse = ";"),
             ref_status = if (!length(dated)) "special_or_invalid_date" else
                 if (any(raw %in% as.character(ygb_special_dates))) "valid_with_special_component" else "valid")
    }, by = eid]
    ix <- match(collapsed$eid, patients$eid)
    for (cc in setdiff(names(collapsed), "eid")) set(patients, i = ix, j = cc, value = collapsed[[cc]])
    set(patients, i = ix, j = "computed_ref", value = collapsed$ref)
} else if (!isTRUE(raw_available["ref"]) && !is.null(cache$ref)) {
    cr <- cache$ref$raw[match(patients$eid, cache$ref$eid)]
    patients[, ref_raw := fifelse(is.na(cr), "", cr)]
    patients[!is.na(ref), ref_status := "valid_cache_only"]
    patients[is.na(ref) & nzchar(ref_raw), ref_status := "special_or_invalid_date"]
    if ("cnt_ref" %in% names(patients)) patients[is.na(ref) & !nzchar(ref_raw) & !is.na(cnt_ref) & cnt_ref > 0, ref_status := "undated_cache_evidence"]
}
src_code <- c(`20` = "death", `21` = "death", `30` = "gp", `31` = "gp", `40` = "hospital", `41` = "hospital", `50` = "srd", `51` = "srd")
for (i in which(nzchar(patients$ref_source))) {
    cs <- strsplit(patients$ref_source[i], ";", fixed = TRUE)[[1L]]
    cats <- unique(unname(src_code[cs])); cats <- cats[!is.na(cats)]
    patients$ref_expected_source[i] <- paste(cats, collapse = ";")
    # Multiple grouped reference fields can legitimately have different sources.
    actual <- patients$reconstructed_source_code[i]
    patients$ref_source_match[i] <- if (!length(cats)) "unrecognised_source_code" else if (is.na(actual)) "no_reconstructed_source" else
        if (length(cs) > 1L) "grouped_multiple_sources" else if (cs == actual) "same_code" else if (src_code[cs] == src_code[actual]) "same_first_source_other_sources_differ" else "different_first_source"
}
cmp_cols <- c("icd10", "icd9", "opcs4", "srd", "gp", "death")
patients[, ref_match_sources := ""]
for (s in cmp_cols) {
    ix <- which(!is.na(patients$ref) & !is.na(patients[[s]]) & patients[[s]] == patients$ref)
    patients$ref_match_sources[ix] <- paste0(patients$ref_match_sources[ix], ifelse(nzchar(patients$ref_match_sources[ix]), ";", ""), s)
}
patients[, ref_explanation := data.table::fcase(
    ref_status == "special_or_invalid_date", "reference_special_date",
    is.na(ref) & !is.na(any), "any_only", !is.na(ref) & is.na(any), "ref_only",
    any == ref, "same_day", any < ref, "any_earlier", any > ref, "ref_earlier",
    default = "neither_dated")]
patients[, cache_mismatch_sources := ""]
ss <- intersect(names(cache), c("icd10", "icd9", "opcs4", "srd", "gp2", "gp3", "ref"))
ss <- ss[vapply(ss, function(s) isTRUE(raw_available[s]), logical(1))]
for (s in ss) {
    a <- patients[[if (s == "ref") "saved_ref" else s]]; b <- patients[[paste0("computed_", s)]]
    hit <- which(xor(is.na(a), is.na(b)) | (!is.na(a) & !is.na(b) & a != b))
    patients$cache_mismatch_sources[hit] <- paste0(patients$cache_mismatch_sources[hit], ifelse(nzchar(patients$cache_mismatch_sources[hit]), ";", ""), s)
}
ec <- ev[, .(n_evidence_rows = .N, n_unique_valid_dates = uniqueN(date[!is.na(date)]),
             n_undated_rows = sum(is.na(date)), n_record_rows = sum(granularity %in% c("record", "episode", "record_day_cached"))), by = eid]
patients <- merge(patients, ec, by = "eid", all.x = TRUE, sort = FALSE)
patients[, any_minus_ref_days := as.numeric(any - ref)]
setorder(patients, eid)
setcolorder(ev, c("eid", "source", "code", "date", "date_raw", "date_status", "origin", "granularity", "match_local", "match_official"))
setorder(ev, eid, source, date, code, origin, na.last = TRUE)
fwrite(patients, file.path(work, "patients.tsv.gz"), sep = "\t", na = "", quote = "auto", compress = "gzip")
fwrite(ev, file.path(work, "events.tsv.gz"), sep = "\t", na = "", quote = "auto", compress = "gzip")
meta_add("source_inputs", as.list(raw_available)); meta_add("death_date_and_cause_fields",death_fields_available)
meta_add("as_of", as.character(asof)); meta_add("cohort_ids_in_available_inputs", length(roster))
meta_add("date_follow_end", as.character(date_follow_end))
meta_add("followup_source", "0f/pheno.R::date_follow_end")
meta_add("adu_source", adu_source)
meta_add("adu_available_n", sum(is.finite(patients$adu)))
meta_add("aod_schema_version", 1L)
meta_add("aod_granularity", list(code_first_aod = "Distinct first dates per diagnosis/procedure code",
    record_day_cached = "Distinct recorded GP dates cached by phe.R",
    self_report_aod = "Approximate self-reported onset dates",
    summary_first_per_code = "Raw hospital/procedure summary slots: first-per-code only",
    episode = "Linked HES episode date; deduplicate/merge before recurrence analysis",
    record = "Linked GP or operation row; repeated codes are not independent events"))
meta_add("existing_adu_imported", any(is.finite(patients$adu)))
meta_add("case_union_n", nrow(patients)); meta_add("r_inputs", inputs); meta_add("saved_sources", unname(source_state))
meta_add("date_rules", list(any = "Minimum of six official-mapped raw source dates, without REF, procedures or saved source FOD",
    aod_min = "min(valid local evidence across saved AOD and available raw records), excluding procedure context",
    first_source_tie_order = "death > primary care > hospital > self-report",
    special_dates = "Retained as raw evidence, not plotted as calendar dates or silently converted to disease-free controls",
    cached_dates = "Source columns show saved FOD when available; computed_* columns independently use raw evidence and current definitions",
    reference_date = "ref uses validated raw YGB reference fields when any requested reference field is available; otherwise saved reference fallback. saved_ref preserves the cleaned saved aggregate and computed_ref the raw reference minimum."))
meta_add("audit_limitations", unique(c(limitations,
    "YGB first-occurrence fields and local records may come from different releases; file timestamps do not establish matching clinical data cutoffs.",
    "Source mappings are pinned to the distributed UKB Showcase coding tables. Date equality does not prove complete reconstruction or true disease onset.",
    "Hospital summary AOD contains first date per diagnosis code, not all admissions. Linked HES episodes and raw/cached GP recorded dates expose repeat records, not confirmed relapses.",
    "Dates after the available death date are flagged and excluded; a death date is not a source-specific follow-up end for other people.",
    "Missing disease evidence in a source is not proof of disease absence or availability of follow-up in that source.",
    "Cached FOD/AOD and raw record evidence can describe the same event; evidence-row counts are not independent episode counts.",
    "Self-reported dates and birth day 15 are approximate; coding819 birth-related placeholders remain flagged rather than assigned exact days.")))
message("Extracted ", nrow(patients), " people and ", nrow(ev), " evidence rows (all retained; no sampling).")
