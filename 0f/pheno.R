# Load the shared path table relative to this script (also supports source()).
local({
    files <- Filter(Negate(is.null), lapply(sys.frames(), function(x) x$ofile))
    entry <- if (length(files)) tail(files, 1L)[[1L]] else sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))[1L]
    if (is.na(entry)) stop("Cannot locate this script; use source() or Rscript")
    directory <- dirname(normalizePath(entry, winslash = "/"))
    repeat {
        adapter <- file.path(directory, "0f", "0os.R")
        if (file.exists(adapter)) break
        parent <- dirname(directory)
        if (parent == directory) stop("Cannot locate 0f/0os.R")
        directory <- parent
    }
    source(adapter, local = parent.env(environment()))
    os_paths_init(default_mode = "hpc")
})

source(file.path(dirname(normalizePath(tail(Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile)), 1)[[1]])), "png_output.R"), local = TRUE)

date_follow_end <- as.Date("2023-04-01")


# 🚩 Shared 0phe functions
`%||%` <- function(a, b) if (!is.null(a)) a else b


set.seed(12345)


# 🚩 Runtime and file-output helpers
setwd2 <- function(path) {
	if (!dir.exists(path)) dir.create(path, recursive = TRUE)
	setwd(path)
}

step_header <- function(x) {
	cat("\n#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n")
	cat("# ", x, "\n", sep = "")
	cat("#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n")
	invisible(NULL)
}

.is_file_path <- function(x) is.character(x) && length(x) == 1 && !is.na(x)

.as_xlsx_sheets <- function(x) {
	if (is.data.frame(x)) x <- list(data = x)
	if (!is.list(x)) stop("write_xlsx() can only write a data frame or a list.", call. = FALSE)
	x <- x[!vapply(x, is.null, logical(1))]
	if (!length(x)) x <- list(data = data.frame())
	x <- lapply(x, function(z) {
		if (inherits(z, "sf")) z <- sf::st_drop_geometry(z)
		as.data.frame(z)
	})
	if (is.null(names(x))) names(x) <- paste0("sheet", seq_along(x))
	bad_names <- is.na(names(x)) | !nzchar(names(x))
	names(x)[bad_names] <- paste0("sheet", which(bad_names))
	names(x) <- make.unique(names(x), sep = "_")
	x
}

write_xlsx <- function(x, file, ...) {
	if (.is_file_path(x) && !.is_file_path(file)) {
		tmp <- x
		x <- file
		file <- tmp
	}
	if (!.is_file_path(file)) stop("write_xlsx() needs one character file path.", call. = FALSE)
	sheets <- .as_xlsx_sheets(x)
	if (requireNamespace("writexl", quietly = TRUE)) {
		writexl::write_xlsx(sheets, path = file, ...)
	} else if (requireNamespace("openxlsx", quietly = TRUE)) {
		openxlsx::write.xlsx(sheets, file = file, overwrite = TRUE, ...)
	} else {
		stop("write_xlsx() requires package 'writexl' or 'openxlsx'.", call. = FALSE)
	}
	invisible(file)
}

write_csv <- function(x, file, ..., row.names = FALSE) {
	if (.is_file_path(x) && !.is_file_path(file)) {
		tmp <- x
		x <- file
		file <- tmp
	}
	if (!.is_file_path(file)) stop("write_csv() needs one character file path.", call. = FALSE)
	utils::write.csv(x, file = file, row.names = row.names, ...)
	invisible(file)
}

write_raw_csv <- function(x, file, rawdir = get0("rawdir", ifnotfound = getwd()), ...) {
	write_csv(x, file.path(rawdir, file), ...)
}

save_rds <- function(x, file, ..., compress = TRUE) {
	if (.is_file_path(x) && !.is_file_path(file)) {
		tmp <- x
		x <- file
		file <- tmp
	}
	if (!.is_file_path(file)) stop("save_rds() needs one character file path.", call. = FALSE)
	saveRDS(x, file = file, ..., compress = compress)
	invisible(file)
}

save_plot <- function(p, file, width = 8, height = 6, w = width, h = height,
			dpi = 300, bg = "white", units = "in",
			limitsize = FALSE, ...) {
	bounded_ggsave(
		filename = file, plot = p, width = w, height = h,
		units = units, dpi = dpi, bg = bg, limitsize = limitsize, ...
	)
	invisible(file)
}


# 🚩 Shared phenotype constants
center.lst <- c(
	"c10003" = "Stockport", "c11001" = "Manchester", "c11002" = "Oxford", "c11003" = "Cardiff", "c11004" = "Glasgow",
	"c11005" = "Edinburgh", "c11006" = "Stoke", "c11007" = "Reading", "c11008" = "Bury", "c11009" = "Newcastle",
	"c11010" = "Leeds", "c11011" = "Bristol", "c11012" = "Barts", "c11013" = "Nottingham", "c11014" = "Sheffield",
	"c11016" = "Liverpool", "c11017" = "Middlesbrough", "c11018" = "Hounslow", "c11020" = "Croydon", "c11021" = "Birmingham",
	"c11022" = "Swansea", "c11023" = "Wrexham", "c11024" = "Cheadle", "c11025" = "Cheadle", "c11026" = "Reading",
	"c11027" = "Newcastle", "c11028" = "Bristol"
)

dx.lst <- c(
	cvd_htn = "Hypertension", cvd_cad = "Coronary artery disease", mi = "Myocardial infarction",
	stroke_i = "Ischemic stroke", stroke_ih = "Intracerebral hemorrhage", stroke_sh = "Subarachnoid hemorrhage",
	cvd_hfail = "Heart failure", cvd_afib = "Atrial fibrillation",
	cvd_pad = "Peripheral arterial disease", cvd_dvt = "Deep vein thrombosis", cvd_pe = "Pulmonary embolism",
	t2dm = "Type 2 diabetes",
	dm = "Diabetes mellitus", epilepsy = "Epilepsy or status epilepticus",
	dementia = "All-cause dementia", ad = "Alzheimer's disease", mdd = "Depressive episode or recurrent depressive disorder (F32–F33)",
	copd = "Chronic obstructive pulmonary disease", asthma = "Asthma",
	ckd = "Chronic kidney disease", ra = "Rheumatoid arthritis",
	death = "All-cause mortality"
)

cvd.lst <- c(
	cvd_cad = "Coronary artery disease", stroke_i = "Ischemic stroke",
	cvd_hfail = "Heart failure", cvd_afib = "Atrial fibrillation",
	cvd_aosten = "Aortic valve stenosis", cvd_thaneu = "Thoracic aneurysm", cvd_abaneu = "Abdominal aneurysm",
	cvd_dvt = "Deep vein thrombosis", cvd_pe = "Pulmonary embolism",
	cvd_htn = "Hypertension",
	cvd_pad = "Peripheral arterial disease", cvd_cmyo = "Cardiomyopathy",
	stroke_ih = "Intracerebral hemorrhage", stroke_sh = "Subarachnoid hemorrhage", stroke_tia = "Transient ischemic attack",
	carrest = "Cardiac arrest", death = "All-cause mortality"
)

# Shared default adjustment set; project-specific covariates are selected by callers.
vars.basic <- c("age", "sex", "tdi", "PC1", "PC2")
vars.basic1 <- c(vars.basic, "center")
vars.le8 <- c("diet.pts", "pa.pts", "smoke.pts", "bmi.pts", "nonhdl.pts", "hba1c.pts", "bp.pts", "sleep.pts")
names.le8 <- gsub("\\.pts$", "", vars.le8)


# 🚩 Data cleaning and variant matching


inormal <- function(x) qnorm((rank(x, na.last = "keep") - 0.5) / sum(!is.na(x)))


neg2NA <- function(dat1, neg_list) {
	check_cols <- names(dat1)[vapply(dat1, function(x) is.numeric(x) || inherits(x, "integer64") || inherits(x, "Date") || is.character(x), logical(1))]
	neg_cols <- check_cols[vapply(dat1[check_cols], function(x) {
		if (is.character(x)) {
			v <- suppressWarnings(as.numeric(x))
			nv <- v[!is.na(v) & v < 0]
			length(nv) > 0 && all(nv %in% neg_list)
		} else {
			nv <- x[!is.na(x) & x < 0]
			length(nv) > 0 && all(nv %in% neg_list)
		}
	}, logical(1))]
	for (col in neg_cols) {
		if (is.character(dat1[[col]])) {
			v <- suppressWarnings(as.numeric(dat1[[col]]))
			dat1[[col]][!is.na(v) & v < 0] <- NA
		} else {
			dat1[[col]][!is.na(dat1[[col]]) & dat1[[col]] < 0] <- NA
		}
	}
	dat1
}


drop_10pct <- function(dat1, vars, imp = FALSE, mis_rate = 0.1, rowmax = mis_rate, colmax = mis_rate, k = 10, seed = 1) {
	mis <- colMeans(is.na(dat1[, vars, drop = FALSE]))
	Ydrop <- names(mis)[mis > mis_rate]
	dat1 <- dat1 %>% dplyr::select( - all_of(Ydrop))
	new_vars <- setdiff(vars, Ydrop)
	if (imp && length(new_vars) > 0 && nrow(dat1) > 0) {
		message("Performing KNN imputation...")
		imp_res <- impute::impute.knn(as.matrix(dat1[, new_vars, drop = FALSE]), rowmax = rowmax, colmax = colmax, k = k, rng.seed = seed)
		dat1[, new_vars] <- as.data.frame(imp_res$data)
	}
	message(paste("Dropped:", length(Ydrop), "vars. Remaining:", length(new_vars)))
	return(list(dat = dat1, vars = new_vars))
}

clean_biom <- function(dat, eid_col = "eid", miss_col = 0.1, miss_row = 0.1, var_thr = 1e-6, imp = TRUE, nonnegative = FALSE) {
	dat <- as.data.frame(dat)
	stopifnot(eid_col %in% names(dat))
	stopifnot(is.logical(nonnegative), length(nonnegative) == 1L, !is.na(nonnegative))
	bio_cols <- setdiff(names(dat), eid_col)
	dat[bio_cols] <- lapply(dat[bio_cols], function(x) {
		x <- suppressWarnings(as.numeric(x))
		x[!is.finite(x)] <- NA_real_
		x
	})
	# Concentrations cannot be negative; signed scales such as Olink NPX can.
	negative_rows <- list()
	if (nonnegative) {
		negative_rows <- lapply(dat[bio_cols], function(x) which(!is.na(x) & x < 0))
		for (cc in bio_cols) dat[[cc]][negative_rows[[cc]]] <- NA_real_
		message("Negative biomarker values set to NA: ", sum(lengths(negative_rows)))
	}
	dat[[eid_col]] <- as.character(dat[[eid_col]])
	bio_cols <- setdiff(names(dat), eid_col)
	missv <- colMeans(is.na(dat[bio_cols]))
	keep_cols <- names(missv)[missv <= miss_col]
	dat <- dat[, c(eid_col, keep_cols), drop = FALSE]
	message("Cols kept after miss_col: ", length(keep_cols), " / ", length(missv))
	bio_cols <- setdiff(names(dat), eid_col)
	# With no measurements left there is no row missingness rate to compute.
	# Preserve the original IDs; NA logical indices would fabricate NA-ID rows.
	if (!length(bio_cols) || !nrow(dat)) return(dat)
	keep_row <- rowMeans(is.na(dat[bio_cols])) <= miss_row
	retained_rows <- which(keep_row)
	dat <- dat[keep_row, , drop = FALSE]
	message("Rows kept after miss_row: ", nrow(dat))
	if (!nrow(dat)) return(dat)
	bio_cols <- setdiff(names(dat), eid_col)
	vv <- sapply(dat[bio_cols], var, na.rm = TRUE)
	vdrop <- names(vv)[is.na(vv) | vv < var_thr]
	if (length(vdrop) > 0)
		dat <- dat[, setdiff(names(dat), vdrop), drop = FALSE]
	message("Cols dropped by var_thr: ", length(vdrop), "; remaining: ", ncol(dat) - 1)
	if (isTRUE(imp)) {
		bio_cols <- setdiff(names(dat), eid_col)
		datDrop <- drop_10pct(dat, vars = bio_cols, imp = TRUE, mis_rate = 0.1)
		dat <- datDrop$dat
	}
	# Invalid observations remain NA even when ordinary missing values are imputed.
	if (nonnegative) {
		for (cc in setdiff(names(dat), eid_col)) {
			dat[[cc]][retained_rows %in% negative_rows[[cc]]] <- NA_real_
			dat[[cc]][!is.na(dat[[cc]]) & dat[[cc]] < 0] <- NA_real_
		}
	}
	dat
}

# Missing-phenotype imputation


f3c <- function(x, keepNA = FALSE) { # Split into low, middle, and high groups.
	qunt <- ntile(x, 4)
	res <- ifelse(qunt == 1, "low", ifelse(qunt == 4, "high", "middle"))
	if (keepNA) {res[is.na(x)] <- "TBD"; return(factor(res, levels = c("TBD", "low", "middle", "high")))
	} else {return(factor(res, levels = c("low", "middle", "high")))}
}


split_multiple <- function(x, sep = "|", fun = "max") {
	parts <- strsplit(as.character(x), sep, fixed = TRUE)
	sapply(parts, function(v) {
		v <- v[nzchar(v)] # Drop empty string entries.
		if (length(v) == 0) return(NA_real_)
		nums <- suppressWarnings(as.numeric(v))
		if (fun %in% c("max", "min", "mean")) { return(do.call(fun, list(nums))) }
		if (grepl("^-?\\d+$", fun)) { # If fun is numeric, return the Nth element.
			N <- as.integer(fun)
			if (N > 0 && N <= length(nums)) return(nums[N])
			if (N < 0 && abs(N) <= length(nums)) return(nums[length(nums) + N + 1])
			return(NA_real_)
		}
		stop("Invalid 'fun' argument.")
	})
}


# 🚩 P-value thinning and display compression
# P-value thinning for large association scans.
thinP0 <- function(dat1, P = 1e-3, p_col = "P", base_keep = 0.10, decade_factor = 0.5, min_keep = 0.01, seed = 1234) {
	stopifnot(is.data.table(dat1) || is.data.frame(dat1))
	set.seed(seed)
	p <- as.numeric(dat1[[p_col]])
	ok <- !is.na(p) & p > 0 & p <= 1; keep <- rep(TRUE, length(p))
	idx_thin <- which(ok & p > P)
	if (length(idx_thin) > 0) {
		p2 <- p[idx_thin]
		decade <- floor(log10(p2 / P))
		prob <- base_keep * (decade_factor ^ decade); prob <- pmax(prob, min_keep)
		keep[idx_thin] <- (runif(length(idx_thin)) < prob)
	}
	dat1[keep, ]
}

# Compress very small p-values for plotting.
thinP1 <- function(p, min_p = 1e-300, max_log10 = 50, compress_threshold = 10) {
		p <- as.numeric(p)
		p[!is.na(p) & (p < min_p | p == 0)] <- min_p
		log10p <-  - log10(p)
		current_max <- max(log10p[is.finite(log10p)], na.rm = TRUE)
		if (current_max <= max_log10) { return(p) }
		scaling_factor <- (max_log10 - compress_threshold) / (current_max - compress_threshold)
		log10p_new <- ifelse(log10p <= compress_threshold, log10p, compress_threshold + (log10p - compress_threshold) * scaling_factor)
		return(10 ^ ( - log10p_new))
}


# 🚩 Vector summaries and code mapping

rowMeans1 <- function(x, per = 0.5) {
	x <- data.matrix(as.data.frame(x))
	NA.pt <- rowMeans(is.na(x))
	out <- rowMeans(x, na.rm = TRUE)
	out[NA.pt > per] <- NA_real_
	out[is.nan(out)] <- NA_real_
	return(out)
}
rowSums1 <- function(x, per = 0.5) {
	x <- data.matrix(as.data.frame(x))
	NA.pt <- rowMeans(is.na(x))
	out <- rowSums(x, na.rm = TRUE)
	out[NA.pt > per] <- NA_real_
	out[is.nan(out)] <- NA_real_
	return(out)
}


# Column-name harmonization for GWAS files.
replacement = c('SNP', 'CHR', 'POS', 'EA', 'NEA', 'EAF', 'N', 'BETA', 'SE', 'P')
pattern = c('^snp$|^rsid$|variant_id', '^chr$|^chrom', '^bp$|^pos$|^position|^base_pair', '^ea$|^alt$|^a1$|^allele1$|^effect_allele$', '^nea$|^ref|^allele0$|^a2$|^other_allele', '^eaf$|^freq$|a1freq|effect_allele_freq', '^n$|Neff', '^beta$|^effect$', '^se$|standard_error', '^p$|^pval$|^p_bolt_lmm$')
replace_code <- function(code, sep, mapping_df) {
	base_part <- sub(paste0("\\", sep, ".*"), "", code)
	word <- mapping_df$V2[mapping_df$V1 == base_part]
	suffix <- sub(paste0("^[^", sep, "]*"), "", code)
	if (length(word) == 1 && !is.na(word)) return(paste0(word, suffix)) else return(code)
}


# 🚩 Time-to-event outcomes
# Convert date storage types without treating factor levels as days since 1970.
# YGB coding 819 values are markers, not observed calendar event dates.  Their
# original values remain in the source tables; counts retain the disease evidence.
.phenotype_date <- function(x, special_to_na = FALSE) {
	if (is.factor(x)) x <- as.character(x)
	if (inherits(x, "Date") || inherits(x, "POSIXt")) {
		y <- as.Date(x)
	} else if (is.numeric(x)) {
		y <- as.Date(as.numeric(x), origin = "1970-01-01")
	} else {
		x <- trimws(as.character(x))
		y <- suppressWarnings(as.Date(x, format = "%Y-%m-%d"))
	}
	y[!is.finite(as.numeric(y))] <- as.Date(NA)
	if (isTRUE(special_to_na)) y[y %in% as.Date(c("1900-01-01", "1901-01-01",
		"1902-02-02", "1903-03-03", "1909-09-09", "2037-07-07"))] <- as.Date(NA)
	y
}

# Time-to-event helper.
#
# In addition to the baseline-relative variables, `bi2e` records attained age
# at diagnosis/censoring (birth -> event/censor).  It is intended for a Cox
# model with delayed entry at the participant's baseline age, for example
# Surv(age_at_baseline, bi2e, Yt2e).  It does *not* imply that an omic value
# measured in adulthood was observed, or can be projected, at birth.
t2e <- function(dat, domain, Y_date, birth_date, date_attend, date_lost, date_death,
			date_end = date_follow_end, prefix = NA, time_unit = "year", include_r2e = TRUE) {
	n <- nrow(dat)
	getdate <- function(x, required = FALSE) {
		if(inherits(x, "Date")) {
			if(length(x) == 1L) return(rep(.phenotype_date(x), n))
			if(length(x) != n) stop("Date vector length mismatch")
			return(.phenotype_date(x))
		}
		if (isTRUE(required) && is.character(x) && length(x) == 1L && !is.na(x) && !x %in% names(dat))
			stop("Missing required date column: ", x, call. = FALSE)
		if(is.null(x) || length(x) != 1L || is.na(x) || !x %in% names(dat)) return(rep(as.Date(NA), n))
		.phenotype_date(dat[[x]])
	}
	ba <- getdate(date_attend, required = TRUE);bd <- getdate(birth_date);yd <- getdate(Y_date, required = TRUE)
	yd_clean <- .phenotype_date(yd, special_to_na = TRUE)
	invalid_event <- (!is.na(yd) & is.na(yd_clean)) | (!is.na(yd_clean) & !is.na(bd) & yd_clean < bd)
	yd <- yd_clean;yd[invalid_event] <- as.Date(NA)
	lost <- getdate(date_lost);dead <- getdate(date_death)
	end <- .phenotype_date(date_end);if(length(end) == 1L)end <- rep(end, n)
	if(length(end) != n || anyNA(end))stop("Administrative end date must be valid", call. = FALSE)
	censor <- pmin(lost, dead, end, na.rm = TRUE)
	valid <- !is.na(ba) & !is.na(censor) & censor >= ba & (is.na(bd) | ba >= bd)
	# Same-day diagnosis is baseline disease (never an incident non-case).
	prevalent <- !is.na(yd) & !is.na(ba) & yd <= ba
	incident <- valid & !is.na(yd) & yd > ba & yd <= censor
	beyond <- valid & !is.na(yd) & yd > censor
	dirty <- invalid_event
	# Infer evidence from the selected source and trait, in addition to any
	# explicitly requested domain/legacy count column.
	if (is.character(Y_date) && length(Y_date) == 1L && !is.na(Y_date) && startsWith(Y_date, "fod_")) {
		count_col <- sub("^fod_", "cnt_", Y_date)
		if (count_col %in% names(dat)) {
			evidence <- suppressWarnings(as.numeric(as.character(dat[[count_col]])))
			dirty <- dirty | (is.na(yd) & !is.na(evidence) & evidence > 0)
		}
	}
	if(!is.null(domain) && length(domain) == 1L && !is.na(domain)) {
		dv <- if(domain %in% names(dat))domain else paste0("icd10Ct_", domain)
		if(dv %in% names(dat)) {
			zz <- dat[[dv]]
			if (is.factor(zz)) zz <- as.character(zz)
			evidence <- if(inherits(zz, "Date"))!is.na(zz) else suppressWarnings(as.numeric(zz)) > 0
			dirty <- dirty | (is.na(yd) & !is.na(evidence) & evidence)
		}
	}
	yt <- ifelse(valid & !prevalent & !dirty, as.numeric(incident), NA_real_)
	yr <- ifelse(valid & !dirty & !incident, as.numeric(prevalent), NA_real_)
	stopdate <- censor;stopdate[incident] <- yd[incident]
	forward <- ifelse(!is.na(yt), as.numeric(stopdate - ba), NA_real_)
	# Backward clock remains descriptive; non-cases' r2e equals baseline age.
	if (include_r2e)
		reverse <- ifelse(!is.na(yr), ifelse(prevalent, as.numeric(ba - yd), as.numeric(ba - bd)), NA_real_)
	signed <- ifelse(prevalent, as.numeric(yd - ba), ifelse(incident, forward, NA_real_))
	exitdate <- stopdate;exitdate[prevalent] <- yd[prevalent]
	ageexit <- ifelse((prevalent | !is.na(yt)) & !is.na(bd), as.numeric(exitdate - bd), NA_real_)
	divisor <- if(time_unit == "year")365.25 else if(time_unit %in% c("day", "days"))1 else
		stop("time_unit must be year or day", call. = FALSE)
	vals <- list(Yt2e = yt, Yr2e = yr, t2e = forward / divisor,
				b2e = signed / divisor, bi2e = ageexit / divisor)
	if (include_r2e) vals <- append(vals, list(r2e = reverse / divisor), after = 3L)
	else {
		r2e_name <- if(length(prefix) == 1L && !is.na(prefix)) paste0(prefix, ".r2e") else "r2e"
		dat[[r2e_name]] <- NULL
	}
	nm <- names(vals);if(length(prefix) == 1L && !is.na(prefix))nm <- paste0(prefix, ".", nm)
	dat[nm] <- vals
	attr(dat, "le8_outcome_audit") <- data.frame(metric = c("N", "prevalent_including_same_day",
		"same_day", "incident_within_followup", "diagnosis_after_censor", "invalid_followup", "unknown_date_with_disease_evidence", "special_or_before_birth_event_date"),
		value = c(n, sum(prevalent), sum(!is.na(yd) & !is.na(ba) & yd == ba), sum(incident),
			sum(beyond), sum(!valid), sum(dirty), sum(invalid_event)))
	dat
}

# ADuLT: single disease, no family history; requires an external population CIP.
# ADuLT for one phenotype at a time, without family history.
# Exact conditional means under Pedersen et al., Nat Commun 2023,
# doi:10.1038/s41467-023-41210-z (not a reciprocal-age approximation).
# This file does NOT estimate population cumulative incidence from YGB.
# Reference interface: LTFHPlus::estimate_liability(), documented v2.2.0.
# Patch version: 2026-09-06.1


# 🚩 Adult disease liability
adu_bool <- function(x, name = "option") {
	x <- toupper(trimws(as.character(x)))
	if (length(x) != 1L || is.na(x) || !x %in% c("TRUE", "FALSE", "T", "F", "1", "0", "YES", "NO"))
		stop(name, " must be TRUE or FALSE", call. = FALSE)
	x %in% c("TRUE", "T", "1", "YES")
}
adu_num <- function(x) {
	if (is.numeric(x)) return(as.numeric(x))
	suppressWarnings(as.numeric(as.character(x)))
}
adu_date <- function(x) {
	if (inherits(x, "Date")) return(as.Date(x))
	if (inherits(x, "POSIXt")) return(as.Date(x))
	if (is.numeric(x)) return(as.Date(x, origin = "1970-01-01"))
	# Reject malformed strings rather than interpreting an arbitrary numeric age as a date.
	z <- trimws(as.character(x))
	z[z %in% c("", "NA", ".")] <- NA_character_
	bad <- !is.na(z) & !grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", z)
	if (any(bad)) stop("Dates must be Date objects or ISO YYYY-MM-DD strings.", call. = FALSE)
	as.Date(z, format = "%Y-%m-%d")
}
adu_sex <- function(x) {
	z <- tolower(trimws(as.character(x)))
	z[z %in% c("female", "f")] <- "0"
	z[z %in% c("male", "m")] <- "1"
	z[z %in% c("", "na", ".")] <- NA_character_
	bad <- !is.na(z) & !z %in% c("0", "1", "all")
	if (any(bad)) stop("Sex must use 0=female, 1=male, or (CIP only) 'all'.", call. = FALSE)
	z
}
adu_read_table <- function(file) {
	if (!file.exists(file)) stop("Missing file: ", file, call. = FALSE)
	sep <- if (grepl("\\.csv$", file, ignore.case = TRUE)) "," else "\t"
	utils::read.table(file, header = TRUE, sep = sep, quote = "\"", comment.char = "",
				check.names = FALSE, stringsAsFactors = FALSE,
				colClasses = "character", na.strings = c("NA", ""))
}

# Z = total liability ~ N(0,1), Var(G)=Cov(G,Z)=h2; E[G|Z]=h2*Z.
# Unfixed case: Z >= q; fixed case: Z=q; control: Z <= q.
# No family information and the same h2 for everyone in a trait are required.
adu_posterior <- function(status, cip, h2 = 0.5, case_mode = "unfixed", eps = 1e-5) {
	if (!case_mode %in% c("unfixed", "fixed")) stop("case_mode must be unfixed or fixed")
	if (length(h2) != 1L || !is.finite(h2) || h2 <= 0 || h2 > 1) stop("h2 must be in (0,1]")
	if (length(status) != length(cip)) stop("status/cip length mismatch")
	if (!is.finite(eps) || eps <= 0 || eps >= 0.5) stop("eps must be in (0,0.5)")
	status <- adu_num(status); cip <- adu_num(cip)
	if (any(!is.na(status) & !status %in% 0:1)) stop("status must be 0, 1, or NA")
	if (any(!is.na(cip) & (!is.finite(cip) | cip < 0 | cip > 1))) stop("cip must be in [0,1] or NA")
	ok <- !is.na(status) & !is.na(cip)
	k <- pmin(1 - eps, pmax(eps, cip[ok]))
	# qnorm(lower.tail=FALSE) avoids subtracting very small CIP from 1.
	q <- stats::qnorm(k, lower.tail = FALSE)
	log_phi <- stats::dnorm(q, log = TRUE)
	z <- ifelse(status[ok] == 1,
				if (case_mode == "fixed") q else exp(log_phi - log(k)),
 - exp(log_phi - log1p( - k)))
	out <- rep(NA_real_, length(status)); out[ok] <- h2 * z
	out
}

# Derive all-cases + controls from the selected diagnosis source.
# Does not reuse Yt2e: that column intentionally excludes prevalent cases.
adu_observations <- function(dat, date_col, end_date,
			evidence_col = NULL, status_col = NULL,
			birth_col = "birth_date", attend_col = "date_attend",
			lost_col = "date_lost", death_col = "date_death") {
	n <- nrow(dat)
	if (!n) stop("No participants available for ADuLT")
	req <- c(date_col, birth_col, attend_col, lost_col, death_col, "sex")
	absent <- setdiff(req, names(dat))
	if (length(absent)) stop("Missing required columns: ", paste(absent, collapse = ", "), call. = FALSE)
	bd <- adu_date(dat[[birth_col]]); ba <- adu_date(dat[[attend_col]])
	dx <- adu_date(dat[[date_col]]); lost <- adu_date(dat[[lost_col]])
	dead <- adu_date(dat[[death_col]]); end <- adu_date(end_date)
	if (length(end) == 1L) end <- rep(end, n)
	if (length(end) != n || anyNA(end)) stop("Administrative end date must be valid")
	# Same YGB censoring rule as the existing t2e() helper.
	censor <- pmin(lost, dead, end, na.rm = TRUE)
	sex <- adu_sex(dat$sex)
	evidence <- rep(FALSE, n)
	evidence_used <- character()
	if (!is.null(evidence_col) && length(evidence_col) == 1L && !is.na(evidence_col) && nzchar(evidence_col)) {
		if (evidence_col %in% names(dat)) {
			ev <- adu_num(dat[[evidence_col]])
			evidence <- evidence | (!is.na(ev) & ev > 0)
			evidence_used <- c(evidence_used, evidence_col)
		} else {
			warning("No ", evidence_col, "; undated cases cannot be detected from that count column.", call. = FALSE)
		}
	}
	# Only specify a source-matched disease status column; never a broad CVD indicator.
	if (!is.null(status_col) && length(status_col) == 1L && !is.na(status_col) && nzchar(status_col)) {
		if (!status_col %in% names(dat)) stop("Missing explicitly configured status_col: ", status_col)
		ev <- adu_num(dat[[status_col]])
		if (any(!is.na(ev) & !ev %in% 0:1)) stop("Configured status column is not 0/1: ", status_col)
		evidence <- evidence | (!is.na(ev) & ev == 1)
		evidence_used <- c(evidence_used, status_col)
	}
	reason <- rep("ok", n)
	mark <- function(bad, label) {
		take <- !is.na(bad) & bad & reason == "ok"
		reason[take] <<- label
	}
	mark(is.na(bd) | is.na(ba), "missing_birth_or_attendance")
	mark(is.na(censor) | censor < ba | ba <= bd, "invalid_observation_window")
	mark(!is.na(dx) & dx <= bd, "diagnosis_at_or_before_birth")
	mark(is.na(dx) & evidence, "disease_evidence_but_no_date")
	mark(is.na(sex) | !sex %in% c("0", "1"), "missing_sex")
	event <- !is.na(dx) & dx <= censor
	age <- as.numeric(censor - bd) / 365.25
	age[event] <- as.numeric(dx[event] - bd[event]) / 365.25
	mark(!is.finite(age) | age <= 0 | age > 120, "invalid_age")
	status <- as.integer(event); status[reason != "ok"] <- NA_integer_
	age[reason != "ok"] <- NA_real_
	data.frame(status = status, age = age, sex = sex,
				birth_year = as.integer(format(bd, "%Y")),
				prevalent = event & !is.na(ba) & dx <= ba,
				diagnosis_after_censor = !is.na(dx) & dx > censor,
				reason = reason, stringsAsFactors = FALSE,
				evidence_columns = paste(evidence_used, collapse = ";"))
}

# Explicit opt-in provisional calibration from the selected YGB cohort.
# Retrospective age-from-birth histories include prevalent cases. This cannot
# correct survival to recruitment, healthy-volunteer selection or incomplete
# pre-recruitment diagnoses, and is NOT a population lifetime-risk estimate.
adu_cohort_cip <- function(dat, trait, end_date, file, audit_dir,
			input_source = "all.rds; White GWAS cohort") {
	if (file.exists(file)) stop("CIP already exists; refusing to replace it: ", file)
	ob <- adu_observations(dat, paste0("fod_icd10_", trait), end_date,
				evidence_col = paste0("cnt_icd10_", trait))
	death <- adu_date(dat$date_death)
	censor <- pmin(adu_date(dat$date_lost), death, adu_date(end_date), na.rm = TRUE)
	competing <- !is.na(death) & death == censor & !is.na(ob$status) & ob$status == 0
	curves <- list(); counts <- list()
	for (sx in c("0", "1")) {
		ii <- which(ob$sex == sx & !is.na(ob$status))
		if (!length(ii)) stop("No usable observations for sex ", sx)
		times <- sort(unique(ob$age[ii]))
		group <- match(ob$age[ii], times)
		exits <- tabulate(group, length(times))
		cases <- tabulate(group[ob$status[ii] == 1], length(times))
		deaths <- tabulate(group[competing[ii]], length(times))
		risk <- length(ii) - c(0, head(cumsum(exits), - 1))
		survival <- cumprod(1 - (cases + deaths) / risk)
		cif <- cumsum(c(1, head(survival, - 1)) * cases / risk)
		keep <- cases > 0 | seq_along(times) == length(times)
		curves[[sx]] <- data.frame(trait = trait, sex = sx,
			age = c(0, times[keep]), cip = c(0, cif[keep]),
			source = paste("YGB_EMPIRICAL_PROVISIONAL", input_source,
				"retrospective birth-age Aalen-Johansen; death competing; selected survivors; pipeline testing only", sep = "; "),
			interpolation = "constant")
		counts[[sx]] <- data.frame(sex = sx, eligible = length(ii),
			cases = sum(cases), competing_deaths = sum(deaths),
			max_age = max(times), final_cip = tail(cif, 1))
	}
	result <- do.call(rbind, curves)
	dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
	dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)
	write.table(result, file, sep = "\t", quote = FALSE, row.names = FALSE)
	write.table(do.call(rbind, counts), file.path(audit_dir, paste0(basename(file), ".qc.tsv")),
		sep = "\t", quote = FALSE, row.names = FALSE)
	writeLines(c(paste("Created:", Sys.time()), paste("Input:", input_source),
		paste("Administrative censor:", end_date),
		"PROVISIONAL: cohort-derived calibration for pipeline testing, not population CIP.",
		"All eligible participants are retrospectively treated as at risk from birth.",
		"Recruitment survivor bias, healthy-volunteer selection, historical underascertainment and birth-cohort effects remain.",
		"CAD on/before censor is the event; otherwise death at censor is competing; loss/admin end is censored.",
		"Same-day CAD/death counts as CAD. Invalid/undated disease observations are excluded.",
		"Replace with externally validated age-specific cumulative incidence for inference.",
		"Required columns: trait sex age cip source; sex 0=female, 1=male; cip in [0,1].",
		"Optional interpolation=constant preserves this empirical step curve; absent means linear interpolation.",
		"After replacing CIP, regenerate ygb.phe and rerun both REGENIE stages for .adu."),
		file.path(audit_dir, paste0(basename(file), ".provenance.txt")))
	invisible(result)
}

# Interpolation in AGE only, within an explicitly selected curve.
# No extrapolation, no inferred birth cohorts, no empirical YGB prevalence fallback.
adu_lookup_cip <- function(cip_table, trait, obs) {
	req <- c("trait", "sex", "age", "cip", "source")
	if (length(setdiff(req, names(cip_table)))) stop("CIP file requires: ", paste(req, collapse = ", "))
	zz <- cip_table[!is.na(cip_table$trait) & cip_table$trait == trait, , drop = FALSE]
	if (!nrow(zz)) stop("No CIP curve for trait '", trait, "'.")
	zz$sex <- adu_sex(zz$sex); zz$age <- adu_num(zz$age); zz$cip <- adu_num(zz$cip)
	if (anyNA(zz[c("sex", "age", "cip", "source")]) ||
			any(!is.finite(zz$age) | zz$age < 0 | zz$age > 120) ||
			any(!is.finite(zz$cip) | zz$cip < 0 | zz$cip > 1)) stop("Invalid CIP entries for ", trait)
	if (any(!nzchar(trimws(zz$source)) | grepl("TODO|TO_FILL|SYNTHETIC|EXAMPLE", zz$source, ignore.case = TRUE)))
		stop("Supply a real population CIP source; templates/synthetic curves are not analysis input.")
	if (any(grepl("YGB_EMPIRICAL_PROVISIONAL", zz$source, fixed = TRUE)))
		warning(trait, ": using provisional YGB cohort CIP for pipeline testing; replace for population-calibrated inference.", call. = FALSE)
	if (any(zz$sex == "all") && any(zz$sex != "all")) stop("Do not mix pooled and sex-specific CIP curves for ", trait)
	if (all(zz$sex == "all")) warning(trait, ": pooled CIP; sex-specific calibration is unavailable.", call. = FALSE)
	has_birth <- "birth_year" %in% names(zz) && any(!is.na(zz$birth_year) & nzchar(zz$birth_year))
	if (has_birth) {
		zz$birth_year <- adu_num(zz$birth_year)
		if (anyNA(zz$birth_year) || any(zz$birth_year != floor(zz$birth_year))) stop("CIP birth_year must be complete integer years")
	} else {
		warning(trait, ": CIP is not stratified by birth year; cohort effects remain unmodelled in Y.", call. = FALSE)
	}
	key <- if (has_birth) paste(zz$sex, zz$birth_year, sep = "|") else zz$sex
	s <- if (all(zz$sex == "all")) rep("all", nrow(obs)) else obs$sex
	query_key <- if (has_birth) paste(s, obs$birth_year, sep = "|") else s
	good <- !is.na(obs$status) & is.finite(obs$age)
	needed <- unique(query_key[good])
	missing_keys <- setdiff(needed, unique(key))
	if (length(missing_keys)) stop("CIP missing strata for ", trait, ": ", paste(head(missing_keys, 12), collapse = ", "))
	ans <- rep(NA_real_, nrow(obs))
	for (ky in unique(key)) {
		z <- zz[key == ky, , drop = FALSE]; z <- z[order(z$age), , drop = FALSE]
		if (nrow(z) < 2 || anyDuplicated(z$age)) stop("CIP needs >=2 unique ages per stratum: ", trait, "/", ky)
		if (any(diff(z$cip) < 0)) stop("CIP must be non-decreasing: ", trait, "/", ky)
		if (diff(range(z$cip)) == 0) stop("CIP curve is constant; cannot encode onset age: ", trait, "/", ky)
		ii <- which(good & query_key == ky)
		if (!length(ii)) next
		a <- obs$age[ii]
		# Text serialization can round an endpoint by a few floating-point ulps.
		if (any(a < min(z$age) - 1e-8 | a > max(z$age) + 1e-8))
			stop(sprintf("CIP age coverage insufficient for %s/%s: needed %.3f..%.3f, supplied %.3f..%.3f. No extrapolation performed.",
						trait, ky, min(a), max(a), min(z$age), max(z$age)))
		a <- pmax(min(z$age), pmin(max(z$age), a))
		interpolation <- if ("interpolation" %in% names(z)) unique(z$interpolation) else "linear"
		if (length(interpolation) != 1L || is.na(interpolation) || !interpolation %in% c("linear", "constant"))
			stop("CIP interpolation must be linear or constant for ", trait, "/", ky)
		ans[ii] <- stats::approx(z$age, z$cip, xout = a, method = interpolation,
					f = 0, ties = "ordered", rule = 1)$y
	}
	list(cip = ans, source = paste(unique(zz$source), collapse = "; "),
			 sex_stratified = !all(zz$sex == "all"), birth_stratified = has_birth)
}

# Main entry point used inside phe4gwas, BEFORE select() removes the dates.
ygb_add_adult <- function(dat, indir, outdir, end_date,
			default_traits = c("cvd_cad", "stroke_i", "stroke_o")) {
	if (!adu_bool(Sys.getenv("ADULT_ENABLE", "FALSE"), "ADULT_ENABLE")) return(dat)
	if (!nrow(dat)) stop("No participants after the existing White filter")
	if (all(c("FID", "IID") %in% names(dat)) &&
			(anyNA(dat$FID) || anyNA(dat$IID) || anyDuplicated(paste(dat$FID, dat$IID, sep = "|"))))
		stop("FID/IID must be non-missing and unique")
	traits_text <- Sys.getenv("ADULT_TRAITS", paste(default_traits, collapse = ","))
	traits <- unique(trimws(strsplit(traits_text, ",", fixed = TRUE)[[1]]))
	traits <- traits[nzchar(traits)]
	if (any(grepl("(_clinical|stroke_i_raw|(^|_)depress)$",traits)) || !length(traits) || any(!grepl("^[A-Za-z][A-Za-z0-9_.]*$", traits))) stop("Invalid ADULT_TRAITS")
	cip_file <- Sys.getenv("ADULT_CIP_FILE", file.path(indir, "common", "adu_cip.tsv"))
	config_file <- Sys.getenv("ADULT_TRAIT_FILE", "")
	case_mode <- tolower(Sys.getenv("ADULT_CASE_MODE", "unfixed"))
	if (!case_mode %in% c("unfixed", "fixed")) stop("ADULT_CASE_MODE must be unfixed or fixed")
	standardize <- adu_bool(Sys.getenv("ADULT_STANDARDIZE", "TRUE"), "ADULT_STANDARDIZE")
	eps <- adu_num(Sys.getenv("ADULT_MIN_CIP", "1e-5"))
	if (length(eps) != 1L || !is.finite(eps) || eps <= 0 || eps >= 0.5) stop("Invalid ADULT_MIN_CIP")
	cfg <- data.frame(trait = traits, date_col = paste0("fod_icd10_", traits),
				evidence_col = paste0("cnt_icd10_", traits), status_col = "",
				h2 = 0.5, stringsAsFactors = FALSE)
	if (nzchar(config_file)) {
		ov <- adu_read_table(config_file)
		if (!"trait" %in% names(ov) || anyNA(ov$trait) || anyDuplicated(ov$trait)) stop("Invalid trait configuration")
		if (length(setdiff(traits, ov$trait))) stop("Trait configuration must contain every ADULT_TRAITS entry")
		ov <- ov[match(traits, ov$trait), , drop = FALSE]
		for (nm in intersect(setdiff(names(cfg), "trait"), names(ov))) cfg[[nm]] <- ov[[nm]]
	}
    fields <- c(cfg$date_col,cfg$evidence_col,cfg$status_col)
    if (any(grepl("(_clinical|stroke_i_raw|(^|_)depress)([.]|$)",fields))) stop("Retired disease column in ADULT_TRAIT_FILE")
	cfg$h2 <- adu_num(cfg$h2)
	if (any(!is.finite(cfg$h2) | cfg$h2 <= 0 | cfg$h2 > 1)) stop("h2 must be in (0,1]")
	if (anyNA(cfg$date_col) || any(!nzchar(cfg$date_col))) stop("Missing date_col in trait configuration")
	dir.create(file.path(outdir, "adu"), recursive = TRUE, showWarnings = FALSE)
	audit_dir <- file.path(outdir, "adu")
	# Aggregate-only manifest: no participant IDs or participant-level dates.
	manifest <- cfg
	manifest$date_col_present <- cfg$date_col %in% names(dat)
	manifest$evidence_col_present <- !is.na(cfg$evidence_col) & cfg$evidence_col %in% names(dat)
	utils::write.table(manifest, file.path(audit_dir, "input_manifest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
	absent <- cfg$date_col[!manifest$date_col_present]
	if (length(absent)) stop("ADuLT stopped: missing diagnosis columns (not converted to controls): ", paste(absent, collapse = ", "))
	if (!file.exists(cip_file)) {
		template <- file.path(audit_dir, "adu_cip.template.tsv")
		writeLines("trait\tsex\tage\tcip\tsource", template)
		stop("ADuLT requires population cumulative incidence curves. Missing: ", cip_file,
				 "\nHeader template: ", template, "\nThe existing ygb.phe has NOT been overwritten.", call. = FALSE)
	}
	cip_table <- adu_read_table(cip_file)
	if (!nrow(cip_table)) stop("CIP file has no data; fill it from a documented population source.")
	new_values <- vector("list", length(traits)); names(new_values) <- paste0(traits, ".adu")
	qc <- vector("list", length(traits)); reasons <- vector("list", length(traits))
	for (j in seq_along(traits)) {
		tr <- traits[j]
		ob <- adu_observations(dat, cfg$date_col[j], end_date,
					evidence_col = cfg$evidence_col[j], status_col = cfg$status_col[j])
		cc <- adu_lookup_cip(cip_table, tr, ob)
		if (case_mode == "fixed" && (!cc$sex_stratified || !cc$birth_stratified))
			warning(tr, ": fixed-case mode used without sex AND birth-year-stratified CIP. Unfixed is recommended.", call. = FALSE)
		raw <- adu_posterior(ob$status, cc$cip, cfg$h2[j], case_mode, eps)
		nc <- sum(ob$status == 1L, na.rm = TRUE); nn <- sum(ob$status == 0L, na.rm = TRUE)
		if (!nc || !nn) stop(tr, ": no analysable cases or no controls; no ygb.phe written.")
		mu <- mean(raw, na.rm = TRUE); ss <- stats::sd(raw, na.rm = TRUE)
		if (!is.finite(ss) || ss <= 0) stop(tr, ": zero/non-finite ADuLT phenotype variance")
		new_values[[j]] <- if (standardize) (raw - mu) / ss else raw
		if (nc / (nc + nn) < 1 / 80)
			warning(tr, ": case fraction <1/80. ADuLT paper cautions about QT test calibration; inspect QQ and allele counts.", call. = FALSE)
		qs <- as.data.frame(table(ob$reason), stringsAsFactors = FALSE)
		names(qs) <- c("reason", "n"); qs$trait <- tr
		reasons[[j]] <- qs[, c("trait", "reason", "n")]
		qc[[j]] <- data.frame(trait = tr, output = paste0(tr, ".adu"), date_col = cfg$date_col[j],
					n = nrow(dat), cases = nc, controls = nn,
					prevalent_cases = sum(ob$prevalent & !is.na(raw), na.rm = TRUE),
					missing = sum(is.na(raw)), case_fraction = nc / (nc + nn),
					diagnosis_after_censor = sum(ob$diagnosis_after_censor, na.rm = TRUE),
					age_min = min(ob$age, na.rm = TRUE), age_max = max(ob$age, na.rm = TRUE),
					cip_clipped = sum(!is.na(raw) & (cc$cip < eps | cc$cip > 1 - eps), na.rm = TRUE),
					case_mode = case_mode, h2 = cfg$h2[j], standardized = standardize,
					raw_mean = mu, raw_sd = ss, source = cc$source,
					cip_sex_stratified = cc$sex_stratified,
					cip_birth_year_stratified = cc$birth_stratified,
					evidence_columns = ob$evidence_columns[1], stringsAsFactors = FALSE)
		message(sprintf("ADuLT %-16s: cases=%d (prevalent=%d), controls=%d, missing=%d",
						tr, nc, qc[[j]]$prevalent_cases, nn, sum(is.na(raw))))
	}
	# Add no columns until every requested trait succeeds. Never change t2e columns.
	for (nm in names(new_values)) dat[[nm]] <- new_values[[nm]]
	utils::write.table(do.call(rbind, qc), file.path(audit_dir, "phenotype_qc.tsv"), sep = "\t", quote = TRUE, row.names = FALSE, na = "NA")
	utils::write.table(do.call(rbind, reasons), file.path(audit_dir, "exclusion_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
	# The curve is aggregate reference information, not participant data.
	utils::write.table(cip_table, file.path(audit_dir, "cip_used.tsv"), sep = "\t", quote = TRUE, row.names = FALSE, na = "NA")
	version <- if (requireNamespace("LTFHPlus", quietly = TRUE)) as.character(utils::packageVersion("LTFHPlus")) else "not installed (closed form used)"
	writeLines(c("ADuLT engine: exact closed-form posterior mean, no family history",
					"Patch version: 2026-09-06.1", paste("LTFHPlus:", version),
					paste("CIP file:", normalizePath(cip_file, winslash = "/")),
					paste("CIP MD5:", unname(tools::md5sum(cip_file))),
					paste("Administrative end:", paste(unique(as.character(end_date)), collapse = ",")),
					"No genotype or PRS was used to construct Y. CIP comes from the recorded file; see source for provisional YGB calibration.",
					capture.output(sessionInfo())), file.path(audit_dir, "run_metadata.txt"))
	dat
}

# Shared disease dictionaries and version checks.
ygb_check_names <- function(x, origin) {
    bad <- grep("(_clinical|stroke_i_raw|(^|_)(depress|acd))([.]|$)|❌", x, value=TRUE)
    if (length(bad)) stop(origin, " contains retired phenotypes. Replace the common tables and rebuild YGB. First example: ",bad[1L],call.=FALSE)
    invisible(TRUE)
}
# One row per phenotype. The second column, not a fixed list in R, sets the panel.
ygb_read_icd10 <- function(path) {
    d <- read.delim(path, header=FALSE, sep="\t", quote="", fill=TRUE, colClasses="character",
                    comment.char="", check.names=FALSE, stringsAsFactors=FALSE)
    if (!nrow(d) || !ncol(d) %in% 2:3 || anyNA(d[1:2]) || any(d[[2L]] %in% c("depression","sle2")) ||
        any(!grepl("^[a-z][a-z0-9_]*$", d[[2L]])) || anyDuplicated(d[[2L]]) ||
        any(!nzchar(trimws(d[[1L]]))) || any(grepl("[[:space:]]",d[[1L]])))
        stop("Invalid or duplicate ICD-10 definitions in ",path,call.=FALSE)
    ygb_check_names(d[[2L]],path)
    label <- if (ncol(d)==3L) d[[3L]] else d[[2L]]
    empty <- is.na(label) | !nzchar(label)
    label[empty] <- d[[2L]][empty]
    patterns <- gsub(".", "", toupper(d[[1L]]), fixed=TRUE)
    for (pat in patterns) {
        if (grepl(paste0("^(?:",pat,")"),"",perl=TRUE)) stop("Empty ICD-10 match: ",pat)
    }
    data.frame(pattern=patterns,name=d[[2L]],label=label,stringsAsFactors=FALSE)
}
ygb_panel <- function(root) {
    d <- ygb_read_icd10(file.path(root,"common","icd10.lst"))
    required <- c("dementia","epilepsy","dm","ckd","t2dm","mdd","cvd_cad","cvd_htn","mi","stroke",
                  "stroke_i","stroke_ih","stroke_sh","sle")
    missing <- setdiff(required, d$name)
    if (length(missing)) stop("Missing core ICD-10 endpoints: ",paste(missing,collapse=", "),call.=FALSE)
    d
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
        ids <- ygb_panel(root)$name
        need <- unlist(lapply(c("fod","lod","cnt","cnt_undated"),function(k) paste0(k,"_icd10_",ids)))
        missing <- setdiff(need,names(x))
        if (length(missing)) stop("Incomplete ICD-10 data in ",origin,": ",missing[1L])
    }
    invisible(TRUE)
}

get_icd_fast <- function(ver, dat.code = NA, dat.date = NA, fn,
			save_aod_list = FALSE, save_aod_text = TRUE,
			normalize_dot = TRUE, verbose = TRUE) {
	if (!requireNamespace("data.table", quietly = TRUE)) stop("get_icd_fast() requires data.table.", call. = FALSE)
	DT <- data.table::as.data.table
	as_date_fast <- function(x) {
		.phenotype_date(x, special_to_na = TRUE)
	}
	clean_code_fast <- function(x) {
		x <- toupper(trimws(as.character(x)))
		x[x %in% c("", "NA", "NAN")] <- NA_character_
		if (isTRUE(normalize_dot)) x <- gsub("\\.", "", x)
		x
	}
	clean_pattern_fast <- function(x) {
		x <- toupper(trimws(as.character(x)))
		if (isTRUE(normalize_dot)) x <- gsub("\\.", "", x)
		x
	}
	wide_one <- function(ans, value, prefix, all_eids, all_traits, default = NA) {
		out <- data.table::data.table(eid = all_eids)
		if (nrow(ans) > 0 && value %in% names(ans)) {
			w <- data.table::dcast(ans, eid ~ trait, value.var = value)
			old <- setdiff(names(w), "eid")
			data.table::setnames(w, old, paste0(prefix, old))
			out <- merge(out, w, by = "eid", all.x = TRUE, sort = FALSE)
		}
		need <- paste0(prefix, all_traits)
		miss <- setdiff(need, names(out))
		for (cc in miss) out[[cc]] <- default
		out <- out[, c("eid", need), with = FALSE]
		out
	}

	if (!is.data.frame(dat.code)) dat.code <- readRDS(paste0(indir, "/Rdata/", ver, ".code0.rds"))
	if (!is.data.frame(dat.date)) dat.date <- readRDS(paste0(indir, "/Rdata/", ver, ".date0.rds"))
	code0 <- if (data.table::is.data.table(dat.code)) data.table::copy(dat.code) else DT(dat.code)
	date0 <- if (data.table::is.data.table(dat.date)) data.table::copy(dat.date) else DT(dat.date)
	if (!"eid" %in% names(code0) || !"eid" %in% names(date0))
		stop("Code and date tables must both contain eid.", call. = FALSE)
	if (anyDuplicated(names(code0)) || anyDuplicated(names(date0)))
		stop("Code/date column names must be unique.", call. = FALSE)
	code0[, eid := as.character(eid)]; date0[, eid := as.character(eid)]
	if (anyNA(code0$eid) || anyNA(date0$eid) || any(!nzchar(code0$eid)) || any(!nzchar(date0$eid)) ||
		anyDuplicated(code0$eid) || anyDuplicated(date0$eid))
		stop("Code/date tables require unique non-missing eid values.", call. = FALSE)
	stopifnot(identical(code0$eid, date0$eid))

	fn0 <- DT(fn)[, 1:2, with = FALSE]
	data.table::setnames(fn0, c("pattern", "trait"))
	fn0 <- fn0[!is.na(pattern) & nzchar(as.character(pattern)) & !is.na(trait) & nzchar(as.character(trait))]
	fn0[, `:=`(pattern = as.character(pattern), trait = as.character(trait))]
	fn0[, pattern_clean := clean_pattern_fast(pattern)]
	all_traits <- unique(fn0$trait)
	all_eids <- code0$eid
	make_aodtxt <- isTRUE(save_aod_text) || isTRUE(save_aod_list)

	if (isTRUE(verbose)) message("get_icd_fast(): ", ver, " | traits=", nrow(fn0), " | participants=", nrow(code0))
	if (!nrow(fn0)) return(as.data.frame(data.table::data.table(eid = all_eids)))

	code_cols <- setdiff(names(code0), "eid")
	date_cols <- setdiff(names(date0), "eid")
	if (length(code_cols) != length(date_cols))
		stop("Code/date slot counts differ; refusing to truncate events.", call. = FALSE)
	# In the saved code0/date0 tables the numeric suffix is the slot key.  Pair
	# by that key even if columns were reordered; never by a coincidental order.
	if (length(code_cols) && all(grepl("^i[0-9]+$", code_cols)) && all(grepl("^d[0-9]+$", date_cols))) {
		code_slot <- sub("^i", "", code_cols); date_slot <- sub("^d", "", date_cols)
		if (!setequal(code_slot, date_slot)) stop("Code/date slot identifiers differ.", call. = FALSE)
		date_cols <- date_cols[match(code_slot, date_slot)]
	}
	nslot <- length(code_cols)

	code_mat <- as.matrix(code0[, ..code_cols])
	idx <- which(!is.na(code_mat) & code_mat != "", arr.ind = TRUE)
	if (!nrow(idx)) {
		ans <- data.table::data.table(eid = character(), trait = character(), cnt = integer(), cnt_undated = integer(), fod = as.Date(character()), lod = as.Date(character()), aodtxt = character())
	} else {
		long <- data.table::data.table(eid = code0$eid[idx[, 1]], row_idx = idx[, 1], slot = idx[, 2], code = clean_code_fast(code_mat[idx]))
		rm(code_mat); gc(verbose = FALSE)
		long[, date := as.Date(NA)]
		for (j in seq_len(nslot)) {
			ii <- which(long$slot == j)
			if (length(ii)) data.table::set(long, i = ii, j = "date", value = as_date_fast(date0[[date_cols[j]]])[long$row_idx[ii]])
		}
		long[, row_idx := NULL]
		long <- long[!is.na(code) & nzchar(code)]
		if (isTRUE(verbose)) message("get_icd_fast(): ", ver, " | coded events=", format(nrow(long), big.mark = ","), " | dated events=", format(sum(!is.na(long$date)), big.mark = ","), " | unique codes=", length(unique(long$code)))

		if (!nrow(long)) {
			ans <- data.table::data.table(eid = character(), trait = character(), cnt = integer(), cnt_undated = integer(), fod = as.Date(character()), lod = as.Date(character()), aodtxt = character())
		} else {
			data.table::setkey(long, code)
			codes <- unique(long$code)
			hits_cnt <- vector("list", nrow(fn0))
			hits_date <- vector("list", nrow(fn0))
			for (i in seq_len(nrow(fn0))) {
				if (isTRUE(verbose) && (i == 1 || i == nrow(fn0) || i %% 25 == 0)) message("  ", ver, " trait ", i, "/", nrow(fn0), ": ", fn0$trait[i])
				# Match the same code-prefix policy as date-check; SRD codes are exact.
				pattern <- paste0("^(?:", fn0$pattern_clean[i], ")", if (ver == "srd") "$" else "")
				hit_codes <- codes[grepl(pattern, codes, perl = TRUE)]
				if (length(hit_codes)) {
					z <- long[data.table::data.table(code = hit_codes), on = "code", .(eid, slot, code, date), nomatch = 0L]
					if (nrow(z)) {
						z[, trait := fn0$trait[i]]
						hits_cnt[[i]] <- z[, .(eid, trait, slot, code, date)]
						zd <- z[!is.na(date)]
						if (nrow(zd)) hits_date[[i]] <- zd[, .(eid, trait, slot, code, date)]
					}
				}
			}
			hit_cnt <- data.table::rbindlist(hits_cnt, use.names = TRUE, fill = TRUE)
			hit_date <- data.table::rbindlist(hits_date, use.names = TRUE, fill = TRUE)

			if (nrow(hit_cnt)) {
				hit_cnt <- unique(hit_cnt, by = c("eid", "trait", "slot", "code"))
				ans_cnt <- hit_cnt[, .(cnt = .N, cnt_undated = sum(is.na(date))), by = .(eid, trait)]
			} else {
				ans_cnt <- data.table::data.table(eid = character(), trait = character(), cnt = integer(), cnt_undated = integer())
			}

			if (nrow(hit_date)) {
				hit_date <- unique(hit_date, by = c("eid", "trait", "slot", "code", "date"))
				ans_date <- hit_date[, .(
					fod = min(date, na.rm = TRUE),
					lod = max(date, na.rm = TRUE),
					aodtxt = if (isTRUE(make_aodtxt)) paste(format(sort(unique(date)), "%Y-%m-%d"), collapse = "|") else NA_character_
				), by = .(eid, trait)]
			} else {
				ans_date <- data.table::data.table(eid = character(), trait = character(), fod = as.Date(character()), lod = as.Date(character()), aodtxt = character())
			}

			ans <- merge(ans_cnt, ans_date, by = c("eid", "trait"), all = TRUE, sort = FALSE)
			ans[is.na(cnt), cnt := 0L]
		}
	}

	out <- data.table::data.table(eid = all_eids)
	out <- merge(out, wide_one(ans, "fod", paste0("fod_", ver, "_"), all_eids, all_traits, default = as.Date(NA)), by = "eid", all.x = TRUE, sort = FALSE)
	out <- merge(out, wide_one(ans, "lod", paste0("lod_", ver, "_"), all_eids, all_traits, default = as.Date(NA)), by = "eid", all.x = TRUE, sort = FALSE)
	out <- merge(out, wide_one(ans, "cnt", paste0("cnt_", ver, "_"), all_eids, all_traits, default = 0L), by = "eid", all.x = TRUE, sort = FALSE)
	out <- merge(out, wide_one(ans, "cnt_undated", paste0("cnt_undated_", ver, "_"), all_eids, all_traits, default = 0L), by = "eid", all.x = TRUE, sort = FALSE)
	cnt_cols <- c(paste0("cnt_", ver, "_", all_traits), paste0("cnt_undated_", ver, "_", all_traits))
	for (cc in cnt_cols) out[is.na(get(cc)), (cc) := 0L]

	if (isTRUE(make_aodtxt)) {
		aodtxt_wide <- wide_one(ans, "aodtxt", paste0("aodtxt_", ver, "_"), all_eids, all_traits, default = NA_character_)
		if (isTRUE(save_aod_text)) out <- merge(out, aodtxt_wide, by = "eid", all.x = TRUE, sort = FALSE)
		if (isTRUE(save_aod_list)) {
			# Optional list columns. Keep disabled by default because they greatly increase all.rds size.
			aodtxt_cols <- setdiff(names(aodtxt_wide), "eid")
			for (cc in aodtxt_cols) {
				newcc <- sub("^aodtxt_", "aod_", cc)
				out[[newcc]] <- I(lapply(aodtxt_wide[[cc]][match(out$eid, aodtxt_wide$eid)], function(x) {
					if (is.na(x) || !nzchar(x)) as.Date(character()) else as.Date(strsplit(x, "\\|", perl = TRUE)[[1]])
				}))
			}
		}
	}
	as.data.frame(out[match(all_eids, out$eid)])
}

# FOD helper.
get_fod <- function(dat.fod, dat.this, code.this, label.this) {
	new_col_name <- paste0("fod_ref_", label.this)
	if (new_col_name %in% names(dat.this)) return(dat.this)
	if (!is.data.frame(dat.fod)) dat.fod <- readRDS(file.path(Sys.getenv("YGB_PHE", os_path("DIR_YGB")), "Rdata/fod.date0.rds"))
	if (!"eid" %in% names(dat.fod) || !"eid" %in% names(dat.this) || anyNA(dat.fod$eid) ||
		anyNA(dat.this$eid) || anyDuplicated(dat.fod$eid) || anyDuplicated(dat.this$eid))
		stop("FOD tables require unique non-missing eid values.", call. = FALSE)
	# Match a complete field identifier, while allowing its instance/array suffix.
	field_ids <- sub("_.*$", "", names(dat.fod))
	target_cols <- names(dat.fod)[grepl(paste0("^(?:", code.this, ")$"), field_ids, perl = TRUE)]
	if (length(target_cols) == 0) { warning(paste("No columns found for pattern:", code.this)); return(dat.this) }
	subset_dates <- dat.fod[, target_cols, drop = FALSE]
	valid_dates <- lapply(subset_dates, .phenotype_date, special_to_na = TRUE)
	first <- do.call(pmin, c(valid_dates, na.rm = TRUE))
	ii <- match(as.character(dat.this$eid), as.character(dat.fod$eid))
	dat.this[[new_col_name]] <- first[ii]
	# Preserve coded-but-undated evidence when special values are removed.
	recorded <- lapply(subset_dates, function(x) !is.na(x) & nzchar(trimws(as.character(x))) & !as.character(x) %in% c("NA", "NaN"))
	counts <- Reduce(`+`, recorded)
	undated <- Reduce(`+`, Map(function(r, d) r & is.na(d), recorded, valid_dates))
	dat.this[[paste0("cnt_ref_", label.this)]] <- counts[ii]
	dat.this[[paste0("cnt_undated_ref_", label.this)]] <- undated[ii]
	dat.this
}


# 🚩 Relatedness filtering
rel_seek <- function(eid, cutoff = 0.0882, id1_col = "ID1", id2_col = "ID2", kin_col = "Kinship") {
	rel_file <- Sys.getenv("YGB_REL_FILE", unset = file.path(os_path("DIR_YGB"), "rap/raw/ygb_rel.dat"))
	rel <- read.table(rel_file, header = TRUE)
	rel_sub <- rel[rel[[kin_col]] > cutoff & rel[[id1_col]] %in% eid & rel[[id2_col]] %in% eid, c(id1_col, id2_col, kin_col)]
	rel_sub$rowid <- seq_len(nrow(rel_sub))
	work <- rel_sub[, c(id1_col, id2_col, "rowid")]; names(work) <- c("ID1", "ID2", "rowid")
	ids_all <- sort(unique(c(work$ID1, work$ID2))); n_ids <- length(ids_all)
	idx_all <- match(c(work$ID1, work$ID2), ids_all)
	deg <- tabulate(idx_all, nbins = n_ids)
	remove_ids <- vector("integer", 0L)
	removed_pairs <- rel_sub[0, c(id1_col, id2_col, kin_col)]
	removed_pairs$removed_id <- removed_pairs[[id1_col]][0]

	while (nrow(work) > 0L) { # Greedy loop: each step removes the ID with the most relatives.
		i_max <- which.max(deg)
		id_remove <- ids_all[i_max]
		rows <- work$ID1 == id_remove | work$ID2 == id_remove # Find all edges containing this ID.
		if (!any(rows)) {deg[i_max] <- 0L; next}
		rm_rowid <- work$rowid[rows]
		tmp <- rel_sub[match(rm_rowid, rel_sub$rowid), c(id1_col, id2_col, kin_col)]
		tmp$removed_id <- id_remove
		removed_pairs <- rbind(removed_pairs, tmp)
		partners <- ifelse(work$ID1[rows] == id_remove, work$ID2[rows], work$ID1[rows])
		tab_partners <- table(partners)
		idx_partners <- match(as.integer(names(tab_partners)), ids_all)
		deg[idx_partners] <- deg[idx_partners] - as.integer(tab_partners)
		deg[i_max] <- 0L # Zero out the degree for the removed ID.
		work <- work[!rows, , drop = FALSE] # Remove these edges from the working table.
		remove_ids <- c(remove_ids, id_remove) # Record the removed ID.
	}
	remove_ids <- unique(remove_ids)
	list(remove_ids = remove_ids, pairs_removed = removed_pairs)
}


# 🚩 Checked table joins
merge_check <- function(..., by = "eid", by.x = NULL, by.y = NULL,
			update_parent = TRUE, verbose = TRUE) {
	exprs <- as.list(substitute(list(...)))[ - 1]
	dots <- list(...)
	if (!length(dots)) stop("merge_check() needs at least one data frame or one list of data frames.", call. = FALSE)

	is_df_list <- length(dots) == 1L && is.list(dots[[1]]) && !is.data.frame(dots[[1]]) &&
		all(vapply(dots[[1]], is.data.frame, logical(1)))
	if (is_df_list) {
		dfs <- dots[[1]]
		nm <- names(dfs)
		if (is.null(nm) || any(!nzchar(nm))) nm <- paste0("dat", seq_along(dfs))
		names(dfs) <- nm
	} else {
		if (!all(vapply(dots, is.data.frame, logical(1)))) stop("merge_check() inputs must be data frames, or one list of data frames.", call. = FALSE)
		dfs <- dots
		nm <- names(dfs)
		ex_nm <- vapply(exprs, function(z) paste(deparse(z), collapse = ""), character(1))
		if (is.null(nm)) nm <- rep("", length(dfs))
		nm[!nzchar(nm)] <- ex_nm[!nzchar(nm)]
		nm[!nzchar(nm)] <- paste0("dat", which(!nzchar(nm)))
		names(dfs) <- nm
	}

	if (!is.null(by.x) || !is.null(by.y)) {
		if (length(dfs) != 2L) stop("merge_check(): by.x/by.y are supported only for two data frames.", call. = FALSE)
		if (is.null(by.x) || is.null(by.y)) stop("merge_check(): use both by.x and by.y, or use by only.", call. = FALSE)
		key_list <- list(as.character(by.x), as.character(by.y))
		key_label <- paste0("by.x=", paste(by.x, collapse = "+"), ", by.y=", paste(by.y, collapse = "+"))
	} else {
		key_list <- rep(list(as.character(by)), length(dfs))
		key_label <- paste(by, collapse = "+")
	}

	fmt <- function(x) {
		x <- unique(as.character(x))
		x <- x[nzchar(x)]
		if (!length(x)) return("")
		if (length(x) == 1L) return(x)
		if (length(x) == 2L) return(paste(x, collapse = " and "))
		paste0(paste(head(x, - 1), collapse = ", "), ", and ", tail(x, 1))
	}

	first_from <- setNames(character(0), character(0))
	seen_order <- character(0)
	drop_log <- list()
	log_i <- 0L

	for (i in seq_along(dfs)) {
		df <- as.data.frame(dfs[[i]], stringsAsFactors = FALSE, check.names = FALSE)
		keys <- key_list[[i]]
		missing_keys <- setdiff(keys, names(df))
		if (length(missing_keys)) stop("merge_check(): key column(s) missing in ", nm[i], ": ", paste(missing_keys, collapse = ", "), call. = FALSE)

		# Remove duplicated column names within the same data frame, keeping the first occurrence.
		internal_dup <- duplicated(names(df))
		if (any(internal_dup)) {
			dropped <- names(df)[internal_dup]
			log_i <- log_i + 1L
			drop_log[[log_i]] <- data.frame(
				variable = dropped,
				dropped_from = nm[i],
				kept_from = nm[i],
				reason = "duplicated_within_data_frame",
				stringsAsFactors = FALSE
			)
			df <- df[, !internal_dup, drop = FALSE]
		}

		# Remove variables that appeared in earlier data frames, except merge keys needed by base::merge().
		non_key <- setdiff(names(df), keys)
		dup_vars <- intersect(non_key, names(first_from))
		if (length(dup_vars)) {
			log_i <- log_i + 1L
			drop_log[[log_i]] <- data.frame(
				variable = dup_vars,
				dropped_from = nm[i],
				kept_from = unname(first_from[dup_vars]),
				reason = "duplicated_across_data_frames",
				stringsAsFactors = FALSE
			)
			df <- df[, !(names(df) %in% dup_vars), drop = FALSE]
		}

		new_vars <- setdiff(names(df), keys)
		new_vars <- setdiff(new_vars, names(first_from))
		if (length(new_vars)) {
			first_from[new_vars] <- nm[i]
			seen_order <- c(seen_order, new_vars)
		}
		dfs[[i]] <- df
	}

	report <- if (length(drop_log)) do.call(rbind, drop_log) else data.frame(variable = character(), dropped_from = character(), kept_from = character(), reason = character())
	attr(dfs, "merge_check_report") <- report

	if (verbose) {
		if (!nrow(report)) {
			message("merge_check(): all columns except the by column(s) are unique [", key_label, "].")
		} else {
			message("merge_check(): duplicated non-key columns detected [", key_label, "]; keeping the first occurrence.")

			# Across-data-frame duplicated variables.
			rep2 <- report[report$reason == "duplicated_across_data_frames", , drop = FALSE]
			if (nrow(rep2)) {
				for (v in unique(rep2$variable)) {
					rv <- rep2[rep2$variable == v, , drop = FALSE]
					kept <- rv$kept_from[1]
					dropped <- unique(rv$dropped_from)
					appeared <- unique(c(kept, dropped))
					message("  - ", v, " appeared in ", fmt(appeared), "; keeping ", v, " in ", kept, "; dropping ", v, " from ", fmt(dropped), ".")
				}
			}

			# Internal duplicated variables.
			rep1 <- report[report$reason == "duplicated_within_data_frame", , drop = FALSE]
			if (nrow(rep1)) {
				for (ii in seq_len(nrow(rep1))) {
					message("  - ", rep1$variable[ii], " appeared more than once in ", rep1$dropped_from[ii], "; keeping the first ", rep1$variable[ii], " in ", rep1$kept_from[ii], ".")
				}
			}
		}
	}

	if (isTRUE(update_parent)) {
		penv <- parent.frame()
		for (i in seq_along(dfs)) {
			obj <- nm[i]
			if (nzchar(obj) && make.names(obj) == obj) assign(obj, dfs[[i]], envir = penv)
		}
	}

	return(dfs)
}


# 🚩 Genomic locus collapse
# Distance-only loci: strongest remaining SNP first; fixed maximum width.
# Already assigned windows clip new windows so all loci remain non-overlapping.
# POS is 1-based; returned BED start/end are 0-based, half-open.
loci_collapse <- function(file, collapse_size = "1Mb", CHR = "Chr", POS = "bp",
			P = "pJ", SNP = "SNP", output = NULL) {
	size <- function(x) {
		if (is.numeric(x) && length(x) == 1L) return(x)
		m <- regmatches(tolower(x), regexec("^([0-9.]+)\\s*(bp|kb|mb)?$", tolower(x)))[[1]]
		if (!length(m)) stop("collapse_size must be bp, kb or Mb")
		as.numeric(m[2]) * switch(m[3], kb = 1000, mb = 1000000, 1)
	}
	width <- size(collapse_size)
	if (length(width) != 1L || !is.finite(width) || width < 1 || width != floor(width)) stop("Invalid collapse_size")
	d <- if (is.data.frame(file)) file else read.table(file, header = TRUE, sep = "", quote = "", comment.char = "", stringsAsFactors = FALSE, check.names = FALSE)
	if (!nrow(d) || !all(c(CHR, POS, P, SNP) %in% names(d))) stop("Empty input or missing CHR/POS/P/SNP columns")
	chr <- toupper(sub("^chr", "", as.character(d[[CHR]]), ignore.case = TRUE)); chr[chr == "23"] <- "X";chr[chr == "24"] <- "Y";chr[chr == "MT"] <- "M"
	pos <- suppressWarnings(as.numeric(d[[POS]])); p <- suppressWarnings(as.numeric(d[[P]])); snp <- as.character(d[[SNP]])
	bad <- !chr %in% c(as.character(1:22), "X", "Y", "M") | !is.finite(pos) | pos < 1 | pos != floor(pos) | !is.finite(p) | p < 0 | p > 1 | is.na(snp) | !nzchar(snp)
	bad <- bad | toupper(snp) %in% c("NA", "NAN", ".")
	for(i in which(!bad & grepl(":", snp))) {
		m <- regmatches(snp[i], regexec("^(?:chr)?([^:]+):([0-9]+):([ACGT]+):([ACGT]+)$", snp[i], ignore.case = TRUE, perl = TRUE))[[1]]
		if(!length(m)) {bad[i] <- TRUE;next}
		id_chr <- toupper(m[2]);if(id_chr == "23")id_chr <- "X"
		if(id_chr != chr[i] || as.numeric(m[3]) != pos[i])bad[i] <- TRUE
	}
	source_rows <- seq_len(nrow(d))
	if(any(bad)) {
		for(i in which(bad))cat(sprintf("[loci_collapse] SKIP input_row=%d SNP=%s reason=invalid_record_or_coordinate_conflict\n", i, snp[i]))
		source_rows <- source_rows[!bad];d <- d[!bad, , drop = FALSE]
		chr <- chr[!bad];pos <- pos[!bad];p <- p[!bad];snp <- snp[!bad]
	}
	if(!nrow(d))stop("No valid SNP records remain")
	log_p <- log(p)
	# COJO rounds extremely small joint P values to zero. Recover their ordering
	# from the joint Wald statistic, without changing the reported P column.
	if(P == "pJ" && all(c("bJ", "bJ_se") %in% names(d))) {
		beta <- suppressWarnings(as.numeric(d$bJ));se <- suppressWarnings(as.numeric(d$bJ_se))
		use <- p == 0 & is.finite(beta) & is.finite(se) & se > 0
		log_p[use] <- log(2) + stats::pnorm( - abs(beta[use] / se[use]), log.p = TRUE)
	}
	z <- data.frame(row = seq_len(nrow(d)), chr = chr, pos = pos, p = p, log_p = log_p, snp = snp, start = pmax(0, pos - 1 - floor(width / 2)), end = pos - 1 - floor(width / 2) + width)
	z <- z[order(match(z$chr, c(as.character(1:22), "X", "Y", "M")), z$pos, z$p, z$snp, z$row), ]
	group <- integer(nrow(z));g <- 0L;windows <- list()
	for(i in order(z$log_p, z$pos, z$snp, z$row)) {
		if(group[i] != 0L) next
		lo <- z$start[i];hi <- z$end[i]
		for(w in windows) if(w$chr == z$chr[i]) {
			if(w$end < z$pos[i]) lo <- max(lo, w$end)
			if(w$start >= z$pos[i]) hi <- min(hi, w$start)
		}
		take <- which(group == 0L & z$chr == z$chr[i] & z$pos > lo & z$pos <= hi)
		g <- g + 1L;group[take] <- g
		windows[[g]] <- data.frame(chr = z$chr[i], start = lo, end = hi, lead_snp = z$snp[i],
			lead_pos = z$pos[i], lead_p = z$p[i], lead_log_p = z$log_p[i], n_snps = length(take), old_group = g)
	}
	loci <- do.call(rbind, windows)
	loci <- loci[order(match(loci$chr, c(as.character(1:22), "X", "Y", "M")), loci$start), ]
	loci$locus_id <- sprintf("cojo_%04d", seq_len(nrow(loci)))
	z$locus_id <- loci$locus_id[match(group, loci$old_group)]
	loci$old_group <- NULL
	rownames(loci) <- NULL
	members <- cbind(data.frame(input_row = source_rows[z$row], locus_id = z$locus_id), d[z$row, , drop = FALSE]);rownames(members) <- NULL
	if(!is.null(output)) {
		dir.create(output, recursive = TRUE, showWarnings = FALSE)
		write.table(loci, file.path(output, "collapsed.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
		write.table(loci[, c("chr", "start", "end", "lead_snp")], file.path(output, "collapsed.bed"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
		write.table(members, file.path(output, "members.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
	}
	list(loci = loci, members = members, collapse_size = width, p_column = P)
}
