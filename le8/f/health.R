le8_rebuild_baseline <- function(dat, audit_dir = NULL) {
	x <- le8_attach_baseline_medication(as.data.frame(dat)) ; n <- nrow(x)
	getnum <- function(v) if (v %in% names(x)) suppressWarnings(as.numeric(as.character(x[[v]]))) else rep(NA_real_, n)
	dt <- function(z) .phenotype_date(z, special_to_na=TRUE)
	if (!"date_attend" %in% names(x)) stop("Baseline date_attend is required")
	baseline <- dt(x$date_attend)
	old_names <- intersect(c("drug.lipid", "drug.dm", "drug.htn", "dm.yes", "htn.yes", "nonhdl.pts", "hba1c.pts", "bp.pts"), names(x))
	old <- x[, old_names, drop = FALSE]
	mapfile <- Sys.getenv("LE8_BASELINE_MAP", "")
	if (nzchar(mapfile)) {
		m <- read.csv(mapfile, stringsAsFactors = FALSE)
		if (!all(c("canonical", "column", "unit") %in% names(m)) || anyDuplicated(m$canonical)) stop("Invalid baseline map")
		if (any(!m$column %in% names(x))) stop("Baseline mapping refers to missing columns")
		expected <- c(bmi = "kg/m2", bb_TC = "mmol/L", bb_HDL = "mmol/L", bb_HBA1C = "mmol/mol", sbp = "mmHg", dbp = "mmHg")
		if (any(!m$canonical %in% names(expected)) || any(m$unit != expected[m$canonical])) stop("Convert baseline units before mapping")
		for (j in seq_len(nrow(m))) x[[m$canonical[j]]] <- x[[m$column[j]]]
	}
	med_info <- le8_baseline_med_values(x)
	meds <- med_info$values
	medcols <- med_info$columns
	for (v in colnames(meds)) x[[v]] <- meds[, v]
	baseline_diagnosis <- function(suffix) {
		cc <- grep(paste0("^fod_(srd|icd10|icd9|gp|ref)_", suffix, "$"), names(x), value = TRUE)
		hit <- rep(FALSE, n)
		for (v in cc) {
			d <- dt(x[[v]]) ; hit <- hit | (!is.na(d) & !is.na(baseline) & d <= baseline)
		}
		# No recorded diagnosis is not proof of absence; this indicator describes records.
		hit
	}
	if(!all(c("bb_TC","bb_HDL","bb_HBA1C","bmi") %in% names(x))) stop("Missing baseline measurements")
	x$nonhdl <- (getnum("bb_TC") - getnum("bb_HDL")) * 38.67
	x$nonhdl[!is.finite(x$nonhdl) | x$nonhdl < 0] <- NA_real_
	x$hba1c_ngsp <- getnum("bb_HBA1C") * .0915 + 2.15
	x$hba1c_ngsp[getnum("bb_HBA1C") <= 0] <- NA_real_
	for (v in c("sbp", "dbp")) {
		cc <- grep(paste0("^", v, "_.*_i0([_.]|$)"), names(x), value = TRUE)
		if (length(cc)) {
			z <- as.matrix(x[, cc, drop = FALSE]) ; storage.mode(z) <- "double" ; z[z <= 0] <- NA_real_
			x[[v]] <- rowMeans(z, na.rm = TRUE)
		}
		if (!v %in% names(x)) x[[v]] <- rep(NA_real_, n)
		x[[v]][!is.finite(x[[v]]) | x[[v]] <= 0] <- NA_real_
	}
	x$dm.yes <- ifelse(baseline_diagnosis("t2dm") | baseline_diagnosis("dm") | (getnum("dm.baseline") %in% 1) | x$drug.dm == 1 | x$hba1c_ngsp >= 6.5, 1, 0)
	# Unknown medication + no positive evidence remains unknown.
	x$htn.yes <- ifelse(baseline_diagnosis("cvd_htn") | x$drug.htn == 1, 1, 0)
	cutscore <- function(v, br, sc) as.numeric(as.character(cut(v, br, labels = sc, right = FALSE)))
	x$bmi[x$bmi <= 0 & !is.na(x$bmi)] <- NA_real_
	x$bmi.pts <- cutscore(getnum("bmi"), c(0, 25, 30, 35, 40, Inf), c(100, 70, 30, 15, 0))
	z <- cutscore(x$nonhdl, c(0, 130, 160, 190, 220, Inf), c(100, 60, 40, 20, 0))
	x$nonhdl.pts <- ifelse(z == 0, 0, pmax(z - 20 * x$drug.lipid, 0))
	h <- x$hba1c_ngsp
	x$hba1c.pts <- ifelse(x$dm.yes == 0 & h < 5.7, 100, ifelse(x$dm.yes == 0 & h < 6.5, 60,
		ifelse(h >= 6.5 | x$dm.yes == 1, cutscore(h, c(0, 7, 8, 9, 10, Inf), c(40, 30, 20, 10, 0)), NA_real_)
	))
	s <- x$sbp ; d <- x$dbp
	z <- ifelse(s >= 160 | d >= 100, 0, ifelse(s >= 140 | d >= 90, 25, ifelse(s >= 130 | d >= 80, 50, ifelse(s >= 120, 75, 100))))
	z[is.na(s) | is.na(d)] <- NA_real_
	x$bp.pts <- ifelse(z == 0, 0, pmax(z - 20 * x$drug.htn, 0))
	x$.le8_baseline_version <- LE8_BASELINE_VERSION
	audit <- do.call(rbind, lapply(old_names, function(v) {
		a <- as.character(old[[v]]) ; b <- as.character(x[[v]])
		data.frame(
			variable = v, N = n, changed = sum((is.na(a) != is.na(b)) | (!is.na(a) & !is.na(b) & a != b)),
			old_missing = sum(is.na(a)), new_missing = sum(is.na(b)), version = LE8_BASELINE_VERSION
		)
	}))
	if (is.null(audit)) audit <- data.frame(variable = character(), N = integer())
	attr(x, "baseline_audit") <- audit
    x
}

