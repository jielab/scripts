# Standalone fallback. Matched to 0f/pheno.R in a2830c7.
date_follow_end <- as.Date("2023-04-01")
vars.le8 <- c("diet.pts", "pa.pts", "smoke.pts", "bmi.pts", "nonhdl.pts", "hba1c.pts", "bp.pts", "sleep.pts")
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
get_fod <- function(dat.fod, dat.this, code.this, label.this) {
	new_col_name <- paste0("fod_ref_", label.this)
	if (new_col_name %in% names(dat.this)) return(dat.this)
	if (!is.data.frame(dat.fod)) stop("Expected a dated reference table")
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
