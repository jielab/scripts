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

# C1 associations, inherited-score helpers and the dedicated PGS analysis.
# LE8_C1_MODE=helpers loads PGS functions only; pgs/correlate execute one analysis.
.c1_mode <- Sys.getenv("LE8_C1_MODE", unset = if (identical(Sys.getenv("LE8_JOB"), "pgs_focus")) "pgs" else if (sys.nframe() == 0L || identical(Sys.getenv("LE8_JOB"), "c1_correlate")) "correlate" else "helpers")
if (!.c1_mode %in% c("helpers", "pgs", "correlate")) stop("Unknown LE8_C1_MODE: ", .c1_mode)

# C1 inherited-score scan utilities.
#
# A COJO PGS is fixed at conception, but it is not the biomarker concentration
# "measured at birth".  These functions therefore keep PGS and adult measured
# omics in parallel columns and never substitute one for the other.

C1_PGS_SCAN_VERSION <- "2026-09-21.full-scan-provenance"

# c1 pgs helpers
# c1.correlate.R
# Statistical primitives for measured / biomarker-PGS comparisons.
# No individual records are exported. G is captured genetic prediction; R is
# the remainder, not an environmental, lifestyle, or disease-consequence fraction.
PGS_FOCUS_VERSION <- "2026-09-21.matched-locus-v1"
pgs_num <- function(key, default) {
	x <- suppressWarnings(as.numeric(Sys.getenv(key, as.character(default)))) ; if (length(x) != 1L || is.na(x)) stop("Invalid ", key) ; x
}
pgs_csv <- function(key, default = "") unique(Filter(nzchar, trimws(strsplit(Sys.getenv(key, default), ",", fixed = TRUE)[[1]])))
pgs_bind <- function(x) as.data.frame(data.table::rbindlist(x, fill = TRUE, use.names = TRUE))
pgs_hash <- function(x) {
	f <- tempfile() ; on.exit(unlink(f)) ; saveRDS(x, f, compress = FALSE, version = 2) ; unname(tools::md5sum(f))
}
pgs_stamp <- function(files) {
	files <- sort(unique(files[!is.na(files) & nzchar(files)])) ; data.frame(file = files, size = file.info(files)$size, mtime = as.numeric(file.info(files)$mtime))
}
pgs_ids <- function(d, label) {
	if (!"eid" %in% names(d)) stop(label, " lacks eid")
	d$eid <- as.character(d$eid)
	if (anyNA(d$eid) || any(!nzchar(d$eid)) || anyDuplicated(d$eid)) stop(label, " has missing/duplicate eid")
	d
}
pgs_complete <- function(d, cols) {
	if (length(setdiff(cols, names(d)))) return(rep(FALSE, nrow(d)))
	ok <- complete.cases(d[, cols, drop = FALSE])
	for (v in cols) if (is.numeric(d[[v]])) ok <- ok & is.finite(d[[v]])
	ok
}
pgs_folds <- function(group, k = 5L, seed = 2026L) {
	group <- as.character(group) ; if (anyNA(group) || any(!nzchar(group))) stop("Missing PGS fold group")
	u <- sort(unique(group)) ; if (length(u) < k) stop("Too few independent fold groups")
	set.seed(seed) ; f <- sample(rep(seq_len(k), length.out = length(u))) ; f[match(group, u)]
}
pgs_classify <- function(bm, bg, qm, qg, alpha = .05) {
	out <- rep("Neither supported", length(bm)) ; valid <- is.finite(bm) & is.finite(bg) & is.finite(qm) & is.finite(qg)
	m <- is.finite(qm) & qm < alpha ; g <- is.finite(qg) & qg < alpha
	out[m & !g] <- "Measured only" ; out[g & !m] <- "PGS only"
	out[which(valid & m & g & bm * bg >= 0)] <- "Both supported: concordant"
	out[which(valid & m & g & bm * bg < 0)] <- "Both supported: opposite"
	out[!valid] <- "Unavailable comparison" ; out
}
pgs_adjust <- function(d, p = "p", groups = character(), out = "FDR") {
	if (!nrow(d) || !p %in% names(d)) return(d)
	key <- if (length(groups)) do.call(paste, c(d[groups], sep = "\r")) else rep("all", nrow(d))
	d[[out]] <- NA_real_
	for (g in unique(key)) {
		ii <- which(key == g) ; d[[out]][ii] <- p.adjust(d[[p]][ii], "BH")
	} ; d
}
pgs_cox <- function(d, xs, covars, fold = FALSE, min_events = pgs_num("PGS_MIN_EVENTS", 20)) {
	covars <- unique(setdiff(covars, xs)) ; need <- c(".time", ".event", xs, covars)
	empty <- data.frame(
		term = xs, beta = NA_real_, se = NA_real_, p = NA_real_, lo = NA_real_, hi = NA_real_,
		N = nrow(d), events = sum(d$.event == 1, na.rm = TRUE), status = "insufficient data", warning = "", dropped_constant_covariates = ""
	)
	result <- list(effects = empty, contrast = data.frame(), loglik = NA_real_, vcov = NULL)
	if (length(setdiff(need, names(d)))) {
		result$effects$status <- paste("missing covariates:", paste(setdiff(need, names(d)), collapse = ",")) ; return(result)
	}
	# Do not silently change the common sample between nested models.
	if (!all(pgs_complete(d, need)) || any(d$.time <= 0) || any(!d$.event %in% c(0, 1))) {
		result$effects$status <- "invalid common model sample" ; return(result)
	}
	if (nrow(d) < pgs_num("PGS_MIN_N", 200) || sum(d$.event) < min_events) return(result)
	if (any(vapply(d[xs], function(x) !is.finite(sd(x)) || sd(x) <= 1e-12, logical(1)))) {
		result$effects$status <- "constant exposure" ; return(result)
	}
	drop <- covars[vapply(d[covars], function(x) length(unique(x)) < 2L, logical(1))] ; covars <- setdiff(covars, drop)
	rhs <- paste(sprintf("`%s`", c(xs, covars)), collapse = " + ")
	if (fold && length(unique(d$.fold)) > 1) rhs <- paste(rhs, "strata(.fold)", sep = " + ")
	ff <- as.formula(paste("survival::Surv(.time,.event) ~", rhs)) ; environment(ff) <- environment()
	strata <- survival::strata ; warnings <- character()
	args <- list(
		formula = ff, data = d, ties = "efron", model = FALSE, x = FALSE, y = FALSE,
		control = survival::coxph.control(iter.max = 40)
	)
	if (".group" %in% names(d) && anyDuplicated(d$.group)) {
		args$cluster <- d$.group ; args$robust <- TRUE
	}
	fit <- tryCatch(withCallingHandlers(do.call(survival::coxph, args), warning = function(w) {
		warnings <<- c(warnings, conditionMessage(w)) ; invokeRestart("muffleWarning")
	}), error = function(e) e)
	if (inherits(fit, "error")) {
		result$effects$status <- paste("fit failed:", conditionMessage(fit)) ; return(result)
	}
	cc <- coef(fit) ; V <- vcov(fit) ; ii <- match(xs, names(cc)) ; b <- unname(cc[ii]) ; s <- sqrt(diag(V)[ii])
	valid <- is.finite(b) & is.finite(s) & s > 0
	if (any(grepl("infinite|converg", warnings, ignore.case = TRUE))) valid[] <- FALSE
	result$effects$beta <- ifelse(valid, b, NA_real_) ; result$effects$se <- ifelse(valid, s, NA_real_)
	result$effects$p <- ifelse(valid, 2 * pnorm( - abs(b / s)), NA_real_)
	result$effects$lo <- ifelse(valid, b - 1.96 * s, NA_real_) ; result$effects$hi <- ifelse(valid, b + 1.96 * s, NA_real_)
	result$effects$status <- ifelse(valid, "ok", "non-estimable or convergence warning")
	result$effects$warning <- paste(unique(warnings), collapse = "; ")
	result$effects$dropped_constant_covariates <- paste(drop, collapse = ";")
	result$loglik <- fit$loglik[2] ; result$vcov <- V
	if (all(c(".G", ".R") %in% xs) && all(valid)) {
		delta <- unname(cc[".G"] - cc[".R"]) ; v <- V[".G", ".G"] + V[".R", ".R"] - 2 * V[".G", ".R"]
		result$contrast <- data.frame(
			beta_difference = delta, se_difference = if (v > 0) sqrt(v) else NA_real_,
			covariance_GR = V[".G", ".R"], p = if (v > 0) 2 * pnorm( - abs(delta / sqrt(v))) else NA_real_,
			lo = if (v > 0) delta - 1.96 * sqrt(v) else NA_real_, hi = if (v > 0) delta + 1.96 * sqrt(v) else NA_real_,
			N = nrow(d), events = sum(d$.event), uncertainty = "Conditional on cross-fitted calibration; see refitted bootstrap"
		)
	}
	result
}
pgs_incident <- function(d, cols) d[pgs_complete(d, c(cols, ".time", ".event", ".prev")) &
	d$.prev %in% 0 & is.finite(d$.time) & d$.time > 0 & d$.event %in% c(0, 1), , drop = FALSE]
pgs_pair <- function(d, covars, feature, adjustment = "basic", scope = "existing_full") {
	z <- pgs_incident(d, c(".m", ".g", covars)) ; id <- pgs_hash(sort(z$eid))
	z$.M <- as.numeric(scale(z$.m)) ; z$.P <- as.numeric(scale(z$.g))
	fits <- list(measured = pgs_cox(z, ".M", covars), pgs = pgs_cox(z, ".P", covars), joint = pgs_cox(z, c(".M", ".P"), covars))
	rows <- lapply(names(fits), function(model) {
		a <- fits[[model]]$effects ; a$feature <- feature ; a$model <- model ; a$adjustment <- adjustment ; a$scope <- scope ; a$sample_hash <- id ; a$covariates <- paste(covars, collapse = ";") ; a$unit <- "log HR per own SD in the identical complete-case sample" ; a
	})
	a <- pgs_bind(rows) ; m <- fits$measured$effects ; g <- fits$pgs$effects ; j <- fits$joint$effects
	lr <- 2 * (fits$joint$loglik - fits$measured$loglik)
	s <- data.frame(feature, scope, adjustment,
		N = nrow(z), events = sum(z$.event), sample_hash = id,
		measured_beta = m$beta, measured_se = m$se, measured_p = m$p, pgs_beta = g$beta, pgs_se = g$se, pgs_p = g$p,
		measured_joint_beta = j$beta[match(".M", j$term)], pgs_joint_beta = j$beta[match(".P", j$term)],
		pgs_joint_p = j$p[match(".P", j$term)], pgs_increment_LRT_p = if (!anyDuplicated(z$.group) && is.finite(lr)) pchisq(max(0, lr), 1, lower.tail = FALSE) else NA_real_,
		LRT_status = if (anyDuplicated(z$.group)) "withheld for clustered observations; use robust joint Wald" else "iid partial-likelihood diagnostic",
		correlation = if (nrow(z) > 2 && all(is.finite(z$.M)) && all(is.finite(z$.P))) cor(z$.M, z$.P) else NA_real_,
		covariates = paste(covars, collapse = ";"), comparison = "identical people, follow-up and adjustment; own-SD associations, not MR"
	)
	list(effects = a, summary = s)
}
pgs_calibrate <- function(d, covars, k = 5L, seed = 2026L, diagnostics = TRUE) {
	d <- as.data.frame(d)
	if (!".group" %in% names(d)) d$.group <- d$eid
	if (anyNA(d$.group) || any(!nzchar(as.character(d$.group)))) stop("Missing PGS fold group")
	if (!".fold" %in% names(d)) d$.fold <- if (length(unique(d$.group)) < k)
		rep(NA_integer_, nrow(d)) else pgs_folds(d$.group, k, seed)
	for (nm in c(".M", ".G", ".R", ".pred", ".pred0")) d[[nm]] <- rep(NA_real_, nrow(d))
	reports <- list() ; ok <- pgs_complete(d, c(".m", ".g", covars))
	for (f in sort(unique(d$.fold))) {
		train <- d[d$.fold != f & d$.prev %in% 0 & ok, , drop = FALSE] ; ii <- which(d$.fold == f & ok)
		if (nrow(train) < 100 || !length(ii) || sd(train$.m) <= 1e-12 || sd(train$.g) <= 1e-12) next
		om <- mean(train$.m) ; os <- sd(train$.m) ; gm <- mean(train$.g) ; gs <- sd(train$.g)
		train$.y <- (train$.m - om) / os ; train$.p <- (train$.g - gm) / gs
		cv <- covars[vapply(train[covars], function(x) length(unique(x)) > 1, logical(1))]
		fit <- tryCatch(lm(reformulate(c(".p", cv), ".y"), train), error = function(e) NULL)
		fit0 <- if (diagnostics) tryCatch(lm(reformulate(if (length(cv)) cv else "1", ".y"), train), error = function(e) NULL) else NULL
		if (is.null(fit) || (diagnostics && is.null(fit0)) || !is.finite(coef(fit)[".p"])) next
		test <- d[ii, , drop = FALSE] ; test$.p <- (test$.g - gm) / gs ; b <- unname(coef(fit)[".p"])
		p <- if (diagnostics) tryCatch(as.numeric(predict(fit, test)), error = function(e) rep(NA_real_, nrow(test))) else rep(NA_real_, nrow(test))
		p0 <- if (diagnostics) tryCatch(as.numeric(predict(fit0, test)), error = function(e) rep(NA_real_, nrow(test))) else rep(NA_real_, nrow(test))
		d$.M[ii] <- (test$.m - om) / os ; d$.G[ii] <- b * test$.p ; d$.R[ii] <- d$.M[ii] - d$.G[ii]
		d$.pred[ii] <- p ; d$.pred0[ii] <- p0
		reports[[length(reports) + 1L]] <- data.frame(
			fold = f, N_train = nrow(train), N_test = length(ii), slope = b,
			omic_mean = om, omic_sd = os, pgs_mean = gm, pgs_sd = gs,
			calibration = "baseline disease-free training groups; future outcomes not used"
		)
	}
	ii <- d$.prev %in% 0 & pgs_complete(d, c(".M", ".pred", ".pred0"))
	mse0 <- sum((d$.M[ii] - d$.pred0[ii]) ^ 2) ; r2 <- if (mse0 > 0) 1 - sum((d$.M[ii] - d$.pred[ii]) ^ 2) / mse0 else NA_real_
	folds <- pgs_bind(reports)
	if (!nrow(folds)) folds <- data.frame(fold=integer(), N_train=integer(), N_test=integer(), slope=numeric(),
		omic_mean=numeric(), omic_sd=numeric(), pgs_mean=numeric(), pgs_sd=numeric(), calibration=character())
	b <- folds$slope
	audit <- data.frame(
		N_calibration = sum(ii), partial_R2 = r2,
		slope_mean = if (length(b)) mean(b) else NA_real_, slope_min = if (length(b)) min(b) else NA_real_, slope_max = if (length(b)) max(b) else NA_real_,
		orientation = if (!length(b)) "unavailable" else if (all(b > 0)) "positive in all folds" else if (all(b < 0)) "negative in all folds" else "unstable across folds",
		weak_capture = !is.finite(r2) || r2 < pgs_num("PGS_MIN_PARTIAL_R2", .005),
		identity_max_error = if (any(is.finite(d$.M))) max(abs(d$.M - d$.G - d$.R), na.rm = TRUE) else NA_real_,
		calibration_folds = length(b), unit = "training-fold whole-biomarker SD; G/R not separately standardized"
	)
	list(data = d, folds = folds, audit = audit)
}
pgs_component_models <- function(d, covars, feature, scope = "existing_full", landmark = 0, end = Inf) {
	z <- pgs_incident(d, c(".M", ".G", ".R", covars)) ; z <- z[z$.time > landmark, , drop = FALSE]
	z$.event <- as.integer(z$.event == 1 & z$.time <= end) ; z$.time <- pmin(z$.time, end) - landmark
	fits <- list(
		measured = pgs_cox(z, ".M", covars, TRUE), genetic = pgs_cox(z, ".G", covars, TRUE),
		remaining = pgs_cox(z, ".R", covars, TRUE), joint = pgs_cox(z, c(".G", ".R"), covars, TRUE)
	)
	effects <- pgs_bind(lapply(names(fits), function(nm) {
		a <- fits[[nm]]$effects ; a$model <- nm ; a
	}))
	for (nm in c("effects", "contrast")) {
		a <- if (nm == "effects") effects else fits$joint$contrast
		if (nrow(a)) {
			a$feature <- feature ; a$scope <- scope ; a$landmark <- landmark ; a$end <- end ; a$sample_hash <- pgs_hash(sort(z$eid)) ; a$covariates <- paste(covars, collapse = ";")
		}
		if (nm == "effects") effects <- a else contrast <- a
	}
	list(effects = effects, contrast = contrast)
}
pgs_bootstrap <- function(d, covars, feature, B = 100L, k = 5L, seed = 2026L) {
	if (B < 1) return(data.frame())
	if (!".group" %in% names(d)) d$.group <- d$eid
	if (!".fold" %in% names(d)) d$.fold <- pgs_folds(d$.group, k, seed)
	groups <- split(seq_len(nrow(d)), d$.group) ; rows <- vector("list", B)
	for (b in seq_len(B)) {
		set.seed(seed + b) ; ii <- unlist(groups[sample(seq_along(groups), length(groups), replace = TRUE)], use.names = FALSE)
		# Repeated copies of an individual/family always remain in the same fold.
		cal <- pgs_calibrate(d[ii, , drop = FALSE], covars, k, seed, diagnostics = FALSE)
		fitdata <- pgs_incident(cal$data, c(".G", ".R", covars))
		res <- pgs_cox(fitdata, c(".G", ".R"), covars, TRUE)
		z <- res$effects ; delta <- res$contrast$beta_difference
		rows[[b]] <- data.frame(
			replicate = b, genetic = if (nrow(z)) z$beta[match(".G", z$term)] else NA_real_,
			remaining = if (nrow(z)) z$beta[match(".R", z$term)] else NA_real_, difference = if (length(delta)) delta[1] else NA_real_
		)
	}
	draws <- pgs_bind(rows)
	pgs_bind(lapply(c("genetic", "remaining", "difference"), function(term) {
		x <- draws[[term]] ; x <- x[is.finite(x)] ; n <- length(x) ; valid <- n >= max(30, ceiling(.8 * B))
		data.frame(feature, term,
			requested = B, successful = n, lo = if (valid) unname(quantile(x, .025)) else NA_real_,
			hi = if (valid) unname(quantile(x, .975)) else NA_real_,
			sign_tail = if (valid) min(1, 2 * min((sum(x <= 0) + 1) / (n + 1), (sum(x >= 0) + 1) / (n + 1))) else NA_real_,
			status = if (valid) "ok" else "too few successful refits",
			uncertainty = "Participant/family resampling with calibration refit; conditional on selected candidate and original GWAS weights"
		)
	}))
}
pgs_lifestyle <- function(d, covars, components, feature) {
	pgs_bind(lapply(components, function(component) pgs_bind(lapply(c(".M", ".G", ".R"), function(part) {
		cols <- unique(c(part, component, covars)) ; z <- d[d$.prev %in% 0 & pgs_complete(d, cols), , drop = FALSE]
		ans <- data.frame(feature, component, part, N = nrow(z), beta = NA_real_, se = NA_real_, p = NA_real_, status = "unavailable")
		if (nrow(z) < 200 || !component %in% names(z) || sd(z[[component]]) <= 0 || sd(z[[part]]) <= 0) return(ans)
		z$.x <- as.numeric(scale(z[[component]])) ; z$.y <- z[[part]]
		cv <- setdiff(covars, component) ; cv <- cv[vapply(z[cv], function(x) length(unique(x)) > 1, logical(1))]
		f <- tryCatch(lm(reformulate(c(".x", cv), ".y"), z), error = function(e) NULL)
		if (is.null(f)) return(ans) ; s <- coef(summary(f)) ; if (!".x" %in% rownames(s)) return(ans)
		ans$beta <- s[".x", 1] ; ans$se <- s[".x", 2] ; ans$p <- s[".x", 4]
		if (anyDuplicated(z$.group)) {
			X <- model.matrix(f) ; B <- tryCatch(solve(crossprod(X)), error = function(e) NULL)
			if (!is.null(B)) {
				u <- rowsum(X * as.numeric(residuals(f)), z$.group, reorder = FALSE) ; ng <- nrow(u)
				V <- B %*% crossprod(u) %*% B
				ans$se <- sqrt(V[".x", ".x"] * ng / (ng - 1) * (nrow(z) - 1) / (nrow(z) - ncol(X)))
				ans$p <- 2 * pt( - abs(ans$beta / ans$se), df = ng - 1)
			} else {
				ans$se <- NA_real_ ; ans$p <- NA_real_
			}
		}
		ans$status <- "association only; not mediation or environmental fraction" ; ans
	}))))
}
pgs_prevalent <- function(d, covars, feature) {
	# Baseline case-control association is kept separate from incident hazards.
	z <- d[pgs_complete(d, c(".M", ".G", ".R", ".prev", covars)) & d$.prev %in% c(0, 1), , drop = FALSE]
	if (nrow(z) < pgs_num("PGS_MIN_N", 200) || min(table(factor(z$.prev, levels = 0 : 1))) < pgs_num("PGS_MIN_EVENTS", 20)) return(data.frame())
	cv <- covars[vapply(z[covars], function(x) length(unique(x)) > 1, logical(1))]
	pgs_bind(lapply(list(measured = ".M", joint = c(".G", ".R")), function(xs) {
		if (any(vapply(z[xs], function(x) sd(x) <= 1e-12, logical(1)))) return(data.frame())
		warns <- character() ; f <- tryCatch(withCallingHandlers(glm(reformulate(c(xs, cv), ".prev"), data = z, family = binomial()),
			warning = function(w) {
				warns <<- c(warns, conditionMessage(w)) ; invokeRestart("muffleWarning")
			}
		), error = function(e) NULL)
		if (is.null(f) || !f$converged || length(warns)) return(data.frame(feature, status = "prevalent logistic non-estimable"))
		V <- vcov(f)
		if (anyDuplicated(z$.group)) {
			X <- model.matrix(f) ; score <- X * as.numeric(z$.prev - fitted(f)) ; u <- rowsum(score, z$.group, reorder = FALSE)
			V <- V %*% crossprod(u) %*% V
		}
		b <- coef(f)[xs] ; se <- sqrt(diag(V)[xs]) ; data.frame(feature,
			term = xs, model = if (length(xs) == 1) "measured" else "joint",
			beta = unname(b), se = unname(se), p = 2 * pnorm( - abs(b / se)), lo = b - 1.96 * se, hi = b + 1.96 * se,
			N = nrow(z), cases = sum(z$.prev), status = "ok", unit = "log OR per training-fold biomarker SD; not comparable in magnitude with log HR"
		)
	}))
}


# c1.correlate.R
# Called by c1.correlate.R; independent pgs_focus entry avoids rerunning MR/ML.
pgs_focus_anchors <- function(layer) {
	default <- if (layer == "protein") "PCSK9,LPA,GDF15,NTPROBNP,MMP12,CCL19,CCL21,CXCL13,AGER,IL15,TNFRSF4" else
		"L_VLDL_TG.pct,L_VLDL_TG,Total_TG,ApoB,VLDL_size,GlycA,Albumin,Phe,Lactate,DHA,LA.pct"
	pgs_csv(if (layer == "protein") "PGS_PROT_ANCHORS" else "PGS_MET_ANCHORS", default)
}
pgs_focus_selection <- function(summary, layer) {
	d <- summary ; ranked <- if (nrow(d)) d$feature[order(!(d$evidence_pattern == "Both supported: opposite"),
		pmax(d$measured_FDR, d$pgs_FDR), d$measured_p,
		na.last = TRUE
	)] else character()
	unique(c(intersect(pgs_focus_anchors(layer), d$feature), head(ranked, pgs_num("PGS_DEEP_MAX", 24))))
}
pgs_focus_export <- function(tables, root, prefix = "c1.pgs_focus") {
	dir.create(root, recursive = TRUE, showWarnings = FALSE)
	for (nm in names(tables)) {
		d <- tables[[nm]] ; if (!is.data.frame(d)) next
		if (!ncol(d)) d <- data.frame(status = "unavailable / not estimated")
		data.table::fwrite(d, file.path(root, paste0(prefix, ".", nm, ".csv")))
	}
	wb <- openxlsx::createWorkbook()
	for (nm in names(tables)) {
		d <- tables[[nm]] ; if (!is.data.frame(d)) next
		if (!ncol(d)) d <- data.frame(status = "unavailable / not estimated")
		# Excel has a hard row limit; CSV retains all rows if a large family exceeds it.
		if (nrow(d) > 1048500) d <- data.frame(status = "Full table exceeds Excel row limit; see companion CSV", rows = nrow(d))
		sh <- substr(nm, 1, 31) ; openxlsx::addWorksheet(wb, sh)
		if (nrow(d)) openxlsx::writeDataTable(wb, sh, d) else openxlsx::writeData(wb, sh, d)
		openxlsx::freezePane(wb, sh, firstRow = TRUE) ; openxlsx::setColWidths(wb, sh, seq_len(ncol(d)), 18)
	}
	openxlsx::saveWorkbook(wb, file.path(root, paste0(prefix, ".xlsx")), overwrite = TRUE)
}
pgs_focus_deep <- function(d, covars, feature, layer, boot = 0L) {
	k <- as.integer(pgs_num("PGS_FOLDS", 5)) ; seed <- as.integer(pgs_num("SEED", 2026))
	cal <- pgs_calibrate(d, covars, k, seed) ; cal$audit$feature <- feature ; cal$folds$feature <- rep(feature, nrow(cal$folds))
	main <- pgs_component_models(cal$data, covars, feature)
	cuts <- sort(unique(as.numeric(pgs_csv("PGS_TIME_CUTS", "0,2,5,10,Inf"))))
	if (length(cuts) < 2 || anyNA(cuts) || cuts[1] != 0 || any(diff(cuts) <= 0)) stop("Invalid PGS_TIME_CUTS")
	windows <- lapply(seq_len(length(cuts) - 1L), function(i) pgs_component_models(cal$data, covars, feature, landmark = cuts[i], end = cuts[i + 1]))
	landmarks <- lapply(c(2, 5), function(L) pgs_component_models(cal$data, covars, feature, landmark = L))
	sens <- list() ; sensitivity_sets <- list(
		LE4 = unique(c(covars, pgs_csv("PGS_LE4_COVARS", "diet.pts,pa.pts,smoke.pts,sleep.pts"))),
		LE8 = unique(c(covars, get0("vars.le8", ifnotfound = character()))),
		treatment = unique(c(covars, pgs_csv("PGS_TREATMENT_COVARS", "drug.lipid,drug.htn,drug.dm")))
	)
	for (nm in names(sensitivity_sets)) {
		cv <- sensitivity_sets[[nm]] ; z <- d[pgs_complete(d, c(".m", ".g", cv)), , drop = FALSE]
		if (identical(cv, covars)) next
		# Both models use the SAME restricted sample; no silent covariate dropping.
		a <- pgs_pair(z, covars, feature, paste0(nm, "_restricted_basic"))
		b <- pgs_pair(z, cv, feature, paste0(nm, "_adjusted"))
		sens[[nm]] <- pgs_bind(list(a$summary, b$summary))
	}
	# Outlier influence sensitivity is separate from the primary preprocessing.
	w <- d ; ii <- w$.prev %in% 0 & is.finite(w$.m)
	if (sum(ii) > 200) {
		lim <- quantile(w$.m[ii], c(.01, .99)) ; w$.m <- pmin(pmax(w$.m, lim[1]), lim[2]) ; sens$winsor <- pgs_pair(w, covars, feature, "measured_winsor_1_99")$summary
	}
	life <- pgs_lifestyle(cal$data, covars, intersect(get0("vars.le8", ifnotfound = character()), names(d)), feature)
	list(
		calibration = cal$audit, folds = cal$folds, components = main$effects, contrasts = main$contrast,
		prevalent = pgs_prevalent(cal$data, covars, feature),
		windows = pgs_bind(lapply(windows, `[[`, "effects")), window_contrasts = pgs_bind(lapply(windows, `[[`, "contrast")),
		landmarks = pgs_bind(lapply(landmarks, `[[`, "effects")), landmark_contrasts = pgs_bind(lapply(landmarks, `[[`, "contrast")),
		sensitivity = pgs_bind(sens), lifestyle = life,
		bootstrap = pgs_bootstrap(d, covars, feature, B = boot, k = k, seed = seed)
	)
}
run_c1_pgs_focus <- function(layer, outdir) {
	rd <- file.path(outdir, "c1_correlate") ; dir.create(rd, recursive = TRUE, showWarnings = FALSE)
	sf <- find_c1_pgs_file(layer)
	if (is.na(sf)) {
		out <- list(status = data.frame(status = "unavailable", detail = "Biomarker PGS input missing"))
		pgs_focus_export(out, rd) ; saveRDS(out, file.path(rd, "c1.pgs_focus.rds")) ; stop("Biomarker PGS input missing for ", layer, "; focused analysis stopped")
	}
	primary <- pgs_csv("PGS_BASIC_COVARS", paste(if (length(get0("le8_custom_covars", ifnotfound = character()))) le8_custom_covars else vars.basic, collapse = ","))
	# A supplied genetic score is not a disease PRS, even when its name is similar.
	scores <- pgs_ids(read_c1_pgs(sf), "PGS") ; biom <- pgs_ids(if (layer == "protein") read_prot() else read_met(), "Measured omics")
	feats <- setdiff(names(biom), "eid") ; mp <- map_c1_pgs_columns(feats, names(scores))
	only <- pgs_csv("PGS_FEATURES") ; if (length(only)) mp <- mp[intersect(names(mp), only)]
	if (!length(mp)) stop("No exact measured/PGS feature matches for ", layer)
	ph <- pgs_ids(read_all(), "Phenotypes") |>
		filter_analysis_cohort() |>
		make_outcome(Y)
	if (length(setdiff(primary, names(ph)))) stop("Missing primary PGS covariates: ", paste(setdiff(primary, names(ph)), collapse = ","))
	ph$.prev <- make_prevalent_status(ph, Y) ; ph$.time <- ph[[paste0(Y, ".t2e")]] ; ph$.event <- ph[[paste0(Y, ".Yt2e")]]
	# A diagnosis count without an onset date is an unresolved baseline state,
	# not a healthy control for calibration or prevalent analysis.
	dc <- if (Y %in% names(ph)) Y else paste0("icd10Ct_", Y)
	yd <- paste0("fod_icd10_", Y)
	if (all(c(dc, yd) %in% names(ph))) {
		positive <- if (inherits(ph[[dc]], "Date")) !is.na(ph[[dc]]) else suppressWarnings(as.numeric(ph[[dc]])) > 0
		unknown <- is.na(ph[[yd]]) & positive %in% TRUE ; ph$.prev[unknown] <- NA_real_
	}
	groupcol <- Sys.getenv("PGS_GROUP_COLUMN", "")
	if (nzchar(groupcol) && !groupcol %in% names(ph)) stop("PGS_GROUP_COLUMN missing: ", groupcol)
	ph$.group <- le8_participant_groups(ph)
	if (anyNA(ph$.group) || any(!nzchar(ph$.group))) stop("Missing PGS group IDs; do not silently split related participants")
	need <- unique(c(
		"eid", ".prev", ".time", ".event", ".group", primary, vars.le8,
		pgs_csv("PGS_TREATMENT_COVARS", "drug.lipid,drug.htn,drug.dm")
	))
	base <- ph[, intersect(need, names(ph)), drop = FALSE] ; rm(ph) ; invisible(gc())
	score_ids <- le8_align_id_values(scores$eid, base$eid)
	ids <- intersect(intersect(base$eid, biom$eid), score_ids)
	base <- base[match(ids, base$eid), , drop = FALSE]
	im <- match(ids, biom$eid) ; ig <- match(ids, score_ids)
	base$.fold <- pgs_folds(base$.group, as.integer(pgs_num("PGS_FOLDS", 5)), as.integer(pgs_num("SEED", 2026)))
	inputs <- c(
		sf, file.path(indir, "Rdata", c("all.rds", if (layer == "protein") "prot.rds" else "met.rds")),
		Sys.getenv("LE8_BASELINE_MED_FILE", file.path(indir, "rap/vip.tab.gz"))
	)
	sig <- pgs_hash(list(
		version = PGS_FOCUS_VERSION, files = pgs_stamp(inputs), Y = Y, primary = primary,
		baseline = LE8_BASELINE_VERSION, options = le8_analysis_options(), features = names(mp), group = groupcol,
		end = as.character(date_follow_end), folds = base$.fold, settings = Sys.getenv(c("PGS_FOLDS", "PGS_DEEP_MAX", "PGS_MIN_N", "PGS_MIN_EVENTS", "PGS_BOOT", "PGS_BOOT_FEATURES", "PGS_TIME_CUTS", "PGS_LE4_COVARS", "PGS_TREATMENT_COVARS", "LE8_BASELINE_MED_COLUMNS", "LE8_BASELINE_MAP", "PGS_PROT_ANCHORS", "PGS_MET_ANCHORS", "PGS_MIN_PARTIAL_R2", "PGS_GWAS_SOURCE", "PGS_GWAS_OVERLAP"))
	))
	cache <- le8_cache_dir("pgs_focus", layer, sig) ; dir.create(cache, recursive = TRUE, showWarnings = FALSE)
	getdata <- function(f) {
		d <- base ; d$.m <- suppressWarnings(as.numeric(biom[[f]][im])) ; d$.g <- suppressWarnings(as.numeric(scores[[mp[[f]]]][ig])) ; d
	}
	message("[LE8] START PGS/", layer, " matched scan | ", length(mp), " features; ", nrow(base), " matched participants")
	scanfile <- file.path(cache, "scan.rds") ; pairs <- if (file.exists(scanfile) && !LE8_REPLACE) readRDS(scanfile) else {
		ans <- lapply(names(mp), function(f) pgs_pair(getdata(f), primary, f)) ; saveRDS(ans, scanfile, compress = FALSE) ; ans
	}
	paired <- pgs_bind(lapply(pairs, `[[`, "summary")) ; effects <- pgs_bind(lapply(pairs, `[[`, "effects")) ; rm(pairs)
	paired$measured_FDR <- p.adjust(paired$measured_p, "BH") ; paired$pgs_FDR <- p.adjust(paired$pgs_p, "BH")
	paired$pgs_joint_FDR <- p.adjust(paired$pgs_joint_p, "BH")
	# Intersection-union test for opposite directions, with two possible
	# orientations corrected before BH over the full matched scan.
	zm <- paired$measured_beta / paired$measured_se ; zg <- paired$pgs_beta / paired$pgs_se
	paired$opposite_conjunction_p <- pmin(1, 2 * pmin(pmax(pnorm( - zm), pnorm(zg)), pmax(pnorm(zm), pnorm( - zg))))
	paired$opposite_conjunction_FDR <- p.adjust(paired$opposite_conjunction_p, "BH")
	paired$opposite_conjunction_supported <- is.finite(paired$opposite_conjunction_FDR) & paired$opposite_conjunction_FDR < .05
	paired$evidence_pattern <- pgs_classify(paired$measured_beta, paired$pgs_beta, paired$measured_FDR, paired$pgs_FDR)
	effects <- pgs_adjust(effects, groups = c("model", "term"))
	candidates <- pgs_focus_selection(paired, layer) ; paired$deep_selected <- paired$feature %in% candidates
	selection <- data.frame(
		feature = candidates, selection = ifelse(candidates %in% pgs_focus_anchors(layer), "declared anchor", "exploratory same-sample ranking"),
		caveat = "Same data used for candidate selection; candidate-only FDR is not independent confirmation"
	)
	defaultboot <- if (layer == "protein") "PCSK9,LPA,CCL19,CCL21" else "L_VLDL_TG.pct,GlycA,Lactate"
	bootfeatures <- pgs_csv("PGS_BOOT_FEATURES", defaultboot) ; B <- as.integer(pgs_num("PGS_BOOT", 100))
	message("[LE8] DONE PGS/", layer, " matched scan | opposite=", sum(paired$evidence_pattern == "Both supported: opposite"))
	message("[LE8] START PGS/", layer, " component analysis | ", length(candidates), " candidates; bootstrap=", B, " for ", length(intersect(candidates, bootfeatures)), " anchors")
	deep <- lapply(candidates, function(f) {
		cf <- file.path(cache, paste0("feature_", pgs_hash(f), ".rds"))
		if (file.exists(cf) && !LE8_REPLACE) return(readRDS(cf))
		z <- pgs_focus_deep(getdata(f), primary, f, layer, if (f %in% bootfeatures) B else 0L)
		tmp <- paste0(cf, ".tmp") ; saveRDS(z, tmp, compress = FALSE) ; if (!file.rename(tmp, cf)) stop("Cannot save PGS feature checkpoint") ; z
	})
	nm <- unique(unlist(lapply(deep, names))) ; out <- setNames(lapply(nm, function(n) pgs_bind(lapply(deep, `[[`, n))), nm)
	out$paired <- paired ; out$matched_models <- effects ; out$selection <- selection
	reference_file <- file.path(rd, paste0(if (layer == "protein") "pwas" else "mwas", "_pgs_incident_full_genetic.csv"))
	if (file.exists(reference_file)) {
		ref <- as.data.frame(data.table::fread(reference_file, showProgress = FALSE))
		if (nrow(ref)) {
			ref$comparison_role <- "Historical full-genetic-cohort reference; not matched to current measured analysis; see original adjustment metadata"
			out$full_cohort_reference <- ref
		}
	}
	if (layer == "metabolite") out$composition <- pgs_composition_analysis(base, biom, im, mp, getdata, primary)
	for (n in intersect(c("components", "windows", "landmarks", "prevalent"), names(out))) out[[n]] <- pgs_adjust(out[[n]], groups = intersect(c("scope", "model", "term", "landmark", "end"), names(out[[n]])))
	for (n in intersect(c("contrasts", "window_contrasts", "landmark_contrasts"), names(out))) out[[n]] <- pgs_adjust(out[[n]], groups = intersect(c("scope", "landmark", "end"), names(out[[n]])))
	out$lifestyle <- pgs_adjust(out$lifestyle, groups = intersect(c("part"), names(out$lifestyle)))
	out$status <- data.frame(
		status = "ok", version = PGS_FOCUS_VERSION, signature = sig, layer, outcome = Y, N_matched = nrow(base), features = length(mp), estimable_pairs = sum(is.finite(paired$measured_p) & is.finite(paired$pgs_p)), deep_features = length(candidates),
		adjustment = paste(primary, collapse = ";"), PGS_source = sf, GWAS_source = Sys.getenv("PGS_GWAS_SOURCE", "unknown"),
		GWAS_overlap = Sys.getenv("PGS_GWAS_OVERLAP", "unknown"), group_column = if (nzchar(groupcol)) groupcol else "eid; family structure not supplied",
		interpretation = "Association decomposition, not causal partition or biomarker concentration at birth"
	)
	out$source_status <- data.frame(status = "disabled", detail = "LE8 reads only the canonical merged PGS; genotype rescoring belongs to gwas/format.sh pgs")
	pgs_focus_export(out, rd) ; saveRDS(out, file.path(rd, "c1.pgs_focus.rds"), compress = "gzip")
	message("[LE8] DONE PGS/", layer, " component analysis")
	out
}

pgs_composition_analysis <- function(base, biom, im, mp, getdata, covars) {
	targets <- intersect(pgs_csv("PGS_COMPOSITION_TARGETS", "L_VLDL_TG.pct"), names(mp))
	controls <- pgs_csv("PGS_COMPOSITION_CONTROLS", "L_VLDL_TG,Total_TG,ApoB,VLDL_size")
	rows <- list()
	for (f in targets) for (v in controls) for (kind in c("measured", "pgs")) {
		tag <- paste(f, v, kind)
		if (!v %in% names(biom) || (kind == "pgs" && !v %in% names(mp))) {
			rows[[tag]] <- data.frame(feature = f, control = v, control_type = kind, status = "control unavailable") ; next
		}
		d <- getdata(f) ; d$.burden <- if (kind == "measured") as.numeric(biom[[v]][im]) else getdata(v)$.g
		d <- d[pgs_complete(d, c(".m", ".g", ".burden", covars)), , drop = FALSE]
		a <- pgs_pair(d, covars, f, "burden_restricted_basic")$summary
		b <- pgs_pair(d, c(covars, ".burden"), f, "burden_conditioned")$summary
		z <- pgs_bind(list(a, b)) ; z$control <- v ; z$control_type <- kind
		z$status <- "Conditional sensitivity; potential mediator/collider adjustment, not a causal direct effect"
		rows[[tag]] <- z
	}
	pgs_bind(rows)
}


# c1.correlate.R
# Aggregate-only figures. Every rendered page has a companion workbook.
pgs_theme <- function() ggplot2::theme_classic(base_size = 11) + ggplot2::theme(
	plot.title = ggplot2::element_text(face = "bold", size = 12), plot.subtitle = ggplot2::element_text(size = 9, color = "#526172"),
	legend.position = "bottom", legend.title = ggplot2::element_blank(), plot.margin = ggplot2::margin(10, 12, 10, 10)
)
pgs_palette <- c(
	"Both supported: opposite" = "#B34359", "Both supported: concordant" = "#287D8E",
	"Measured only" = "#B39557", "PGS only" = "#7964A5", "Neither supported" = "#C1C8CE", "Unavailable comparison" = "#E0E3E5"
)
pgs_ok <- function(d, cols) is.data.frame(d) && nrow(d) > 0 && all(cols %in% names(d))
pgs_pick <- function(x, n = 8) {
	if (!pgs_ok(x$paired, c("feature", "evidence_pattern"))) return(character())
	d <- x$paired ; anchor <- if (pgs_ok(x$selection, c("feature", "selection"))) x$selection$feature[x$selection$selection == "declared anchor"] else character()
	ranked <- d$feature[order(d$evidence_pattern != "Both supported: opposite", pmax(d$measured_FDR, d$pgs_FDR), d$measured_p, na.last = TRUE)]
	# Ranked discordants plus declared biological controls; selection is exploratory.
	unique(head(c(head(ranked, n %/% 2), anchor, ranked), n))
}
pgs_forest_plot <- function(d, title, subtitle = "", unit = "Log HR", label = "feature", color = "series") {
	if (!pgs_ok(d, c(label, "beta", "lo", "hi", color))) return(NULL)
	d <- d[is.finite(d$beta) & is.finite(d$lo) & is.finite(d$hi), , drop = FALSE] ; if (!nrow(d)) return(NULL)
	d$.label <- factor(d[[label]], levels = rev(unique(d[[label]]))) ; d$.series <- d[[color]]
	ggplot2::ggplot(d, ggplot2::aes(beta, .label, color = .series)) +
		ggplot2::geom_vline(xintercept = 0, linetype = 2, color = "grey65") +
		ggplot2::geom_errorbarh(ggplot2::aes(xmin = lo, xmax = hi), height = .15, position = ggplot2::position_dodge(.55)) +
		ggplot2::geom_point(position = ggplot2::position_dodge(.55), size = 2) +
		ggplot2::scale_color_manual(values = rep(c("#287D8E", "#B34359", "#7964A5", "#B39557", "#526172", "#59A596", "#A57761", "#555555"), length.out = max(1, length(unique(d$.series))))) +
		ggplot2::labs(title = title, subtitle = subtitle, x = unit, y = NULL, color = NULL) +
		pgs_theme()
}
pgs_locus_panels <- function(features, loci) {
	pp <- list()
	if (pgs_ok(features, c("observed_beta", "pgs_beta", "triangulation_class"))) {
		a <- features[is.finite(features$observed_beta) & is.finite(features$pgs_beta), , drop = FALSE]
		if (nrow(a)) pp$comparison <- ggplot2::ggplot(a, ggplot2::aes(pgs_beta, observed_beta, color = triangulation_class)) +
			ggplot2::geom_hline(yintercept = 0, color = "grey80") +
			ggplot2::geom_vline(xintercept = 0, color = "grey80") +
			ggplot2::geom_point(alpha = .65) +
			ggplot2::scale_color_manual(values = pgs_palette) +
			ggplot2::labs(
				title = "Measured and PGS associations", subtitle = if (all(a$matched_comparison)) "Identical participants and adjustment" else "Contains legacy unmatched screening; rerun pgs_focus",
				x = "PGS log HR / own SD", y = "Measured log HR / own SD", color = NULL
			) +
			pgs_theme()
	}
	if (pgs_ok(loci, c("feature", "locus", "locus_class", "PP.H4", "PP.H4_robust_min", "PP.H3"))) {
		rank <- match(loci$feature, features$feature) ; a <- head(loci[order(rank, - loci$PP.H4, na.last = TRUE), ], 14)
		a$.label <- paste(a$feature, a$locus_class, a$locus, sep = " | ")
		z <- pgs_bind(lapply(c("PP.H3", "PP.H4", "PP.H4_robust_min"), function(n) data.frame(label = a$.label, metric = n, posterior = a[[n]])))
		z$label <- factor(z$label, levels = rev(unique(a$.label)))
		pp$loci <- ggplot2::ggplot(z, ggplot2::aes(metric, label, fill = posterior)) +
			ggplot2::geom_tile(color = "white") +
			ggplot2::geom_text(ggplot2::aes(label = ifelse(is.finite(posterior), sprintf("%.2f", posterior), "NA")), size = 2.7) +
			ggplot2::scale_fill_gradient(low = "#F0F4F5", high = "#247F8C", limits = c(0, 1), na.value = "#DEDEDE") +
			ggplot2::scale_x_discrete(labels = c("PP.H3" = "H3", "PP.H4" = "H4 default", "PP.H4_robust_min" = "H4 min prior")) +
			ggplot2::labs(title = "Locus support and prior sensitivity", subtitle = "All regions retained in workbook; NA means not tested", x = NULL, y = NULL, fill = NULL) +
			pgs_theme() +
			ggplot2::theme(axis.text.y = ggplot2::element_text(size = 7), legend.position = "none")
		z <- unique(loci[, c("region_cluster", "cluster_features", "cluster_robust_features")]) ; z <- head(z[order( - z$cluster_robust_features, - z$cluster_features), ], 10)
		pp$clusters <- ggplot2::ggplot(z, ggplot2::aes(cluster_robust_features, reorder(region_cluster, cluster_robust_features))) +
			ggplot2::geom_col(fill = "#7964A5", width = .7) +
			ggplot2::labs(title = "Shared-region concentration", subtitle = "Overlapping windows, not independent causal signals", x = "Biomarkers with robust H4", y = NULL) +
			pgs_theme()
	}
	pp
}
pgs_main_panels <- function(x, tri = data.frame(), loci = data.frame()) {
	pp <- list() ; chosen <- pgs_pick(x) ; d <- x$paired
	if (pgs_ok(d, c("feature", "pgs_beta", "measured_beta", "evidence_pattern"))) {
		a <- d[is.finite(d$pgs_beta) & is.finite(d$measured_beta), , drop = FALSE] ; a$label <- ifelse(a$feature %in% chosen, a$feature, NA_character_)
		if (nrow(a)) pp$paired <- ggplot2::ggplot(a, ggplot2::aes(pgs_beta, measured_beta, color = evidence_pattern)) +
			ggplot2::geom_hline(yintercept = 0, color = "grey80") +
			ggplot2::geom_vline(xintercept = 0, color = "grey80") +
			ggplot2::geom_point(alpha = .65, size = 1.7) +
			ggrepel::geom_text_repel(ggplot2::aes(label = label), size = 2.8, seed = 2026, max.overlaps = 20, na.rm = TRUE) +
			ggplot2::scale_color_manual(values = pgs_palette) +
			ggplot2::labs(
				title = "Measured level versus biomarker PGS",
				subtitle = "Identical people and covariates; BH FDR within each full scan", x = "PGS log HR / own SD", y = "Measured log HR / own SD", color = NULL
			) +
			pgs_theme()
	}
	a <- x$matched_models
	if (pgs_ok(a, c("feature", "model", "beta", "lo", "hi"))) {
		a <- a[a$feature %in% chosen & a$model %in% c("measured", "pgs"), ] ; a$series <- ifelse(a$model == "measured", "Measured", "Biomarker PGS")
		pp$effects <- pgs_forest_plot(a, "Direction and uncertainty", "Separate models, identical sample", "Log HR per own SD")
	}
	a <- x$components
	if (pgs_ok(a, c("feature", "term", "model", "beta", "lo", "hi"))) {
		a <- a[a$feature %in% chosen & a$model == "joint", ] ; a$series <- ifelse(a$term == ".G", "PGS-captured G", "Remaining R")
		pp$components <- pgs_forest_plot(a, "Captured and remaining components", "Joint model; conditional 95% CI; refitted bootstrap in workbook", "Log HR per whole-biomarker SD")
	}
	a <- x$calibration
	if (pgs_ok(a, c("feature", "partial_R2", "weak_capture"))) {
		a <- a[a$feature %in% chosen & is.finite(a$partial_R2), ]
		if (nrow(a)) pp$calibration <- ggplot2::ggplot(a, ggplot2::aes(partial_R2, reorder(feature, partial_R2), color = weak_capture)) +
			ggplot2::geom_vline(xintercept = 0, color = "grey75") +
			ggplot2::geom_point(size = 2.7) +
			ggplot2::scale_color_manual(values = c("FALSE" = "#287D8E", "TRUE" = "#B39557"), labels = c("Adequate capture", "Weak capture")) +
			ggplot2::labs(title = "Does PGS capture the measured biomarker?", subtitle = "Held-out incremental prediction; negative values retained", x = "Cross-fitted partial R²", y = NULL, color = NULL) +
			pgs_theme()
	}
	a <- x$window_contrasts
	if (pgs_ok(a, c("feature", "beta_difference", "lo", "hi", "landmark", "end"))) {
		a <- a[a$feature %in% head(chosen, 4) & is.finite(a$beta_difference), ]
		if (nrow(a)) {
			a$window <- paste0(a$landmark, "–", ifelse(is.finite(a$end), a$end, "end")) ; a$window <- factor(a$window, levels = unique(a$window[order(a$landmark)]))
			pp$time <- ggplot2::ggplot(a, ggplot2::aes(window, beta_difference, color = feature, group = feature)) +
				ggplot2::geom_hline(yintercept = 0, linetype = 2, color = "grey65") +
				ggplot2::geom_line() +
				ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = hi), width = .12, position = ggplot2::position_dodge(.25)) +
				ggplot2::geom_point(position = ggplot2::position_dodge(.25)) +
				ggplot2::labs(title = "Does discordance persist with follow-up?", subtitle = "Risk-set intervals; joint contrast includes G/R covariance", x = "Years since baseline", y = "βG − βR (conditional 95% CI)", color = NULL) +
				pgs_theme()
		}
	}
	if (nrow(loci)) {
		# Order by the same declared figure candidates, not a second best-H4 ranking.
		tr <- if (nrow(tri)) tri[order(match(tri$feature, chosen), na.last = TRUE), , drop = FALSE] else data.frame(feature = chosen)
		lp <- pgs_locus_panels(tr, loci) ; pp$loci <- lp$loci
	}
	Filter(Negate(is.null), pp)
}
pgs_save_panels <- function(pp, rd, stem, tables, title, caption = "") {
	# Publication and facet-expanded panels can arrive without list names.
	# Assign keys before filtering/pagination so they retain their input identity.
	keys <- names(pp) ; if (is.null(keys)) keys <- rep("", length(pp))
	missing <- is.na(keys) | !nzchar(keys)
	keys[missing] <- paste0("panel_", which(missing)) ; names(pp) <- keys
	pp <- Filter(Negate(is.null), pp) ; if (!length(pp)) return(invisible(NULL))
	dir.create(rd, recursive = TRUE, showWarnings = FALSE) ; manifest <- list()
	group <- le8_figure_rule(paste0(stem, '.png'))$group
	for (start in seq(1, length(pp), by = 6L)) {
		page <- pp[start : min(length(pp), start + 5L)] ; name <- if (length(pp) <= 6) stem else paste0(stem, ".page", ceiling(start / 6))
		p <- patchwork::wrap_plots(page, ncol = 2) + patchwork::plot_annotation(
			title = title,
			caption = stringr::str_wrap(caption, 140), tag_levels = "A", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 17), plot.caption = ggplot2::element_text(hjust = 0, size = 9))
		)
		height <- ceiling(length(page) / 2) * 4.7 + 1
		bounded_ggsave(file.path(rd, paste0(name, ".png")), p, width = 17, height = height, dpi = as.integer(Sys.getenv("LE8_FINAL_DPI", "300")), bg = "white", limitsize = FALSE)
		le8_table_plot_exports(page, rd, name)
		provenance <- data.frame(panel = LETTERS[seq_along(page)], key = names(page), title = vapply(page, function(p) paste(as.character(p$labels$title), collapse = " "), character(1)))
		pgs_focus_export(c(list(panels = provenance, caption = data.frame(caption = caption)), tables), rd, name)
		manifest[[length(manifest) + 1]] <- data.frame(file = paste0(name, ".png"), group = group, panels = length(page), source = "PGS focus aggregate results")
	}
	mf <- file.path(rd, "figure_manifest.csv") ; old <- if (file.exists(mf)) as.data.frame(data.table::fread(mf)) else data.frame()
	new <- pgs_bind(manifest)
	if (nrow(old) && 'group' %in% names(old)) {
		old$group <- sub('^(c[1-5][.])?Fig[0-9]+[.]', '', old$group)
		stale <- old$file[old$group == group & !old$file %in% new$file]
		old <- old[old$group != group, , drop = FALSE]
		if (length(stale)) unlink(file.path(rd, stale))
	}
	data.table::fwrite(pgs_bind(list(old, new)), mf)
	le8_refresh_figure_files(rd)
	invisible(pp)
}
pgs_plot_focus <- function(x, outdir, tri = data.frame(), loci = data.frame()) {
	caption <- "Exploratory association decomposition. G denotes the part captured by the supplied PGS; R includes uncaptured genetics, lifestyle, disease and measurement. Opposite associations do not establish antagonistic pleiotropy. Conditional CIs do not include calibration uncertainty; anchor bootstrap refits calibration."
	rd <- file.path(outdir, "c1_correlate")
	pgs_save_panels(pgs_main_panels(x, tri, loci), rd, "c1.FigPGS.overview", x, "Measured levels and genetic prediction", caption)
	chosen <- pgs_pick(x, 12) ; extra <- list()
	a <- x$landmarks
	if (pgs_ok(a, c("feature", "model", "term", "landmark", "beta", "lo", "hi"))) {
		a <- a[a$feature %in% head(chosen, 6) & a$model == "joint", ] ; a$series <- paste(a$term, "after", a$landmark, "y")
		extra$landmarks <- pgs_forest_plot(a, "Minimum lead-time sensitivity", unit = "Joint log HR / whole-biomarker SD")
	}
	a <- x$bootstrap
	if (pgs_ok(a, c("feature", "term", "lo", "hi", "status"))) {
		a <- a[a$term == "difference" & a$status == "ok", ] ; b <- x$contrasts
		if (nrow(a) && pgs_ok(b, c("feature", "beta_difference"))) {
			a$beta <- b$beta_difference[match(a$feature, b$feature)] ; a$series <- "Refitted bootstrap" ;
			extra$bootstrap <- pgs_forest_plot(a, "Refitted bootstrap of βG − βR", "Participant / family resampling; selected anchors only", unit = "Joint coefficient difference")
		}
	}
	a <- x$lifestyle
	if (pgs_ok(a, c("feature", "component", "part", "beta"))) {
		a <- a[a$feature %in% head(chosen, 8) & a$part == ".R" & is.finite(a$beta), ]
		if (nrow(a)) extra$lifestyle <- ggplot2::ggplot(a, ggplot2::aes(component, feature, fill = beta)) +
			ggplot2::geom_tile(color = "white") +
			ggplot2::scale_fill_gradient2(low = "#B34359", mid = "white", high = "#287D8E") +
			ggplot2::labs(title = "LE8 connections with remaining component R", subtitle = "Adjusted contemporaneous associations; not intervention effects", x = NULL, y = NULL, fill = NULL) +
			pgs_theme() +
			ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
	}
	a <- x$source_models
	if (pgs_ok(a, c("feature", "scope", "model", "beta", "lo", "hi"))) {
		a <- a[a$model == "pgs", ] ; a$series <- a$scope
		extra$sources <- pgs_forest_plot(a, "Actual rescoring by genetic source", "Common genotype-complete participants; see allele audit", unit = "PGS log HR per own SD")
	}
	a <- x$prevalent
	if (pgs_ok(a, c("feature", "model", "term", "beta", "lo", "hi"))) {
		a <- a[a$feature %in% chosen & a$model == "joint", ] ; a$series <- ifelse(a$term == ".G", "PGS-captured G", "Remaining R")
		extra$prevalent <- pgs_forest_plot(a, "Baseline prevalent cases: G and R", "Descriptive case-control analysis; separate from incident hazards", unit = "Log OR / whole-biomarker SD")
	}
	pgs_save_panels(extra, rd, "c1.FigPGS.sensitivity", x, "Discordance sensitivity analyses", caption)
}
pgs_publication_joint <- function(trait, analysis_root, layers = c("prot", "met")) {
	if (!all(c("prot", "met") %in% layers)) return(invisible(NULL))
	root <- file.path(analysis_root, trait) ; objects <- list() ; tri <- list() ; loci <- list() ; tables <- list() ; pp <- list()
	for (layer in c("prot", "met")) {
		f <- file.path(root, layer, "c1_correlate", "c1.pgs_focus.rds")
		if (!file.exists(f)) return(invisible(NULL)) ; x <- readRDS(f)
		if (!pgs_ok(x$paired, c("feature", "evidence_pattern"))) return(invisible(NULL))
		cf <- file.path(root, layer, "c3_coloc", "c3.coloc_summary.csv")
		co <- if (file.exists(cf)) as.data.frame(data.table::fread(cf)) else data.frame()
		tr <- make_c3_pgs_integration(coloc_summary = co, focus = x) ; lo <- attr(tr, "loci")
		parts <- pgs_main_panels(x, tr, lo)
		if (!is.null(parts$paired)) pp[[paste0(layer, "_paired")]] <- parts$paired + ggplot2::labs(title = paste(toupper(layer), "| Measured versus PGS"))
		if (!is.null(parts$components)) pp[[paste0(layer, "_components")]] <- parts$components + ggplot2::labs(title = paste(toupper(layer), "| Captured and remaining"))
		for (n in names(x)) if (is.data.frame(x[[n]])) tables[[paste0(layer, "_", n)]] <- x[[n]]
		tables[[paste0(layer, "_loci")]] <- lo
		pick <- pgs_pick(x, 6) ; cc <- x$calibration
		if (pgs_ok(cc, c("feature", "partial_R2"))) {
			cc <- cc[cc$feature %in% pick, ] ; cc$feature <- paste(toupper(layer), cc$feature, sep = ": ") ; objects[[layer]] <- cc
		}
		tr$feature <- paste(toupper(layer), tr$feature, sep = ": ") ; tri[[layer]] <- tr
		if (nrow(lo)) {
			lo$feature <- paste(toupper(layer), lo$feature, sep = ": ") ; loci[[layer]] <- lo
		}
	}
	cc <- pgs_bind(objects)
	if (nrow(cc)) {
		# Use all selected cross-layer calibration rows, not a new discovery ranking.
		cc <- cc[is.finite(cc$partial_R2), ]
		if (nrow(cc)) pp$calibration <- ggplot2::ggplot(cc, ggplot2::aes(partial_R2, reorder(feature, partial_R2), color = weak_capture)) +
			ggplot2::geom_vline(xintercept = 0, color = "grey75") +
			ggplot2::geom_point(size = 2.5) +
			ggplot2::scale_color_manual(values = c("FALSE" = "#287D8E", "TRUE" = "#B39557")) +
			ggplot2::labs(title = "PGS capture across both omic layers", x = "Cross-fitted partial R²", y = NULL, color = "Weak capture") +
			pgs_theme()
	}
	loc <- pgs_locus_panels(pgs_bind(tri), pgs_bind(loci)) ; if (!is.null(loc$loci)) pp$loci <- loc$loci
	if (length(pp)) pgs_save_panels(
		pp, le8_final_dir(trait = trait, root = analysis_root), "Fig1.PGS_integrated", tables, paste(trait, "| Measured and genetically predicted biomarkers"),
		"Exploratory matched-cohort comparisons within each omic layer. G and R share the whole-biomarker scale; R is not pure lifestyle. The protein and metabolite cohorts need not contain the same people. Colocalization remains locus-specific. See each layer's Fig1 for follow-up contrasts and its workbook for refitted bootstrap and source-score sensitivity."
	)
	invisible(pp)
}


find_c1_pgs_file <- function(layer, required = TRUE) {
	label <- switch(layer, protein = "prot", prot = "prot", metabolite = "met", met = "met",
		stop("Unknown PGS layer: ", layer, call. = FALSE))
	file <- file.path(Sys.getenv("DIR_DATA", os_path("DIR_BIG")), "gwas", label, "pgs", paste0(label, ".pgs.gz"))
	if (!file.exists(file) || is.na(file.size(file)) || file.size(file) <= 0) {
		if (!required) return(NA_character_)
		stop("Required canonical PGS file missing/empty: ", file, call. = FALSE)
	}
	normalizePath(file, winslash = "/", mustWork = TRUE)
}


c1_pgs_signature <- function(layer) {
	if (le8_c1_pgs_mode() == "skip") return("skipped_by_request")
	f <- find_c1_pgs_file(layer)
	if (is.na(f)) return("missing")
	i <- file.info(f)
	paste(normalizePath(f, winslash = "/", mustWork = FALSE), i$size,
		format(i$mtime, "%Y-%m-%dT%H:%M:%S%z"),
		sep = "|"
	)
}

read_c1_pgs <- function(file) {
	column_dir <- getOption("le8.pgs_column_dir")
	if (!is.null(column_dir)) return(c1_pgs_disk_columns(file, column_dir))
	x <- if (grepl("\\.rds$", file, ignore.case = TRUE)) readRDS(file) else
		data.table::fread(file, showProgress = FALSE, check.names = FALSE)
	x <- as_tibble(x)
	if (!"eid" %in% names(x)) stop("PGS file must contain eid: ", file, call. = FALSE)
	# Keep this conversion: YGB joins otherwise fail when one input stores eid
	# as integer64 and another stores it as character.
	pgs_ids(x, "Biomarker PGS input")
}

# The full scan only needs names, eid, column selection and one score at a time.
# Keep its numerical function (and checkpoint signature) unchanged while using
# lossless RDS columns instead of retaining the multi-GiB score table during fits.
c1_pgs_disk_columns <- function(file, directory, features = NULL) {
	dir.create(directory, recursive = TRUE, showWarnings = FALSE, mode = "0700")
	if (!grepl("\\.rds$", file, ignore.case = TRUE)) {
		# fread's ordinary reader materializes the whole wide table before
		# staging. Decompress once on disk, then select bounded column batches.
		input <- file
		if (grepl("\\.gz$", file, ignore.case = TRUE)) {
			input <- tempfile("scores-", tmpdir = directory)
			on.exit(unlink(input), add = TRUE)
			message("C1/PGS: decompress scores to temporary disk storage (8 MiB buffer)")
			local({
				src <- gzfile(file, "rb"); on.exit(close(src), add = TRUE)
				dst <- file(input, "wb"); on.exit(close(dst), add = TRUE)
				repeat {
					block <- readBin(src, "raw", n = 8L * 1024L^2L)
					if (!length(block)) break
					writeBin(block, dst)
				}
			})
			Sys.chmod(input, "0600")
		}
		header <- names(data.table::fread(input, nrows = 0L, showProgress = FALSE, check.names = FALSE))
		if (!"eid" %in% header) stop("PGS file must contain eid: ", file, call. = FALSE)
		if (anyDuplicated(header)) stop("Duplicate PGS column names: ", file, call. = FALSE)
		if (!is.null(features)) header <- unique(c("eid", unname(map_c1_pgs_columns(features, header))))
		paths <- setNames(as.list(file.path(directory, sprintf("%05d.rds", seq_along(header)))), header)
		message("C1/PGS: stage ", length(header) - 1L, " score columns in batches of 64")
		for (start in seq.int(1L, length(header), by = 64L)) {
			columns <- seq.int(start, min(start + 63L, length(header)))
			x <- data.table::fread(input, select = header[columns], showProgress = FALSE, check.names = FALSE)
			if ("eid" %in% names(x)) x <- pgs_ids(as_tibble(x), "Biomarker PGS input")
			for (name in names(x)) {
				saveRDS(x[[name]], paths[[name]], compress = FALSE)
				Sys.chmod(paths[[name]], "0600")
			}
			rm(x); invisible(gc(full = TRUE))
			message("C1/PGS: staged ", max(columns), "/", length(header), " columns")
		}
		return(structure(paths, class = "c1_pgs_columns"))
	}
	# Read through the ordinary reader once; restore the scoped option on errors.
	old <- options(le8.pgs_column_dir = NULL)
	on.exit(options(old), add = TRUE)
	x <- as.list(read_c1_pgs(file))
	if (!is.null(features)) x <- x[unique(c("eid", unname(map_c1_pgs_columns(features, names(x)))))]
	paths <- setNames(as.list(file.path(directory, sprintf("%05d.rds", seq_along(x)))), names(x))
	message("C1/PGS: stage ", length(x) - 1L, " score columns on disk for bounded-memory fitting")
	for (i in seq_along(paths)) {
		saveRDS(x[[i]], paths[[i]], compress = FALSE)
		Sys.chmod(paths[[i]], "0600")
		# Preserve column positions while releasing each serialized vector.
		x[i] <- list(NULL)
		if (i %% 64L == 0L) invisible(gc())
	}
	rm(x) ; invisible(gc(full = TRUE))
	structure(paths, class = "c1_pgs_columns")
}

# Review additions need only anchor scores. Never reload the entire wide PGS
# table after the bounded-memory main scan has finished.
c1_read_pgs_anchors <- function(file, features) {
	directory <- tempfile("c1-pgs-anchors-")
	on.exit(unlink(directory, recursive = TRUE), add = TRUE)
	columns <- c1_pgs_disk_columns(file, directory, features = features)
	as_tibble(setNames(lapply(names(columns), function(n) columns[[n]]), names(columns)))
}

`[[.c1_pgs_columns` <- function(x, i, ...) {
	path <- unclass(x)[[i]]
	if (is.null(path)) return(NULL)
	readRDS(path)
}
`$.c1_pgs_columns` <- function(x, name) x[[name]]
`[.c1_pgs_columns` <- function(x, i, j, drop = FALSE) {
	if (!missing(i)) stop("PGS disk columns support column selection only")
	paths <- unclass(x)
	if (!missing(j)) paths <- paths[j]
	if (any(vapply(paths, is.null, logical(1)))) stop("Unknown PGS score column")
	structure(paths, class = "c1_pgs_columns")
}

c1_with_pgs_columns <- function(expr) {
	directory <- tempfile("c1-pgs-columns-")
	old <- options(le8.pgs_column_dir = directory)
	on.exit({ options(old); unlink(directory, recursive = TRUE) }, add = TRUE)
	force(expr)
}

# PGS uses the measured cohort's IDs, but not its wide omics matrix. Release
# that binding while fitting, then restore the exact table for downstream plots.
# Accept a binding name so a forced data argument cannot retain the R object.
c1_with_parked_data <- function(name, expr, envir = parent.frame()) {
	stopifnot(is.character(name), length(name) == 1L, exists(name, envir, inherits = FALSE))
	directory <- tempfile("c1-parked-data-")
	dir.create(directory, mode = "0700")
	on.exit(unlink(directory, recursive = TRUE), add = TRUE)
	path <- file.path(directory, "data.rds")
	saveRDS(get(name, envir, inherits = FALSE), path, compress = FALSE)
	Sys.chmod(path, "0600")
	on.exit({ invisible(gc(full = TRUE)); assign(name, readRDS(path), envir = envir) },
		add = TRUE, after = FALSE)
	rm(list = name, envir = envir)
	invisible(gc(full = TRUE))
	message('[LE8] RESOURCE C1/PGS: parked measured data on disk (',
		round(file.info(path)$size / 1024^3, 3), ' GiB); restoring after PGS')
	force(expr)
}

c1_saved_pgs_table <- function(rawdir, filename, cached = NULL) {
	valid <- function(x) is.data.frame(x) && is.numeric(x$p.value) &&
		any(is.finite(x$p.value) & x$p.value >= 0 & x$p.value <= 1)
	# Prefer the serialized estimates, retaining their original precision/FDR.
	if (valid(cached)) return(cached)
	if (is.null(rawdir)) return(NULL)
	path <- file.path(rawdir, filename)
	if (!file.exists(path) || file.size(path) == 0) return(NULL)
	x <- tryCatch(as_tibble(data.table::fread(path, showProgress = FALSE)), error = function(e) NULL)
	if (valid(x)) x else NULL
}

c1_saved_pgs_result <- function(rawdir) {
	if (is.null(rawdir)) return(list())
	path <- file.path(rawdir, "c1.res.rds")
	if (!file.exists(path)) return(list())
	x <- tryCatch(readRDS(path), error = function(e) NULL)
	if (is.list(x)) x else list()
}

c1_pgs_stage <- function(layer, features, covars, outcome = Y, rawdir = NULL,
		overlap_eids = NULL, measured_binding = NULL, envir = parent.frame()) {
	if (le8_c1_pgs_mode() == "skip") {
		ans <- list(signature = "skipped_by_request", score_file = NA_character_,
			status = tibble(status = "skipped_by_request", detail = "PGS association disabled (--pgs FALSE); not tested"),
			vldl_conditional = tibble(), score_map = character())
		old <- c1_saved_pgs_result(rawdir)
		prefix <- if (layer == "protein") "pwas" else "mwas"
		reused <- character()
		for (kind in c("incident", "prevalent", "attained_age", "incident_same_omic",
				"prevalent_same_omic", "attained_age_same_omic")) {
			file_kind <- if (grepl("_same_omic$", kind)) kind else paste0(kind, "_full_genetic")
			saved <- c1_saved_pgs_table(rawdir, paste0(prefix, "_pgs_", file_kind, ".csv"), old[[paste0("pgs_", kind)]])
			ans[[kind]] <- if (is.null(saved)) empty_c1_pgs_assoc(features) else saved
			if (!is.null(saved)) reused <- c(reused, kind)
		}
		if (length(reused)) {
			ans$signature <- old$meta$pgs_scan_signature %||% "saved_aggregate_no_refit"
			if (all(c("term", "score_column") %in% names(ans$incident))) {
				mapped <- ans$incident[!is.na(ans$incident$score_column) & nzchar(ans$incident$score_column), ]
				ans$score_map <- setNames(mapped$score_column, mapped$term)
			}
			ans$status <- tibble(status = "reused_saved_results", requested_mode = "skip",
				analyses_retained = length(reused), detail = "Saved PGS fits retained without refitting; original cohort and model definitions apply")
			ans$vldl_conditional <- c1_saved_pgs_table(rawdir, "c1.L_VLDL_TG_pct_pgs_conditional.csv",
				old$L_VLDL_TG_pct_pgs_conditional) %||% tibble()
			message("[LE8] DONE C1/", layer, " PGS: retained ", length(reused), " saved analyses; --pgs FALSE prevents refitting")
		} else message("[LE8] SKIP C1/", layer, " PGS: no saved fits; disabled by --pgs FALSE; ABM does not require this scan")
		return(ans)
	}
	# Resolve caller arguments before temporarily removing its measured table.
	force(layer); force(features); force(covars); force(outcome); force(rawdir); force(overlap_eids)
	run <- function() c1_with_pgs_columns(run_c1_pgs_scan(layer, features, covars, outcome,
		rawdir, overlap_eids = overlap_eids))
	if (is.null(measured_binding)) run() else c1_with_parked_data(measured_binding, run(), envir)
}

map_c1_pgs_columns <- function(features, nms) {
	one <- function(f) {
		candidates <- c(
			paste0(f, ".pgs"), paste0(f, "_pgs"), paste0(f, ".PGS"),
			paste0(f, "_PGS"), paste0(f, "_GRS"), paste0("GRS_", f), paste0(f, ".SCORE_SUM"), f
		)
		hit <- candidates[candidates %in% nms]
		if (length(hit)) hit[[1]] else NA_character_
	}
	ans <- setNames(vapply(features, one, character(1)), features)
	ans[!is.na(ans)]
}

empty_c1_pgs_assoc <- function(features, score_columns = character()) {
	tibble(
		term = features, score_column = unname(score_columns[features]),
		estimate = NA_real_, beta = NA_real_, std.error = NA_real_, conf.low = NA_real_,
		conf.high = NA_real_, statistic = NA_real_, p.value = NA_real_,
		N_total = NA_integer_, N_event = NA_integer_, FDR = NA_real_
	)
}

# Atomic per-feature checkpoints survive an interrupted transaction workspace.
c1_save_checkpoint <- function(value, path) {
	dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
	tmp <- tempfile('.checkpoint-', tmpdir = dirname(path))
	on.exit(unlink(tmp), add = TRUE)
	saveRDS(value, tmp, compress = FALSE)
	if (!file.rename(tmp, path)) stop('Cannot save C1 checkpoint: ', path, call. = FALSE)
	invisible(value)
}

# Compile the six fixed model designs once, retaining the original routines as
# fallbacks for missing scores, unusual designs, warnings or separated logits.
# Numerical formulas, Efron ties, score scaling and checkpoint identity stay fixed.
c1_pgs_fast_fitter <- function(original) {
	if (!toupper(Sys.getenv("C1_PGS_FAST", "TRUE")) %in% c("TRUE", "1")) return(original)
	e <- environment(original)
	needed <- c("base", "covars", "score_map", "score_values", "tvar", "evar")
	if (!all(vapply(needed, exists, logical(1), envir = e, inherits = FALSE))) return(original)
	base <- e$base ; covars <- e$covars
	prepare <- function(kind, same = FALSE) {
		cv <- if (kind == "age") setdiff(covars, unique(c("age", grep("^age($|[._])", covars, value = TRUE, ignore.case = TRUE)))) else covars
		response <- switch(kind, incident = c(e$tvar, e$evar), prev = "prevalent_status", age = c(".attained_entry", ".attained_exit", e$evar))
		d <- as.data.frame(base[, unique(c(response, cv)), drop = FALSE])
		ok <- complete.cases(d)
		if (same) ok <- ok & base$.omic_overlap %in% TRUE
		if (kind == "prev") for (nm in names(d)) if (is.numeric(d[[nm]])) ok <- ok & is.finite(d[[nm]])
		if (kind == "age") ok <- ok & d$.attained_exit > d$.attained_entry
		rows <- which(ok) ; d <- d[rows, , drop = FALSE]
		d$.pgs_score <- 0
		drop <- if (kind == "prev") cv[vapply(d[cv], function(v) length(unique(v)) < 2L, logical(1))] else character()
		cv <- setdiff(cv, drop)
		form <- as.formula(paste("~", paste(bt(c(".pgs_score", cv)), collapse = " + ")))
		# glm drops unused factor levels in its model frame; coxph retains them.
		mf <- model.frame(form, d, drop.unused.levels = kind == "prev", na.action = na.fail)
		x <- model.matrix(form, mf)
		if (kind != "prev") x <- x[, colnames(x) != "(Intercept)", drop = FALSE]
		y <- switch(kind, incident = survival::Surv(d[[e$tvar]], d[[e$evar]]),
			prev = d$prevalent_status, age = survival::Surv(d$.attained_entry, d$.attained_exit, d[[e$evar]]))
		if (kind != "prev") y <- survival::aeqSurv(y)
		if (any(!is.finite(x)) || any(!is.finite(y))) stop("Nonfinite fixed model design")
		event <- if (kind == "prev") y else d[[e$evar]]
		list(kind = kind, rows = rows, x = x, y = y, event = event, N = length(rows),
			cases = sum(event == 1), column = match(".pgs_score", colnames(x)), drop = paste(drop, collapse = ";"))
	}
	designs <- tryCatch(list(incident = prepare("incident"), prevalent = prepare("prev"), attained_age = prepare("age"),
		incident_same_omic = prepare("incident", TRUE), prevalent_same_omic = prepare("prev", TRUE), attained_age_same_omic = prepare("age", TRUE)), error = function(error) NULL)
	if (is.null(designs)) return(original)
	one <- function(model, scores, feature, column) {
		n <- model$N ; ne <- model$cases ; kind <- model$kind
		ans <- tibble(term = feature, estimate = NA_real_, beta = NA_real_, std.error = NA_real_,
			conf.low = NA_real_, conf.high = NA_real_, statistic = NA_real_, p.value = NA_real_, N_total = n, N_event = ne)
		if (kind == "age") ans$time_scale <- "attained age with delayed entry"
		if (kind == "prev") {
			ans$status <- "insufficient_data" ; ans$warning <- "" ; ans$dropped_constant_covariates <- "" ; ans$fit_method <- "not_fitted"
		}
		finish <- function(x) { x$FDR <- x$p.value ; x$score_column <- column ; x }
		if (n < 500L || ne < 20L || length(unique(model$event)) < 2L || (kind == "prev" && n - ne < 20L)) return(finish(ans))
		g <- scores[model$rows]
		if (kind == "prev") g <- suppressWarnings(as.numeric(as.character(g)))
		sx <- sd(g)
		if (!is.finite(sx) || sx <= 0) {
			if (kind == "prev") ans$status <- "constant_exposure"
			return(finish(ans))
		}
		x <- model$x
		x[, model$column] <- if (kind == "prev") (g - mean(g)) / sx else as.numeric(scale(g))
		warnings <- character()
		fit <- tryCatch(withCallingHandlers({
			if (kind == "prev") glm.fit(x, model$y, family = binomial(), control = glm.control(maxit = 100)) else {
				fitter <- if (kind == "age") survival::agreg.fit else survival::coxph.fit
				fitter(x, model$y, strata = integer(), offset = rep(0, n), init = NULL,
					control = survival::coxph.control(), weights = rep(1, n), method = "efron", rownames = NULL,
					resid = FALSE, nocenter = c(-1, 0, 1))
			}
		}, warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") }), error = function(error) NULL)
		if (is.null(fit) || length(warnings)) return(NULL)
		if (kind == "prev") {
			eta_case <- fit$linear.predictors[model$y == 1] ; eta_control <- fit$linear.predictors[model$y == 0]
			separation <- all(is.finite(fit$linear.predictors)) && min(eta_case) >= max(eta_control) - 1e-8 && max(eta_case) > min(eta_control) + 1e-8
			if (!isTRUE(fit$converged) || isTRUE(fit$boundary) || separation) return(NULL)
			class(fit) <- c("glm", "lm")
			sm <- coef(summary(fit))
			if (!".pgs_score" %in% rownames(sm)) return(NULL)
			b <- unname(sm[".pgs_score", "Estimate"]) ; se <- unname(sm[".pgs_score", "Std. Error"])
			ans$status <- "ok" ; ans$fit_method <- "glm_mle" ; ans$dropped_constant_covariates <- model$drop
		} else { b <- unname(fit$coefficients[model$column]) ; se <- sqrt(fit$var[model$column, model$column]) }
		if (!is.finite(b) || !is.finite(se) || se <= 0) return(NULL)
		ans$estimate <- exp(b) ; ans$beta <- b ; ans$std.error <- se
		ans$conf.low <- exp(b - 1.96 * se) ; ans$conf.high <- exp(b + 1.96 * se)
		ans$statistic <- b / se ; ans$p.value <- 2 * pnorm(abs(b / se), lower.tail = FALSE)
		finish(ans)
	}
	fast <- function(feature) {
		column <- e$score_map[[feature]] ; scores <- e$score_values(column)
		if (any(!is.finite(scores))) return(original(feature))
		out <- lapply(designs, one, scores = scores, feature = feature, column = column)
		if (any(vapply(out, is.null, logical(1)))) original(feature) else out
	}
	attr(fast, "pgs_design_rows") <- max(vapply(designs, function(d) d$N, integer(1)))
	attr(fast, "pgs_design_columns") <- max(vapply(designs, function(d) ncol(d$x), integer(1)))
	message("[LE8] PROGRESS C1/PGS: six fixed model designs cached; fast fitting enabled")
	fast
}

c1_pgs_checkpoint_scan <- function(score_map, fit_feature, signature, layer, workers = N_CORES) {
	checkpoint <- le8_cache_dir('c1_pgs', layer, signature)
	if (LE8_REPLACE && dir.exists(checkpoint)) unlink(checkpoint, recursive = TRUE)
	dir.create(checkpoint, recursive = TRUE, showWarnings = FALSE)
	features <- names(score_map)
	kinds <- c('incident', 'prevalent', 'attained_age', 'incident_same_omic', 'prevalent_same_omic', 'attained_age_same_omic')
	valid <- function(value, feature) is.list(value) && all(kinds %in% names(value)) &&
		all(vapply(value[kinds], function(z) is.data.frame(z) && nrow(z) == 1L &&
			identical(z$term, feature) && identical(z$score_column, unname(score_map[[feature]])), logical(1)))
	file_for <- function(feature) file.path(checkpoint, paste0(pgs_hash(feature), '.rds'))
	rows <- setNames(vector('list', length(features)), features)
	for (feature in features) {
		path <- file_for(feature)
		if (!file.exists(path)) next
		old <- tryCatch(readRDS(path), error = function(e) NULL)
		if (identical(old$signature, signature) && valid(old$result, feature)) rows[[feature]] <- old$result
	}
	pending <- features[vapply(rows, is.null, logical(1))]
	resumed <- length(features) - length(pending)
	if (length(pending)) fit_feature <- c1_pgs_fast_fitter(fit_feature)
	# Bound workspace by the actual full-cohort design instead of assigning the
	# same 8 GiB to every model. Includes 40 dense work matrices plus 1.5 GiB;
	# the scheduler separately reserves parent/fork copies and the phase reserve.
	# User memory claims still take precedence, and uncompiled fits retain 8 GiB.
	if (!is.null(attr(fit_feature, "pgs_design_rows")) && !nzchar(Sys.getenv("LE8_CPU_TASK_MEMORY_GIB", ""))) {
		claim <- max(2, 1.5 + 40 * 8 * attr(fit_feature, "pgs_design_rows") *
			(attr(fit_feature, "pgs_design_columns") + 4) / 1024^3)
		Sys.setenv(LE8_CPU_TASK_MEMORY_GIB = as.character(claim))
		on.exit(Sys.unsetenv("LE8_CPU_TASK_MEMORY_GIB"), add = TRUE)
	}
	workers <- le8_worker_plan(length(pending),'pgs',
        if(Sys.getenv('LE8_PGS_WORKERS','auto')=='auto') if(nzchar(Sys.getenv('LSB_JOBID'))) workers else min(4L,workers) else as.integer(Sys.getenv('LE8_PGS_WORKERS'))) 
	message('[LE8] PROGRESS C1/PGS ', layer, ': resumed=', resumed, '/', length(features), ' workers=', workers,
		' checkpoint=', checkpoint)
	started <- proc.time()[['elapsed']] ; last_report <- started ; completed <- resumed
	complete <- function(feature) {
		result <- fit_feature(feature)
		if (!valid(result, feature)) stop('Incomplete PGS result for ', feature, call. = FALSE)
		c1_save_checkpoint(list(signature = signature, result = result), file_for(feature))
		# All six model frames have returned; collect once per feature, not per model.
		invisible(gc())
		if (workers == 1L) {
			completed <<- completed + 1L
			now <- proc.time()[['elapsed']]
			if (now - last_report >= 60) {
				message('[LE8] PROGRESS C1/PGS ', layer, ': ', completed, '/', length(features),
					' validated; last=', feature, '; elapsed=', round((now - started) / 60, 1), ' min')
				last_report <<- now
			}
		}
		result
	}
    if(length(pending)) {
        values <- le8_dynamic_map(as.list(pending),complete,workers=workers,block_size=4L,seed=SEED,task_ids=pending)
        if(any(vapply(seq_along(pending),function(i) !valid(values[[i]],pending[[i]]),logical(1))))
            stop('PGS worker failed; completed feature checkpoints retained; scan is incomplete.',call.=FALSE)
        rows[pending] <- values
    }
    message('[LE8] PROGRESS C1/PGS ',layer,': ',length(features),'/',length(features),' validated; resumed=',resumed,
        '; elapsed=',round((proc.time()[['elapsed']]-started)/60,1),' min')

	unname(rows)
}

run_c1_pgs_scan <- function(
	layer, features, covars, outcome = Y, rawdir = NULL,
	overlap_eids = NULL
) {
	score_file <- find_c1_pgs_file(layer)
	overlap_eids <- as.character(overlap_eids %||% character())
	overlap_signature <- if (!length(overlap_eids)) "none" else le8_hash_object(sort(unique(overlap_eids)))
	signature <- pgs_hash(list(C1_PGS_SCAN_VERSION, c1_pgs_signature(layer), overlap_signature,
		outcome = outcome, covars = covars, features = features, baseline = LE8_BASELINE_VERSION,
		options = le8_analysis_options(), phenotypes = pgs_stamp(c(file.path(indir, "Rdata/all.rds"), file.path(indir, "rap/vip.tab.gz"))),
		max_scores = Sys.getenv("C1_PGS_MAX", "0"), follow_end = date_follow_end,
		methods = lapply(c("cox_scan", "cox_scan_delayed_entry", "logistic_scan", "make_outcome", "t2e",
			"le8_select_phenotypes", "le8_rebuild_baseline", "make_prevalent_status", "add_attained_age_time",
			"filter_analysis_cohort", "map_c1_pgs_columns", "run_c1_pgs_scan"), function(name) {
			fun <- get(name, mode = "function") ; list(formals(fun), body(fun))
		}), packages = vapply(c("survival", "stats"), function(p) as.character(packageVersion(p)), character(1))
	))
	cache <- if (is.null(rawdir)) NA_character_ else file.path(rawdir, "c1.pgs_scan.rds")
	if (!is.na(cache) && cache_valid(cache)) {
		old <- tryCatch(readRDS(cache), error = function(e) NULL)
		if (is.list(old) && identical(old$signature, signature) &&
			all(c("status", "incident", "prevalent", "attained_age") %in% names(old))) {
			message("C1/", layer, ": reuse inherited-omic PGS scans")
			return(old)
		}
	}
	empty <- list(
		signature = signature, score_file = score_file,
		status = tibble(status = "unavailable", detail = if (is.na(score_file))
			"Canonical prot.pgs.gz/met.pgs.gz was not found" else "No assayed feature matched a PGS column"),
		incident = empty_c1_pgs_assoc(features), prevalent = empty_c1_pgs_assoc(features),
		attained_age = empty_c1_pgs_assoc(features),
		incident_same_omic = empty_c1_pgs_assoc(features),
		prevalent_same_omic = empty_c1_pgs_assoc(features),
		attained_age_same_omic = empty_c1_pgs_assoc(features),
		vldl_conditional = tibble(), score_map = character()
	)
	if (is.na(score_file)) {
		warning("C1/", layer, ": inherited-score file is unavailable; PGS panels will be blank.", call. = FALSE)
		return(empty)
	}
	# read_all() transiently loads the full phenotype RDS. Finish that work and
	# collect its unused columns before loading the much wider genetic scores.
	message("C1/", layer, ": prepare PGS phenotypes")
	need <- unique(c(
		"eid", "ethnic.c", covars, "birth_date", "date_attend", "date_lost",
		"date_death", paste0("fod_icd10_", outcome), paste0("cnt_icd10_", outcome)
	))
	ph <- read_all(need) |>
		filter_analysis_cohort() |>
		make_outcome(outcome) |>
		add_attained_age_time(outcome)
	ph$prevalent_status <- make_prevalent_status(ph, outcome)
	# Do not remove this conversion; see read_c1_pgs().
	ph$eid <- as.character(ph$eid)
	invisible(gc(full = TRUE))
	message("C1/", layer, ": load PGS scores: ", score_file)
	scores <- read_c1_pgs(score_file)
	score_map <- map_c1_pgs_columns(features, names(scores))
	max_scores <- suppressWarnings(as.integer(Sys.getenv("C1_PGS_MAX", unset = "0")))
	if (is.finite(max_scores) && max_scores > 0) score_map <- head(score_map, max_scores)
	if (!length(score_map)) return(empty)
	# Select columns without copying their vectors. A row subset of the entire
	# protein score table would allocate another multi-GiB table before fitting.
	scores <- scores[, unique(c("eid", unname(score_map))), drop = FALSE]
	idx <- match(le8_align_id_values(scores$eid, ph$eid), ph$eid)
	score_rows <- which(!is.na(idx))
	base <- ph[idx[score_rows], , drop = FALSE]
	base$.omic_overlap <- if (length(overlap_eids)) base$eid %in% overlap_eids else TRUE
	rm(ph, idx) ; invisible(gc(full = TRUE))
	# Preserve score-file order and full precision, materializing only the
	# current feature (also used by the metabolite conditional models below).
	score_values <- function(column) suppressWarnings(as.numeric(scores[[column]][score_rows]))
	tvar <- paste0(outcome, ".t2e") ; evar <- paste0(outcome, ".Yt2e")
	covars <- intersect(covars, names(base))

	message("C1/", layer, ": scan ", length(score_map), " inherited omic scores; N=", nrow(base),
		"; same-omic N=", sum(base$.omic_overlap))
	fit_feature <- function(feature) {
		gcol <- score_map[[feature]]
		d <- base
		d$.pgs_score <- score_values(gcol)
		inc <- cox_scan(d, ".pgs_score", covars, outcome, time_var = tvar, event_var = evar) |>
			mutate(term = feature, score_column = gcol)
		prev <- logistic_scan(d, ".pgs_score", covars, "prevalent_status") |>
			mutate(term = feature, score_column = gcol)
		age <- cox_scan_delayed_entry(d, ".pgs_score", setdiff(
			covars,
			unique(c("age", grep("^age($|[._])", covars, value = TRUE, ignore.case = TRUE)))
		), outcome) |>
			mutate(term = feature, score_column = gcol)
		ds <- d[d$.omic_overlap %in% TRUE, , drop = FALSE]
		inc_same <- cox_scan(ds, ".pgs_score", covars, outcome, time_var = tvar, event_var = evar) |>
			mutate(term = feature, score_column = gcol)
		prev_same <- logistic_scan(ds, ".pgs_score", covars, "prevalent_status") |>
			mutate(term = feature, score_column = gcol)
		age_same <- cox_scan_delayed_entry(ds, ".pgs_score", setdiff(
			covars,
			unique(c("age", grep("^age($|[._])", covars, value = TRUE, ignore.case = TRUE)))
		), outcome) |>
			mutate(term = feature, score_column = gcol)
		list(
			incident = inc, prevalent = prev, attained_age = age,
			incident_same_omic = inc_same, prevalent_same_omic = prev_same,
			attained_age_same_omic = age_same
		)
	}
	rows <- c1_pgs_checkpoint_scan(score_map, fit_feature, signature, layer)
	finish <- function(kind) bind_rows(lapply(rows, `[[`, kind)) |>
		mutate(FDR = p.adjust(p.value, "BH")) |>
		arrange(p.value)
	vldl_conditional <- tibble()
	if (layer == "metabolite" && "L_VLDL_TG.pct" %in% names(score_map)) {
		comparator_features <- intersect(
			c("L_VLDL_TG", "Total_TG", "ApoB", "VLDL_size"),
			names(score_map)
		)
		model_sets <- c(
			list(`Target PGS only` = character()),
			setNames(lapply(comparator_features, c), paste0("+ ", comparator_features))
		)
		if (length(comparator_features) > 1L)
			model_sets[["+ all burden/size PGS"]] <- comparator_features
		dd <- base
		target_name <- ".pgs_L_VLDL_TG_pct"
		dd[[target_name]] <- score_values(score_map[["L_VLDL_TG.pct"]])
		zmap <- setNames(character(length(comparator_features)), comparator_features)
		for (feature in comparator_features) {
			zn <- paste0(".pgs_", make.names(feature)) ; zmap[[feature]] <- zn
			dd[[zn]] <- score_values(score_map[[feature]])
		}
		same_n_need <- unique(c(tvar, evar, covars, target_name, unname(zmap)))
		dd <- dd[complete.cases(dd[, same_n_need, drop = FALSE]), , drop = FALSE]
		for (nm in c(target_name, unname(zmap))) dd[[nm]] <- as.numeric(scale(dd[[nm]]))
		vldl_conditional <- map_dfr(names(model_sets), function(model_name) {
			adjust_features <- model_sets[[model_name]] ; xs <- c(target_name, unname(zmap[adjust_features]))
			empty_row <- tibble(
				model = model_name, target = "L_VLDL_TG.pct PGS", adjusters =
					paste(adjust_features, collapse = ";"), beta = NA_real_, std.error = NA_real_, conf.low = NA_real_,
				conf.high = NA_real_, p.value = NA_real_, N_total = nrow(dd), N_event = sum(dd[[evar]] == 1),
				max_abs_score_correlation = NA_real_, exposure_condition_number = NA_real_
			)
			if (nrow(dd) < 500 || sum(dd[[evar]] == 1) < 20) return(empty_row)
			ff <- as.formula(paste0(
				"Surv(", bt(tvar), ",", bt(evar), ") ~ ",
				paste(bt(c(xs, covars)), collapse = " + ")
			))
			fit <- tryCatch(coxph(ff, dd, ties = "efron"), error = function(e) NULL)
			if (is.null(fit)) return(empty_row)
			sm <- coef(summary(fit)) ; if (!target_name %in% rownames(sm)) return(empty_row)
			b <- sm[target_name, "coef"] ; se <- sm[target_name, "se(coef)"]
			cm <- if (length(xs) > 1L) cor(dd[, xs, drop = FALSE]) else matrix(1, 1, 1)
			max_cor <- if (length(xs) > 1L) max(abs(cm[1, - 1]), na.rm = TRUE) else 0
			cond <- if (length(xs) > 1L) tryCatch(kappa(cm), error = function(e) NA_real_) else 1
			tibble(
				model = model_name, target = "L_VLDL_TG.pct PGS", adjusters = paste(adjust_features, collapse = ";"),
				beta = b, std.error = se, conf.low = b - 1.96 * se, conf.high = b + 1.96 * se,
				p.value = sm[target_name, "Pr(>|z|)"], N_total = nrow(dd), N_event = sum(dd[[evar]] == 1),
				max_abs_score_correlation = max_cor, exposure_condition_number = cond
			)
		}) |> mutate(
			FDR = p.adjust(p.value, "BH"),
			interpretation = "Exploratory multivariable PGS association; not multivariable MR"
		)
	}
	ans <- list(
		signature = signature, score_file = score_file,
		status = tibble(
			status = "ok", detail = paste(length(score_map), "matched PGS columns"),
			score_file = score_file, genotype_rows = length(score_rows), phenotype_matches = nrow(base),
			same_omic_rows = sum(base$.omic_overlap),
			adjustment = paste(covars, collapse = ";")
		),
		incident = finish("incident"), prevalent = finish("prevalent"),
		attained_age = finish("attained_age"),
		incident_same_omic = finish("incident_same_omic"),
		prevalent_same_omic = finish("prevalent_same_omic"),
		attained_age_same_omic = finish("attained_age_same_omic"),
		vldl_conditional = vldl_conditional, score_map = score_map
	)
	if (!is.na(cache)) c1_save_checkpoint(ans, cache)
	ans
}

build_pgs_actual_concordance <- function(pgs_full, observed, pgs_same = NULL) {
	analyses <- c(
		incident = "Incident", prevalent = "Baseline prevalent",
		attained_age = "Attained-age delayed entry"
	)
	map_dfr(names(analyses), function(nm) {
		g <- as_tibble(pgs_full[[nm]] %||% tibble())
		s <- as_tibble((pgs_same %||% list())[[nm]] %||% tibble())
		o <- as_tibble(observed[[nm]] %||% tibble())
		if (!nrow(g) && !nrow(s) && !nrow(o)) return(tibble())
		if (nrow(g) && !"score_column" %in% names(g)) g$score_column <- NA_character_
		if (nrow(s) && !"score_column" %in% names(s)) s$score_column <- NA_character_
		gg <- if (nrow(g)) g |> transmute(
			feature = term, score_column,
			pgs_full_beta = beta, pgs_full_se = std.error, pgs_full_p = p.value,
			pgs_full_FDR = FDR, pgs_full_N = N_total, pgs_full_events = N_event
		) else
			tibble(
				feature = character(), score_column = character(), pgs_full_beta = double(),
				pgs_full_se = double(), pgs_full_p = double(), pgs_full_FDR = double(),
				pgs_full_N = double(), pgs_full_events = double()
			)
		ss <- if (nrow(s)) s |> transmute(
			feature = term,
			pgs_same_beta = beta, pgs_same_se = std.error, pgs_same_p = p.value,
			pgs_same_FDR = FDR, pgs_same_N = N_total, pgs_same_events = N_event
		) else
			tibble(
				feature = character(), pgs_same_beta = double(), pgs_same_se = double(),
				pgs_same_p = double(), pgs_same_FDR = double(), pgs_same_N = double(),
				pgs_same_events = double()
			)
		oo <- if (nrow(o)) o |> transmute(
			feature = term, observed_beta = beta,
			observed_se = std.error, observed_p = p.value, observed_FDR = FDR,
			observed_N = N_total, observed_events = N_event
		) else
			tibble(
				feature = character(), observed_beta = double(), observed_se = double(),
				observed_p = double(), observed_FDR = double(), observed_N = double(),
				observed_events = double()
			)
		full_join(gg, ss, by = "feature") |>
			full_join(oo, by = "feature") |>
			mutate(
				analysis = analyses[[nm]],
				# Compatibility aliases now refer explicitly to the full genetic cohort.
				pgs_beta = pgs_full_beta, pgs_p = pgs_full_p, pgs_FDR = pgs_full_FDR,
				pgs_N = pgs_full_N, pgs_events = pgs_full_events,
				pgs_supported = ifelse(is.finite(pgs_full_FDR), pgs_full_FDR < .05, NA),
				observed_supported = ifelse(is.finite(observed_FDR), observed_FDR < .05, NA),
				sign_concordant = ifelse(is.finite(pgs_full_beta) & is.finite(observed_beta),
					sign(pgs_full_beta) == sign(observed_beta), NA),
				same_omic_sign_concordant = ifelse(is.finite(pgs_same_beta) & is.finite(observed_beta),
					sign(pgs_same_beta) == sign(observed_beta), NA),
				beta_difference_full = observed_beta - pgs_full_beta,
				beta_difference_same_omic = observed_beta - pgs_same_beta,
				evidence_pattern = case_when(
					is.na(pgs_supported) | is.na(observed_supported) ~ "Unavailable comparison",
					pgs_supported & observed_supported & sign_concordant ~ "Both, same direction",
					pgs_supported & observed_supported & !sign_concordant ~ "Both, opposite direction",
					pgs_supported & !observed_supported ~ "PGS only",
					!pgs_supported & observed_supported ~ "Observed only",
					TRUE ~ "Neither at FDR 5%"
				)
			)
	})
}

plot_pgs_actual_concordance <- function(x, anchors = character()) {
	d <- as_tibble(x)
	fmt_n <- function(v) {
		n <- sort(unique(as.integer(v[is.finite(v)])))
		if (!length(n)) return("NA")
		z <- if (length(n) == 1L) n else range(n)
		paste(format(z, big.mark = ",", scientific = FALSE, trim = TRUE), collapse = "–")
	}
	one_panel <- function(xvar, nvar, panel_title, xlab) {
		z <- d |> filter(is.finite(.data[[xvar]]), is.finite(observed_beta))
		if (!nrow(z)) return(blank_plot(panel_title, "No matched PGS–observed effect pair was estimable"))
		facets <- z |>
			group_by(analysis) |>
			summarise(
				facet = paste0(
					first(analysis), "\nPGS N = ", fmt_n(.data[[nvar]]),
					"; measured N = ", fmt_n(observed_N)
				), .groups = "drop"
			)
		z <- z |>
			left_join(facets, by = "analysis") |>
			group_by(analysis) |>
			mutate(
				.discord = abs(observed_beta - .data[[xvar]]),
				label = ifelse(feature %in% anchors | min_rank(desc(.discord)) <= 6, feature, NA_character_),
				direction = ifelse(sign(observed_beta) == sign(.data[[xvar]]),
					"Same direction", "Opposite direction"
				)
			) |>
			ungroup()
		st <- z |>
			group_by(facet) |>
			summarise(
				rho = suppressWarnings(cor(.data[[xvar]], observed_beta, method = "spearman", use = "complete.obs")),
				stat_label = ifelse(is.finite(rho), sprintf("Spearman rho = %.2f", rho), "Spearman rho = NA"),
				.groups = "drop"
			)
		ggplot(z, aes(x = .data[[xvar]], y = observed_beta, color = direction)) +
			geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey58") +
			geom_hline(yintercept = 0, color = "grey82") +
			geom_vline(xintercept = 0, color = "grey82") +
			geom_point(alpha = .62, size = 1.65) +
			geom_text(
				data = st, aes(x =  - Inf, y = Inf, label = stat_label), inherit.aes = FALSE,
				hjust =  - .04, vjust = 1.25, size = 2.5, fontface = "bold", color = "grey30"
			) +
			ggrepel::geom_text_repel(aes(label = label),
				size = 2.25, max.overlaps = 24,
				seed = 91, show.legend = FALSE
			) +
			facet_wrap( ~ facet, scales = "free", nrow = 1) +
			scale_color_manual(values = c(
				"Same direction" = "#1B9E77",
				"Opposite direction" = "#D7301F"
			)) +
			labs(
				title = panel_title,
				subtitle = "Effects, not P values, are compared; both predictors are standardized within their own model",
				x = xlab, y = "Measured adult omic: log HR/OR per 1 SD", color = NULL
			) +
			theme_5c(8) +
			theme(legend.position = "bottom")
	}
	pa <- one_panel(
		"pgs_full_beta", "pgs_full_N",
		"a. Full genetic cohort: inherited versus measured effect size",
		"Inherited omic PGS: log HR/OR per 1 SD"
	)
	pb <- one_panel(
		"pgs_same_beta", "pgs_same_N",
		"b. Same-omic-subset sensitivity",
		"Inherited omic PGS in assay subset: log HR/OR per 1 SD"
	)
	pa / pb + plot_layout(heights = c(1, 1)) +
		plot_annotation(caption = paste0(
			"PGS is fixed at conception but is not a biomarker measured at birth. ",
			"Effect concordance is descriptive and is not an MR or mediation estimate."
		))
}

# Cross-module PGS triangulation and matched-PGS associations
# Locus-resolved triangulation. A genome-wide PGS is never an input to coloc.
# Keep every tested region; overlapping regions are not independent discoveries.
pgs_coloc_loci <- function(x, h4 = .70) {
	d <- as.data.frame(x) ; if (!nrow(d) || !all(c("feature", "PP.H4") %in% names(d))) return(data.frame())
	numeric_cols <- c("chr", "start", "end", "PP.H3", "PP.H4_robust_min", "credible_set_n")
	for (n in numeric_cols) if (!n %in% names(d)) d[[n]] <- NA_real_
	for (n in c("locus", "locus_class", "status", "lead_shared")) if (!n %in% names(d)) d[[n]] <- NA_character_
	d$chr <- sub("^chr", "", as.character(d$chr), ignore.case = TRUE)
	d$prior_tested <- is.finite(d$PP.H4_robust_min)
	d$robust_coloc <- d$status %in% "ok" & d$prior_tested & d$PP.H4_robust_min >= h4
	d$locus_evidence <- ifelse(!d$status %in% "ok", "Unavailable / failed",
		ifelse(d$robust_coloc, "H4 robust across tested priors", ifelse(d$PP.H4 >= h4 & !d$prior_tested,
			"H4 default; prior sensitivity unavailable", ifelse(d$PP.H4 >= h4, "H4 sensitive to priors",
				ifelse(is.finite(d$PP.H3) & d$PP.H3 >= h4, "H3: distinct signals favored", "No strong H3/H4 support")
			)
		))
	)
	d$region_cluster <- NA_character_
	for (ch in unique(d$chr[!is.na(d$chr)])) {
		ix <- which(d$chr == ch & is.finite(d$start) & is.finite(d$end) & d$start <= d$end)
		ix <- ix[order(d$start[ix], d$end[ix])] ; right <-  - Inf ; k <- 0L
		for (i in ix) {
			if (d$start[i] > right) {
				k <- k + 1L ; right <- d$end[i]
			} else right <- max(right, d$end[i]) ; d$region_cluster[i] <- paste0("chr", ch, "_region", k)
		}
	}
	# Unknown coordinates are not merged based only on a reused lead label.
	missing <- which(is.na(d$region_cluster)) ; d$region_cluster[missing] <- paste0("unmapped_", missing)
	d$cluster_features <- vapply(d$region_cluster, function(k) length(unique(d$feature[d$region_cluster == k])), integer(1))
	d$cluster_robust_features <- vapply(d$region_cluster, function(k) length(unique(d$feature[d$region_cluster == k & d$robust_coloc])), integer(1))
	d$interpretation <- "Overlapping windows define a region cluster, not one fine-mapped causal signal; H4 is locus-specific"
	d
}
make_c3_pgs_integration <- function(c1 = list(), c2 = list(), coloc_summary = data.frame(), h4 = .70, focus = NULL) {
	loci <- pgs_coloc_loci(coloc_summary, h4)
	paired <- if (is.list(focus)) focus$paired else NULL
	if (is.data.frame(paired) && nrow(paired)) {
		z <- as.data.frame(paired) ; names(z)[names(z) == "measured_beta"] <- "observed_beta"
		names(z)[names(z) == "measured_p"] <- "observed_p" ; names(z)[names(z) == "measured_FDR"] <- "observed_FDR"
		z$matched_comparison <- TRUE
	} else {
		a <- c1$association_adj2 ; if (is.null(a)) a <- c1$association
		p <- c1$pgs_incident
		conv <- function(d, pgs = FALSE) {
			if (is.null(d) || !nrow(d)) return(data.frame(feature = character()))
			pre <- if (pgs) "pgs" else "observed" ; o <- data.frame(feature = d$term)
			o[[paste0(pre, "_beta")]] <- d$beta ; o[[paste0(pre, "_p")]] <- d$p.value ; o[[paste0(pre, "_FDR")]] <- d$FDR ; o
		}
		z <- merge(conv(a), conv(p, TRUE), by = "feature", all = TRUE) ; z$matched_comparison <- rep(FALSE, nrow(z))
	}
	features <- unique(c(z$feature, loci$feature))
	if (!length(features)) {
		z <- data.frame(feature = character()) ; attr(z, "loci") <- loci ; return(z)
	}
	z <- merge(data.frame(feature = features), z, by = "feature", all.x = TRUE)
	if (!nrow(z)) {
		attr(z, "loci") <- loci ; return(z)
	}
	for (n in c("observed_beta", "observed_p", "observed_FDR", "pgs_beta", "pgs_p", "pgs_FDR")) if (!n %in% names(z)) z[[n]] <- NA_real_
	if (!"matched_comparison" %in% names(z)) z$matched_comparison <- FALSE
	z$matched_comparison[is.na(z$matched_comparison)] <- FALSE
	z$observed_supported <- is.finite(z$observed_FDR) & z$observed_FDR < .05
	z$pgs_supported <- is.finite(z$pgs_FDR) & z$pgs_FDR < .05
	z$pgs_observed_sign_match <- is.finite(z$observed_beta) & is.finite(z$pgs_beta) & z$observed_beta * z$pgs_beta >= 0
	z$triangulation_class <- pgs_classify(z$observed_beta, z$pgs_beta, z$observed_FDR, z$pgs_FDR)
	z$n_loci_tested <- z$n_robust_loci <- z$n_region_clusters <- 0L ; z$robust_PP4 <- NA_real_ ; z$coloc_supported <- FALSE
	z$coloc_summary <- "Not tested / unavailable"
	for (i in seq_len(nrow(z))) {
		a <- loci[loci$feature == z$feature[i], , drop = FALSE] ; if (!nrow(a)) next
		z$n_loci_tested[i] <- sum(a$status %in% "ok") ; z$n_robust_loci[i] <- sum(a$robust_coloc)
		z$n_region_clusters[i] <- length(unique(a$region_cluster[a$robust_coloc]))
		z$robust_PP4[i] <- if (any(is.finite(a$PP.H4_robust_min))) max(a$PP.H4_robust_min, na.rm = TRUE) else NA_real_
		z$coloc_supported[i] <- any(a$robust_coloc)
		z$coloc_summary[i] <- paste(unique(paste(a$locus_class, a$locus_evidence, sep = ": ")), collapse = "; ")
	}
	z$inherited_locus_pattern <- z$observed_supported & z$pgs_supported & z$pgs_observed_sign_match & z$coloc_supported
	z$reactive_compatible_pattern <- FALSE # Absence of genetic support is not evidence of consequence.
	z$interpretation <- ifelse(z$matched_comparison,
		"Identical-sample associations; opposite directions do not establish antagonistic pleiotropy or causal partition",
		"Legacy different-sample screening only; run pgs_focus before comparing direction or statistical strength"
	)
	if (is.list(focus) && is.data.frame(focus$calibration) && nrow(focus$calibration)) z <- merge(z, focus$calibration, by = "feature", all.x = TRUE)
	z <- z[order(!(z$triangulation_class == "Both supported: opposite"), z$pgs_p, z$observed_p), , drop = FALSE]
	attr(z, "loci") <- loci ; z
}
read_c3_pgs_integration <- function(layer, outdir, coloc_summary) {
	get <- function(module, file) {
		p <- file.path(outdir, module, file) ; if (file.exists(p)) tryCatch(readRDS(p), error = function(e) list()) else list()
	}
	x <- make_c3_pgs_integration(
		get("c1_correlate", "c1.res.rds"), get("c2_cause", "c2.res.rds"),
		coloc_summary, get0("H4_STRONG", ifnotfound = .70), get("c1_correlate", "c1.pgs_focus.rds")
	)
	rd <- file.path(outdir, "c3_coloc") ; dir.create(rd, recursive = TRUE, showWarnings = FALSE)
	loci <- attr(x, "loci") ; clusters <- if (nrow(loci)) unique(loci[, c("region_cluster", "chr", "cluster_features", "cluster_robust_features")]) else data.frame()
	pgs_focus_export(list(features = x, loci = loci, region_clusters = clusters), rd, "c3.pgs_focus")
	# Refresh the established CSV name as well; downstream readers must not see
	# an old "PGS weak" label after a focused rerun.
	data.table::fwrite(as.data.frame(x), file.path(rd, "c3.pgs_observed_coloc_triangulation.csv"))
	x
}
plot_c3_pgs_integration <- function(x, outdir) {
	if (!nrow(x)) return(invisible(NULL))
	rd <- file.path(outdir, "c3_coloc") ; dir.create(rd, recursive = TRUE, showWarnings = FALSE)
	pp <- pgs_locus_panels(x, attr(x, "loci"))
	if (length(pp)) pgs_save_panels(
		pp, rd, "c3.Fig5.pgs_coloc_triangulation",
		list(features = as.data.frame(x), loci = attr(x, "loci")), "Measured / PGS discordance and locus evidence"
	)
	invisible(x)
}

# Matched biomarker PGS -> measured omic. This is calibration/association,
# not a disease PRS -> all proteins scan and not identification of mediation.
le8_pgs_bridge <- function(dat, features, fold, covars, disease, membership, layer, rawdir) {
	empty <- list(scan = tibble(), bridges = tibble(), status = tibble(status = "PGS input unavailable"))
	emit <- function(out) {
		for (nm in names(out)) write_raw_csv(out[[nm]], paste0("c4.matched_PGS_", nm, ".csv"), rawdir)
		out
	}
	f <- find_c1_pgs_file(layer)
	if (is.na(f) || !nzchar(f) || !file.exists(f)) return(emit(empty))
	message("C4: load matched omic PGS: ", f)
	scores <- read_c1_pgs(f)
	if (anyDuplicated(scores$eid) || anyDuplicated(dat$eid)) stop("Duplicate eid in omic/PGS input")
	mapping <- map_c1_pgs_columns(features, setdiff(names(scores), "eid"))
	if (!length(mapping)) return(emit(empty))
	idx <- match(as.character(dat$eid), le8_align_id_values(scores$eid, dat$eid))
	scores <- scores[idx, unname(mapping), drop = FALSE]
	covars <- intersect(covars, names(dat)) ; rows <- list()
	for (h in unique(fold)) for (feature in names(mapping)) {
		y <- suppressWarnings(as.numeric(dat[[feature]])) ; g <- as.numeric(scores[[mapping[[feature]]]])
		keep <- fold == h & is.finite(y) & is.finite(g) & complete.cases(dat[, covars, drop = FALSE])
		n <- sum(keep) ; r <- p <- NA_real_
		if (n >= 100) {
			# Subset covariates only: copying thousands of omic columns for every
			# QR fit made a genome-wide bridge needlessly slow and memory intensive.
			M <- model.matrix(reformulate(covars), dat[keep, covars, drop = FALSE]) ; q <- qr(M)
			yr <- qr.resid(q, y[keep]) ; gr <- qr.resid(q, g[keep]) ; den <- sqrt(sum(yr ^ 2) * sum(gr ^ 2)) ; df <- n - q$rank - 1
			if (is.finite(den) && den > 0 && df > 2) {
				r <- max( - .999999, min(.999999, sum(yr * gr) / den)) ; p <- 2 * pt(abs(r) * sqrt(df / (1 - r * r)), df, lower.tail = FALSE)
			}
		}
		rows[[length(rows) + 1L]] <- tibble(feature, score_column = mapping[[feature]], split = h, n, r, p.value = p)
		if (length(rows) %% 500L == 0L) message("C4 matched PGS: ", length(rows), " / ", length(unique(fold)) * length(mapping), " fits")
	}
	rm(scores) ; invisible(gc())
	scan <- bind_rows(rows) |>
		group_by(split) |>
		mutate(FDR = p.adjust(p.value, "BH")) |>
		ungroup()
	a <- scan |>
		filter(split == "discovery") |>
		select(feature, score_column, n_disc = n, r_disc = r, p_disc = p.value, FDR_disc = FDR)
	b <- scan |>
		filter(split == "replication") |>
		select(feature, n_rep = n, r_rep = r, p_rep = p.value, FDR_rep = FDR)
	z <- left_join(a, b, by = "feature") |> mutate(
		replicated = coalesce(FDR_disc < .05 & FDR_rep < .05 & r_disc * r_rep > 0, FALSE),
		partial_R2_rep = r_rep ^ 2, edge = "biomarker PGS -> measured biomarker",
		causal_mediation_identified = FALSE, source_file = f
	)
	if (nrow(membership)) z <- left_join(z, membership |> select(any_of(c("feature", "primary_component", "set", "strict_YS"))), by = "feature")
	if (nrow(disease)) z <- left_join(z, disease |> transmute(feature = term, observed_disease_p = p.value), by = "feature")
	c1file <- file.path(dirname(rawdir), "c1_correlate", "c1.res.rds")
	if (file.exists(c1file)) {
		c1 <- readRDS(c1file) ; pg <- c1$pgs_incident %||% tibble()
		if (nrow(pg)) z <- left_join(z, pg |> transmute(feature = term, PGS_disease_beta = beta, PGS_disease_p = p.value, PGS_disease_FDR = FDR), by = "feature")
	}
	status <- tibble(
		status = "ok", matched_scores = length(mapping), replicated_edges = sum(z$replicated),
		note = "Split-replicated partial association; discovery GWAS overlap and score transportability require separate assessment"
	)
	for (nm in c("scan", "bridges", "status")) {
		value <- switch(nm,
			scan = scan,
			bridges = z,
			status = status
		)
		write_raw_csv(value, paste0("c4.matched_PGS_", nm, ".csv"), rawdir)
	}
	list(scan = scan, bridges = z, status = status)
}


if (.c1_mode == "pgs") {
	source(file.path(Sys.getenv("LE8_FDIR", "."), "0.common.R"))
for (layer in c(if (prot_DO) "protein", if (met_DO) "metabolite")) {
		outdir <- if (layer == "protein")
			out.prot else out.met
		x <- run_c1_pgs_focus(layer, outdir)
		cf <- file.path(outdir, "c3_coloc", "c3.coloc_summary.csv")
		co <- if (file.exists(cf))
			as.data.frame(data.table::fread(cf, showProgress = FALSE)) else data.frame()
		tri <- read_c3_pgs_integration(layer, outdir, co)
		pgs_plot_focus(x, outdir, tri, attr(tri, "loci"))
		plot_c3_pgs_integration(tri, outdir)
		rm(x, tri)
		invisible(gc())
	}
} else if (.c1_mode == "correlate") {
# Incident molecular associations provide the common biomarker catalogue for C2-C5.
source(file.path(Sys.getenv("LE8_FDIR"), "0.common.R"))
run_c1_layer <- function(layer) {
    if (LE8_REUSE_RESULTS) return(le8_restore_outputs(layer, "c1_correlate"))
    le8_begin_analysis(layer, "c1_correlate")
    outdir <- if (layer == "protein") out.prot else out.met
    setwd2(outdir)
    rawdir <- le8_job_dir(outdir, LE8_JOB)
    dir.create(rawdir, recursive=TRUE, showWarnings=FALSE)
    biom <- if (layer == "protein") read_prot() else read_met()
    features <- setdiff(names(biom), "eid")
    csv <- function(key, default="") {
        vals <- trimws(strsplit(Sys.getenv(key, default), ",", fixed=TRUE)[[1L]])
        vals[nzchar(vals)]
    }
    treatment <- csv("C1_TREATMENT_VARS")
    if (!truthy(Sys.getenv("LE8_TREATMENT_BASELINE_CONFIRMED", "FALSE"))) treatment <- setdiff(treatment, "drug.lipid")
    adjustment <- if (le8_custom_adjustment()) le8_custom_covars else
        unique(c(vars.basic, csv("C1_LE4_COVARS", "diet.pts,pa.pts,smoke.pts,sleep.pts"), treatment))
    fields <- unique(c("eid","ethnic.c","birth_date","date_attend","date_lost","date_death",
        vars.basic, vars.le8, adjustment, paste0("fod_icd10_",Y), paste0("cnt_icd10_",Y)))
    dat <- read_all(fields) |> filter_analysis_cohort() |> inner_join(biom, by="eid") |> make_outcome(Y)
    rm(biom)
    tv <- paste0(Y,".t2e")
    ev <- paste0(Y,".Yt2e")
    dat <- dat[which(is.finite(dat[[tv]]) & dat[[tv]]>0 & !is.na(dat[[ev]])), , drop=FALSE]
    basic <- intersect(vars.basic, names(dat))
    adj <- intersect(adjustment, names(dat))
    scan <- function(vars) cox_scan(dat, features, vars, Y, time_var=tv, event_var=ev)
    base <- scan(basic)
    adjusted <- if (identical(basic, adj)) base else scan(adj)
    assoc <- if (covs_use_name=="basic") base else adjusted
    cohort <- tibble(trait=Y, layer=layer, N=nrow(dat), events=sum(dat[[ev]]==1), endpoint="icd_ref_masked")
    top <- head(assoc$term[order(assoc$p.value, na.last=NA)], as.integer(Sys.getenv("C1_TOP_N", "30")))
    out <- list(meta=module_meta(layer, extra=list(code_version=le8_c1_association_version(),
        N=nrow(dat), events=sum(dat[[ev]]==1), covariates=adj)), cohort=cohort,
        association=assoc, association_basic=base, association_adj2=adjusted, association_LE4=adjusted, top_features=top)
    if (layer=="protein") { out$pwas_incident <- assoc; out$top_proteins <- top } else out$MWAS <- assoc
    write_raw_csv(cohort, "c1.cohort.csv", rawdir)
    write_raw_csv(assoc, "c1.incident.csv", rawdir)
    le8_render_c1(out, layer, outdir, rawdir)
    finalize_outputs(LE8_JOB,outdir)
    saveRDS(out,file.path(rawdir,"c1.res.rds"),compress="xz")
    invisible(out)
}
if (prot_DO) le8_stage("C1/protein", run_c1_layer("protein"))
if (met_DO) le8_stage("C1/metabolite", run_c1_layer("metabolite"))
}
