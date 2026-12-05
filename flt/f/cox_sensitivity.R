source(file.path(Sys.getenv("FLT_CODE"), "runtime.R"))
library(data.table)
library(survival)

data_dir <- Sys.getenv("FLT_COHORT")
cfg <- readRDS(file.path(data_dir, "analysis_config.rds"))
base <- readRDS(file.path(data_dir, "dat.base.rds"))
imp <- readRDS(file.path(data_dir, "dat.base.imp.rds"))

meta <- as.data.table(flt_manifest())

# Only disjoint raw rating items enter the food-specific comparator. Restrict
# the focal comparisons to a fixed set of people with an available comparator.
selected <- Sys.getenv("FLT_FIELD")
if (nzchar(selected)) {
  raw <- if (nzchar(Sys.getenv("FLT_COHORT_RDS"))) meta$name else readxl::read_excel(Sys.getenv("FLT_DICTIONARY"),sheet="Sheet1")$name
  items <- intersect(setdiff(raw,selected),names(imp))
  if (!nzchar(Sys.getenv("FLT_COHORT_RDS"))) items <- grep("^p[0-9]+$",items,value=TRUE)
  if (!length(items)) {
    group_dir <- file.path(flt_root,"01cox")
    dir.create(group_dir,showWarnings=FALSE,recursive=TRUE)
    fwrite(data.table(status="no_other_rating_available"),file.path(group_dir,"general-liking-status.csv"))
    quit(status=0)
  }
  rating <- imp[items]
  rating[] <- lapply(rating,function(x) replace(x,!x %in% 1:9,NA_real_))
  imp$general_liking <- rowMeans(rating,na.rm=TRUE)
  imp$general_liking[rowMeans(!is.na(rating))<.70] <- NA_real_
}
# FPQ sensitivity reassigns the risk set and age only for this model.
fit <- function(data, y, food, mode, lag = 0, comparator = FALSE,
                same_sample = FALSE) {
    key <- paste0(y,c(".eligible",".t2e",".Yt2e"))
    use <- data[[key[1]]] & data[[key[2]]] > lag
    if (same_sample) use <- use & is.finite(data$general_liking)
    covariates <- c(cfg$covs.all, if (comparator) "general_liking")
    d <- data[which(use), covariates, drop = FALSE]
    d$time <- data[[key[2]]][which(use)] - lag
    d$event <- data[[key[3]]][which(use)]
    d$liking <- data[[food]][which(use)]
    d <- d[complete.cases(d), , drop = FALSE]
    row <- data.table(outcome = y, name = food, model = mode, N = nrow(d),
                      events = sum(d$event), person_years = sum(d$time),
                      beta = NA_real_, SE = NA_real_, HR = NA_real_,
                      lower = NA_real_, upper = NA_real_, P = NA_real_, PH_P = NA_real_,
                      status = "ok", detail = "")
    tryCatch({
        if (!nrow(d) || sum(d$event) < 5L || length(unique(d$liking)) < 2L)
            stop("Insufficient variation or events")
        model <- coxph(reformulate(c("liking", covariates), "Surv(time, event)"), d, singular.ok = FALSE)
        b <- coef(model)["liking"]
        se <- sqrt(vcov(model)["liking", "liking"])
        if (!is.finite(b) || !is.finite(se) || se <= 0) stop("Invalid model estimate")
        ph <- if (nzchar(selected))
            tryCatch(cox.zph(model)$table["liking", "p"], error = function(e) NA_real_) else NA_real_
        row[, `:=`(beta = b, SE = se, HR = exp(b), lower = exp(b - 1.96 * se),
                   upper = exp(b + 1.96 * se), P = 2 * pnorm(-abs(b / se)), PH_P = ph)]
    }, warning = function(w) row[, `:=`(status = "warning", detail = conditionMessage(w))],
       error = function(e) row[, `:=`(status = "unavailable", detail = conditionMessage(e))])
    row
}

if (!nzchar(selected)) {
recruitment <- readRDS(file.path(data_dir,"recruitment.imp.rds"))
panel <- unique(na.omit(flt_panel()$cohort)); panel <- panel[nzchar(panel)]
all_pairs <- CJ(y = panel, food = meta$name)
cores <- if (.Platform$OS.type == "unix") flt_cores() else 1L
data.table::setDTthreads(1L)
comparison <- parallel::mclapply(seq_len(nrow(all_pairs)), function(i) {
    y <- all_pairs$y[i]; food <- all_pairs$food[i]
    rbind(fit(base, y, food, "Complete case"),
          fit(imp, y, food, "Two-year landmark", lag = 2),
          fit(recruitment, y, food, "Recruitment time origin"))
}, mc.cores = cores, mc.preschedule = TRUE)
if (any(vapply(comparison, inherits, logical(1), "try-error"))) stop("Cox worker failed")
d <- rbindlist(comparison)
} else {
  y <- Sys.getenv("FLT_COHORT_ID")
  d <- rbind(fit(imp,y,selected,"Common sample",same_sample=TRUE),
        fit(imp,y,selected,"Other-food liking adjusted",comparator=TRUE,same_sample=TRUE))
}
d[model %in% c("Complete case", "Two-year landmark", "Recruitment time origin"),
  FDR := p.adjust(P, "BH", n = .N), by = .(model, outcome)]
out <- file.path(flt_root, "01cox")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
fwrite(d, file.path(out, "cox-sensitivity.csv"))
if (nzchar(selected)) fwrite(data.table(item = items), file.path(out, "general-liking-items.csv"))
