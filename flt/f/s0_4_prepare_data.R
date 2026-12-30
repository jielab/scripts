source(file.path(Sys.getenv("FLT_CODE"), "runtime.R"))
library(dplyr)
library(readxl)

project <- Sys.getenv("FLT_OUT")
indir <- Sys.getenv("FLT_YGB")
outdir <- Sys.getenv("FLT_COHORT")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 1. Cohort and covariates
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
covs.all <- c("age", "sex", "edu", "inc", "smoke_status", "alcohol_status", "bmi", "tdi", "pa_met_tot") # "ethnic.c3"

source(file.path(Sys.getenv("FLT_SHARED"), "pheno.R"))
dat0 <- readRDS(file.path(indir, "Rdata/all.rds"))
ygb_check_maps(dat0,indir)
dat0 <- as.data.frame(dat0)
flt <- as.data.frame(readRDS(file.path(Sys.getenv("FLT_PREP"), "flt.rds")))
icd <- readRDS(file.path(Sys.getenv("FLT_PREP"),"fod.icd10.rds"))
ygb_check_maps(icd,indir,"icd10","FLT ICD-10")
icd <- as.data.frame(icd)

dat0$eid <- as.character(dat0$eid)
flt$eid <- as.character(flt$eid)
icd$eid <- as.character(icd$eid)
icd <- icd[!grepl("^-",icd$eid),,drop=FALSE] # same withdrawal filter as YGB merge
flt_vars <- flt_manifest()$name # 187L
flt <- flt[c("eid", flt_vars, "p20750")]
flt[flt_vars] <- lapply(flt[flt_vars], function(x) replace(x, !is.finite(x), NA_real_))

panel_def <- ygb_panel(indir)
Ys <- panel_def$name
outcomes <- data.frame(outcome = Ys, label = panel_def$label, pattern = panel_def$pattern, date_field = paste0("fod_icd10_", Ys), count_field = paste0("cnt_icd10_", Ys))
Ys <- outcomes$outcome
icd <- icd[c("eid", outcomes$date_field, outcomes$count_field)]
for (nm in c("dat0", "flt", "icd")) {
  ids <- get(nm)$eid
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop(nm, ": eid 缺失或重复")
}

# The YGB rebuild and the FLT extraction must describe identical participants and dates.
ix <- match(icd$eid,dat0$eid)
if (anyNA(ix)) stop("ICD participants absent from all.rds. Rebuild YGB.")
for (field in c(outcomes$date_field,outcomes$count_field)) {
    a <- as.numeric(icd[[field]])
    b <- as.numeric(dat0[[field]][ix])
    if (!identical(a,b)) stop("YGB and FLT disagree on ",field,". Rebuild YGB.")
}
reg <- flt_panel()
measures <- unique(na.omit(reg$measure)); measures <- measures[nzchar(measures)]
if (length(setdiff(measures,names(dat0)))) stop("Missing configured measurement in all.rds: ",paste(setdiff(measures,names(dat0)),collapse=", "))
dat <- flt %>%
  inner_join(dat0 %>% select(eid, date_attend, date_lost, date_death,
    home_east, home_north, center, age, sex, ethnic.c, edu.raw, inc, smoke_status, alcohol_status, bmi, tdi, pa_met_tot, all_of(measures)), by="eid", relationship="one-to-one", na_matches="never") %>%
  left_join(icd, by="eid", relationship="one-to-one", na_matches="never")
cat("FLT 队列人数：", nrow(dat), "\n") # FLT 队列人数： 181835  
rm(dat0, flt, icd)
date_cols <- c("date_attend", "date_lost", "date_death", outcomes$date_field)
dat[date_cols] <- lapply(dat[date_cols], as.Date)

# Covariate
has_code <- function(x, codes) {grepl(paste0("(^|\\|)(", paste(codes, collapse = "|"), ")(\\||$)"), x)}
current_status <- function(x) {factor(ifelse(x %in% c(0, 1), "No", ifelse(x == 2, "Yes", NA)), c("No", "Yes"))}
dat <- dat %>% mutate(
  sex = factor(sex, 0:1, c("Female", "Male")),
  ethnic.c3 = factor(ifelse(is.na(ethnic.c), NA, ifelse(ethnic.c == "White", "White", "Others")), c("White", "Others")),
  smoke_status = current_status(smoke_status),
  alcohol_status = current_status(alcohol_status),
  edu = factor(case_when(has_code(edu.raw, 1) ~ "high", has_code(edu.raw, c(2, 5, 6)) ~ "middle", has_code(edu.raw, c(3, 4, 7, -7)) ~ "low", TRUE ~ NA_character_), c("low", "middle", "high")),
  inc = factor(case_when(inc == 1 ~ "low", inc %in% c(2, 3) ~ "middle", inc %in% c(4, 5) ~ "high", TRUE ~ NA_character_), levels = c("low", "middle", "high")),
  pa_met_tot = ifelse(is.finite(pa_met_tot) & pa_met_tot >= 0, pa_met_tot, NA_real_)
)
dat$edu.raw <- NULL  # The FLT cohort stores the derived education factor only.
for (v in covs.all) {if (is.numeric(dat[[v]])) dat[[v]][!is.finite(dat[[v]])] <- NA_real_}
dat$complete_covariates <- complete.cases(dat[covs.all])

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 2. Baseline diseases, follow-up and outcomes
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 从入组日期起算；分结局排除既往病，以及有诊断但无日期等无法确定状态者。
# 与 0phe.f.R 的随访截止日期保持一致。
dat$start_date <- as.Date(dat$p20750)
valid_date <- !is.na(dat$start_date) & !is.na(dat$date_attend) & dat$start_date >= dat$date_attend
dat$start_date[!valid_date] <- as.Date(NA)
dat$age_at_fpq <- dat$age + as.numeric(dat$start_date - dat$date_attend) / 365.25
dat$end0 <- pmin(dat$date_lost, dat$date_death, date_follow_end, na.rm = TRUE)
dat$valid_followup <- !is.na(dat$start_date) & dat$end0 > dat$start_date
tab_event <- list()
for (i in seq_along(Ys)) {
  Y <- Ys[i]
  d <- dat[[outcomes$date_field[i]]]
  count <- dat[[outcomes$count_field[i]]]
  # 排除计数/日期矛盾及无效计数，避免将未知状态当作无病。
  consistent <- is.finite(count) & count >= 0 & count == floor(count) & ((count == 0 & is.na(d)) | (count > 0 & !is.na(d)))
  eligible <- consistent & dat$valid_followup & !is.na(count) & (count == 0 | !is.na(d)) & (is.na(d) | d > dat$start_date)
  eligible[is.na(eligible)] <- FALSE
  event <- !is.na(d) & d > dat$start_date & d <= dat$end0
  time <- as.numeric(pmin(d, dat$end0, na.rm = TRUE) - dat$start_date) / 365.25
  dat[[paste0(Y, ".eligible")]] <- eligible
  dat[[paste0(Y, ".Yt2e")]] <- ifelse(eligible, as.integer(event), NA_integer_)
  dat[[paste0(Y, ".t2e")]] <- ifelse(eligible, time, NA_real_)
  old_start <- dat$date_attend
  old_ok <- consistent & !is.na(old_start) & dat$end0 > old_start & (is.na(d) | d > old_start)
  old_ok[is.na(old_ok)] <- FALSE
  dat[[paste0(Y, ".recruit.eligible")]] <- old_ok
  dat[[paste0(Y, ".recruit.time")]] <- ifelse(old_ok, as.numeric(pmin(d, dat$end0, na.rm = TRUE) - old_start) / 365.25, NA_real_)
  dat[[paste0(Y, ".recruit.event")]] <- ifelse(old_ok, as.integer(!is.na(d) & d <= dat$end0), NA_integer_)
  for (suffix in c("eligible","t2e","Yt2e"))
    dat[[paste0(Y, ".fpq.", suffix)]] <- dat[[paste0(Y, ".", suffix)]]
  dat[[paste0(Y,".eligible")]] <- old_ok
  dat[[paste0(Y,".t2e")]] <- dat[[paste0(Y,".recruit.time")]]
  dat[[paste0(Y,".Yt2e")]] <- dat[[paste0(Y,".recruit.event")]]
  followup <- dat[[paste0(Y,".t2e")]][old_ok]
  tab_event[[i]] <- data.frame(outcome = Y, submitted_flt = nrow(dat), missing_or_invalid_fpq_date = sum(!valid_date),
    excluded_inconsistent = sum(!consistent),
    prevalent_at_fpq = sum(consistent & !is.na(d) & d <= dat$start_date, na.rm = TRUE),
    fpq_total = sum(eligible), fpq_cases = sum(event[eligible]),
    recruitment_total = sum(old_ok), recruitment_cases = sum(dat[[paste0(Y,".Yt2e")]][old_ok]),
    fpq_person_years=sum(time[eligible]), recruitment_person_years = sum(followup), recruitment_mean_fu = if (length(followup)) mean(followup) else NA_real_,
    recruitment_median_fu = if (length(followup)) median(followup) else NA_real_,
    fpq_complete_covariates = sum(dat$complete_covariates[eligible]))
}
tab_event <- bind_rows(tab_event)
# Cross-sectional FPQ population precedes disease-specific risk-set exclusions.
cross <- dat[unique(c("eid",flt_vars,"age","sex","edu","inc","tdi","center","home_east","home_north",measures))]
cross$bmi <- dat$bmi
# Ascertain case status as of the preference questionnaire, retaining unknown status.
for (code in intersect(c("anxiety","mdd",as.character(reg$cohort)),Ys)) {
  dx <- dat[[paste0("fod_icd10_",code)]]
  cnt <- dat[[paste0("cnt_icd10_",code)]]
  observed <- valid_date & dat$end0 >= dat$start_date & is.finite(cnt) & cnt >= 0 &
    cnt == floor(cnt) & ((cnt == 0 & is.na(dx)) | (cnt > 0 & !is.na(dx)))
  cross[[paste0("history_",code)]] <- ifelse(observed,as.numeric(!is.na(dx) & dx <= dat$start_date),NA_real_)
}
cross$age <- dat$age_at_fpq
saveRDS(cross,file.path(outdir,"fpq-cross-section.rds"))
rm(cross)
dat$fpq_date <- dat$start_date
clinical <- unique(na.omit(reg$cohort)); clinical <- clinical[nzchar(clinical)]
if (!all(clinical %in% Ys)) stop("Unmapped incident endpoints: ",paste(setdiff(clinical,Ys),collapse=", "))
impute_covariates <- function(d) {
  for (v in covs.all) {
    x <- d[[v]]
    if (all(is.na(x))) stop("No observed covariate values for ",v)
    value <- if (is.numeric(x)) mean(x,na.rm=TRUE) else names(which.max(table(x)))
    d[[v]][is.na(x)] <- value
  }
  d
}
# Keep the full recruitment risk sets for the draft time-origin sensitivity.
if (length(clinical)) {
  ii <- rowSums(dat[paste0(clinical,".recruit.eligible")])>0
  keep <- unique(c("eid",flt_vars,covs.all,unlist(lapply(clinical,function(y) paste0(y,c(".eligible",".t2e",".Yt2e"))))))
  saveRDS(impute_covariates(dat[ii,keep,drop=FALSE]), file.path(outdir,"recruitment.imp.rds"))
}
for (y in Ys) for (k in c("eligible","t2e","Yt2e")) dat[[paste0(y,".",k)]] <- dat[[paste0(y,".fpq.",k)]]
ii <- if (length(clinical)) rowSums(dat[paste0(clinical,".eligible")])>0 else valid_date
dat.base <- dat[ii,,drop=FALSE]
dat.base$age <- dat.base$age_at_fpq
rm(dat)
covs_miss <- bind_rows(lapply(covs.all, function(v) {
  x <- dat.base[[v]]
  tibble(variable=v, class=class(x)[1], n_total=length(x),
    n_missing=sum(is.na(x)), pct_missing=round(mean(is.na(x))*100, 2),
    n_nonmissing=sum(!is.na(x)),
    n_level=if (is.factor(x) || is.character(x)) n_distinct(x, na.rm=TRUE) else NA_integer_)
})) %>% arrange(desc(pct_missing), variable)
print(covs_miss, n=Inf)

# 连续变量填均值，分类变量填众数；食物偏好和结局不插补。
dat.base.imp <- impute_covariates(dat.base)
dat.base.imp$age_at_fpq <- dat.base.imp$age
dat.base.imp$complete_covariates <- complete.cases(dat.base.imp[covs.all])
stopifnot(all(dat.base.imp$complete_covariates))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 4. Save
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# dat.base 保留未插补协变量；完整病例分析还须筛选 complete_covariates。
analysis_config <- list(Ys = Ys, flt_vars = flt_vars, covs.all = covs.all, outcomes = outcomes, date_follow_end = date_follow_end,
  time_origin = "FPQ assessment (field 20750); recruitment origin retained for sensitivity",
  primary_data_file = "dat.base.imp.rds", complete_case_data_file = "dat.base.rds")
saveRDS(dat.base, file.path(outdir, "dat.base.rds"))
saveRDS(dat.base.imp, file.path(outdir, "dat.base.imp.rds"))
saveRDS(analysis_config, file.path(outdir, "analysis_config.rds"))
write.csv(tab_event, file.path(Sys.getenv("FLT_REPORTS"), "cohort-flow.csv"), row.names = FALSE)
print(tab_event)
