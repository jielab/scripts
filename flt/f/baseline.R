source(file.path(Sys.getenv("FLT_CODE"),"runtime.R"))
library(data.table)
library(survival)
cfgdir <- Sys.getenv("FLT_COHORT")

raw <- readRDS(file.path(cfgdir,"dat.base.rds"))
d <- readRDS(file.path(cfgdir,"dat.base.imp.rds"))
stopifnot(identical(raw$eid,d$eid))
out <- file.path(flt_root,"01cox")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
traits <- Sys.getenv("FLT_FIELD")
diseases <- Sys.getenv("FLT_COHORT_ID")
food <- Sys.getenv("FLT_FOOD_LABEL")
covs <- c("age","sex","bmi","edu","inc","tdi","smoke_status","alcohol_status","pa_met_tot")
cohort <- subset(flt_panel(),!is.na(cohort)&nzchar(cohort))
cohort <- cohort[!duplicated(cohort$cohort),]
definitions <- readRDS(file.path(Sys.getenv("FLT_COHORT"),"analysis_config.rds"))$outcomes
groups <- c("All eligible"="",setNames(cohort$cohort,definitions$label[match(cohort$cohort,definitions$outcome)]))
describe <- function(y) {
  ix <- if (!nzchar(y)) seq_len(nrow(d)) else which(d[[paste0(y,".Yt2e")]]==1)
  z <- d[ix,covs]
  rows <- list(data.table(Characteristic="Participants",Level="",Value=format(nrow(z),big.mark=",")))
  labs <- c(age="Age at FPQ (years)",sex="Sex",bmi="BMI (kg/m²)",edu="Education",inc="Household income",
    tdi="Townsend deprivation index",smoke_status="Current smoking",alcohol_status="Current drinking",pa_met_tot="Physical activity (MET-min/week)")
  for (nm in covs) {
    v <- z[[nm]]
    rows[[nm]] <- if (is.factor(v)) {
      n <- table(v)
      data.table(Characteristic=labs[[nm]],Level=names(n),Value=sprintf("%d (%.1f%%)",n,100*n/length(v)))
    } else data.table(Characteristic=labs[[nm]],Level="Mean (SD)",Value=sprintf("%.2f (%.2f)",mean(v),sd(v)))
  }
  rbindlist(rows)
}
baseline <- rbindlist(lapply(groups,describe),idcol="Population")
table1 <- dcast(baseline,Characteristic+Level~Population,value.var="Value")[baseline[Population=="All eligible"],
    on=.(Characteristic,Level)][,c("Population","Value"):=NULL]
setcolorder(table1,c("Characteristic","Level",names(groups)))
fwrite(table1,file.path(out,"participant-characteristics.csv"))
