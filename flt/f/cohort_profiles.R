source(file.path(Sys.getenv("FLT_CODE"),"runtime.R"))
library(data.table)
library(survival)
cfgdir <- Sys.getenv("FLT_COHORT")
cross <- as.data.table(readRDS(file.path(cfgdir,"fpq-cross-section.rds")))
raw <- readRDS(file.path(cfgdir,"dat.base.rds"))
d <- readRDS(file.path(cfgdir,"dat.base.imp.rds"))
stopifnot(identical(raw$eid,d$eid))
out <- file.path(flt_root,"01cox")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
traits <- Sys.getenv("FLT_FIELD")
diseases <- Sys.getenv("FLT_COHORT_ID")
food <- Sys.getenv("FLT_FOOD_LABEL")
covs <- c("age","sex","bmi","edu","inc","tdi","smoke_status","alcohol_status","pa_met_tot")
geo <- rbindlist(lapply(c(10000,2000),function(m) rbindlist(lapply(seq_along(traits),function(i) {
    g <- cross[is.finite(home_east) & is.finite(home_north) & home_east>0 & home_north>0 &
      is.finite(get(traits[i])),.(n=.N,avg=mean(get(traits[i]))),
      by=.(east=(floor(home_east/m)+.5)*m,north=(floor(home_north/m)+.5)*m)]
    g[n<30L,avg:=NA_real_]
    g[, ':='(km=m/1000,food=food[i])]
}))))
fwrite(geo,file.path(out,"residential-grids.csv"))
if (!nzchar(diseases)) quit(status=0)
region <- read.delim(file.path(Sys.getenv("FLT_CONFIG"),"centres.tsv"),colClasses="character")
d$region <- factor(region$region[match(sub("^c","",as.character(d$center)),region$centre)])
if (!any(!is.na(d$region))) stop("No matching assessment centre codes in all.rds")
diet <- readRDS(file.path(Sys.getenv("FLT_YGB"),"Rdata/diet.fudan.rds"))
stopifnot(!anyDuplicated(diet$eid))
ids <- match(d$eid,diet$eid)
proxies <- Sys.getenv("FLT_PROXY")
cuts <- quantile(raw$tdi,c(1/3,2/3),na.rm=TRUE)
subgroups <- list(age=factor(ifelse(raw$age<65,"<65","65+")),sex=raw$sex,inc=raw$inc,
                  tdi=if(length(unique(cuts))==2L) cut(raw$tdi,c(-Inf,cuts,Inf),c("Low","Middle","High")) else factor(rep(NA_character_,nrow(raw))),edu=raw$edu)
result <- list()
for (i in seq_along(traits)) {
  y <- diseases[i]
  z <- d[covs]
  z$time <- d[[paste0(y,".t2e")]]; z$event <- d[[paste0(y,".Yt2e")]]; z$time[!(d[[paste0(y,".eligible")]] %in% TRUE)] <- NA_real_
  z$x <- d[[traits[i]]]; z$region <- d$region; z$intake <- if (nzchar(proxies[i])) diet[[proxies[i]]][ids] else NA_real_
  z$intake[!is.finite(z$intake) | z$intake<0] <- NA_real_
  fit <- function(terms,data) coxph(reformulate(terms,"Surv(time,event)"),data=data,ties="efron")
  row <- function(label,stratum,adjust,keep=rep(TRUE,nrow(z)),interaction_p=NA_real_) {
    sub <- droplevels(z[which(keep & complete.cases(z[c("time","event","x",adjust)])),])
    model <- tryCatch(fit(c("x",adjust),sub),error=identity)
    detail <- if (inherits(model,"error")) conditionMessage(model) else ""
    b <- se <- NA_real_
    if (!nzchar(detail)) {b <- coef(model)[["x"]]; se <- sqrt(vcov(model)["x","x"])}
    if (!nzchar(detail) && (!is.finite(b) || !is.finite(se))) detail <- "nonestimable coefficient"
    data.table(food=food[i],outcome=y,model=label,level=stratum,N=nrow(sub),events=sum(sub$event),HR=exp(b),
      lower=exp(b-1.96*se),upper=exp(b+1.96*se),p=2*pnorm(-abs(b/se)),p_interaction=interaction_p,status=if(nzchar(detail)) "unavailable" else "ok",detail=detail)
  }
  result[[paste(i,"reg")]] <- row("Region adjusted","",c(covs,"region"))
  if (any(is.finite(z$intake))) for (adj in c(FALSE,TRUE)) result[[paste(i,"intake",adj)]] <- row(if(adj) "Intake adjusted" else "Matched intake sample",
    "",c(covs,if(adj) "intake"),is.finite(z$intake))
  for (nm in names(subgroups)) {
    z$subgroup <- subgroups[[nm]]
    other <- setdiff(covs,nm)
    ss <- droplevels(z[complete.cases(z[c("time","event","x","subgroup",other)]),])
    pv <- tryCatch({a <- fit(c("x","subgroup",other),ss); b <- fit(c("x*subgroup",other),ss)
      pchisq(2*diff(c(as.numeric(logLik(a)),as.numeric(logLik(b)))),attr(logLik(b),"df")-attr(logLik(a),"df"),lower.tail=FALSE)},error=function(e) NA_real_)
    for (lev in levels(ss$subgroup)) result[[paste(i,nm,lev)]] <- row(nm,lev,other,z$subgroup==lev,pv)
  }
}
fwrite(rbindlist(result),file.path(out,"focal-subgroups.csv"))
