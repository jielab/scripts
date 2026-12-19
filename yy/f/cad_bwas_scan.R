# Exact Cox refits for three ascertainment rules and size-matched random exclusions.
suppressPackageStartupMessages({library(data.table); library(survival)})
setDTthreads(1L)
args <- commandArgs(TRUE)
rds <- args[1]; output <- args[3]; layer <- args[4]
cores <- as.integer(args[5]); n_draws <- as.integer(args[6]); seed <- as.integer(args[7])
dir.create(output, recursive=TRUE, showWarnings=FALSE)
base_cov <- c("age","sex","tdi","PC1","PC2")
extra_cov <- c("baseline_lipid_i0","bmi","pa.pts","smoke.pts","sleep.pts")
d <- fread(cmd=paste("gzip -dc --", shQuote(args[2])), colClasses=list(character="eid"), na.strings="NA")
d[, c("B","C") := lapply(.SD,as.logical), .SDcols=c("B","C")]
stopifnot(!anyDuplicated(d$eid), !anyNA(d$B), !anyNA(d$C), all(!d$C | d$B))
x <- readRDS(rds)
stopifnot(is.data.frame(x), "eid" %in% names(x), !anyDuplicated(names(x)),
          !anyNA(x$eid), !anyDuplicated(x$eid))
assay_N <- nrow(x)
fields <- setdiff(names(x),"eid")
if (layer=="bbc") {
    script <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
    source(file.path(dirname(normalizePath(script)), "bbc_fields.R"))
    inv <- bbc_inventory(x)
    fields <- inv$field[inv$use=="primary blood"]
} else {
    fields <- fields[!grepl("(^|[. _:-])(plate|well|centre|center)([. _:-]|$)|_i[1-9][0-9]*($|_)",fields,ignore.case=TRUE)]
}
fields <- fields[vapply(fields,function(nm) is.numeric(x[[nm]]) && !inherits(x[[nm]],c("Date","POSIXt")), logical(1))]
if (!length(fields)) stop("No baseline numeric ", layer, " assays")
if (any(tolower(fields) %in% c("age","sex","event","time","target","split","y","group","role","date_attend")))
    stop("Participant or outcome fields among assay columns")
# Sort by participant ID once so random controls are reproducible after input reordering.
d <- d[eid %chin% as.character(x$eid)][order(eid)]
matched_N <- nrow(d)
complete <- function(z, fields) {
    Reduce(`&`, lapply(z[, ..fields], function(v) if (is.numeric(v)) is.finite(v) else !is.na(v) & nzchar(as.character(v))))
}
d <- d[complete(d, c("center",base_cov))]
rows <- match(d$eid, as.character(x$eid))
d[, center := factor(center)]
for (nm in c(base_cov,extra_cov)) {
    if (!is.numeric(d[[nm]]) && !is.logical(d[[nm]])) stop("Non-numeric YGB covariate: ",nm)
}
stopifnot(nrow(d)>0)
d[, A := TRUE]
arms <- c("A","B","C")
flow <- rbindlist(lapply(arms,function(arm) data.table(layer=layer, arm=arm,
    assay_N=assay_N, matched_A_before_covariates=matched_N, N=sum(d[[arm]]),
    events=sum(d$event[d[[arm]]]), person_years=sum(d$time[d[[arm]]])/365.25)))
fwrite(flow,file.path(output,"cohort_flow.tsv"),sep="\t")
priority_names <- c(ldlc="LDL-C", clinicalldlc="LDL-C", bbldl="LDL-C",
                    apob="apoB", bbapob="apoB", pcsk9="PCSK9", gdf15="GDF15")
priority <- unname(priority_names[gsub("[^a-z0-9]","",tolower(fields))])
safe_fit <- function(expr) {
    tryCatch(withCallingHandlers(expr,warning=function(w) stop(conditionMessage(w),call.=FALSE)),
             error=function(e) structure(list(message=conditionMessage(e)),class="failed_fit"))
}
fit_arm <- function(dat, keep, covs) {
    q <- dat[keep]
    N <- nrow(q); events <- sum(q$event)
    result <- list(N=N,events=events,years=sum(q$time)/365.25,beta=NA_real_,se=NA_real_,status="ok")
    if (events<10L || N<=length(covs)+2L || uniqueN(q$z)<2L) {
        result$status <- "insufficient events or variation"
        return(result)
    }
    f <- reformulate(c("z",covs,"strata(center)"), response="Surv(time,event)")
    fit <- safe_fit(coxph(f, data=q, ties="efron", x=TRUE, y=TRUE, singular.ok=FALSE))
    if (inherits(fit,"failed_fit")) { result$status <- fit$message; return(result) }
    infl <- safe_fit(as.matrix(residuals(fit, type="dfbeta"))[,1L])
    if (inherits(infl,"failed_fit")) { result$status <- infl$message; return(result) }
    if (any(!is.finite(c(coef(fit),infl)))) { result$status <- "nonfinite coefficient or influence"; return(result) }
    result$initial <- unname(coef(fit))
    result$beta <- result$initial[1]
    result$influence <- numeric(nrow(dat))
    result$influence[keep] <- infl
    result$se <- sqrt(sum(infl^2))
    result
}
# Sampling cases and noncases separately preserves both the total and the event count.
random_reference <- function(dat,covs,initial,draw_seed,draws) {
    if (all(dat$C)) return(rep(0,draws))
    X <- as.matrix(dat[,c("z",covs),with=FALSE])
    Y <- Surv(dat$time,dat$event)
    center <- as.integer(dat$center)
    pools <- split(seq_len(nrow(dat)), factor(dat$event,levels=0:1))
    remove <- vapply(pools,function(ix) sum(!dat$C[ix]),integer(1))
    set.seed(draw_seed)
    ctrl <- coxph.control()
    res <- numeric(draws)
    for (k in seq_len(draws)) {
        keep <- rep(TRUE,nrow(dat))
        for (h in seq_along(pools)) {
            if (remove[h]) keep[pools[[h]][sample.int(length(pools[[h]]),remove[h])]] <- FALSE
        }
        xk <- X[keep,,drop=FALSE]; yk <- Y[keep,,drop=FALSE]; sk <- center[keep]
        refit <- function(start) safe_fit(coxph.fit(xk,yk,strata=sk,offset=NULL,init=start,control=ctrl,
                    weights=NULL,method="efron",rownames=NULL,resid=FALSE))
        fit <- refit(initial)
        if (inherits(fit,"failed_fit") || any(!is.finite(fit$coefficients))) fit <- refit(NULL)
        res[k] <- if (inherits(fit,"failed_fit") || any(!is.finite(fit$coefficients))) NA_real_ else fit$coefficients[1]-initial[1]
    }
    res
}
one_model <- function(dat,covs,model,feature,group,draw_seed,mu,sigma) {
    fits <- setNames(lapply(arms,function(arm) fit_arm(dat,dat[[arm]],covs)),arms)
    est <- rbindlist(lapply(arms,function(arm) {
        f <- fits[[arm]]
        data.table(layer=layer,marker=feature,priority=group,model=model,arm=arm,N=f$N,events=f$events,
            person_years=f$years,mean_A=mu,sd_A=sigma,logHR=f$beta,HR=exp(f$beta),
            HR_low=exp(f$beta-1.96*f$se),HR_high=exp(f$beta+1.96*f$se),
            P=if(is.finite(f$se) && f$se>0) 2*pnorm(-abs(f$beta/f$se)) else NA_real_,status=f$status)
    }))
    pairs <- list(c("A","C"),c("A","B"),c("B","C"))
    ds <- rbindlist(lapply(pairs,function(pair) {
        a <- fits[[pair[1]]]; b <- fits[[pair[2]]]
        delta <- b$beta-a$beta
        se <- if (is.finite(delta)) sqrt(sum((b$influence-a$influence)^2)) else NA_real_
        data.table(layer=layer,marker=feature,priority=group,model=model,contrast=paste(rev(pair),collapse="-"),
            removed_N=a$N-b$N,removed_events=a$events-b$events,logHR_before=a$beta,logHR_after=b$beta,
            delta_logHR=delta,delta_low=delta-1.96*se,delta_high=delta+1.96*se,ratio_HR=exp(delta),
            direction_reversed=if(is.finite(delta)) a$beta*b$beta<0 else NA,
            P_paired=if(is.finite(se) && se>0) 2*pnorm(-abs(delta/se)) else NA_real_,
            status=if(is.finite(delta)) "ok" else paste(pair,c(a$status,b$status),collapse=" / "))
    }))
    control_result <- function(dat,dc,initial,draws) {
        v <- if (is.finite(dc$delta_logHR)) random_reference(dat,covs,initial,draw_seed,draws) else rep(NA_real_,draws)
        vv <- v[is.finite(v)]
        limits <- if(length(vv)) as.numeric(quantile(vv,c(.025,.5,.975),names=FALSE)) else rep(NA_real_,3)
        data.table(layer=layer,marker=feature,priority=group,contrast=dc$contrast,removed_N=dc$removed_N,removed_events=dc$removed_events,
            removed_nonevents=dc$removed_N-dc$removed_events,observed_delta=dc$delta_logHR,requested_draws=draws,valid_draws=length(vv),
            random_mean=if(length(vv)) mean(vv) else NA_real_,random_p025=limits[1],random_median=limits[2],random_p975=limits[3],
            observed_minus_random_mean=if(length(vv)) dc$delta_logHR-mean(vv) else NA_real_,seed=draw_seed)
    }
    random <- inc_random <- NULL
    if (model=="basic") {
        draws <- if (is.na(group)) n_draws else max(100L,n_draws)
        random <- control_result(dat,ds[contrast=="C-A"],fits$A$initial,draws)
        if (!is.na(group))
            inc_random <- control_result(dat[B==TRUE],ds[contrast=="C-B"],fits$B$initial,draws)
    }
    list(est=est,contrasts=ds,random=random,inc_random=inc_random)
}
scan_marker <- function(j) {
    v <- as.numeric(x[[fields[j]]][rows])
    valid <- is.finite(v)
    dat <- d[valid]
    mu <- if(any(valid)) mean(v[valid]) else NA_real_
    sigma <- sd(v[valid])
    dat[, z := if(is.finite(sigma) && sigma>0) (v[valid]-mu)/sigma else rep(0,.N)]
    # Repeatable seed keyed to assay and marker name, independent of scheduling and panel order.
    key <- utf8ToInt(paste(layer,fields[j],sep="/"))
    marker_seed <- as.integer(Reduce(function(h,b) (h*131+b) %% 2147483646,key,init=as.double(seed))+1)
    run <- function(q,cv,m) one_model(q,cv,m,fields[j],priority[j],marker_seed,mu,sigma)
    ans <- list(run(dat,base_cov,"basic"))
    failed <- ans[[1]]$contrasts[contrast=="C-A", !is.finite(delta_logHR)]
    if (failed && uniqueN(v[valid])>1L) {
        ranked <- copy(dat)
        ranked[, z := qnorm((rank(v[valid],ties.method="average")-.5)/.N)]
        ans[[length(ans)+1L]] <- one_model(ranked,base_cov,"rank_sensitivity_after_failed_basic",
            fields[j],priority[j],marker_seed,NA_real_,NA_real_)
    }
    if (!is.na(priority[j])) {
        q <- dat[complete(dat,extra_cov)]
        ans[[length(ans)+1L]] <- run(q,base_cov,"basic_on_sensitivity_sample")
        ans[[length(ans)+1L]] <- run(q,c(base_cov,extra_cov),"treatment_and_behaviour")
        ans[[length(ans)+1L]] <- run(q,c(base_cov,"baseline_lipid_i0"),"lipid_medication_only")
        ans[[length(ans)+1L]] <- run(dat[baseline_lipid_i0==0],base_cov,"no_baseline_lipid_medication")
        ans[[length(ans)+1L]] <- run(dat[baseline_lipid_i0==1],base_cov,"baseline_lipid_medication")
    }
    ans
}
# Bound memory on large assays; R forks share the original assay object read-only.
budget <- suppressWarnings(as.numeric(Sys.getenv("MEMORY_DEFAULT_GIB","16")))
if (!is.finite(budget) || budget<=0) budget <- 16
if (Sys.getenv("submit")!="hpc") {
    local_jobs <- suppressWarnings(as.integer(Sys.getenv("jobs_N","1")))
    if (is.finite(local_jobs) && local_jobs>1L) budget <- budget/local_jobs
}
# Reserve half the budget for the input matrix, master and transient copies.
worker_bytes <- max(256*1024^2, 3000*nrow(d))
workers <- min(cores,length(fields),max(1L, floor(budget*1024^3/2/worker_bytes)))
if (.Platform$OS.type=="windows") workers <- 1L
message(layer,": ",length(fields)," markers, ",workers," workers, ",n_draws," random refits per marker (at least 100 for priority markers)")
res <- parallel::mclapply(seq_along(fields),scan_marker,mc.cores=workers,mc.set.seed=FALSE)
if (any(vapply(res,function(v) is.null(v) || inherits(v,"try-error"),logical(1)))) stop("A marker worker failed; see job log")
results <- do.call(c,res)
collect <- function(key) rbindlist(lapply(results,"[[",key),use.names=TRUE)
est <- collect("est"); ct <- collect("contrasts"); rc <- collect("random"); ir <- collect("inc_random")
if (!ncol(ir)) ir <- rc[0]
est[, q_BH:=NA_real_]; ct[, q_paired_BH:=NA_real_]
est[model=="basic", q_BH:=p.adjust(P,method="BH"),by=arm]
ct[model=="basic", q_paired_BH:=p.adjust(P_paired,method="BH"),by=contrast]
for (nm in c("estimates","contrasts","random_controls","random_after_srd","assays")) {
    out <- switch(nm,estimates=est,contrasts=ct,random_controls=rc,random_after_srd=ir,
        assays=data.table(layer=layer,rds=basename(rds),bytes=file.size(rds),modified=format(file.mtime(rds),tz="UTC",usetz=TRUE),
            markers=length(fields),workers=workers,draws=n_draws,seed=seed,R=R.version.string,survival=as.character(packageVersion("survival"))))
    fwrite(out,file.path(output,paste0(nm,".tsv")),sep="\t",na="NA")
}
if (!any(is.finite(ct[model=="basic" & contrast=="C-A",delta_logHR]))) stop("No estimable A versus C contrast in ",layer)
if (!any(rc$valid_draws>0)) stop("No successful random refits in ",layer)
