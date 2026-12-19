source(file.path(Sys.getenv("FLT_CODE"),"runtime.R"))
source(file.path(Sys.getenv("FLT_CODE"),"linear_hc1.R"))
library(data.table)
d <- readRDS(file.path(Sys.getenv("FLT_COHORT"),"fpq-cross-section.rds"))
d$center <- factor(d$center)
reg <- as.data.table(flt_panel())
dict <- as.data.table(flt_manifest())
models <- list(demographic=c("age","sex","center"), socioeconomic=c("age","sex","center","inc","tdi"))
out <- file.path(flt_root,"cohort-associations")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
fit_outcome <- function(i) {
  field <- reg$measure[i]
  if (!field %in% names(d)) stop("Missing configured cohort measure: ",field)
  positive <- reg$positive[i]
  y <- if (!is.na(positive) && nzchar(positive)) as.numeric(d[[field]]==positive) else {
    if (!is.numeric(d[[field]])) stop("Categorical measure requires a positive level: ",field)
    d[[field]]
  }
  adjust <- lapply(models,setdiff,y=field)
  common <- is.finite(y)&complete.cases(d[unique(unlist(adjust))])
  rbindlist(lapply(seq_len(nrow(dict)),function(j) {
    x <- d[[dict$name[j]]]
    ix <- which(common & is.finite(x))
    rbindlist(lapply(names(adjust), function(model) {
      cov <- adjust[[model]]
      data <- as.data.frame(d[ix,cov,drop=FALSE])
      rbindlist(lapply(c("measure_to_liking","liking_to_measure"),function(direction) {
        spread <- sd(x[ix])
        xstd <- if (length(ix)>1 && is.finite(spread) && spread>0) (x[ix]-mean(x[ix]))/spread else rep(NA_real_,length(ix))
        data$.outcome <- if (direction=="measure_to_liking") xstd else y[ix]
        z <- fit_pair(data,if(direction=="measure_to_liking") y[ix] else xstd,cov)
        data.table(food=dict$gwas_id[j],outcome=reg$id[i],field,positive,model,direction,n=z$n,
            beta=z$beta,se=z$se,lower=z$CI_low,upper=z$CI_high,p=z$p,status=z$status,detail=z$message)
      }))
    }))
  }))
}
ii <- if ("measure" %in% names(reg)) which(!is.na(reg$measure)&nzchar(reg$measure)) else integer()
if (length(ii)) {
  tab <- rbindlist(lapply(ii,fit_outcome))
  tab[,q:=p.adjust(p,"BH",n=nrow(dict)),by=.(outcome,direction,model)]
  fwrite(tab,file.path(out,"cross-sectional.csv"))
}
