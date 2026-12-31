# Beverage profiles following 13_individual.R by W. Xian.
# The YGB models use mapped years, assessment centre, age and sex.
if (dir.exists(Sys.getenv("FLT_R_LIBRARY"))) .libPaths(c(Sys.getenv("FLT_R_LIBRARY"),.libPaths()))
library(data.table)
a <- commandArgs(TRUE)
folder <- a[1]; prep <- a[2]; out <- a[4]
d <- as.data.frame(fread(a[3],colClasses=c(eid="character")))
stopifnot(!anyDuplicated(d$eid))
idx <- function(z) {
  stopifnot("eid" %in% names(z),!anyDuplicated(z$eid))
  p <- match(d$eid,as.character(z$eid))
  stopifnot(sum(!is.na(p))>100)
  p
}
readuk <- function(id) as.data.frame(readRDS(file.path(if(id=="diet.fudan")file.path(folder,"Rdata")else prep,paste0(id,".rds"))))
x <- as.list(d[c("coffee_without","coffee_with","tea_without","tea_with")])
names(x) <- c("Unsweetened coffee","Sweetened coffee","Unsweetened tea","Sweetened tea")
x[["Coffee difference"]] <- x[[2]]-x[[1]]
x[["Tea difference"]] <- x[[4]]-x[[3]]
d$center <- factor(d$center)
save_tab <- function(t,name) {
  if(name=="webq_mapping")return(fwrite(t,file.path(out,"WebQ_fields.csv")))
  if(name=="radar")names(t) <- c("Preference","Food group","Maximum liking N","Reference N","Group mean (g/day)","Reference mean (g/day)","Difference (SD)","Min-max")
  else names(t) <- c("Preference","Trait","Participants","Correlation","P","BH-adjusted P")
  fwrite(t,file.path(out,paste0(c(intake="X10",radar="X11",behavior="X12")[[name]],".csv")))
}
diet_fields <- list(
  `Alcoholic Beverages` = c(26067,26138,26151,26152,26153),
  `Non-alcoholic Beverages` = c(26081,26082,26095,26124,26126,26127,26141,26142,26148),
  Dairy = c(26084,26087,26096,26099,26102,26103,26131,26133,26150,26154),
  Eggs = 26088,
  `Fats and Oils` = c(26062,26063,26110,26111,26112),
  Fruits = 26089:26094,
  Vegetables = c(26065,26098,26123,26125,26143,26144,26146,26147,26101,26115,26118,26119,26120),
  `Soybean Products` = c(26086,26136,26137),
  `Nuts and Seeds` = 26106:26108,
   `Grains` = c(26071,26074,26076,26077,26105,26114,26072,26073,26075,26078,26079,26083,26097,26113,26128,26139),
  `Red and Processed Meat` = c(26066,26100,26104,26117,26122),
  Poultry = c(26069,26121),
  `Seafood and Fish` = c(26070,26109,26132,26149),
  `Meat Substitutes` = 26145,
  `Sweets and Desserts` = c(26064,26068,26080,26085,26140),
  `Savoury Foods and Condiments` = c(26116,26129,26130,26134,26135)
)

diet <- readuk("diet.fudan")
i <- idx(diet)
fields <- c(list("Coffee total"=26081:26082,"Tea total"=26141:26142),diet_fields)
intake <- lapply(fields,function(ids){
 w <- diet[paste0("w.p",ids)]
 stopifnot(all(vapply(w,is.numeric,logical(1))),all(vapply(w,function(col)all(col>=0,na.rm=TRUE),logical(1))))
 rowSums(w)[i]
})
save_tab(data.table(group=names(fields),ids=sapply(fields,paste,collapse=";")),"webq_mapping")
rm(diet);gc()
# Quantified sugar additions. Missing is not zero. Code 111 is variable and code 300 is top-coded at three.
scols <- function(id) paste0("p",id,"_i",0:4)
s <- fread(file.path(folder,"rap/diet.tab.gz"),select=c("eid",scols(100370),scols(100490)),nThread=4)
si <- idx(s)
# One observation per person and drink across WebQ recalls. Count only recorded additions.
dose <- function(id){
 a <- as.matrix(s[,scols(id),with=FALSE])
 stopifnot(all(na.omit(as.vector(a)) %in% c(555,1,2,300,111)))
 a[a==111] <- NA; a[a==555] <- .5; a[a==300] <- 3
 rowMeans(a,na.rm=TRUE)[si]
}
intake <- c(intake[1:2],list("Coffee sugar dose"=dose(100370),"Tea sugar dose"=dose(100490)),intake[-(1:2)])
rm(s);gc()
# Pairwise Spearman and covariate-adjusted partial rank correlations.
assoc <- function(v,adjust=FALSE){
 t <- rbindlist(lapply(names(v),function(k)rbindlist(lapply(names(x),function(j){
  a <- x[[j]]; b <- v[[k]]
  ok <- is.finite(a)&is.finite(b)
  if(adjust) ok <- ok & complete.cases(d[c("age","sex","center","edu")])
  n <- sum(ok)
  if(n<100)stop("Too few pairs for ",j," / ",k)
  z <- cbind(rank(a[ok]),rank(b[ok]))
  df <- n-2
  if(adjust){
   m <- model.matrix(~age+sex+center+edu,data=d[ok,])
   fit <- lm.fit(m,z)
   z <- fit$residuals;df <- n-fit$rank-1
  }
  r <- cor(z[,1],z[,2])
  data.table(score=j,trait=k,n=n,r=r,p=2*pt(-abs(r)*sqrt(df/(1-r*r)),df))
 }))))
 stopifnot(all(is.finite(t$r)))
 t[,q:=p.adjust(p,"BH")]
 t
}
a <- assoc(intake)
save_tab(a,"intake")
print(a[trait %in% names(intake)[1:4]])
# Exact 9/9 on raw ratings. Same denominator definition on each axis.
rad <- rbindlist(lapply(names(x)[1:4],function(j)rbindlist(lapply(names(diet_fields),function(k){
 w <- intake[[k]]; valid <- is.finite(w)&is.finite(x[[j]])
 high <- valid & x[[j]]==9
 data.table(score=j,trait=k,n=sum(high),reference_n=sum(valid),g_day=mean(w[high]),reference_g_day=mean(w[valid]),z=(mean(w[high])-mean(w[valid]))/sd(w[valid]))
}))))
rad[,min_max:=(g_day-min(g_day))/diff(range(g_day)),by=trait]
save_tab(rad,"radar")
life <- readuk("lifestyle_36vars"); brain <- readuk("behavioral")
vars <- c("sleep_duration","tv_time","computer_time","pa_met_tot","summed_mvpa","walking_duration","liking_gym","liking_stairs","liking_sweat")
mental <- paste0(c("fluid_intelligence","reaction_time","numeric_memory","life_satisfaction","subjective_wellbeing","phq4","gad7"),".z")
v <- c(as.list(life[idx(life),vars]),as.list(brain[idx(brain),mental]))
names(v) <- c("Sleep duration","TV time","Computer time","Physical activity","Moderate / vigorous activity","Walking duration","Liking gym","Liking stairs","Liking sweating","Fluid intelligence","Reaction time","Numeric memory","Life satisfaction","Subjective well-being","PHQ-4","GAD-7")
rm(life,brain);gc()
v <- append(v,list("Task completion"=d$completion,
                   "Sustained mental effort"=d$effort),after=12L)
# Baseline UKB measures. Keep all original beverage ratings and contrasts.
meas <- fread(file.path(folder,"rap/vip.tab.gz"),nThread=4,
 select=c("eid","p20116_i0","p1558_i0","p21001_i0","p23099_i0","p48_i0","p49_i0"))
meas <- meas[idx(meas),]
extra <- with(meas,list(
 "Current smoking"=ifelse(p20116_i0 %in% 0:2,as.numeric(p20116_i0==2),NA_real_),
 "Alcohol intake frequency"=ifelse(p1558_i0 %in% 1:6,7-p1558_i0,NA_real_),
 "BMI"=ifelse(p21001_i0>0,p21001_i0,NA_real_),
 "Body fat percentage"=ifelse(p23099_i0>0 & p23099_i0<=100,p23099_i0,NA_real_),
 "Waist-to-hip ratio"=ifelse(p48_i0>0 & p49_i0>0,p48_i0/p49_i0,NA_real_)))
v <- append(v,extra,after=length(vars))
v[["Fluid intelligence"]] <- -v[["Fluid intelligence"]] # YGB behavioural score stores the deficit direction
v[["Numeric memory"]] <- -v[["Numeric memory"]]
b <- assoc(v,TRUE);save_tab(b,"behavior")
print(b[order(-abs(r))][1:8])
