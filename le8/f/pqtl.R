# Run with the same YGB R launcher as le8.sh. All individual data stay in scratch.
a <- commandArgs(TRUE)
suppressPackageStartupMessages(library(data.table))
if (a[1]=="fields") {
    x <- as.data.frame(readRDS(a[2]))
    tr <- strsplit(a[4],",",fixed=TRUE)[[1]]
    cols <- c("eid","age","sex","ethnic.c","genetic_sex","sex.genetic","p22001","22001",
        "date_attend","birth_date","date_death","date_lost","smoke.c","smoke_status","alcohol.c",
        "alcohol_days","alcohol_units","sleep_duration","pa_mins","bmi","tdi","sbp","dbp",
        "nonhdl","hba1c_ngsp","bb_CRE","bb_CREA","bb_PLT","creatinine","platelet_count","center",
        "dm.baseline","drug.dm",paste0("PC",1:10),paste0(c("bmi","bp","diet","pa","smoke","sleep","nonhdl","hba1c"),".pts"))
    for (y in tr) cols <- c(cols,y,paste0(y,c(".t2e",".Yt2e")),paste0(c("fod_ref_","cnt_ref_",
        "cnt_undated_ref_","fod_icd9_","fod_srd_","fod_gp_"),y))
    z <- x[,intersect(cols,names(x)),drop=FALSE]
    z$eid <- as.character(z$eid)
    stopifnot(!anyDuplicated(z$eid),!anyNA(z$eid))
    ids <- readLines(a[5])
    z <- z[z$eid %in% ids,,drop=FALSE]
    vip <- file.path(dirname(dirname(a[2])),"rap","vip.tab.gz")
    if (file.exists(vip)) {
        h <- names(fread(vip,nrows=0))
        chosen <- grep("^p(22001|1239|6146|1538|680|1558|30080|30700)(_i0)?(_a[0-9]+)?$",h,value=TRUE)
        if (length(chosen)) {
            v <- fread(vip,select=c("eid",chosen),colClasses=list(character="eid"))
            stopifnot(!anyDuplicated(v$eid))
            for (k in chosen) if (!k %in% names(z)) z[[k]] <- v[[k]][match(z$eid,v$eid)]
        }
    }
    fwrite(z,a[3],sep="\t",na="NA",dateTimeAs="ISO")
    quit(save="no")
}
if (a[1]=="prune") {
    x <- as.matrix(fread(a[2]))
    remove <- caret::findCorrelation(cor(x,use="pairwise.complete.obs"),cutoff=.5,names=TRUE)
    writeLines(as.character(remove),a[3])
    quit(save="no")
}
if (a[1]=="check") {
    for (p in c("data.table","caret","stabs","glmnet","pROC"))
        cat(p,as.character(packageVersion(p)),"\n")
    quit(save="no")
}
stopifnot(a[1]=="lasso")
# Fig. 5. One split for both arms. Default CV follows the authors' actual R code.
suppressPackageStartupMessages({library(caret);library(glmnet);library(stabs);library(pROC)})
d <- fread(a[2],data.table=FALSE,check.names=FALSE)
y <- d$Y
seed <- as.integer(a[4])
set.seed(seed)
ii <- as.vector(createDataPartition(factor(y, levels=c(0,1)),p=.7,list=FALSE))
train <- y[ii]
test <- y[-ii]
fit <- function(arm) {
    X <- as.matrix(d[,startsWith(names(d),paste0(arm,".")),drop=FALSE])
    colnames(X) <- substring(colnames(X),nchar(arm)+2L)
    tx <- X[ii,,drop=FALSE]
    pr <- rep(NA_real_,ncol(X))
    blank <- function(reason) list(status=reason,pr=pr,w=rep(0,ncol(X)),auc=NA_real_,lo=NA_real_,hi=NA_real_,ece=NA_real_,roc=NULL)
    if(ncol(tx)<2L || min(table(factor(train,levels=0:1)))<10L || length(unique(test))<2L) return(blank("insufficient"))
    set.seed(seed+as.integer(a[5]))
    s <- stabs::stabsel(x=tx,y=train,fitfun=stabs::glmnet.lasso,
              args.fitfun=list(family="binomial",alpha=1),cutoff=.6,PFER=3,B=as.integer(a[6]))
    pr <- as.numeric(s$max)
    stopifnot(length(pr)==ncol(X))
    j <- s$selected
    if(!length(j)) return(blank("no_stable"))
    w <- rep(0,ncol(X))
    if(length(j)==1L) {
        w[j] <- unname(coef(glm(train ~ tx[,j],family=binomial()))[2])
    } else {
        m <- cv.glmnet(tx[,j,drop=FALSE],train,family="binomial",alpha=1,nfolds=5,
                       nlambda=200,type.measure=a[7])
        w[j] <- as.numeric(coef(m,s="lambda.min"))[-1L]
        if(!any(w!=0)) w[j] <- as.numeric(coef(m,s="lambda.1se"))[-1L]
    }
    if(!all(is.finite(w))) return(blank("nonfinite_weights"))
    if(!any(w!=0)) return(blank("all_zero"))
    u <- drop(X %*% w)
    q <- glm(y~value,data=data.frame(y=train,value=u[ii]),family=binomial())
    p <- predict(q,newdata=data.frame(value=u[-ii]),type="response")
    # Fixed direction, never flip a weak score after seeing the test outcomes.
    r <- pROC::roc(test,p,levels=c(0,1),direction="<",quiet=TRUE)
    ci <- as.numeric(pROC::ci.auc(r,method="delong"))
    bins <- cut(p,seq(0,1,length.out=16),include.lowest=TRUE)
    ece <- sum(abs(tapply(p-test,bins,sum)),na.rm=TRUE)/length(test)
    list(status="ok",pr=pr,w=w,auc=as.numeric(pROC::auc(r)),lo=ci[1],hi=ci[3],ece=ece,roc=r)
}
r <- fit("raw")
s <- fit("adjusted")
pv <- if (is.null(r$roc)||is.null(s$roc)) NA_real_ else
    as.numeric(pROC::roc.test(s$roc,r$roc,paired=TRUE,method="delong",alternative="greater")$p.value)
row <- function(z,label) data.frame(arm=label,status=z$status,auc=z$auc,lo=z$lo,hi=z$hi,ece=z$ece,
     train_n=length(train),test_n=length(test),test_cases=sum(test),p_paired=pv)
fwrite(rbind(row(r,"raw"),row(s,"adjusted")),a[3],sep="\t",na="NA")
nm <- sub("^raw[.]","",grep("^raw[.]",names(d),value=TRUE))
fwrite(data.frame(protein=nm,raw_prob=r$pr,adjusted_prob=s$pr,raw_weight=r$w,adjusted_weight=s$w),
       paste0(a[3],".coef"),sep="\t",na="NA")
