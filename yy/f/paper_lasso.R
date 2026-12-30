# Fixed-horizon binomial LASSO. Fit the path once; independent validation families choose lambda.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
wd <- args[[1]]
library(glmnet)
meta <- read.delim(file.path(wd,"rows.tsv"))
features <- readLines(file.path(wd,"features.txt"))
x <- matrix(readBin(file.path(wd,"x.f32"), numeric(), n=nrow(meta)*length(features),
                    size=4L,endian="little"), nrow=nrow(meta))
stopifnot(ncol(x)==length(features),all(is.finite(x)))
train <- which(meta$role=="fit")
valid <- which(meta$role=="validation")
test <- which(meta$role=="test")
pf <- read.delim(file.path(wd,"penalty.tsv"))$penalty
path <- glmnet(x[train,,drop=FALSE],meta$y[train],weights=meta$w[train],family="binomial",
               alpha=1,standardize=FALSE,penalty.factor=pf,nlambda=60,maxit=100000L)
if (path$jerr != 0L) stop("Incomplete glmnet path (jerr=",path$jerr,")")
v <- predict(path,x[valid,,drop=FALSE],type="response")
v <- pmin(pmax(v,1e-8),1-1e-8)
loss <- colSums((-meta$y[valid]*log(v)-(1-meta$y[valid])*log1p(-v))*meta$w[valid])/sum(meta$w[valid])
best <- which.min(loss)
lambda <- path$lambda[best]
prob <- as.numeric(predict(path,x[test,,drop=FALSE],s=lambda,type="response"))
write.table(data.frame(prob=prob),file.path(wd,"pred.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
write.table(data.frame(lambda=path$lambda,deviance=loss,selected=seq_along(loss)==best,
                       nonzero=path$df),file.path(wd,"path.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
cf <- as.numeric(coef(path,s=lambda))
write.table(data.frame(feature=c("(Intercept)",features),coefficient=cf),
            file.path(wd,"coef.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
