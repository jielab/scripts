fit_pair <- function(base, x, covs) {
  d <- base
  d$.flt <- x
  for (nm in names(d)) if (is.numeric(d[[nm]])) d[[nm]][!is.finite(d[[nm]])] <- NA_real_
  d <- droplevels(d[complete.cases(d), , drop=FALSE])
  ans <- data.frame(n=nrow(d), beta=NA_real_, se=NA_real_, CI_low=NA_real_, CI_high=NA_real_, p=NA_real_, status="ok", message="")
  warnings <- character()
  fit <- tryCatch(withCallingHandlers({
    if (nrow(d)<3L || length(unique(d$.flt))<2L || length(unique(d$.outcome))<2L) stop("样本不足或暴露/结局无变化")
    constant <- covs[vapply(d[covs], function(z) length(unique(z))<2L, logical(1))]
    if (length(constant)) stop("协变量无变化：",paste(constant,collapse=","))
    f <- reformulate(c(".flt", covs), response=".outcome")
    fit <- lm(f, data=d, na.action=na.fail, x=TRUE, y=FALSE)
    if (fit$rank<ncol(fit$x) || fit$df.residual<=0L) stop("设计矩阵秩不足或残差自由度不足")
    # HC1 的 FLT 方差：n/(n-p) * sum(e^2 * (X (X'X)^-1[,flt])^2)。
    bread <- summary(fit)$cov.unscaled
    influence <- drop(fit$x[,rownames(bread),drop=FALSE] %*% bread[,".flt"])
    se <- sqrt(nrow(d)/fit$df.residual * sum((residuals(fit)*influence)^2))
    beta <- unname(coef(fit)[".flt"])
    if (!is.finite(se) || se<=0 || !is.finite(beta)) stop("无效估计")
    critical <- qt(0.975, fit$df.residual)
    c(beta=beta, se=se, CI_low=beta-critical*se, CI_high=beta+critical*se, p=2*pt(-abs(beta/se), df=fit$df.residual))
  }, warning=function(w) {warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")}),
  error=function(e) e)
  if (inherits(fit,"error")) {ans$status <- "error"; ans$message <- conditionMessage(fit)
  } else {
    ans[names(fit)] <- as.list(fit)
    if (length(warnings)) {ans$status <- "warning"; ans$message <- paste(unique(warnings),collapse="; ")}
  }
  ans
}
