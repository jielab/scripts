# Adapted from Wenyan Xian, flt_edu/scripts/07_placo.R (0e2b02a7).
# Called inside run_placo. Check the spline against the bundled PLACO+ implementation.
classic <- FALSE
exact <- FALSE
max_z2 <- z_sq_max
suggestive <- p_cut
test_p <- function(z1,z2,v,r){
 scale <- 1-r^2
 density <- function(x) besselK(x/scale,0,expon.scaled=TRUE)*
   (exp(-x/(1+r))+exp(-x/(1-r)))/(pi*sqrt(scale))
 tailp <- function(t){
   if(t==0) return(1)
   if(t<.2){
     # K0 在 0 处有对数奇点。x=t*u^4 使被积函数在端点趋于 0。
     smooth <- function(u){
       x <- t*u^4
       y <- numeric(length(u))
       ok <- x>0
       y[ok] <- 4*t*u[ok]^3*density(x[ok])
       y
     }
     return(1-integrate(smooth,0,1,rel.tol=1e-9,abs.tol=1e-14,subdivisions=400L)$value)
   }
   integrate(density,t,Inf,rel.tol=1e-9,abs.tol=1e-90,subdivisions=400L)$value
 }
 single <- function(t)tailp(t/sqrt(v[1]))+tailp(t/sqrt(v[2]))-tailp(t)
 t <- abs(z1*z2)
 if(exact) p <- vapply(t,single,numeric(1)) else {
   grid <- seq(log(1e-10),log(max_z2+1),length.out=2501)
   vals <- vapply(exp(grid),single,numeric(1))
   stopifnot(all(is.finite(vals)&vals>0))
   p <- exp(splinefun(grid,log(vals),method="natural")(log(pmax(t,1e-10))))
   redo <- which(p<=2*suggestive | t<1e-10)
   p[redo] <- vapply(t[redo],single,numeric(1))
 }
 stopifnot(all(is.finite(p)&p>0))
 # 对照原项目内嵌的 PLACO 0.2.0，涵盖显著性边界。
 check <- c(.05,.4,1,3,7,12,15,18,20)
 oracle <- vapply(check,function(x){
   if(classic) impl$env$placo(c(x,1),v,AbsTol=1e-16)$p.placo else
     impl$env$placo.plus(c(x,1),v,r,AbsTol=1e-16)$p.placo.plus
 },numeric(1))
 observed <- if(exact)vapply(check,single,numeric(1)) else exp(splinefun(grid,log(vals),method="natural")(log(check)))
 err <- max(abs(observed/oracle-1))
 if(!is.finite(err)||err>1e-5)stop("PLACO numerical validation failed: ",err)
 list(p=pmin(1,p),error=err)
}
