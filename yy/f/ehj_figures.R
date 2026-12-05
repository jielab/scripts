#!/usr/bin/env Rscript
# Draw the manuscript directly from the aggregate source directory.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2) stop("Usage: Rscript ehj_figures.R <source directory> <output directory>")
src <- args[1]
out <- args[2]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
gettab <- function(name) {
    d <- read.delim(file.path(src,paste0(name,".tsv")), check.names=FALSE, na.strings=c("", "NA"))
    # Native sparse-outcome sheets omit statistics that were never estimable.
    if (name %in% c("history_contrasts","history_centres","four_features")) {
        for (key in setdiff(c("estimate","lower","upper"),names(d))) d[[key]] <- rep(NA_real_,nrow(d))
    }
    d
}
ink <- "#183440"
teal <- "#007A73"
rust <- "#AF4930"
blue <- "#396895"
grey <- "#637781"
light <- "#DCE4E6"
gold <- "#986B1B"
purple <- "#786282"
arms <- c("ICD only","REF screen","REF + metabolic screen","REF + random screen")
short <- c("ICD only","REF","REF + score","REF + random")
assays <- c(met="Metabolites",prot="Proteins",prot_met="Paired assays")
traits <- c(cvd_cad="CAD",mi="MI",cvd_hfail="Heart failure",cvd_afib="Atrial fibrillation",
            cvd_pad="PAD",cvd_stroke_i="Ischemic stroke")
trait <- gettab("source_runs")$trait[1]
hc <- gettab("history_contrasts")
gr <- subset(gettab("density_gradient"),layer=="met")
g <- gr[gr$level>=0,]
perf <- gettab("lasso_performance")
diffs <- gettab("lasso_differences")
fit <- gettab("lasso_status")
refs <- "REF baseline eligible"
policy <- gettab("policy_value")
pc <- subset(policy,layer=="met" & task=="post_assay_error" & policy=="family_count" & comparator=="risk_only")
deg <- gettab("decomposition")
feat <- gettab("four_features")
baseSD <- setNames(feat$SD[feat$group=="no_prior_any_source"],feat$feature[feat$group=="no_prior_any_source"])
feat$lo <- feat$lower / unname(baseSD[feat$feature])
feat$hi <- feat$upper / unname(baseSD[feat$feature])
fmt <- function(x, digits=3) ifelse(is.finite(x),formatC(x,format="f",digits=digits),"NE")
num <- function(x) format(x,big.mark=",",scientific=FALSE,trim=TRUE)
titles <- c(Fig1="When coronary disease first appears in the record",
 Fig2="A metabolic history of first-year hospital cases",
 Fig3="Lipoprotein concentration and composition",
 Fig4="Ten-year risk after screening the training cohort",
 Fig5="Prediction error by matched twin count",
 Figs1="Sources of prior evidence in first-year cases",
 Figs2="Validation across treatment, timing and centers",
 Figs3="Metabolic contrasts across overlapping sources",
 Figs4="Training screens across test definitions and assays",
 Figs5="Selection, pruning and local predictions",
 Figs6="Prediction error within baseline risk strata",
 Figs7="Recorded history and matched twin count across outcomes",
 Figs8="Calibration and event concentration in the matching study",
 Figs9="Timing of the first hospital record and baseline treatment",
 Figs10="Agreement and time lags across sources", Figs11="Forecasting individual loss from baseline risk and twin support",
 Figs12="Non-lipid analytes and treatment", GraphicalAbstract="Baseline metabolic history and matched twin count")
if(trait!="cvd_cad") titles[1] <- "When disease first appears in the record"
style <- function(mat, heights=NULL, widths=NULL) {
    if (is.null(heights)) heights <- rep(1,nrow(mat))
    if (is.null(widths)) widths <- rep(1,ncol(mat))
    layout(mat,widths=widths,heights=heights)
    par(family="sans",fg=ink,col.axis=ink,col.lab=ink,col.main=ink,las=1,bty="l",
        mgp=c(2.1,.55,0),tcl=-.22,cex.axis=.88,cex.lab=.95,oma=c(.2,.2,.3,.3),
        mar=c(3.6,4,2.5,1.1),lend="round")
}
heading <- function(letter,s,line=.88) {
    left <- par("fig")[1]+.02*diff(par("fig")[1:2])
    x <- grconvertX(left,from="ndc",to="user")
    mtext(paste0(letter,"   ",s),side=3,line=line,at=x,adj=0,font=2,cex=.94,col=ink,xpd=NA)
}
note <- function(s) { plot.new(); text(.5,.5,s,cex=.9,col=grey) }
key <- function(pos,labels,cols,lty=1,pch=NA,ncol=1)
    legend(pos,legend=labels,col=cols,lty=lty,pch=pch,bty="n",cex=.83,ncol=ncol,
           seg.len=1.8,x.intersp=.55,y.intersp=1.02,text.col=ink)
forest <- function(lab,x,lo,hi,xlab,ref=0,lim=NULL,cols=teal,space=5.7) {
    par(mar=c(3.6,space,2.5,1))
    xx <- c(x,lo,hi,ref)
    if (is.null(lim)) {
        lim <- range(xx[is.finite(xx)],finite=TRUE)
        if (!all(is.finite(lim)) || diff(lim)<1e-9) lim <- ref+c(-.02,.02)
        lim <- extendrange(lim,f=.12)
    }
    if (!length(x)) { note("Insufficient observations"); return(invisible(NULL)) }
    y <- rev(seq_along(x))
    plot(NA,xlim=lim,ylim=c(.5,length(x)+.5),yaxt="n",ylab="",xlab=xlab,bty="l",yaxs="i")
    axis(2,at=y,labels=lab,las=1,tick=TRUE,line=0,cex.axis=.87)
    abline(v=ref,col="#98A7AA",lty=3)
    segments(lo,y,hi,y,col=cols,lwd=1.8)
    points(x,y,pch=16,col=cols,cex=.92)
    if (any(!is.finite(x))) text(lim[1]+.17*diff(lim),y[!is.finite(x)],"NE",cex=.82,col=grey)
}
tableplot <- function(cols,headers,rows,align=NULL,cex=.84) {
    par(mar=c(1,.9,2.5,.9))
    plot.new(); plot.window(c(0,1),c(0,1))
    if (is.null(align)) align <- c(0,rep(.5,length(cols)-1))
    for (j in seq_along(cols)) text(cols[j],.88,headers[j],adj=c(align[j],.5),cex=cex,font=2)
    yy <- seq(.68,.13,length.out=max(nrow(rows),2))[seq_len(nrow(rows))]
    segments(0,.77,1,.77,col=ink)
    for (i in seq_len(nrow(rows))) {
        for (j in seq_along(cols)) text(cols[j],yy[i],rows[i,j],adj=c(align[j],.5),cex=cex)
        segments(0,yy[i]-.075,1,yy[i]-.075,col=light)
    }
}
markers <- c(ApoB="Apolipoprotein B",Remnant_C="Remnant cholesterol",ApoA1="Apolipoprotein A1",
             Total_TG="Total triglycerides",GlycA="Glycoprotein acetyls",Glu="Glucose",
             Total_BCAA="Branched-chain amino acids",Creatinine="Creatinine")
sizes <- c("XXL_VLDL","XL_VLDL","L_VLDL","M_VLDL","S_VLDL","XS_VLDL","IDL","L_LDL","M_LDL","S_LDL","XL_HDL","L_HDL","M_HDL","S_HDL")
sizeLabels <- sub("_.*","",sizes)
particle <- function(substance) {
    z <- subset(feat,group=="REF_prior")
    groups <- c("VLDL","IDL","LDL","HDL")
    at <- seq_along(sizes)
    v <- lapply(c("",".pct"),function(end) {
        z[match(paste0(sizes,"_",substance,end),z$feature),]
    })
    lim <- range(unlist(lapply(v,function(a)c(a$lo,a$hi,a$mean_z_vs_no_prior))),0,finite=TRUE)
    if (diff(lim)<.01) lim <- c(-.1,.1)
    par(mar=c(4.8,4,2.5,.9))
    plot(NA,xlim=c(.55,14.45),ylim=extendrange(lim,f=.15),xaxt="n",ylab="Mean difference (reference SD)",xlab="",bty="l")
    abline(h=0,lty=3,col=grey); abline(v=c(6.5,7.5,10.5),col=light,lty=3)
    axis(1,at=at,labels=sizeLabels,cex.axis=.75)
    mtext(groups,side=1,at=c(3.5,7,9,12.5),line=1.65,cex=.81)
    for(j in 1:2) {
        x <- at+c(-.13,.13)[j]; a <- v[[j]]; cc <- c(blue,rust)[j]
        for(ix in list(1:6,7,8:10,11:14)) lines(x[ix],a$mean_z_vs_no_prior[ix],col=cc)
        segments(x,a$lo,x,a$hi,col=cc);points(x,a$mean_z_vs_no_prior,pch=c(16,17)[j],col=cc,cex=.72)
    }
    mtext("Circles   concentration       Triangles   percentage of subclass lipids",1,line=3.1,cex=.78)
}

sources <- c("SRD","GP","Lipid Rx","ICD-10","UKB REF","Mapped FOD")
source_col <- c("#943E2A","#367BB0","#906A15","#173540","#9A5782","#14786E")
source_pch <- c(16,17,15,18,3,8)
divcol <- function(x,lim) {
    pal <- colorRampPalette(c("#256585","#94C1CF","#F7F7F2","#EDB29B","#A34335"))(101)
    ifelse(is.finite(x),pal[pmax(1,pmin(101,round(50*x/lim)+51))],"#E7EAEB")
}
record_histories <- function() {
    v <- gettab("example_histories"); r <- v[!duplicated(v$row),]
    if(!nrow(r)){note("No repeated source pattern with five or more cases");return()}
    par(mar=c(4.4,8,2.5,1.4))
    plot(NA,xlim=c(-4.5,4.5),ylim=c(.45,nrow(r)+1.45),xaxs="i",yaxs="i",axes=FALSE,xlab="",ylab="")
    u <- par("usr")
    rect(u[1],u[3],0,u[4],col="#F8EEE9",border=NA)
    rect(0,u[3],u[2],u[4],col="#EBF4F2",border=NA)
    yy <- rev(seq_len(nrow(r)))
    for(i in seq_len(nrow(r))){
        a <- v[v$row==r$row[i] & is.finite(v$time_bin),]
        a <- a[order(match(a$source,sources)),]
        offset <- ave(a$time_bin,a$time_bin,FUN=function(t) (seq_along(t)-(length(t)+1)/2)*.13)
        if(nrow(a)) {
            segments(min(a$time_bin+offset),yy[i],max(a$time_bin+offset),yy[i],col="#A2B1AE",lwd=1)
            k <- match(a$source,sources)
            points(a$time_bin+offset,rep(yy[i],nrow(a)),pch=source_pch[k],col=source_col[k],cex=1.02,lwd=1.5)
        }
    }
    abline(v=0,col=ink,lwd=1.5);box(bty="l")
    axis(2,at=yy,labels=paste0(ifelse(r$REF_history=="On/before baseline","Prior REF","Other REF"),"   ",num(r$N)),cex.axis=.83)
    axis(1,at=-3:4,labels=c("<−5 y","−5 to −1 y","−365 to −1 d","Day 0","1–90 d","91–365 d","1–5 y",">5 y"),cex.axis=.81)
    text(c(-2.25,0,2.25),nrow(r)+.82,c("Before enrollment","Baseline","After enrollment"),col=c(rust,ink,teal),font=2,cex=.87)
    legend(par("usr")[1]+.07,grconvertY(grconvertY(par("usr")[3],"user","inches")-.26,"inches","user"),xjust=0,yjust=1,xpd=NA,horiz=TRUE,legend=sources,pch=source_pch,col=source_col,bty="n",pt.cex=.9,cex=.82)
}
record_sankey <- function() {
    d <- gettab("record_flow")
    lev <- list(c("Prior lipid Rx","No prior Rx recorded"),c("Baseline REF","Other REF status"),c("Days 1–90","Days 91–365"))
    labs <- list(c("Prior Rx","No Rx record"),c("Prior REF","Other REF"),c("1–90 d","91–365 d"))
    vals <- as.matrix(d[c("rx","history","hospital")]); h <- d$N/sum(d$N)*.85
    starts <- matrix(0,nrow(d),3); xs <- c(.09,.50,.91)
    pp <- list()
    for(j in 1:3){
        top <- .94
        for(k in 1:2){
            ix <- which(vals[,j]==lev[[j]][k]); bot <- top-sum(h[ix])
            if(length(ix)){
                ix <- ix[order(vals[ix,2],vals[ix,1],vals[ix,3])]
                starts[ix,j] <- bot+c(0,head(cumsum(h[ix]),-1))
            }
            pp[[length(pp)+1]] <- list(x=xs[j],low=bot,high=top,lab=labs[[j]][k], n=sum(d$N[ix]))
            top <- bot-.08
        }
    }
    par(mar=c(1.6,1.8,3,1.5));plot.new();plot.window(c(-.1,1.1),c(-.08,1.16),xaxs="i",yaxs="i")
    for(j in 1:2) for(i in seq_len(nrow(d))){
        t <- seq(0,1,length.out=40); smooth <- t*t*(3-2*t)
        xx <- xs[j]+(xs[j+1]-xs[j])*t; y <- (1-smooth)*starts[i,j]+smooth*starts[i,j+1]
        col <- if(d$history[i]=="Baseline REF") "#DE9C87" else "#9BC8C2"
        polygon(c(xx,rev(xx)),c(y,rev(y+h[i])),col=col,border=NA)
    }
    for(a in pp) {
        if(a$n==0) next
        rect(a$x-.014,a$low,a$x+.014,a$high,col=ink,border=NA)
        x <- a$x+if(a$x<.8) .023 else -.023; adj <- if(a$x<.8) 0 else 1
        y <- (a$low+a$high)/2
        text(x,y,paste0(a$lab,"\n",num(a$n)),adj=c(adj,.5),cex=.78,col="#142D36",font=2)
    }
    text(xs,1.09,c("Prescription","UKB REF","Hospital ICD"),font=2,cex=.81)
}
volcano <- function(){
    v <- gettab("volcano");v <- v[is.finite(v$minus_log10_q) & is.finite(v$mean_z_vs_no_prior),]
    if(!nrow(v)){note("No estimable feature contrasts");return()}
    par(mar=c(3.7,4.2,2.5,.8))
    x <- v$mean_z_vs_no_prior; y <- v$minus_log10_q
    mx <- max(abs(x),.12)*1.23; ymax <- max(y,2)*1.19
    plot(NA,xlim=c(-mx,mx),ylim=c(0,ymax),xlab="Prior REF minus no prior record (SD)",ylab=expression(-log[10]("FDR-adjusted P")))
    abline(h=-log10(.05),v=0,lty=3,col=grey)
    cc <- c(Lower=blue,Higher=rust,Other="#A5AFB1")
    points(x,y,pch=16,col=adjustcolor(cc[v$direction],alpha.f=.68),cex=.66)
    labels <- c(IDL_PL="IDL phospholipids",XS_VLDL_TG.pct="XS-VLDL TG %")
    for(i in seq_along(labels)){
        ix <- match(names(labels)[i],v$feature);if(is.na(ix))next
        y2 <- min(ymax*.95,y[ix]+ymax*.10)
        x2 <- if(i==1) max(-mx*.96,x[ix]-.08*mx) else min(mx*.94,x[ix]+.06*mx)
        segments(x[ix],y[ix],x2,y2,col=ink);text(x2,y2,labels[i],adj=c(if(i==1)0 else 1,0),cex=.77)
    }
    mtext(sprintf("%d lower   ·   %d higher at FDR < 0.05",sum(v$direction=="Lower"),sum(v$direction=="Higher")),3,line=-.35,adj=1,cex=.77)
}
clusterplot <- function(){
    z <- gettab("cluster_effects");n <- nrow(z);m <- as.matrix(z[c("REF_prior","GP_prior","SRD_prior")])
    limit <- max(abs(m),.01,na.rm=TRUE)
    par(mar=c(3.5,10,2.5,.9))
    plot(NA,xlim=c(.5,3.5),ylim=c(.5,n+.5),xaxs="i",yaxs="i",axes=FALSE,xlab="",ylab="")
    for(i in seq_len(n))for(j in 1:3){
        y <- n+1-i;v <- m[i,j]
        rect(j-.5,y-.5,j+.5,y+.5,col=divcol(v,limit),border="white")
        text(j,y,ifelse(is.finite(v),sprintf("%+.2f",v),"—"),col=if(is.finite(v)&&abs(v)>.72*limit)"white" else ink,cex=.78)
    }
    axis(2,at=n:1,labels=z$display,cex.axis=.78);axis(1,at=1:3,labels=c("REF","GP","Self-report"));box(bty="l")
    mtext("Mean difference in reference SD units",1,line=2.0,cex=.82)
}
pathmap <- function(){
    v <- gettab("pathway_nodes"); par(mar=c(1,1.4,2.6,1.2))
    plot.new();plot.window(c(0,1),c(0,1),xaxs="i",yaxs="i")
    paths <- unique(v$pathway); display <- ifelse(v$feature=="BHB","3-HB",v$display)
    for(i in seq_along(paths)){
        ix <- which(v$pathway==paths[i]);y <- c(.82,.57,.32,.07)[i];xx <- c(.15,.50,.85)[seq_along(ix)]
        text(.012,y+.12,paths[i],adj=0,font=2,cex=.82)
        for(j in seq_len(length(ix)-1L)){
            arrows(xx[j]+.132,y,xx[j+1]-.132,y,code=if((i==2 && j==2)||(i==3 && j==1))3 else 2,length=.055,col=grey,lty=if(i==2 && j==1)2 else 1)
        }
        for(j in seq_along(ix)){
            a <- ix[j];v1 <- v$mean_z_vs_no_prior[a]
            rect(xx[j]-.13,y-.065,xx[j]+.13,y+.065,col=divcol(v1,.8),border=NA)
            fg <- if(is.finite(v1)&&abs(v1)>.52)"white" else ink
            text(xx[j],y+.025,display[a],cex=.74,font=2,col=fg)
            text(xx[j],y-.032,paste0(ifelse(is.finite(v1),sprintf("%+.2f",v1),"NE"),ifelse(!is.na(v$q[a])&&v$q[a]<.05,"*","")),cex=.75,col=fg)
        }
    }
}
coefpanel <- function(arm,span,col){
    z <- gettab("lasso_coefficients"); lab <- c("NTPROBNP","MMP12","GDF15","PCSK9","LPA")
    v <- z[z$arm==arm,];val <- v$coefficient[match(lab,v$feature)]; y <- rev(seq_along(lab))
    par(mar=c(3.7,6.3,3.3,1))
    plot(NA,xlim=span,ylim=c(.5,5.5),yaxt="n",xlab="Fitted log-odds coefficient",ylab="",xaxs="i")
    axis(2,at=y,labels=lab,cex.axis=.87);abline(v=0,col=grey,lty=3)
    segments(0,y,val,y,lwd=2,col=col);points(val,y,pch=16,col=col)
    text(val,y,sprintf("%+.3f",val),pos=4,cex=.75)
    f <- fit[fit$arm==arm,]; clinical <- c("(Intercept)","age","bmi","sbp","dbp","bb_TC","bb_HDL","bb_HBA1C","sex")
    nprot <- sum(v$coefficient!=0 & !v$feature %in% clinical,na.rm=TRUE)
    mtext(sprintf("%s participants   ·   %s events   ·   %s selected proteins",num(f$train_N),num(f$train_events),num(nprot)),3,line=.1,adj=0,cex=.76)
}
countaxis <- function(){
    v <- gettab("twin_coverage")
    if(nrow(v))axis(1,at=seq_len(nrow(v)),labels=num(v$min_twins),cex.axis=.81)
}

count_heat <- function(d,values,caption,signed=FALSE){
    levels <- sort(unique(d$level)); bins <- sort(unique(d$risk_bin))
    nr <- length(levels);nc <- length(bins)
    lim <- max(abs(values),1e-12,na.rm=TRUE)
    par(mar=c(3.9,6.2,2.5,1))
    plot(NA,xlim=c(.5,nc+.5),ylim=c(.5,nr+.5),xaxs="i",yaxs="i",axes=FALSE,xlab="",ylab="")
    pal <- colorRampPalette(c("#F0F6F4","#9ACAC4","#21716E","#164348"))(101)
    for(i in seq_len(nrow(d))){
        x <- match(d$risk_bin[i],bins);y <- nr+1-match(d$level[i],levels);v <- values[i]
        col <- if(signed)divcol(v,lim) else pal[min(101,1+round(100*v/lim))]
        rect(x-.5,y-.5,x+.5,y+.5,col=col,border="white")
        lab <- if(signed)sprintf("%+.1f",v) else sprintf("%.1f",v)
        text(x,y,lab,col=if(abs(v)>(if(signed).72 else .60)*lim)"white" else ink,cex=if(signed).65 else .86)
    }
    axis(1,at=seq_along(bins),labels=bins+1);axis(2,at=nr:1,labels=gr$count_range[match(levels,gr$level)],cex.axis=.84)
    box(bty="l");mtext("Molecular-risk decile in reference donors",1,line=2.1,cex=.84)
    mtext(caption,3,line=-.09,adj=1,cex=.71)
}

draw <- function(id) {
 if(id=="Fig1") {
    style(rbind(c(1,1),c(2,3)),c(1.18,1),c(1.08,1))
    record_histories();heading("a","Recurrent histories among first-year ICD cases")
    record_sankey();heading("b","How prescription and diagnosis records overlap")
    d <- gettab("date_bins"); y <- 100*d$prior/d$N
    par(mar=c(3.8,5,2.5,1.7));pos <- rev(seq_len(nrow(d)))
    plot(NA,xlim=c(0,max(y,1,na.rm=TRUE)*1.37),ylim=range(pos)+c(-.6,.6),yaxt="n",ylab="",xlab="Cases with REF on or before baseline (%)",xaxs="i")
    axis(2,at=pos,labels=d$interval)
    segments(0,pos,y,pos,col=light,lwd=3);points(y,pos,pch=16,col=rust)
    text(y,pos,sprintf("%.1f%%",y),pos=4,cex=.82);heading("c","Prior REF by time to first hospital record")
 } else if(id=="Fig2") {
    style(matrix(1:4,2,byrow=TRUE))
    v <- gettab("history_curves")
    order <- c("Pre-baseline anchors","First-year, prior REF","First-year, no prior record","Later anchors")
    cc <- c(rust,rust,blue,blue); lt <- c(3,1,1,3)
    par(mar=c(3.6,4,2.5,1))
    yr <- max(100*v$count/v$N)*1.65
    plot(NA,xlim=0:1,ylim=c(0,yr),xlab="Full-anchor metabolic history score",ylab="Percent within group")
    for(i in 1:4){ z <- v[v$label==order[i],];lines(z$mid,100*z$count/z$N,col=cc[i],lty=lt[i],lwd=1.7) }
    key("topleft",order,cc,lt)
    aa <- subset(gettab("four_groups"),layer=="met" & group=="REF_prior")
    if(nrow(aa) && is.finite(aa$AUC_vs_no_prior[1])) {
        mtext(paste0("First-year AUC ",fmt(aa$AUC_vs_no_prior)," (95% CI ",fmt(aa$AUC_lower),"–",fmt(aa$AUC_upper),")"),
              side=3,line=-.12,adj=0,cex=.80,col=teal)
    }
    heading("a","Scores in held-out families")
    d <- gettab("score_bands"); ix <- seq_len(nrow(d))
    par(mar=c(4,4.4,2.5,1))
    plot(NA,xlim=c(.62,5.38),ylim=c(0,105),xaxt="n",ylab="First-year cases with prior REF (%)",xlab="Frozen metabolic score band")
    axis(1,at=ix,labels=c("0–.2",".2–.4",".4–.6",".6–.8",".8–1"))
    abline(h=100*sum(d$positive)/sum(d$N),lty=3,col=grey)
    segments(ix,100*d$lower,ix,100*d$upper,col=teal,lwd=2)
    points(ix,100*d$fraction,pch=16,col=teal,cex=1.05)
    text(ix,100*ifelse(is.na(d$upper),d$fraction,d$upper)+5,paste0(d$positive,"/",d$N),cex=.77)
    heading("b","Recorded history across frozen score bands")
    z <- subset(hc,comparison=="REF prior" & subgroup=="All" & panel=="All analytes")
    tr <- subset(hc,comparison=="REF prior" & subgroup %in% c("Baseline lipid therapy","No baseline lipid therapy") & panel=="All analytes")
    a <- subset(gettab("conditional_auc"),contrast=="Within treatment"); v <- rbind(z[c("estimate","lower","upper")],tr[c("estimate","lower","upper")],a[c("estimate","lower","upper")])
    labs <- c("All",ifelse(tr$subgroup=="Baseline lipid therapy","Treated","Untreated"),"Within treatment")
    forest(labs,v$estimate,v$lower,v$upper,"Frozen-score AUC",.5,c(0,1),c(teal,blue,blue,rust),6.4)
    heading("c","Discrimination within treatment groups")
    z <- gettab("history_increment")
    if (!("metric" %in% names(z)) || !nrow(z)) {
        note("Too few first-year cases for paired model comparison")
        heading("d","Added value beyond age, sex and treatment")
        return(invisible(NULL))
    }
    order <- c("AUC","Brier","LogLoss")
    z <- z[match(order,z$metric),]
    rows <- data.frame(m=c("AUC","Brier","Log loss"),base=fmt(z$reference_value),plus=fmt(z$model_value),
        delta=paste0(fmt(z$difference)," [",fmt(z$lower),", ",fmt(z$upper),"]"))
    tableplot(c(.01,.30,.47,.77),c("Metric","Base","Plus score","Change [95% CI]"),rows,cex=.77)
    heading("d","Added value beyond age, sex and treatment")
 } else if(id=="Fig3"){
    style(matrix(1:4,2,byrow=TRUE),c(1.2,1),c(1,1.13))
    volcano();heading("a","Metabolic differences in first-year cases")
    clusterplot();heading("b","Clustered effects across history sources")
    pathmap();heading("c","Selected biochemical pathways")
    particle("TG");heading("d","Triglyceride concentration and composition")
 } else if(id=="Fig4"){
    style(rbind(c(1,2),c(3,3),c(4,4)),c(1.14,1,1))
    z <- gettab("lasso_coefficients");lab <- c("NTPROBNP","MMP12","GDF15","PCSK9","LPA")
    beta <- z$coefficient[z$feature %in% lab & z$arm %in% arms[c(1,3)]]
    span <- range(c(0,beta),na.rm=TRUE); pad <- max(diff(span),.08);span <- span+c(-.05,.37)*pad
    coefpanel(arms[1],span,blue);heading("a","Conventional ICD-10 training",line=1.45)
    coefpanel(arms[3],span,rust);heading("b","After REF and metabolic screening",line=1.45)
    for(test in c("All ICD eligible",refs)){
    z <- perf[perf$test_set==test,]
    vals <- function(k) {v <- z[z$arm==k,];v$estimate[match(metrics,v$metric)]}
    metrics <- c("AUC","Harrell C (10 y)","Brier","Log loss","Calibration bias"); mul <- c(1,1,1,1,100)
    v0 <- vals(arms[1])*mul;v1 <- vals(arms[3])*mul; v2 <- vals(arms[2])*mul
    dd <- subset(diffs,layer=="prot_met" & test_set==test & arm==arms[3])
    ci <- function(ref,pt) {
        a <- dd[dd$reference==ref,];a <- a[match(metrics,a$metric),]
        ifelse(is.finite(a$difference),sprintf("%+.5f [%+.5f, %+.5f]",a$difference*mul,a$lower*mul,a$upper*mul),
               ifelse(is.finite(pt),sprintf("%+.5f",pt),"NE"))
    }
    rows <- data.frame(m=c("AUC","Harrell C","Brier score","Log loss","Mean bias (pp)"),base=fmt(v0,5),screen=fmt(v1,5),
        delta=ci(arms[1],v1-v0),inc=ci(arms[2],v1-v2))
    tableplot(c(.015,.232,.37,.585,.855),c("Metric","ICD only","REF + score","Change vs ICD [95% CI]","Change vs REF [95% CI]"),rows,cex=.83)
    heading(if(test==refs)"d" else "c",paste0(if(test==refs)"Baseline REF-eligible test cohort" else "All ICD-eligible test participants","   ·   ",num(z$test_N[1])," eligible, ",num(z$known_N[1])," known outcomes, ",num(z$cases[1])," events"))
    }
 } else if(id=="Fig5"){
    style(matrix(1:4,2,byrow=TRUE),c(1,1))
    v <- gettab("twin_coverage");x <- seq_len(nrow(v));par(mar=c(3.8,4.3,2.6,.8))
    plot(x,100*v$coverage,type="o",pch=16,col=blue,lwd=2,xaxt="n",ylim=c(0,100),xlab="Minimum matched twin count",ylab="Retained from the full test set (%)")
    countaxis();lines(x,100*v$case_coverage,type="o",lty=2,col=rust,pch=17,lwd=2)
    key("topright",c("All participants","Observed events"),c(blue,rust),lty=c(1,2),pch=c(16,17))
    heading("a","Coverage of people and future events")
    yy <- 100*c(v$molecular_Brier,v$twin_Brier)
    plot(NA,xlim=range(x)+c(-.1,.1),ylim=extendrange(yy,f=.25),xaxt="n",xlab="Minimum matched twin count",ylab="Ten-year Brier score × 100")
    countaxis();lines(x,100*v$molecular_Brier,col=teal,lwd=1.8,type="o",pch=16)
    lines(x,100*v$twin_Brier,col=rust,lty=2,lwd=1.5,type="o",pch=2)
    key("topright",c("Molecular model","Twin event rate"),c(teal,rust),lty=c(1,2),pch=c(16,2))
    heading("b","Prediction error in retained participants")
    z <- gettab("density_contrast")
    forest(assays[z$layer],100*z$difference,100*z$lower,100*z$upper,"Risk-standardized Brier difference × 100",space=6.4)
    heading("c","High vs low counts at similar baseline risk")
    forest(deg$term,100*deg$estimate,100*deg$lower,100*deg$upper,"High minus low Brier score × 100",cols=c(ink,blue,rust,teal,purple),space=7.8)
    heading("d","Contribution of case mix and prediction error")
 } else if(id=="Figs1") {
    style(rbind(c(1,2),c(3,3)))
    z <- gettab("four_overlap"); sources <- c("REF_prior","GP_prior","SRD_prior")
    lab <- apply(z[sources],1,function(a)paste(c("REF","GP","Self-report")[as.numeric(a)==1],collapse=" + "))
    lab[lab==""] <- ifelse(z$no_prior_any_source[lab==""]==1,"No prior record","Other / unresolved")
    ix <- order(z$N,decreasing=TRUE);z <- z[ix,];lab <- lab[ix]
    tableplot(c(.03,.84),c("Recorded source combination","Cases"),data.frame(lab,num(z$N)),cex=.88)
    heading("a","Overlap in all assayed first-year cases")
    z <- subset(gettab("four_groups"),layer=="met" & group!="no_prior_any_source")
    labs <- paste0(c(REF_prior="Prior REF",GP_prior="Prior GP",SRD_prior="Prior self-report")[z$group]," (",z$N_outer_test,")")
    forest(labs,z$AUC_vs_no_prior,z$AUC_lower,z$AUC_upper,"Full-anchor AUC",.5,c(0,1),space=8.2)
    heading("b","Held-out cases by evidence source")
    z <- subset(hc,subgroup=="All" & panel=="All analytes")
    lab <- paste0(z$comparison," (",z$positive_N,"/",z$reference_N,")")
    forest(lab,z$estimate,z$lower,z$upper,"Frozen-score AUC",.5,c(0,1),space=10.4)
    heading("c","History defined by directly mapped records")
 } else if(id=="Figs2") {
    style(rbind(c(1,2),c(3,3)))
    z <- subset(hc,comparison=="REF prior" & panel=="All analytes" & subgroup %in% c("All","ICD days 1–90","ICD days 91–365","Prior GP prescription observed"))
    lab <- ifelse(z$subgroup=="Prior GP prescription observed","Prior GP Rx",z$subgroup)
    forest(lab,z$estimate,z$lower,z$upper,"Frozen-score AUC",.5,c(0,1),space=7.3)
    heading("a","First-year timing and prescribing")
    z <- gettab("history_centres");lab <- paste0("Set ",z$centre_group," (",z$positive_N,"/",z$reference_N,")")
    forest(lab,z$estimate,z$lower,z$upper,"Center-held-out AUC",.5,c(0,1),space=7.4)
    heading("b","Transport across assessment centers")
    c <- subset(gettab("threshold_cells"),treatment %in% c("All","Untreated","Treated"))
    f <- c[c$flag==1,]; u <- c[c$flag==0,]
    yield <- function(v) ifelse(v$N>0,paste0(v$positive," / ",v$N," (",fmt(100*v$positive/v$N,1),"%)"),"NE")
    rows <- data.frame(f$treatment,yield(f),yield(u),paste0(f$positive," / ",f$positive+u$positive))
    tableplot(c(.02,.35,.65,.89),c("Lipid treatment","Prior REF, flagged","Prior REF, unflagged","Histories recovered"),rows,cex=.89)
    heading("c","Yield of the frozen cutoff by baseline treatment")
 } else if(id=="Figs3") {
    style(rbind(c(1,1),c(2,2)))
    particle("C");heading("a","Cholesterol concentration and composition")
    z <- subset(feat,group %in% c("REF_prior","GP_prior","SRD_prior") & feature %in% names(markers))
    par(mar=c(3.6,11.4,2.5,1))
    yy <- rev(seq_along(markers));lim <- range(c(z$lo,z$hi,z$mean_z_vs_no_prior,-.15,.15),na.rm=TRUE)
    plot(NA,xlim=extendrange(lim,f=.12),ylim=c(.25,length(yy)+.75),yaxt="n",ylab="",xlab="Mean difference (reference SD)",bty="l")
    axis(2,at=yy,labels=markers,tick=TRUE);abline(v=0,col=grey,lty=3)
    cc <- c(teal,blue,rust);for(i in 1:3) {v <- z[z$group==c("REF_prior","GP_prior","SRD_prior")[i],]; y <- yy[match(v$feature,names(markers))]+c(.21,0,-.21)[i]
        segments(v$lo,y,v$hi,y,col=cc[i]);points(v$mean_z_vs_no_prior,y,pch=c(16,17,15)[i],col=cc[i],cex=.67)}
    key("topright",c("REF","GP","Self-report"),cc,pch=c(16,17,15))
    heading("b","Contrasts under three overlapping history definitions")
 } else if(id=="Figs4") {
    style(matrix(1:4,2,byrow=TRUE))
    for(lay in c("prot_met","met")) for(k in c("AUC","Brier")){
        z <- subset(diffs,layer==lay & metric==k & arm=="REF + metabolic screen")
        lab <- paste(ifelse(z$test_set==refs,"REF test","ICD test"),"vs",short[match(z$reference,arms)])
        forest(lab,z$difference,z$lower,z$upper,paste("Paired change in",k),space=9)
        i <- match(lay,c("prot_met","met"))*2-2+match(k,c("AUC","Brier"))
        heading(letters[i],paste(ifelse(lay=="met","Metabolites","Proteins"),"·",k))
    }
 } else if(id=="Figs5") {
    style(matrix(1:4,2,byrow=TRUE))
    z <- subset(pc,metric=="Brier")
    forest(paste0(100*z$budget,"% coverage"),z$difference,z$lower,z$upper,"Brier difference vs risk-only selection",space=6.7)
    heading("a","Selecting by count within risk deciles")
    z <- subset(pc,metric=="Brier");tot <- sum(gr$cases)
    par(mar=c(3.6,4.3,2.5,1))
    plot(100*z$budget,100*z$selected_cases/tot,type="o",col=teal,pch=16,xlab="Target coverage (%)",ylab="Observed events retained (%)",ylim=c(0,100))
    lines(100*z$budget,100*z$reference_cases/tot,type="o",pch=17,col=rust);abline(0,1,lty=3,col=grey)
    key("topleft",c("Count","Risk-only"),c(teal,rust),pch=c(16,17));heading("b","Which future events remain?")
    z <- subset(gettab("policy_pruning"),layer=="met" & model=="sparse_5pct" & test_set=="all_at_risk" & metric=="Brier_IPCW")
    forest(ifelse(z$reference=="full","Full training","Random removal"),z$difference,z$lower,z$upper,"Paired change in Brier",space=7)
    heading("c","Removing sparse training profiles")
    z <- subset(gettab("neighbor_models"),layer=="met" & metric=="Brier_IPCW")
    forest(ifelse(z$model=="neighbor_risk","Local rate","Calibrated blend"),z$difference,z$lower,z$upper,"Paired change vs molecular model",space=7)
    heading("d","Predicting from matched outcomes")
 } else if(id=="Figs6") {
    style(rbind(c(1,1),c(2,2)))
    rb <- gettab("risk_by_count");rb <- rb[rb$level>=0,]
    count_heat(rb,100*rb$brier,"Cell values are Brier score × 100")
    heading("a","Ten-year error by matched twin count and baseline risk")
    z <- gr[order(gr$level<0,gr$level),]
    rows <- data.frame(z$count_range,num(z$eligible),num(z$known),num(z$cases),fmt(z$case_Brier,4),fmt(z$noncase_Brier,4),fmt(z$Brier,4))
    tableplot(c(.01,.25,.40,.52,.66,.82,.96),c("Count","Eligible","Known","Cases","Case error","Noncase error","Brier"),rows,cex=.86)
    heading("b","Coverage and the errors in future cases and noncases")
 } else if(id=="Figs7") {
    style(matrix(1:4,2,byrow=TRUE));d <- gettab("endpoints")
    for(i in 1:4){
        lay <- c("met","prot","met","prot")[i];z <- d[d$layer==lay,]
        if(i<=2) {
          lab <- paste0(traits[z$trait],"  ",z$pos,"/",z$neg)
          forest(lab,z$auc,z$auc_lo,z$auc_hi,"Full-anchor AUC",.5,c(0,1),space=9.2)
        } else forest(traits[z$trait],z$delta,z$lo,z$hi,"Risk-standardized Brier difference",space=7.4)
        heading(letters[i],paste(assays[lay],ifelse(i<=2,"· history","· high vs low count")))
    }
 } else if(id=="Figs8") {
    style(matrix(1:2,1));z <- gettab("policy_calibration")
    lim <- range(c(0,100*z$observed,100*z$predicted))*1.05;cc <- c(blue,teal)
    par(mar=c(3.8,4.4,2.5,1))
    plot(NA,xlim=lim,ylim=lim,xlab="Mean predicted risk (%)",ylab="Observed ten-year risk (%)"); abline(0,1,lty=3,col=grey)
    for(i in 1:2){v <- z[z$model==c("clinical_risk","molecular_risk")[i],];lines(100*v$predicted,100*v$observed,type="o",pch=c(17,16)[i],col=cc[i])}
    key("topleft",c("Clinical + behaviors","Plus metabolites"),cc,pch=c(17,16))
    heading("a","Calibration of the matching-study models")
    v <- z[z$model=="molecular_risk",]; v <- v[order(-v$bin),]
    # The concentration curve uses the unweighted number of observed events; the denominator
    # is participants with known ten-year status. Predicted-risk bins are defined in donors.
    plot(c(0,100*cumsum(v$N)/sum(v$N)),c(0,100*cumsum(v$cases)/sum(v$cases)),type="o",pch=16,
         col=teal,cex=.7,xlab="Known outcomes, highest risk first (%)",ylab="Observed events captured (%)")
    abline(0,1,lty=3,col=grey);heading("b","Event concentration across risk deciles")
 } else if(id=="Figs9") {
    style(matrix(1:2,1))
    sub <- gettab("score_timing")
    labs <- c(">10 y","5–10 y","1–5 y","≤1 y","1–90 d","91–365 d","Year 2","Years 3–5","Years 6–10")
    levels <- c("Prior >10 y","Prior 5–10 y","Prior 1–5 y","Prior ≤1 y",labs[5:9])
    for(i in 1:2){
        par(mar=c(4.9,4.5,2.5,1))
        plot(NA,xlim=c(.65,9.35),ylim=c(0,1),xaxt="n",xlab="",ylab="Full-anchor metabolic history score")
        axis(1,at=1:9,labels=FALSE);text(1:9,par("usr")[3]-.035,labs,srt=38,adj=1,xpd=TRUE,cex=.78)
        abline(v=4.5,col=grey,lty=3)
        mtext(c("Before enrollment","After enrollment"),1,at=c(2.5,7),line=3.3,cex=.84)
        use <- if(i==1) "All" else c("Untreated","Treated")
        for(j in seq_along(use)){ z <- sub[sub$treatment==use[j],]; x <- match(z$period,levels)+if(i==1) 0 else c(-.10,.10)[j]
            cc <- if(i==1) ink else c(blue,rust)[j]
            segments(x,z$q25,x,z$q75,col=cc);points(x,z$median,pch=c(16,17)[j],col=cc); }
        if(i==2) key("topright",use,c(blue,rust),lty=0,pch=c(16,17))
        heading(letters[i],c("All held-out hospital cases","By baseline lipid treatment")[i])
    }
 } else if(id=="Figs10"){
    style(rbind(c(1,2),c(3,4)))
    z <- gettab("date_curve");tx <- function(day)asinh(day/150)
    par(mar=c(3.7,4.5,2.5,.8)); plot(NA,xlim=tx(c(-40*365.25,365)),ylim=c(0,105),xaxt="n",xlab="Years from baseline (asinh scale)",ylab="Cases with a dated record (%)")
    ticks <- c(-40,-10,-2,0,1);axis(1,at=tx(pmin(365,ticks*365.25)),labels=ticks)
    abline(v=0,col=grey,lty=3)
    for(i in seq_along(sources)){d <- z[z$source==sources[i],];lines(tx(d$day),100*d$recorded/d$N,col=source_col[i],lty=i,lwd=1.65,type="s")}
    key("topleft",sources,source_col,1:6,ncol=2);heading("a","Cumulative evidence by source")
    d <- gettab("date_pairs");lim <- max(abs(d$median_years),1,na.rm=TRUE)
    par(mar=c(4.7,5.3,2.5,.8));plot(NA,xlim=c(.5,6.5),ylim=c(.5,6.5),axes=FALSE,xaxs="i",yaxs="i",xlab="",ylab="")
    for(i in seq_len(nrow(d))){
        x <- match(d$column[i],sources);y <- 7-match(d$row[i],sources);v <- d$median_years[i]
        rect(x-.5,y-.5,x+.5,y+.5,col=divcol(v,lim),border="white")
        fg <- if(is.finite(v)&&abs(v)>.75*lim)"white" else ink
        text(x,y+.13,fmt(v,1),cex=.78,col=fg,font=2)
        if(d$both_dated[i]>0)text(x,y-.19,sprintf("%.0f%%",100*d$same_day[i]/d$both_dated[i]),cex=.62,col=fg)
    }
    axis(1,at=1:6,labels=c("SRD","GP","Rx","ICD","REF","FOD"),cex.axis=.8)
    axis(2,at=6:1,labels=sources,cex.axis=.78);box(bty="l")
    mtext("Median years (row minus column) and % same day",1,line=2.0,cex=.83)
    heading("b","Paired dates among jointly dated cases")
    d <- gettab("date_lag");par(mar=c(3.7,4.5,2.6,.8))
    plot(NA,xlim=c(0,40),ylim=c(0,100),xlab="Years from prior REF to hospital ICD",ylab="Cumulative percentage")
    for(i in 1:2){s <- c("Year 1","After year 1")[i];v <- d[d$period==s,];lines(v$years,100*v$recorded/v$N,col=c(rust,blue)[i],lwd=2)}
    key("bottomright",c("First year","Later years"),c(rust,blue));heading("c","Delay to the hospital record")
    d <- gettab("review_curve"); cells <- subset(gettab("threshold_cells"),treatment=="All"); flag <- cells[cells$flag==1,]
    plot(100*d$N/d$total_N,100*d$positive/d$total_positive,type="o",pch=16,cex=.55,lwd=1.6,col=teal,
         xlim=c(0,100),ylim=c(0,100),xlab="Classifiable first-year cases reviewed (%)",ylab="Prior-REF cases recovered (%)")
    abline(0,1,lty=3,col=grey);points(100*flag$N/sum(cells$N),100*flag$positive/sum(cells$positive),pch=18,col=rust,cex=1.4)
    key("bottomright",c("Frozen score rank","Fixed cutoff"),c(teal,rust),lty=c(1,0),pch=c(NA,18))
    heading("d","Reviewing cases by metabolic score")
 } else if(id=="Figs11"){
    style(rbind(c(1,2),c(3,3)),c(1.6,.64))
    d <- gettab("loss_forecast_cells");levels <- sort(unique(d$level))
    {
        plotrange <- range(100*c(d$observed_loss,d$risk_only_forecast,d$twin_support_forecast),finite=TRUE)
        par(mar=c(3.9,4.5,2.5,.9))
        plot(NA,xlim=range(d$risk_bin+1),ylim=extendrange(plotrange,f=.09),xlab="Molecular-risk decile in reference donors",ylab="Mean squared prediction error × 100")
        vv <- "risk_only_forecast"
        k <- match(levels,gr$level);cc <- c(grey,blue,gold,rust,teal)[seq_along(levels)]
        for(i in seq_along(levels)){
            a <- d[d$level==levels[i],];a <- a[order(a$risk_bin),]
            lines(a$risk_bin+1,100*a[[vv]],col=cc[i],lwd=1.3)
            points(a$risk_bin+1,100*a$observed_loss,col=cc[i],pch=14+i,cex=.72)
        }
        key("topleft",gr$count_range[k],cc,pch=14+seq_along(levels),ncol=2)
        heading("a","Baseline risk forecast")
    }
    count_heat(d,1000*(d$twin_support_forecast-d$risk_only_forecast),"Mean change in predicted loss × 1,000",signed=TRUE)
    heading("b","How twin support changes the error forecast")
    a <- gettab("loss_forecast_test");r <- data.frame(num(a$known),num(a$events),fmt(a$risk_only_MSE,8),fmt(a$twin_support_MSE,8),
        sprintf("%+.2f [%+.2f, %+.2f]",a$difference*1e6,a$lower*1e6,a$upper*1e6))
    tableplot(c(.03,.18,.39,.60,.85),c("Known outcomes","Events","Risk-only MSE","With twin support","Paired change × 10⁶ [95% CI]"),r,cex=.85)
    heading("c","Forecasting each participant's realized squared error")
 } else if(id=="Figs12"){
    style(matrix(1:2,1));pn <- c("All analytes","Named non-lipid analytes")
    for(i in 1:2){
        if(i==1){
            z <- subset(hc,comparison=="REF prior" & subgroup %in% c("All","No baseline lipid therapy","Baseline lipid therapy"))
            labels <- c("All","Untreated","Treated")
            z$level <- match(z$subgroup,c("All","No baseline lipid therapy","Baseline lipid therapy"))
        } else {
            z <- gettab("history_threshold");labels <- c("Sensitivity","Specificity","PPV","NPV")
            z$level <- match(z$metric,labels)
        }
        par(mar=c(3.6,6.8,2.5,.9));n <- length(labels)
        plot(NA,xlim=c(0,1),ylim=c(.4,n+.95),yaxt="n",ylab="",xlab=if(i==1)"Frozen-score AUC" else "Operating characteristic")
        axis(2,at=n:1,labels=labels)
        if(i==1)abline(v=.5,col=grey,lty=3)
        for(j in 1:2){v <- z[z$panel==pn[j],];yp <- n+1-v$level+c(.10,-.10)[j];cc <- c(teal,rust)[j]
            segments(v$lower,yp,v$upper,yp,col=cc,lwd=1.5);points(v$estimate,yp,pch=c(16,17)[j],col=cc)}
        key("topleft",c("All analytes","Named non-lipid analytes"),c(teal,rust),lty=0,pch=c(16,17),ncol=2)
        heading(letters[i],c("Discrimination by baseline lipid treatment","Yield at development-fixed cutoffs")[i])
    }
 } else if(id=="GraphicalAbstract"){
    style(matrix(1:2,1))
    d <- gettab("score_bands");x <- seq_len(nrow(d))
    plot(x,100*d$fraction,xlim=c(.8,5.2),ylim=c(0,100),xaxt="n",pch=16,col=rust,type="o",lwd=2,
         xlab="Frozen metabolic score band",ylab="First-year cases with prior REF (%)")
    axis(1,at=x,labels=c("0–.2",".2–.4",".4–.6",".6–.8",".8–1"));segments(x,100*d$lower,x,100*d$upper,col=rust)
    heading("a","Metabolic evidence of prior disease")
    d <- gettab("twin_coverage"); x <- seq_len(nrow(d))
    plot(x,100*d$molecular_Brier,xaxt="n",pch=16,col=teal,type="o",lwd=2,xlab="Minimum matched twin count",ylab="Ten-year Brier score × 100")
    countaxis();heading("b","Average error at increasing twin counts")
 }
}
for(id in names(titles)) {
    size <- if(id%in%c("Figs8","Figs9","Figs12","GraphicalAbstract")) c(9.0,3.75) else if(id=="Fig4") c(9.3,7.9) else if(id=="Fig3") c(9.5,7.5) else c(9.3,6.5)
    cairo_pdf(file.path(out,paste0(id,".pdf")),width=size[1],height=size[2],pointsize=10)
    draw(id);dev.off()
    png(file.path(out,paste0(id,".png")),width=size[1],height=size[2],units="in",res=600,pointsize=10,type="cairo")
    draw(id);dev.off()
}
