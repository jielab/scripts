#!/usr/bin/env Rscript
args <- commandArgs(TRUE)
source_dir <- args[1]; dest <- args[2]
rd <- function(tab)read.delim(file.path(source_dir,paste0(tab,".tsv")),check.names=FALSE,na.strings=c("","NA"))
ids <- c("cvd_cad","mi","cvd_afib","cvd_hfail","cvd_pad","cvd_stroke_i")
lab <- setNames(c("CAD","MI","AF","Heart failure","PAD","Ischemic stroke"),ids)
ink <- "#183642"; teal <- "#137F78"; orange <- "#B65033"; blue <- "#396E95"; light <- "#CCDADF"
style <- function(){par(mar=c(3.9,6.9,2.7,1.25),bty="l",las=1,fg=ink,col.axis=ink,col.lab=ink,tcl=-.22,mgp=c(2.3,.65,0),cex.axis=.87,cex.lab=.92,family="sans")}
titlep <- function(letter,label){at <- grconvertX(par("fig")[1]+.017*diff(par("fig")[1:2]),"ndc","user")
 mtext(paste(letter," ",label),3,line=1.1,at=at,adj=0,font=2,col=ink,cex=.96,xpd=NA)}
leg <- function(pos,txt,col,pch)legend(pos,txt,col=col,pch=pch,bty="n",cex=.78)
scoreforest <- function(d,labels,lo,hi,est,ref,xlab,span=NULL){
  x <- d[[est]];l <- d[[lo]];h <- d[[hi]];y <- rev(seq_along(x))
  if(is.null(span))span <- extendrange(range(c(l,h,x,ref),finite=TRUE),f=.12)
  plot(NA,xlim=span,ylim=c(.5,length(x)+.5),yaxt="n",ylab="",xlab=xlab)
  axis(2,y,labels);abline(v=ref,lty=3,col="#85969D");segments(l,y,h,y,col=teal,lwd=2);points(x,y,pch=16,col=teal)
  if(any(!is.finite(x)))text(rep(mean(span),sum(!is.finite(x))),y[!is.finite(x)],"NE",col="#657880",cex=.8)
}
draw <- function(id){
 if(id=="Fig6"){
  layout(matrix(1:4,nrow=2,byrow=TRUE));style()
  d <- rd("dates"); d <- d[d$trait!=ids[1],];y <- rev(seq_len(nrow(d)))
  plot(NA,xlim=c(0,110),ylim=c(.5,6.2),xaxs="i",yaxt="n",ylab="",xlab="First-year cases with first-year CAD (%)")
  axis(2,y,lab[d$trait]);for(i in seq_along(y)){
    same <- 100*d$same_ICD_day_CAD[i]/d$first_year[i]; both <- 100*d$first_year_CAD[i]/d$first_year[i]
    rect(0,y[i]-.17,same,y[i]+.17,col=blue,border=NA);rect(same,y[i]-.17,both,y[i]+.17,col="#AACACA",border=NA)
    text(both,y[i],paste0(d$first_year_CAD[i],"/",format(d$first_year[i],big.mark=",")),pos=4,cex=.78)
  }
  legend("topleft",c("Same hospital date","Different hospital dates"),fill=c(blue,"#AACACA"),bty="n",cex=.77,ncol=2)
  titlep("a","Overlap with the first CAD hospital record")
  d <- subset(rd("history_profiles"),trait=="mi" & !grepl("unresolved",history))
  par(mar=c(3.9,8.6,2.7,1));y <- rev(seq_len(nrow(d)))
  plot(NA,xlim=c(0,1),ylim=c(.5,3.5),yaxt="n",xlab="MI metabolic history score, median and IQR",ylab="")
  axis(2,y,paste0(c("Prior MI","Prior CAD only","Neither history"),"  (",d$N,")"))
  segments(d$q25,y,d$q75,y,lwd=3,col=c(orange,orange,blue));points(d$median,y,pch=21,col=ink,bg="white",cex=1.05)
  text(d$median,y+.22,ifelse(is.finite(d$median),sprintf("%.2f",d$median),""),cex=.78,col=ink)
  titlep("b","Coronary history among first-year MI cases")
  d <- rd("history_subgroups");a <- rbind(subset(d,trait=="cvd_cad" & stratum %in% c("All","Without first-year counterpart")),subset(d,trait=="cvd_afib" & stratum %in% c("All","Baseline CAD REF negative")))
  par(mar=c(3.9,9.4,2.7,1));scoreforest(a,paste0(c("CAD, all","CAD, no year-1 MI","AF, all","AF, no prior CAD"),"  ",a$positive,"/",a$negative),"lower","upper","auc",.5,"Metabolic history AUC",c(.40,.87))
  titlep("c","History discrimination after exclusions")
  d <- rd("common_contrast");y <- rev(seq_len(nrow(d)));par(mar=c(3.9,6.4,2.7,1))
  scale <- 1000; lim <- extendrange(c(d$sim_lower,d$sim_upper,0)*scale,f=.10)
  plot(NA,xlim=lim,ylim=c(.5,7.4),yaxt="n",xlab="High minus low Brier score × 1,000",ylab="")
  axis(2,y,lab[d$trait]);abline(v=0,lty=3,col="#84939B")
  segments(d$sim_lower*scale,y,d$sim_upper*scale,y,col="#AABBC3",lwd=1.3)
  segments(d$lower*scale,y,d$upper*scale,y,col=teal,lwd=2.7);points(d$difference*scale,y,pch=16,col=ink)
  legend("topleft",c("Pointwise 95% CI","Simultaneous 95% CI"),col=c(teal,"#9AAEB9"),lwd=c(3,1.5),bty="n",cex=.76,ncol=2)
  titlep("d","One twin-count rule across six outcomes")
 }else if(id=="Figs13"){
  layout(matrix(1:4,2,byrow=TRUE));style();d <- rd("common_gradient");low <- d[d$group=="Low",];high <- d[d$group=="High",]
  for(i in 1:4){
   name <- c("observed","Brier","case_Brier","noncase_Brier")[i];l <- 100*low[[name]];h <- 100*high[[name]];y <- rev(seq_along(l))
   sp <- extendrange(c(l,h),f=.14);plot(NA,xlim=sp,ylim=c(.55,7.8),yaxt="n",ylab="",xlab=c("Observed ten-year risk (%)","Mean Brier score × 100","Mean squared error × 100","Mean squared error × 100")[i])
   axis(2,y,lab[low$trait]);segments(l,y,h,y,col=light,lwd=2);points(l,y,pch=16,col=blue);points(h,y,pch=17,col=orange)
   leg("topleft",c(paste0("≤ ",low$low_at_most[1]," twins"),paste0("> ",low$high_above[1]," twins")),c(blue,orange),c(16,17))
   titlep(letters[i],c("Event frequency","Average prediction error","Error among future cases","Error among noncases")[i])
  }
 }else if(id=="Figs14"){
  layout(matrix(1:2,1),widths=c(1.12,1));style();d <- subset(rd("risk_matrix"),population=="Common known")
  par(mar=c(4.8,6,2.7,1));plot(NA,xlim=c(.5,6.5),ylim=c(.5,6.5),axes=FALSE,xaxs="i",yaxs="i",xlab="",ylab="")
  pal <- colorRampPalette(c("#EEF3ED","#9ECBC4","#126D68"))(100);rg <- range(d$AUC)
  for(i in seq_len(nrow(d))){x <- match(d$score[i],ids);y <- 7-match(d$outcome[i],ids);v <- (d$AUC[i]-rg[1])/max(diff(rg),.001)
    rect(x-.5,y-.5,x+.5,y+.5,col=pal[1+round(99*v)],border="white")
    text(x,y,sprintf("%.3f",d$AUC[i]),col=if(v>.72)"white" else ink,font=if(d$score[i]==d$outcome[i])2 else 1,cex=.85)}
  axis(1,1:6,c("CAD","MI","AF","HF","PAD","Stroke"));axis(2,6:1,lab[ids]);box(bty="l")
  mtext("Endpoint used to train the risk model",1,line=2.3);titlep("a","Discrimination by target outcome and model")
  d <- subset(rd("paired_rank"),population=="Common known");par(mar=c(4.8,6.5,2.7,1))
  scoreforest(d,lab[d$outcome],"sim_lower","sim_upper","own_minus_CAD",0,"AUC difference, own model minus CAD model")
  titlep("b","Paired ranking on the same test participants")
 }else if(id=="GraphicalAbstract"){
  layout(rbind(c(1,2)),widths=c(1.05,1));style()
  d <- subset(rd("history_subgroups"),trait=="cvd_cad" & stratum %in% c("All","Without first-year counterpart"))
  par(mar=c(4.4,5.4,3.2,1.2))
  scoreforest(d,c("All cases","No year-1 MI"),"lower","upper","auc",.5,"CAD history AUC",c(.4,.86))
  titlep("a","Metabolic history of first-year CAD")
  v <- subset(rd("common_gradient"),trait=="cvd_cad")
  values <- 100*rbind(v$Brier,v$case_Brier)
  par(mar=c(4.4,4.5,3.2,.7));plot(NA,xlim=c(.55,2.45),ylim=c(0,103),xaxt="n",ylab="Mean squared error × 100",xlab="")
  axis(1,at=1:2,labels=c("All","Future cases"))
  for(j in 1:2){segments(j-.1,values[j,1],j+.1,values[j,2],col=light,lwd=2);points(j-.1,values[j,1],pch=16,col=blue);points(j+.1,values[j,2],pch=17,col=orange)}
  leg("topleft",c("Low count","High count"),c(blue,orange),c(16,17));titlep("b","Error by matched twin count")
 }else if(id=="Figs16"){
  layout(matrix(1:2,1));style();d <- rd("history_pairs")
  for(j in 1:2){
   t <- c("mi","cvd_afib")[j];z <- subset(d,trait==t & pairs>0)
   par(mar=c(4,12.0,3.0,.8));y <- rev(seq_len(nrow(z)))
   label <- paste0(ifelse(z$case_CAD==1,"Prior","No")," / ",ifelse(z$control_CAD==1,"prior","no")," CAD   ",z$positive,"×",z$negative," (",round(100*z$share),"%)")
   scoreforest(z,label,"lower","upper","empirical_AUC",.5,"Fraction of concordant pairs",c(0,1))
   titlep(letters[j],paste0(lab[t]," history by case and comparator CAD status"))
  }
 }else if(id=="Figs15"){
  layout(matrix(1:2,1));style()
  d <- rd("history_increment");v <- subset(d,metric=="AUC");v <- v[match(ids,v$trait),]
  scoreforest(v,lab[ids],"lower","upper","difference",0,"Change in history-classification AUC",c(-.30,.25))
  titlep("a","Adding the metabolic score to clinical history predictors")
  d <- subset(rd("paired_screens"),test_set=="REF baseline eligible" & reference=="REF screen" & arm=="REF + metabolic screen" & metric=="AUC")
  v <- d[match(ids,d$trait),];n <- subset(rd("screen_counts"),arm=="REF + metabolic screen")
  scoreforest(v,paste0(lab[ids],"   ",n$metabolic_or_random_exclusions[match(ids,n$trait)]),"lower","upper","difference",0,"Protein model AUC change beyond the REF screen")
  titlep("b","Additional first-year training exclusions")
 }
}
for(id in c("Fig6","Figs13","Figs14","Figs15","Figs16","GraphicalAbstract")){
 size <- if(id=="GraphicalAbstract")c(18,11)/2.54 else if(id %in% c("Fig6","Figs13"))c(10.2,7) else c(10,4.0)
 cairo_pdf(file.path(dest,paste0(id,".pdf")),width=size[1],height=size[2],pointsize=10)
 draw(id);dev.off()
 png(file.path(dest,paste0(id,".png")),width=size[1],height=size[2],units="in",res=600,type="cairo",pointsize=10)
 draw(id);dev.off()
}
