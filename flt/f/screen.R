# A row is retained for every prospectively defined food-outcome combination.
source(file.path(Sys.getenv("FLT_CODE"),"runtime.R"))
library(data.table)
dict <- as.data.table(flt_manifest())
reg <- as.data.table(flt_panel())
stopifnot(!anyDuplicated(dict$gwas_id),!anyDuplicated(dict$name),!anyDuplicated(reg$id))
grid <- CJ(food=as.character(dict$gwas_id),outcome=reg$id)
grid <- merge(grid,dict[,.(food=gwas_id,field=name,food_label=item_raw,category)],by="food")
grid <- merge(grid,reg[,.(outcome=id,outcome_label=label,type,cohort)],by="outcome")
attach_results <- function(grid,tab,keys) {
  for (k in keys) {set(grid,j=k,value=as.character(grid[[k]]));set(tab,j=k,value=as.character(tab[[k]]))}
  if (anyDuplicated(tab,by=keys)) stop("Multiple estimates for one primary comparison: ",paste(keys,collapse=","))
  merge(grid,tab,by=keys,all.x=TRUE,sort=FALSE)
}
grid[, ':='(cox_b=NA_real_,cox_p=NA_real_,cox_se=NA_real_,cox_n=NA_real_,cox_events=NA_real_)]
if (Sys.getenv("FLT_DESIGN")!="gwas" && any(nzchar(na.omit(reg$cohort)))) {
  cox <- fread(file.path(flt_root,"01cox/cox_results_table.csv"))
  cx <- cox[Analysis=="continuous" & Status=="ok",.(field=name,cohort=Disease,cox_b=Beta,cox_p=get("P-value"),cox_se=SE,cox_n=N,cox_events=Events)]
  grid[, c("cox_b","cox_p","cox_se","cox_n","cox_events"):=NULL]
  grid <- attach_results(grid,cx,c("field","cohort"))
}
uv <- fread(file.path(flt_run("uvmr"),"uvmr_results.csv"))[method_id=="mr_ivw"]
for (key in c("se","nsnp","F_min")) if (!key %in% names(uv)) uv[,(key):=NA_real_]
for (side in c("forward","reverse")) {
  a <- uv[direction==side,.(food=if (side=="forward") exposure else outcome,
            outcome=if (side=="forward") outcome else exposure,b,p=pval,nsnp,F_min,se)]
  setnames(a,3:7,paste0(side,c("_b","_p","_nsnp","_Fmin","_se")))
  grid <- attach_results(grid,a,c("food","outcome"))
}
mv <- fread(file.path(flt_run("mvmr"),"mvmr_all_results.csv"))
if (!"se" %in% names(mv)) mv[,se:=NA_real_]
m <- mv[method=="MV-IVW" & food==exposure,.(food,outcome,mv_b=b,mv_p=pval,mv_se=se)]
grid <- attach_results(grid,m,c("food","outcome"))
ld <- fread(file.path(flt_run("ldsc"),"ldsc_hdl_results.csv"))
for (key in c("rg","rg_se","gcov_int","gcov_int_se","rg_p","h2_z_flt","h2_z_outcome")) if (!key %in% names(ld)) ld[,(key):=NA_real_]
l <- ld[method=="ldsc" & status=="ok",.(food=trait1,outcome=trait2,rg,rg_se,rg_p,gcov_int,gcov_int_se,h2_z_flt,h2_z_outcome)]
grid <- attach_results(grid,l,c("food","outcome"))
crossfile <- file.path(flt_root,"cohort-associations/cross-sectional.csv")
if (file.exists(crossfile)) {
  observational <- fread(crossfile)[model=="socioeconomic" & direction=="measure_to_liking",
        .(food,outcome,cohort_measure=field,observational_b=beta,observational_p=p,observational_q=q,observational_n=n)]
  grid <- attach_results(grid,observational,c("food","outcome"))
}
# Retain diagnostics for interpreting the screens, independently of the follow-up selection.
grid[, h2_precision := fcase(!is.finite(h2_z_flt) | !is.finite(h2_z_outcome), "unavailable",
                            h2_z_flt >= 4 & h2_z_outcome >= 4, "both_h2_Z_ge_4",
                            default="low_h2_precision")]
conditional <- file.path(flt_run("mvmr"),"mvmr_conditional_F.csv")
if (file.exists(conditional)) {
  strength <- fread(conditional)
  if ("conditional_F" %in% names(strength)) {
    strength <- strength[, .(mv_min_conditional_F=min(conditional_F),
        mv_food_conditional_F=if (sum(exposure==food)==1L) conditional_F[exposure==food] else NA_real_,
        mv_covariance=first(covariance_assumption)),by=.(food,outcome)]
    grid <- attach_results(grid,strength,c("food","outcome"))
  }
}
if (!"mv_min_conditional_F" %in% names(grid))
  grid[, `:=`(mv_min_conditional_F=NA_real_, mv_food_conditional_F=NA_real_, mv_covariance=NA_character_)]
grid[, mv_strength := fcase(!is.finite(mv_min_conditional_F), "unavailable",
                            mv_min_conditional_F < 10, "weak_conditional_F",
                            default="all_conditional_F_ge_10")]
scans <- Sys.glob(file.path(flt_root,"education-discovery","*","discovery-ivw.csv"))
if (length(scans)) {
  ea <- rbindlist(lapply(scans,fread))[, .(food=gwas_id,outcome,ea2_b=beta,ea2_se=se,ea2_p=p,ea2_q=q,
                                          ea2_n_iv=n_harmonised,ea2_status=status)]
  grid <- attach_results(grid,ea,c("food","outcome"))
}
for (stem in c("cox","forward","reverse","rg")) {
  value <- paste0(stem,"_p")
  grid[, (paste0(stem,"_q_panel")):=p.adjust(get(value),"BH",n=.N)]
  grid[, (paste0(stem,"_q")):=p.adjust(get(value),"BH",n=.N),by=outcome]
}
passes <- function(x) is.finite(x) & x<.05
agree <- function(a,b) is.finite(a)&is.finite(b)&sign(a)==sign(b)
grid[, cohort_available:=Sys.getenv("FLT_DESIGN")!="gwas" & !is.na(cohort)&nzchar(cohort)]
grid[, clinical_selected:=cohort_available & passes(cox_q) & passes(forward_q) &
        passes(mv_p) & agree(cox_b,forward_b) & agree(forward_b,mv_b) &
        is.finite(reverse_p) & reverse_p>.05]
grid[, shared_forward:=passes(rg_q)&passes(forward_q)&agree(rg,forward_b)]
grid[, shared_reverse:=passes(rg_q)&passes(reverse_q)&agree(rg,reverse_b)]
grid[, precision_supported_sharing := passes(rg_q) & h2_precision=="both_h2_Z_ge_4"]
if ("ea2_q" %in% names(grid)) grid[, ea2_reverse_agrees := passes(ea2_q) & passes(reverse_q) & agree(ea2_b, reverse_b)]
grid[, genetic_selected:=(clinical_selected & passes(rg_p) & agree(rg,forward_b)) | shared_forward | shared_reverse]
grid[, cohort_selected:=clinical_selected | genetic_selected]
grid[, basis:=fcase(clinical_selected & genetic_selected,"cohort and shared genetics",
        clinical_selected,"cohort triangulation",shared_forward & shared_reverse,"both genetic directions",
        shared_forward,"forward genetic convergence",shared_reverse,"reverse genetic convergence",
        default="did not meet a selection rule")]
grid[, missing_evidence:=apply(.SD,1,function(row) paste(names(row)[!is.finite(row)],collapse=",")),
      .SDcols=c("cox_p","forward_p","reverse_p","mv_p","rg_p")]
# The candidate table is exhaustive. Bound expensive follow-up using the same rule for each Y.
limit <- as.integer(Sys.getenv("FLT_FOLLOWUP_LIMIT","0"))
stopifnot(is.finite(limit),limit>=0)
grid[, genetic_eligible:=genetic_selected]
grid[, clinical_eligible:=clinical_selected]
grid[, genetic_rank_score:=pmin(fifelse(shared_forward,pmax(rg_q,forward_q),Inf),fifelse(shared_reverse,pmax(rg_q,reverse_q),Inf))]
grid[!is.finite(genetic_rank_score),genetic_rank_score:=Inf]
grid[, clinical_rank_score:=pmax(cox_q,forward_q,mv_p)]
setorder(grid,outcome,-clinical_eligible,genetic_rank_score,rg_p,food,na.last=TRUE)
grid[genetic_eligible==TRUE,genetic_rank:=seq_len(.N),by=outcome]
setorder(grid,outcome,clinical_rank_score,food,na.last=TRUE)
grid[clinical_eligible==TRUE,clinical_rank:=seq_len(.N),by=outcome]
grid[,genetic_selected:=genetic_eligible & (limit==0L | genetic_rank<=limit)]
grid[,clinical_selected:=clinical_eligible & (limit==0L | clinical_rank<=limit)]
grid[,cohort_selected:=clinical_selected | genetic_selected]
# The two paired beverage contrasts are tested in every Y independently of screen significance.
grid[, sweet_planned := food %in% c("G738","G855")]
grid[, followup_genetic := genetic_selected | sweet_planned]
grid[, followup_cohort := cohort_selected | sweet_planned]
setorder(grid,outcome,food)
out <- file.path(flt_root,"screen")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
fwrite(grid,file.path(out,"pairs.tsv"),sep="\t",na="NA")
fwrite(grid[,.(planned=.N,cox=sum(is.finite(cox_p)),forward=sum(is.finite(forward_p)),reverse=sum(is.finite(reverse_p)),
    ldsc=sum(is.finite(rg_p)),ldsc_precise=sum(h2_precision=="both_h2_Z_ge_4"),
    shared_precise=sum(precision_supported_sharing),mvmr_F_ge_10=sum(mv_strength=="all_conditional_F_ge_10"),clinical_eligible=sum(clinical_eligible),genetic_eligible=sum(genetic_eligible),clinical=sum(clinical_selected),genetic=sum(genetic_selected)),by=outcome],
    file.path(out,"coverage.tsv"),sep="\t")
