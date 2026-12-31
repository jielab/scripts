# Shared adapters for data produced by FLT analysis stages.
# Add inside R as the HPC R launcher resets R_LIBS_USER.
flt_library <- c(Sys.getenv("FLT_R_LIBRARY"), Sys.getenv("DIET_R_LIBRARY"))
flt_library <- flt_library[nzchar(flt_library) & dir.exists(flt_library)]
if (length(flt_library)) .libPaths(c(flt_library, .libPaths()))
flt_root <- Sys.getenv("FLT_OUT")
flt_placo_file <- function(suffix) {
    root <- Sys.getenv("FLT_PLACO_DIR", file.path(Sys.getenv("FLT_OUT"), "03placo"))
    file.path(root, paste0(Sys.getenv("FLT_PLACO_PREFIX"), suffix))
}
flt_manifest <- function() {
  file <- Sys.getenv("FLT_TRAITS")
  if (nzchar(file)) data.table::fread(file,data.table=FALSE) else
      as.data.frame(readxl::read_excel(Sys.getenv("FLT_DICTIONARY"),sheet="item182"))
}
flt_panel <- function() {
    d <- read.delim(Sys.getenv("FLT_OUTCOMES",file.path(Sys.getenv("FLT_CONFIG"),"panels.tsv")),stringsAsFactors=FALSE)
    selected <- Sys.getenv("FLT_GWAS_Y")
    if (nzchar(selected)) {
        ids <- strsplit(selected, ",", fixed=TRUE)[[1]]
        if (any(!ids %in% d$id)) stop("Missing selected outcome metadata")
        return(d[match(ids,d$id),,drop=FALSE])
    }
    if (Sys.getenv("FLT_PANEL")=="primary") d[d$panel!="extended",,drop=FALSE] else d
}
flt_gwas_common <- function(group) {
    root <- Sys.getenv("FLT_GWAS")
    outcome_common <- Sys.getenv("FLT_OUTCOME_COMMON", file.path(root,"main","common"))
    exposure_common <- Sys.getenv("FLT_EXPOSURE_COMMON", file.path(root,"flt","common"))
    covariate_common <- Sys.getenv("FLT_COVARIATE_COMMON", file.path(root,"covs","common"))
    ifelse(group == "brain", outcome_common, ifelse(group == "flt", exposure_common,
           ifelse(group == "covs", covariate_common, file.path(root,group,"common"))))
}
flt_gwas_file <- function(group, id, required = TRUE) {
    if (!length(id)) return(character())
    if (identical(group, "edu")) {
        # The Python runner resolves each physical path once. Model labels and caches
        # stay Cog / NonCog so the joint fit and publication use the correct direction.
        keys <- c(Cog = "FLT_COG_FILE", NonCog = "FLT_NONCOG_FILE")
        if (any(!id %in% names(keys))) stop("Unknown education component")
        paths <- unname(Sys.getenv(unname(keys[id])))
        if (any(!nzchar(paths) | !file.exists(paths))) stop("Missing education component GWAS: ", paste(paths, collapse = ", "))
        return(paths)
    }
    # Keep trait names unchanged in statistical models. Only the physical
    # input file may have a .EUR suffix. This also handles mixed FLT/Y pairs.
    roots <- flt_gwas_common(group)
    ids <- as.character(id)
    exact <- file.path(roots, ids, "gwas", paste0(ids, ".gz"))
    eur_id <- ifelse(endsWith(ids, ".EUR"), ids, paste0(ids, ".EUR"))
    eur <- file.path(roots, eur_id, "gwas", paste0(eur_id, ".gz"))
    absent <- !file.exists(exact) | dir.exists(exact)
    if (any(absent)) {
        use <- absent & file.exists(eur) & !dir.exists(eur)
        missing <- absent & !use
        if (required && any(missing)) {
            paths <- ifelse(exact == eur, exact, paste(exact, "or", eur))
            stop("Missing GWAS. Checked ", paste(paths[missing], collapse = ", "))
        }
        exact[use] <- eur[use]
    }
    exact
}
# For metadata joins, use the original release instead of the renamed file stem.
flt_gwas_metadata_key <- function(group, id) {
    design <- flt_panel()
    if ("release_id" %in% names(design)) {
        releases <- design$release_id[match(id,design$id)]
        use <- group == "brain" & !is.na(releases) & nzchar(releases)
        id[use] <- releases[use]
    }
    paste(group,id,sep="/")
}
flt_adjust <- function() {
   file <- Sys.getenv("FLT_ADJUST",file.path(Sys.getenv("FLT_CONFIG"),"adjustments.tsv"))
   if (!nzchar(file)) return(data.frame(group=character(),id=character(),label=character()))
   d <- read.delim(file,stringsAsFactors=FALSE)
   selected <- Sys.getenv("FLT_GWAS_COV")
   if (nzchar(selected)) {
       ids <- strsplit(selected, ",", fixed=TRUE)[[1]]
       d <- d[d$group == "covs",,drop=FALSE]
       if (any(!ids %in% d$id)) stop("Missing selected covariate metadata")
       d <- d[match(ids,d$id),,drop=FALSE]
   }
   d
}
flt_labels <- with(flt_panel(),setNames(label,id))
flt_label <- function(x) {
    x <- sub("^.*/", "", x)
    ifelse(x %in% names(flt_labels), unname(flt_labels[x]), x)
}
flt_tab <- function(name) {
    file <- file.path(Sys.getenv("FLT_YGB"), "rap", paste0(name, ".tab.gz"))
    if (file.exists(file)) return(file)
    if (name == "xx.life") {
        previous <- file.path(Sys.getenv("FLT_YGB"), "rap", "cmd_anthropometry_lifestyle.tab.gz")
        if (file.exists(previous)) return(previous)
    }
    path <- file.path(Sys.getenv("FLT_PREP"), paste0(name, ".tab.gz"))
    status <- system2(Sys.getenv("FLT_PYTHON"), shQuote(c(file.path(Sys.getenv("FLT_CODE"), "extract_tab.py"), name, path)))
    if (status != 0) stop("Field extraction failed for ", name)
    path
}
flt_cores <- function() max(1L, as.integer(Sys.getenv("WORKFLOW_CORES", "1")))
flt_shard <- function(n) {
    shard <- as.integer(Sys.getenv("FLT_SHARD", "1"))
    total <- as.integer(Sys.getenv("FLT_SHARDS", "1"))
    which((seq_len(n) - 1L) %% total + 1L == shard)
}
flt_run <- function(type) file.path(flt_root, paste0("02", type), Sys.getenv("FLT_PANEL", "primary"))
flt_workbooks <- function(tables, path) {
    if (!length(tables)) stop("No tables for ", path)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    staging <- paste0(path, ".tmp.xlsx")
    on.exit(unlink(staging))
    openxlsx::write.xlsx(tables, staging, overwrite = TRUE, asTable = FALSE)
    if (!file.rename(staging, path)) stop("Unable to publish ", path)
}
flt_png <- function(file, width, height, res = 300, pointsize = 12) {
    dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
    grDevices::png(file, width = width, height = height, units = "in",
                   res = res, pointsize = pointsize, type = "cairo", bg = "white")
}
flt_cox <- function() {
    d <- read.csv(file.path(flt_root, "01cox/cox_results_table.csv"), check.names=FALSE)
    d <- d[d$Analysis == "continuous",]
    data.frame(name=d$name, label=d[["Food liking"]], category=d$Category, disease=d[["Disease label"]],
               N=d$N, events=d$Events, HR=d$HR, CI_low=d$Conf.low, CI_high=d$Conf.high, P=d[["P-value"]], FDR=d$FDR)
}
flt_uv <- function(which_direction, primary_only = TRUE) {
    path <- flt_run("uvmr")
    main <- read.csv(file.path(path, "uvmr_main_table.csv"), check.names=FALSE)
    main <- main[main$direction == which_direction, ]
    if (primary_only) {
        id <- if (which_direction == "forward") main$outcome else main$exposure
        main <- main[sub("^brain/", "", id) %in% names(flt_labels), ]
    }
    raw <- read.csv(file.path(path, "uvmr_results.csv"), check.names=FALSE)
    if (!nrow(raw)) {
        for (v in c("OR","b","OR_low","OR_high","beta_low","beta_high","pval")) raw[[v]] <- numeric(0)
    }
    at <- match(paste(main$pair_id, main$method_id), paste(raw$pair_id, raw$method_id))
    odds <- main$effect_type == "OR"
    point <- ifelse(odds, raw$OR[at], raw$b[at])
    low <- ifelse(odds, raw$OR_low[at], raw$beta_low[at])
    high <- ifelse(odds, raw$OR_high[at], raw$beta_high[at])
    p <- raw$pval[at]
    valid <- main$method_id == "mr_ivw" & is.finite(p) & main$status == "ok"
    family <- if (which_direction == "forward") main$outcome else main$exposure
    q <- rep(NA_real_, length(p))
    for (idx in split(which(valid), family[valid])) q[idx] <- p.adjust(p[idx], "BH")
    ci <- ifelse(is.finite(point), sprintf("%.12g (%.12g, %.12g)", point, low, high), NA_character_)
    data.frame(Exposure=flt_label(main$exposure), Outcome=flt_label(main$outcome), Method=main$method,
               effect_type=main$effect_type, estimate=point, lower=low, upper=high,
               "OR (95% CI)"=ifelse(odds, ci, NA_character_), "Beta (95% CI)"=ifelse(odds, NA_character_, ci),
               "P-value"=p, "P-FDR"=q, planned_FDR=main$FDR_method, status=main$status, check.names=FALSE)
}
flt_mv <- function() {
    path <- file.path(flt_run("mvmr"), "mvmr_all_results.csv")
    if (!file.exists(path)) return(data.frame(Exposure=character(), Outcome=character(),
        Method=character(), estimate=numeric(), lower=numeric(), upper=numeric(),
        "OR (95%CI)"=character(), "P-value"=numeric(), check.names=FALSE))
    d <- read.csv(path)
    d <- d[d$exposure == d$food, ]
    data.frame(Exposure=flt_label(d$food), Outcome=flt_label(d$outcome), Method=d$method, estimate=d$OR,
        lower=d$OR_low, upper=d$OR_high, "OR (95%CI)"=sprintf("%.12g (%.12g, %.12g)", d$OR, d$OR_low, d$OR_high),
        "P-value"=d$pval, check.names=FALSE)
}

flt_pdf <- function(name, width, height, draw, pointsize=8) {
    dest <- file.path(Sys.getenv("FLT_PAPER"),paste0(name,".pdf"))
    grDevices::cairo_pdf(dest,width=width,height=height,pointsize=pointsize,bg="white")
    tryCatch(draw(),finally=grDevices::dev.off())
}

flt_package_ready <- function(pkg) {
    if (!requireNamespace(pkg, quietly=TRUE)) return(FALSE)
    if (pkg == "MRlap") {
        return(all(c("MR_plink","MR_bfile","MR_pruning_LD") %in% names(formals(MRlap::MRlap))))
    }
    TRUE
}

flt_clump <- function(d, plink, ld_prefix, p_cut=5e-8, clump_kb=10000, clump_r2=.001) {
  if (!nrow(d)) return(character())
  work_dir <- tempfile("uvmr-plink-")
  if (!dir.create(work_dir)) stop("Cannot create PLINK temporary directory.")
  on.exit(unlink(work_dir, recursive = TRUE), add = TRUE)
  prefix <- file.path(work_dir, "plink")
  input <- paste0(prefix, ".tsv")
  console <- paste0(prefix, ".console.txt")
  fwrite(d[order(P), .(SNP, P)], input, sep = "\t")
  status <- system2(plink, c("--bfile", shQuote(ld_prefix), "--clump", shQuote(input),
    "--clump-p1", as.character(p_cut), "--clump-p2", "1", "--clump-r2", as.character(clump_r2),
    "--clump-kb", as.character(clump_kb), "--threads", "1", "--out", shQuote(prefix)), stdout = console, stderr = console)
  log <- if (file.exists(console)) readLines(console, warn = FALSE) else character()
  if (status != 0L) stop("PLINK failed (", status, "): ", paste(tail(log, 12L), collapse = "\n"))
  output <- paste0(prefix, ".clumped")
  if (!file.exists(output)) {
    if (any(grepl("No significant --clump results|No clumps", log, ignore.case = TRUE))) return(character())
    stop("PLINK returned no .clumped file: ", paste(tail(log, 12L), collapse = "\n"))
  }
  hits <- fread(output, showProgress = FALSE)
  if (!"SNP" %in% names(hits)) stop("PLINK output has no SNP column; use PLINK 1.9.")
  unique(as.character(hits$SNP))
}

# Optional GCTA-COJO on a fresh MA file for this run. Match GRCh38 rsID LD panels only.
# With no FLT_GCTA, use the existing marginal GWAS + PLINK path uniformly.
library(data.table)
flt_cojo <- function(gwas_path, audit_path, p_cut=5e-8, clump_kb=10000, clump_r2=.001, min_f=10) {
gcta <- Sys.getenv("FLT_GCTA")
if (!nzchar(gcta)) return(NULL)
ref <- Sys.getenv("FLT_COJO_LD38")
if (!nzchar(ref) || !all(file.exists(paste0(ref,c(".bed",".bim",".fam")))))
    stop("FLT_GCTA requires a GRCh38 rsID PLINK panel in FLT_COJO_LD38")
dir.create(dirname(audit_path),recursive=TRUE,showWarnings=FALSE)
work <- tempfile("gcta-",tmpdir=dirname(audit_path));dir.create(work)
ma <- file.path(work,"input.ma")
on.exit(unlink(ma),add=TRUE)
raw <- fread(gwas_path,select=c("SNP","CHR","POS","EA","NEA","EAF","BETA","SE","P","N"))
raw <- raw[!duplicated(SNP) & !duplicated(SNP,fromLast=TRUE) & grepl("^rs[0-9]+$",SNP)]
raw[,CHR:=suppressWarnings(as.integer(sub("^chr","",CHR,ignore.case=TRUE)))]
raw <- raw[CHR %in% 1:22 & EA %in% c("A","C","G","T") & NEA %in% c("A","C","G","T") & EA!=NEA &
    is.finite(BETA) & is.finite(SE) & SE>0 & EAF>0 & EAF<1 & P>=0 & P<=1 & is.finite(N) & N>2]
if (!nrow(raw)) stop("No complete rows for COJO: ",gwas_path)
if (!any(raw$P<p_cut)) return(NULL)
b <- fread(paste0(ref,".bim"),header=FALSE,select=c(1,2,4,5,6),col.names=c("CHR","SNP","POS","A1","A2"))
b <- b[!duplicated(SNP)&!duplicated(SNP,fromLast=TRUE)]
b[,CHR:=suppressWarnings(as.integer(sub("^chr","",CHR,ignore.case=TRUE)))]
raw <- merge(raw,b,by=c("SNP","CHR","POS"))
raw <- raw[(EA==A1 & NEA==A2)|(EA==A2 & NEA==A1)]
if (!nrow(raw) || !any(raw$P<p_cut)) stop("No usable significant rows in FLT_COJO_LD38 for ",gwas_path)
fwrite(raw[,.(SNP,A1=EA,A2=NEA,freq=EAF,b=BETA,se=SE,p=pmax(P,1e-300),N)],ma,sep="\t")
rm(raw,b);invisible(gc())
prefix <- file.path(work,"selection")
status <- system2(gcta,c("--bfile",shQuote(ref),"--cojo-file",shQuote(ma),"--cojo-slct","--cojo-p",p_cut,
    "--cojo-wind",clump_kb,"--thread-num",1,"--out",shQuote(prefix)),stdout=file.path(work,"stdout"),stderr=file.path(work,"stderr"))
if (status!=0L) stop("GCTA failed. See ",work)
file <- paste0(prefix,".jma.cojo")
if (!file.exists(file)) stop("GCTA produced no joint-selection file. See ",work)
fields <- c(Chr="CHR", SNP="cojo_id", bp="POS", refA="cojo_refA", p="cojo_marginal_p", pJ="cojo_joint_p")
cojo <- fread(file, select=names(fields))
if (!all(names(fields) %in% names(cojo))) stop("Invalid GCTA joint selection header in ",file)
if (!nrow(cojo)) stop("Empty GCTA output in ",work)
setnames(cojo,names(fields),unname(fields))
cojo_chr <- toupper(sub("^chr","",cojo$CHR,ignore.case=TRUE))
cojo_chr[cojo_chr == "X"] <- "23"
cojo_chr[cojo_chr == "Y"] <- "24"
cojo_chr[cojo_chr %in% c("M","MT")] <- "26"
cojo[, CHR := suppressWarnings(as.integer(cojo_chr))]
if (anyNA(cojo$CHR) || anyNA(cojo$cojo_id) || anyDuplicated(cojo$cojo_id))
    stop("Invalid chromosome or duplicate/missing COJO SNP ID in ",file)
cojo[, joint_significant := is.finite(cojo_joint_p) & cojo_joint_p>=0 & cojo_joint_p<p_cut]
cojo[, cojo_refA := toupper(cojo_refA)]
# format.sh generally writes chr:pos:allele:allele IDs from the LD reference.
# Some LD references use rsIDs. Both forms must agree with the same-build location.
parts <- tstrsplit(as.character(cojo$cojo_id),":",fixed=TRUE)
is_rsid <- grepl("^rs[0-9]+$",cojo$cojo_id)
coord <- rep(FALSE,nrow(cojo))
cojo[, coordinate_conflict := FALSE]
if (length(parts)>=4L) {
    coordinate_id <- grepl("^(chr)?[0-9]+:[0-9]+:[ACGT]:[ACGT]$",cojo$cojo_id,ignore.case=TRUE)
    location_agrees <- sub("^chr","",parts[[1]],ignore.case=TRUE)==cojo$CHR & parts[[2]]==cojo$POS
    cojo[, coordinate_conflict := coordinate_id & !location_agrees]
    coord <- coordinate_id & location_agrees
    a <- toupper(parts[[3]]); b <- toupper(parts[[4]])
    coord <- coord & a!=b & (cojo$cojo_refA==a | cojo$cojo_refA==b)
    cojo[, allele_pair := paste0(pmin(a,b),pmax(a,b))]
} else cojo[, allele_pair := NA_character_]
cojo[, valid_id := is_rsid | (coord %in% TRUE)]

cols <- c("SNP","CHR","POS","EA","NEA","BETA","SE","P","EAF","N")
gwas <- fread(gwas_path,select=cols,showProgress=FALSE)
if (!all(cols %in% names(gwas))) stop("Missing GWAS columns: ",paste(setdiff(cols,names(gwas)),collapse=", "))
# rsIDs duplicated anywhere in the full GWAS cannot be used as outcome join keys.
gwas <- gwas[!duplicated(SNP) & !duplicated(SNP,fromLast=TRUE) & POS %in% cojo$POS]
gwas[, CHR := as.integer(sub("^chr","",CHR,ignore.case=TRUE))]
gwas[, `:=`(EA=toupper(EA),NEA=toupper(NEA))]
gwas <- gwas[grepl("^rs[0-9]+$",SNP) & CHR %in% 1:22 &
             EA %chin% c("A","C","G","T") & NEA %chin% c("A","C","G","T") & EA!=NEA]
matches <- merge(cojo[valid_id==TRUE],gwas,by=c("CHR","POS"),allow.cartesian=TRUE)
pair <- function(a,b) paste0(pmin(a,b),pmax(a,b))
strand <- function(x) chartr("ACGT","TGCA",x)
exact_alleles <- matches$allele_pair==pair(matches$EA,matches$NEA)
rev_alleles <- matches$allele_pair==pair(strand(matches$EA),strand(matches$NEA))
rs <- grepl("^rs",matches$cojo_id)
valid_ref <- matches$cojo_refA==matches$EA | matches$cojo_refA==matches$NEA |
             matches$cojo_refA==strand(matches$EA) | matches$cojo_refA==strand(matches$NEA)
matches <- matches[(rs & cojo_id==SNP & valid_ref) | (!rs & (exact_alleles | rev_alleles))]
# Ambiguous multiallelic or many-to-one mappings are excluded, not collapsed.
ambiguous <- unique(matches[duplicated(cojo_id) | duplicated(cojo_id,fromLast=TRUE) |
                            duplicated(SNP) | duplicated(SNP,fromLast=TRUE),cojo_id])
matches <- matches[!cojo_id %chin% ambiguous, c("cojo_id",setdiff(cols,c("CHR","POS"))), with=FALSE]
audit <- merge(cojo,matches,by="cojo_id",all.x=TRUE,sort=FALSE)
audit[, marginal_significant := is.finite(P) & P>=0 & P<p_cut]
audit[, F_stat := fifelse(is.finite(SE) & SE>0,(BETA / SE)^2,NA_real_)]
audit[, status := fcase(!CHR %in% 1:22,"nonautosomal",coordinate_conflict,"cojo_coordinate_disagreement",!valid_id,"unsupported_variant_id",!joint_significant,"joint_p_above_threshold",
                        cojo_id %chin% ambiguous,"ambiguous_match",is.na(SNP),"no_unique_GWAS_match",
                        !marginal_significant,"marginal_p_above_threshold",!is.finite(F_stat),"invalid_effect_or_SE",
                        default="eligible")]
audit[!is.finite(EAF) | EAF<=0 | EAF>=1,EAF:=NA_real_]
audit[!is.finite(N) | N<=2,N:=NA_real_]
panel <- Sys.getenv("FLT_MR_LD_PREFIX")
bim <- fread(paste0(panel,".bim"), header=FALSE, select=c(1L,2L,5L,6L),
             col.names=c("LD_CHR","SNP","LD_A1","LD_A2"))
bim <- bim[!duplicated(SNP) & !duplicated(SNP,fromLast=TRUE) & SNP %chin% na.omit(audit$SNP)]
bim[, `:=`(LD_CHR=as.integer(sub("^chr","",LD_CHR,ignore.case=TRUE)),LD_A1=toupper(LD_A1),LD_A2=toupper(LD_A2))]
audit <- merge(audit,bim,by="SNP",all.x=TRUE,sort=FALSE)
audit[status=="eligible" & is.na(LD_CHR),status:="absent_or_duplicated_in_LD_reference"]
compatible <- with(audit, pair(EA,NEA) == pair(LD_A1,LD_A2) |
                          pair(strand(EA),strand(NEA)) == pair(LD_A1,LD_A2))
audit[status=="eligible" & (LD_CHR != CHR | !compatible %in% TRUE),status:="LD_chromosome_or_allele_mismatch"]
keep <- flt_clump(audit[status=="eligible",.(SNP,P=pmax(P,1e-300))],Sys.getenv("FLT_PLINK"),panel,
                  p_cut=p_cut,clump_kb=clump_kb,clump_r2=clump_r2)
audit[, ld_retained := status=="eligible" & SNP %chin% keep]
audit[status=="eligible",status:=fcase(!ld_retained,"removed_by_LD_clumping",F_stat<min_f,"weak_instrument",default="selected")]
audit[, cojo_source := file]
audit[, c("allele_pair","valid_id","coordinate_conflict") := NULL]
setorder(audit,CHR,POS,cojo_id)
dir.create(dirname(audit_path),recursive=TRUE,showWarnings=FALSE)
tmp <- tempfile(tmpdir=dirname(audit_path))
fwrite(audit,tmp,sep="\t",na="NA")
if (!file.rename(tmp,audit_path)) stop("Cannot publish ",audit_path)
print(audit[, .N,by=status])
fields <- c("SNP","CHR","EA","NEA","BETA","SE","P","EAF","N")
rows <- audit[status=="selected", ..fields]
rows[, P:=pmax(P,1e-300)]
list(n_significant=sum(audit$marginal_significant %in% TRUE & audit$joint_significant %in% TRUE),
     n_clumped=sum(audit$ld_retained), n_fpass=nrow(rows),snps=rows$SNP,data=rows)
}

# HC1 covariance for linear regressions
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
