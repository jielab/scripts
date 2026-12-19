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
flt_gwas_file <- function(group, id) {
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
    file.path(flt_gwas_common(group),id,"gwas",paste0(id,".gz"))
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

source(file.path(Sys.getenv("FLT_CODE"),"cojo.R"))
