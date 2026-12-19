#!/usr/bin/env Rscript
# Deliberate setup only. No analysis script sources this installer.
# Existing requested R packages are retained; there is no blanket update step.
args <- commandArgs(trailingOnly=TRUE)
allowed <- c("--with-optional", "--check")
if (length(setdiff(args, allowed))) stop("Unknown installer option: ", paste(setdiff(args, allowed), collapse=", "))
optional <- "--with-optional" %in% args
if (getRversion() < "4.5.0") stop("Use R >= 4.5; env.yml selects R 4.5.")

# Direct imports, dynamic package lists, and packages needed by the shared 0f
# functions actually used by the MAHA/DOSE workflows. Base/recommended packages
# are checked but not installed from CRAN here.
recommended <- c("MASS", "Matrix", "lattice", "survival")
cran <- c(
    "tidyverse", "dplyr", "tidyr", "readr", "purrr", "tibble", "stringr", "forcats", "ggplot2",
    "data.table", "R.utils", "readxl", "writexl", "openxlsx", "haven", "jsonlite", "digest",
    "survey", "broom", "rms", "pROC", "irr", "matrixStats", "Rcpp",
    "patchwork", "cowplot", "ggrepel", "scales", "flextable", "gtsummary",
    "ggnewscale", "corrplot", "pheatmap", "svglite", "png",
    "mediation", "lavaan", "igraph", "sandwich",
    "sf", "raster", "rosm", "ggspatial", "rnaturalearth", "rnaturalearthdata"
)
bioc <- "impute"  # Shared pheno.R clean_biom()/drop_10pct() when imputation is selected.
if (optional) {
    # Optional SEM diagram and other lazy-loaded 0f plotting/prediction helpers.
    cran <- c(cran, "semPlot", "circlize", "glmnet", "randomForestSRC", "xgboost")
    bioc <- c(bioc, "ComplexHeatmap")
}
github <- c(
    PheWAS="PheWAS/PheWAS@eae96fa5ed3f42e6dc5d22fad09fd7734f0df48f",
    dietaryindex="jamesjiadazhan/dietaryindex@9830a68bcfdc16204b7c2a85668548cb0b5f22d8"
)
options(repos = c(CRAN = "https://cloud.r-project.org"))
available <- function(x) vapply(x, requireNamespace, logical(1), quietly=TRUE)
if ("--check" %in% args) {
    missing <- unique(c(recommended, cran, bioc, names(github)))
    missing <- missing[!available(missing)]
    for (pkg in names(github)) {
        if (requireNamespace(pkg, quietly=TRUE) &&
            !identical(utils::packageDescription(pkg)$RemoteSha, sub("^.*@", "", github[[pkg]])))
            missing <- union(missing, pkg)
    }
    if (length(missing)) stop("Missing/incompatible R packages: ", paste(missing, collapse=", "))
    cat("MAHA/DOSE R dependencies PASS\n")
    quit(save="no", status=0L)
}
missing_cran <- unique(cran[!available(cran)])
if (length(missing_cran)) utils::install.packages(missing_cran)
missing_bioc <- bioc[!available(bioc)]
if (length(missing_bioc)) {
    if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
    BiocManager::install(missing_bioc, ask=FALSE, update=FALSE)
}
for (pkg in names(github)) {
    ref <- github[[pkg]]
    sha <- sub("^.*@", "", ref)
    if (!requireNamespace(pkg, quietly=TRUE) || !identical(utils::packageDescription(pkg)$RemoteSha, sha)) {
        if (!requireNamespace("remotes", quietly=TRUE)) install.packages("remotes")
        remotes::install_github(ref, upgrade="never", dependencies=NA)
    }
    if (!requireNamespace(pkg, quietly=TRUE) || !identical(utils::packageDescription(pkg)$RemoteSha, sha))
        stop("Installation failed for ", ref)
}
required <- unique(c(recommended, cran, bioc, names(github)))
missing <- required[!available(required)]
if (length(missing)) stop("Packages failed to load: ", paste(missing, collapse=", "))
cat(sprintf("Installed MAHA/DOSE environment: %d R packages available.\n", length(required)))
