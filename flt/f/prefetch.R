# Download source packages on the HPC login node; compilation remains in LSF.
source(file.path(Sys.getenv("FLT_CODE"), "runtime.R"))
repo <- file.path(Sys.getenv("FLT_SOFTWARE_DIR", dirname(Sys.getenv("FLT_R_LIBRARY"))), "resources", "R-repo")
dest <- file.path(repo, "src/contrib")
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
download_timeout <- as.integer(Sys.getenv("FLT_DOWNLOAD_TIMEOUT", "1800"))
stopifnot(!is.na(download_timeout), download_timeout > 0L)
options(timeout = download_timeout, download.file.method="curl",
        download.file.extra=paste("--fail --location --retry 2 --connect-timeout 25 --max-time", download_timeout))
# Use the system TLS stack for downloads, outside the conda R library path.
Sys.unsetenv("LD_LIBRARY_PATH")
Sys.setenv(PATH=paste("/usr/bin:/bin", Sys.getenv("PATH"), sep=":"))
bwmr <- Sys.getenv("FLT_BWMR")
if (nzchar(bwmr) && !file.exists(bwmr)) {
    dir.create(dirname(bwmr), recursive=TRUE, showWarnings=FALSE)
    staged <- tempfile(tmpdir=dirname(bwmr))
    download.file("https://raw.githubusercontent.com/jiazhao97/BWMR/master/updates/BWMR_updated.R",
                  staged, mode="wb")
    invisible(parse(staged))
    if (!file.rename(staged, bwmr)) stop("Cannot save BWMR source")
}
cran <- Sys.getenv("FLT_CRAN", "https://mirrors.tuna.tsinghua.edu.cn/CRAN")
upstream <- c(MRlap="n-mounier/MRlap",TwoSampleMR="MRCIEU/TwoSampleMR", MVMR="WSpiller/MVMR",
    MRPRESSO="rondolab/MR-PRESSO", HDL="zhenin/HDL", GenomicSEM="GenomicSEM/GenomicSEM",
    limma="bioc/limma", impute="bioc/impute", MRMix="gqi/MRMix", RadialMR="WSpiller/RadialMR")
if (Sys.getenv("FLT_RUN_HDL", "TRUE") == "FALSE") upstream <- upstream[names(upstream) != "HDL"]
required <- c("tidyverse", "data.table", "survival", "readxl", "ggrepel", "lubridate",
    "broom", "R.utils", "openxlsx", "MendelianRandomization", "robustbase", "ieugwasr", "patchwork", "png", "deTS",
    setdiff(names(upstream), c("MRMix", "RadialMR")))
if (all(vapply(required, flt_package_ready, logical(1)))) {
    cat("All R dependencies are already available; no source downloads needed.\n")
    quit(save="no", status=0L)
}
# MRMix/RadialMR are source dependencies of TwoSampleMR, not independent FLT
# requirements. A working TwoSampleMR does not require downloading them again.
fetch_upstream <- names(upstream)
if (flt_package_ready("TwoSampleMR")) fetch_upstream <- setdiff(fetch_upstream, c("MRMix", "RadialMR"))
for (pkg in fetch_upstream) {
    if (flt_package_ready(pkg)) next
    ref <- if (pkg %in% c("limma", "impute")) "RELEASE_3_22" else "HEAD"
    if (pkg=="MRlap") ref <- "660f026864f8bfbbad5a8206bdff7d58f5d5d05b"
    cached_pkg <- Sys.glob(file.path(dest, paste0(pkg, "_*.tar.gz")))
    cached_pkg <- cached_pkg[file.info(cached_pkg)$size > 0L]
    source_stamp <- file.path(repo, paste0(pkg, ".source-ref"))
    pinned_cache <- pkg != "MRlap" ||
        (file.exists(source_stamp) && identical(readLines(source_stamp, warn=FALSE), ref))
    if (length(cached_pkg) && pinned_cache) {
        cat("Reuse source cache: ", pkg, "\n", sep="")
        next
    }
    tmp <- tempfile(); dir.create(tmp)
    archive <- file.path(tmp, "source.tar.gz")
    url <- paste0("https://api.github.com/repos/", upstream[[pkg]], "/tarball/", ref)
    cat("Fetch source: ", pkg, "\n", sep="")
    download.file(url, archive, mode="wb")
    untar(archive, exdir=tmp)
    roots <- list.dirs(tmp, recursive=FALSE)
    root <- roots[1L]
    if (pkg == "HDL") root <- file.path(root, "HDL")
    desc <- read.dcf(file.path(root, "DESCRIPTION"))
    stopifnot(desc[1L,"Package"] == pkg)
    file.rename(root, file.path(tmp, pkg))
    old <- setwd(tmp)
    tar(file.path(dest, paste0(pkg, "_", desc[1L,"Version"], ".tar.gz")), files=pkg,
        compression="gzip", tar="internal")
    setwd(old)
    writeLines(ref, source_stamp)
    unlink(tmp, recursive=TRUE)
}
tools::write_PACKAGES(dest, type="source")
local <- available.packages(contriburl=paste0("file://", dest), filters=list())
remote <- available.packages(repos=c(CRAN=cran))
db <- rbind(local, remote[!rownames(remote) %in% rownames(local), , drop=FALSE])
pending <- required[!vapply(required, flt_package_ready, logical(1))]
deps <- unique(c(pending, unlist(tools::package_dependencies(pending, db=db,
    which=c("Depends", "Imports", "LinkingTo"), recursive=TRUE))))
need <- deps[!vapply(deps, flt_package_ready, logical(1))]
# Installed namespaces can still be older than a new source package requires.
specs <- unlist(strsplit(na.omit(as.vector(db[intersect(deps, rownames(db)),
    c("Depends", "Imports", "LinkingTo"), drop=FALSE])), ","))
for (spec in specs) {
    spec <- trimws(gsub("[[:space:]]+", " ", spec))
    hit <- regmatches(spec, regexec("^([^ (]+) *\\((>=|<=|==|>|<) *([^ )]+)\\)", spec))[[1L]]
    if (length(hit) != 4L || hit[2L] == "R") next
    pkg <- hit[2L]
    if (!requireNamespace(pkg, quietly=TRUE) ||
        !do.call(hit[3L], list(packageVersion(pkg), package_version(hit[4L])))) need <- c(need, pkg)
}
need <- unique(need)
need <- setdiff(need, rownames(local))
unknown <- setdiff(need, rownames(remote))
if (length(unknown)) stop("Source repository missing: ", paste(unknown, collapse=", "))
if (length(need)) download.packages(need, destdir=dest, available=remote, repos=c(CRAN=cran), type="source")
tools::write_PACKAGES(dest, type="source")
cached <- available.packages(contriburl=paste0("file://", dest), filters=list())
if (length(setdiff(need, rownames(cached)))) stop("Incomplete source downloads; rerun install.sh run")
cat("HPC source cache ready: ", repo, "\n", sep="")
