# Self-contained check of baseline treatment, biomarker thresholds and binary export.
# Run from any working directory with Rscript.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
src <- file.path(dirname(here),"f")
source(file.path(src,"dates.R"))
source(file.path(src,"..","..","0f","ygb_medication.R"))
source(file.path(src,"health.R"))
LE8_BASELINE_VERSION <- "fixture"
indir <- tempfile()
dir.create(indir)
Sys.setenv(LE8_BASELINE_MED_FILE=file.path(indir,"not_present"), LE8_BASELINE_MED_COLUMNS="")
b <- data.frame(eid=c("ONEAA","TWOAA","THREE","FOURA"),
                date_attend=as.Date("2010-01-01"),bmi=c(23,32,50,42),
                bb_TC=4,bb_HDL=1,bb_HBA1C=34,sbp=c(115,135,178,128),dbp=75,
                p6153_i0_a0=c(-7,1,2,-3),fod_icd10_t2dm=as.Date(c("2013-04-02","2009-04-02",NA,NA)),
                bmi.pts=100,nonhdl.pts=100,hba1c.pts=100,bp.pts=100)
z <- le8_rebuild_baseline(b)
stopifnot(all(z$bmi.pts==c(100,30,0,0)),all(z$nonhdl.pts[1:3]==c(100,80,100)),
          all(z$bp.pts[1:3]==c(100,50,0)),all(z$hba1c.pts[1:2]==c(100,40)),
          is.na(z$drug.dm[4]),is.na(z$nonhdl.pts[4]))
if (requireNamespace("data.table",quietly=TRUE)) {
    d <- data.frame(eid=b$eid,A=c(-1,2,3,NA),B=1:4)
    file <- file.path(indir,"prot.raw.rds")
    saveRDS(d,file)
    status <- system2(file.path(R.home("bin"),"Rscript"),
        shQuote(c(file.path(src,"biom.R"),file,indir)))
    stopifnot(status==0,all.equal(readBin(file.path(indir,"biom.bin"),"double",n=8,size=4,endian="little"),c(d$A,d$B))==TRUE)
}
unlink(indir,recursive=TRUE)
message("PASS baseline fixture")
