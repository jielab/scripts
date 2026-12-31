# Limit the export to the variables used below. All files are private to this run.
a <- commandArgs(TRUE)
stopifnot(length(a)==2L)
d <- as.data.frame(readRDS(a[1]))
cols <- c("eid","age","sex","center","edu.raw","ethnic.c","gen_batch",paste0("PC",1:10))
if (Sys.getenv("FLT_TABLES_ONLY")=="1") {
  cols <- c(cols,"edu")
  if (!is.numeric(d$edu)) stop("YGB edu needs to contain mapped years.")
}
if (!all(cols %in% names(d))) stop("Missing in YGB all.rds: ",paste(setdiff(cols,names(d)),collapse=","))
d <- d[,cols,drop=FALSE]
d$eid <- as.character(d$eid)
stopifnot(!anyNA(d$eid), !anyDuplicated(d$eid))
write.table(d,a[2],sep="\t",row.names=FALSE,quote=FALSE,na="NA")
