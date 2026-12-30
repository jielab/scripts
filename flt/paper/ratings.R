# Minimal private extract for a sensitivity analysis. Never exported to paper/.
args <- commandArgs(TRUE)
stopifnot(length(args)==2)
x <- readRDS(args[1])
cols <- c("eid","edu","age","sex","center","p20643","p20644","p20734","p20735")
stopifnot(all(cols %in% names(x)), !anyDuplicated(x$eid), !anyNA(x$eid))
write.table(as.data.frame(x)[,cols,drop=FALSE], args[2], sep="\t", quote=TRUE,
            row.names=FALSE, na="")
