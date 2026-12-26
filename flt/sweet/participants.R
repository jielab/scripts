# Define the observed counterpart of each Y on the same eligible FPQ cohort.
profile_outcomes <- function(cohort, registry, ygb) {
  read_bald <- function() {
    sources <- c(Sys.getenv("FLT_BALD_TSV"),file.path(ygb,"rap","vip.tab.gz"),
                 Sys.getenv("FLT_RAW",file.path(ygb,"rap","raw","pheno.tab.gz")))
    for (path in unique(sources[nzchar(sources) & file.exists(sources)])) {
      cols <- read_rap_header(path)
      key <- intersect(c("p2395_i0","p2395_i0_a0","p2395"),cols)
      if (!length(key)) next
      z <- data.table::fread(path,select=c("eid",key[1]))
      stopifnot(!anyNA(z$eid),!anyDuplicated(z$eid))
      code <- z[[key[1]]][match(cohort$eid,as.character(z$eid))]
      return(ifelse(cohort$sex=="Male" & code %in% 1:4,as.numeric(code>1),NA_real_))
    }
    stop("Missing baseline UKB 2395 for bald0. Expected rap/raw/pheno.tab.gz or FLT_BALD_TSV.")
  }
  codes <- NULL
  manifest <- list()
  scores <- data.frame(eid=cohort$eid)
  for (i in seq_len(nrow(registry))) {
    row <- registry[i,]; y <- row$id; fld <- row$measure; pos <- row$positive
    kind <- "binary"; definition <- ""; x <- NULL
    if (nzchar(fld)) {
      if (!fld %in% names(cohort)) stop("Unknown measure for ",y,": ",fld)
      if (nzchar(pos)) {
        x <- as.numeric(cohort[[fld]]==pos);definition <- paste(fld,"=",pos)
      } else {
        if (!is.numeric(cohort[[fld]])) stop("Continuous measure is not numeric: ",fld)
        kind <- "continuous";x <- cohort[[fld]];definition <- fld
      }
    } else if (y=="bmi") {
      kind <- "continuous";x <- cohort$bmi; x[x<=0] <- NA_real_;definition <- "observed BMI in kg/m2"
    } else if (y=="bald0") {
      x <- read_bald();definition <- "men, field 2395 instance 0: patterns 2-4 versus pattern 1 (cohort proxy)"
    } else {
      id <- row$cohort
      if (nzchar(id)) {
        field <- paste0("history_",id)
        if (!field %in% names(cohort)) stop("Missing FPQ-date history for ",y,": ",field)
        x <- cohort[[field]]
        if (is.null(codes)) {
          codes <- read.delim(file.path(ygb,"common","icd10.lst"),header=FALSE,sep="\t",
                              quote="",comment.char="",fill=TRUE,colClasses="character")
          if (ncol(codes)<2L || anyDuplicated(codes[[2L]])) stop("Invalid ICD-10 dictionary")
        }
        j <- match(id,codes[[2L]])
        if (is.na(j)) stop("Unknown ICD-10 endpoint: ",id)
        definition <- paste(id, if (ncol(codes)>2) codes[[3L]][j] else "", "(ICD-10",codes[[1L]][j],") on or before the FPQ")
      }
    }
    represented <- !is.null(x)
    if (represented) {
      x[!is.finite(x)] <- NA_real_
      if (kind=="binary" && !all(x[!is.na(x)] %in% 0:1)) stop("Invalid case coding for ",y)
      if (length(unique(x[is.finite(x)]))<2L) stop("No measured variation for ",y)
      scores[[y]] <- x
    }
    manifest[[i]] <- data.frame(outcome=y,scale=kind,definition=definition,
        status=if (represented) "measured" else "no_registered_measure",
        n_observed=if (represented) sum(is.finite(x)) else 0)
  }
  list(scores=scores,manifest=do.call(rbind,manifest))
}
