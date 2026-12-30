# Fallback for older YGB releases without observed-assay RDS caches.
# Keep derived data in this run's private scratch/cache, leaving YGB inputs read only.
read_rap_header <- function(path) {
  con <- if (grepl("[.]gz$",path)) gzfile(path,"rt") else file(path,"rt")
  on.exit(close(con))
  names(data.table::fread(text=paste0(readLines(con,n=1L,warn=FALSE),"\n"),header=TRUE))
}
read_image_fields <- function(ygb,panel,ids) {
  want <- c("eid","p54_i2","p26521_i2",paste0("p",panel$field_id,"_i2"))
  paths <- file.path(ygb,"rap",c("img.tab.gz","img.extra.tab.gz"))
  x <- NULL
  for (p in paths[file.exists(paths)]) {
    keep <- intersect(want,read_rap_header(p))
    if (!is.null(x)) keep <- c("eid",setdiff(keep,names(x)))
    if (length(keep)<=1) next
    d <- data.table::fread(p,select=keep)
    d[,eid:=as.character(eid)]
    if(anyNA(d$eid)||anyDuplicated(d$eid)) stop("Duplicate or missing imaging eid in ",p)
    d <- d[eid %in% ids]
    x <- if (is.null(x)) d else merge(x,d,by="eid",all=TRUE,sort=FALSE)
  }
  if (is.null(x)) stop("No imaging fields available")
  x <- as.data.frame(x)
  visits <- x[intersect(c("eid","p54_i2"),names(x))]
  vars <- setdiff(names(x),c("eid","p54_i2"))
  vars <- vars[vapply(x[vars],is.numeric,logical(1))]
  m <- x[c("eid",vars)]
  names(m)[-1] <- paste0("img_",sub("_i2$","",vars))
  list(visits=visits,img=m)
}
read_observed_lab <- function(ygb,layer,ids) {
  p <- file.path(ygb,"rap",if (layer=="prot") "raw/prot.tab.gz" else "met.tab.gz")
  d <- data.table::fread(p)
  d[,eid:=as.character(eid)]
  if (anyNA(d$eid)||anyDuplicated(d$eid)) stop("Duplicate or missing eid in ",p)
  d <- d[eid %in% ids]
  if (layer=="prot") {
    n <- setdiff(names(d),"eid");data.table::setnames(d,n,toupper(n))
  } else {
    data.table::setnames(d, sub("_i0$","",names(d)))
    map <- data.table::fread(file.path(ygb,"common/met.lst"),header=FALSE,select=1:2)
    ratios <- map[grepl("/",V1,fixed=TRUE)]
    for (i in seq_len(nrow(ratios))) {
      operands <- trimws(strsplit(ratios$V1[i],"/",fixed=TRUE)[[1]])
      if (length(operands)!=2 || !all(operands %in% names(d))) stop("Missing operands for ",ratios$V1[i])
      a <- as.numeric(d[[operands[1]]]); b <- as.numeric(d[[operands[2]]])
      v <- a/b;v[!is.finite(v)|a<0|b<=0] <- NA_real_
      data.table::set(d,j=ratios$V2[i],value=v)
    }
    m <- map[!grepl("/",V1,fixed=TRUE) & V1 %in% names(d)]
    data.table::setnames(d,m$V1,m$V2)
  }
  if(anyDuplicated(names(d)))stop("Duplicate assay columns after mapping ",p)
  for (name in setdiff(names(d),"eid")) {
    v <- suppressWarnings(as.numeric(d[[name]]));v[!is.finite(v)|(layer!="prot" & v<0)] <- NA_real_
    data.table::set(d,j=name,value=v)
  }
  as.data.frame(d)
}
