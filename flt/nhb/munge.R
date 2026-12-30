if (dir.exists(Sys.getenv("FLT_R_LIBRARY"))) .libPaths(c(Sys.getenv("FLT_R_LIBRARY"),.libPaths()))
args <- commandArgs(TRUE)
library(data.table)
ld <- args[2]
hm <- fread(file.path(ld,"w_hm3.snplist"),select=c("SNP","A1","A2"))
setnames(hm,c("A1","A2"),c("R1","R2"));stopifnot(!anyDuplicated(hm$SNP))
write_input <- function(path, writer) {
  staging <- tempfile("partial-", tmpdir = dirname(path))
  on.exit(unlink(staging), add = TRUE)
  writer(staging)
  if (!file.rename(staging, path)) stop("Cannot publish ", path)
  path
}
munge_data <- function(d, trait, path, ldsc_ref) {
  d <- d[SNP %in% ldsc_ref$SNP]  # 先缩小到 HM3，再转换和合并，减少内存开销
  for (v in c("BETA", "SE", "P", "N")) set(d, j = v, value = as.numeric(d[[v]]))
  d[, `:=`(EA = toupper(trimws(EA)), NEA = toupper(trimws(NEA)))]
  d <- d[is.finite(BETA) & is.finite(P) & P >= 0 & P <= 1 & is.finite(N) & N > 0]
  if (!nrow(d)) stop("No HM3 SNPs with usable N, beta and P for ", trait)
  d <- d[N >= (as.numeric(stats::quantile(N, .9)) / 1.5)]
  d <- merge(d, ldsc_ref, by = "SNP")
  d <- d[EA %in% c("A", "C", "G", "T") & NEA %in% c("A", "C", "G", "T") & EA != NEA &
         !paste0(EA, NEA) %in% c("AT", "TA", "CG", "GC")]
  complement <- c(A = "T", T = "A", C = "G", G = "C")
  flip <- which(!((d$EA == d$R1 & d$NEA == d$R2) | (d$EA == d$R2 & d$NEA == d$R1)))
  d[flip, `:=`(EA = unname(complement[EA]), NEA = unname(complement[NEA]))]
  d <- d[(EA == R1 & NEA == R2) | (EA == R2 & NEA == R1)]
  d[, Z := fifelse(is.finite(SE) & SE>0,BETA/SE,NA_real_)]
  d[EA != R1, Z := -Z]
  d <- d[is.finite(Z) & !duplicated(SNP) & !duplicated(SNP, fromLast = TRUE)]
  if (!nrow(d)) stop("没有可用 SNP，请检查列名、逐 SNP N 和 HM3 匹配：", trait)
  write_input(path, function(dest) fwrite(d[, .(SNP, N, Z, A1 = R1, A2 = R2)], dest, sep = "\t", compress = "gzip"))
  message(trait, "：保留 ", nrow(d), " 个 SNP")
  nrow(d)
}

d <- fread(args[1], sep="\t")
for (j in seq_len(nrow(d))) {
  g <- fread(d$path[j], select=c("SNP","N","EA","NEA","BETA","SE","P"))
  munge_data(g,d$id[j],d$out[j],hm)
  rm(g)
  gc()
}
