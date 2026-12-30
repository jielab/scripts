# Extract the existing marginal joint LDSC fits. No GWAS or LD reference is loaded.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
base <- args[1L]
destination <- args[2L]
spec <- list(education = c("G738","G855","edu"), component = c("G738","G855","Cog","NonCog"))
for (model in strsplit(args[3L], ",", fixed = TRUE)[[1L]]) {
  stopifnot(model %in% names(spec))
  folder <- if (model == "education") base else file.path(base, "education")
  ids <- spec[[model]]
  manifest <- read.csv(file.path(folder, "trait_manifest.csv"), stringsAsFactors = FALSE)
  actual <- as.character(manifest$trait)
  stopifnot(identical(actual,ids) ||
            (model == "component" && identical(actual,c(ids,"EA","Discount"))))
  fit <- readRDS(file.path(folder, "ldsc_sampling.rds"))
  S <- as.matrix(fit$S)
  V <- as.matrix(fit$V)
  n <- length(actual)
  stopifnot(all(dim(S)==c(n,n)), all(dim(V)==n*(n+1L)/2L))
  if (!is.null(colnames(S))) stopifnot(identical(colnames(S),actual))
  # An optional extended fit can include two additional traits. Select the
  # marginal submatrix and the matching column-major vech elements of V.
  pairs <- which(lower.tri(S,diag=TRUE),arr.ind=TRUE)
  keep <- which(pairs[,1L]<=length(ids) & pairs[,2L]<=length(ids))
  S <- S[seq_along(ids),seq_along(ids),drop=FALSE]
  dimnames(S) <- list(ids,ids)
  out <- file.path(destination,model)
  dir.create(out,showWarnings=FALSE,recursive=TRUE)
  write.csv(S,file.path(out,"S.csv"))
  write.table(V[keep,keep,drop=FALSE],file.path(out,"V.csv"),sep=",",row.names=FALSE,col.names=FALSE)
}
