# Each fit receives identical SNPs with a common set of alleles and outlier exclusions.
if (dir.exists(Sys.getenv("FLT_R_LIBRARY"))) .libPaths(c(Sys.getenv("FLT_R_LIBRARY"), .libPaths()))
args <- commandArgs(TRUE)
stopifnot(length(args) %in% c(2L, 3L))
out <- args[1]
ld <- paste0(sub("/$", "", args[2]), "/")
inputs <- read.csv(file.path(out, "trait_manifest.csv"), stringsAsFactors = FALSE)
ids <- if (length(args) == 3L && args[3] == "income") c("G738", "G855", "edu", "income") else c("G741", "G740", "G858", "G857", "edu")
if (length(args) == 3L && args[3] == "six") ids <- c("G741","G740","G858","G857","Cog","NonCog")
if (length(args)==3L && args[3]=="conditional") ids <- c("G741","G740","G738","G858","G857","G855","edu","Cog","NonCog")
stopifnot(identical(inputs$trait, ids), all(file.exists(inputs$common_file)))
fit <- GenomicSEM::ldsc(traits = inputs$common_file, trait.names = ids,
                        sample.prev = rep(NA_real_, length(ids)),
                        population.prev = rep(NA_real_, length(ids)),
                        ld = ld, wld = ld, n.blocks = 200, chisq.max = Inf,
                        ldsc.log = file.path(out, "joint-items"), stand = FALSE)
saveRDS(fit, file.path(out, "ldsc_sampling.rds"))
stopifnot(identical(colnames(fit$S), ids))
rownames(fit$S) <- ids
write.csv(fit$S, file.path(out, "S.csv"))
write.table(fit$V, file.path(out, "V.csv"), sep = ",", row.names = FALSE, col.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
