#!/usr/bin/env Rscript


# 🚩 1.pca
# Shared PCA projection, distance/QC, and ancestry preparation.
.pca_args <- commandArgs(trailingOnly = TRUE)
if (!length(.pca_args) || .pca_args[1L] %in% c("-h", "--help", "help")) {
	cat("Usage: Rscript f/1.pca.R projection|ancestry [options]\n")
	quit(status = 0L)
}
.pca_mode <- .pca_args[1L]
.pca_args <- .pca_args[ - 1L]
if (!.pca_mode %in% c("projection", "ancestry")) stop("Unknown PCA mode: ", .pca_mode)

if (.pca_mode == "projection") {

suppressPackageStartupMessages({
	library(data.table)
	library(ggplot2)
	library(openxlsx)
	library(patchwork)
})

args <- .pca_args
get_arg <- function(name, default = NULL) {
	i <- match(name, args)
	if (is.na(i)) return(default)
	if (i == length(args) || startsWith(args[i + 1L], "--")) stop("Missing value for ", name, call. = FALSE)
	args[i + 1L]
}

dir <- get_arg("--dir")
pca_file <- get_arg("--pca")
out <- get_arg("--out", pca_file)
med_file <- get_arg("--med")
outdir <- get_arg("--outdir")
data_outdir <- get_arg("--data-outdir", outdir)
n_pc <- as.integer(get_arg("--n-pc", "20"))
distance_pcs <- as.integer(get_arg("--distance-pcs", "10"))
if (is.null(outdir)) stop("Missing --outdir", call. = FALSE)
if (!is.finite(n_pc) || n_pc < 5L) stop("--n-pc must be >=5", call. = FALSE)
if (!is.finite(distance_pcs) || distance_pcs < 5L || distance_pcs > n_pc) stop("Invalid --distance-pcs", call. = FALSE)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_outdir, recursive = TRUE, showWarnings = FALSE)

if (!is.null(dir)) {
	if (!dir.exists(dir)) stop("Missing --dir directory", call. = FALSE)
	if (is.null(out)) out <- file.path(dir, "ygb.discodivas.pca.tsv.gz")
	files <- file.path(dir, paste0("chr", 1:22, ".sscore"))
	missing <- files[!file.exists(files)]
	if (length(missing)) stop("Missing PCA score files: ", paste(missing, collapse = ", "), call. = FALSE)

	# Accumulate one chromosome at a time: no 22-cohort intermediate table.
	pca <- NULL; expected_cols <- NULL
	for(chr in seq_along(files)) {
		x <- fread(files[chr], showProgress = FALSE, colClasses = list(character = intersect(c('IID', '#IID'), names(fread(files[chr], nrows = 0)))))
		id_col <- intersect(c('IID', '#IID'), names(x))[1L]
		score_cols <- setdiff(grep('_SUM$', names(x), value = TRUE), 'NAMED_ALLELE_DOSAGE_SUM')
		if(is.na(id_col) || length(score_cols) != n_pc)stop('Unexpected PCA score columns: ', files[chr])
		if(is.null(expected_cols))expected_cols <- score_cols
		if(!setequal(score_cols, expected_cols))stop('PCA score column mismatch: ', files[chr])
		y <- x[, c(id_col, expected_cols), with = FALSE];setnames(y, id_col, 'IID')
		if(anyNA(y$IID) || anyDuplicated(y$IID) || any(!is.finite(as.matrix(y[, ..expected_cols]))))stop('Invalid PCA IDs/values: ', files[chr])
		if(is.null(pca))pca <- y else {
			if(!setequal(pca$IID, y$IID))stop('Chromosome PCA sample sets differ: ', files[chr])
			ix <- match(pca$IID, y$IID)
			for(v in expected_cols)set(pca, j = v, value = pca[[v]] + y[[v]][ix])
		}
		rm(x, y);invisible(gc(verbose = FALSE))
	}
	setnames(pca, expected_cols, paste0('PC', seq_len(n_pc)))
	dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
	tmp <- paste0(out, '.tmp.gz');fwrite(pca, tmp, sep = '\t', quote = FALSE)
	if(!file.rename(tmp, out))stop('Could not publish PCA projection')
	pca_file <- out
} else {
	if (is.null(pca_file) || !file.exists(pca_file)) stop("Provide --dir or an existing --pca file", call. = FALSE)
	pca <- fread(pca_file, showProgress = FALSE)
}

if (toupper(get_arg("--projection-only", "FALSE")) == "TRUE") quit(status = 0L)
if (is.null(med_file) || !file.exists(med_file)) stop("Missing --med file", call. = FALSE)
med <- fread(med_file, showProgress = FALSE)
id_col <- intersect(c("IID", "#IID", "eid"), names(pca))[1L]
if (length(id_col) != 1L || is.na(id_col)) stop("PCA file has no IID column", call. = FALSE)
setnames(pca, id_col, "IID")
pca[, IID := as.character(IID)]
all_pc_cols <- paste0("PC", seq_len(n_pc))
if (!all(all_pc_cols %in% names(pca))) stop("PCA file lacks ", paste(setdiff(all_pc_cols, names(pca)), collapse = ","), call. = FALSE)
if (anyDuplicated(pca$IID) || anyNA(pca$IID) || any(!is.finite(as.matrix(pca[, ..all_pc_cols])))) stop("Target PCA contains missing values", call. = FALSE)

pop_col <- names(med)[1L]
med_available <- intersect(all_pc_cols, names(med))
actual_distance_pcs <- distance_pcs
if(length(med_available) < distance_pcs)stop('Reference has fewer PCs than requested')
if (actual_distance_pcs < 5L) stop("Reference-center file contains fewer than five PCs", call. = FALSE)
dist_pc_cols <- paste0("PC", seq_len(actual_distance_pcs))
if (!all(dist_pc_cols %in% names(med))) stop("Reference centers must contain consecutive PC1-PC", actual_distance_pcs, call. = FALSE)
if (anyNA(med[, ..dist_pc_cols])) stop("Reference centers contain missing values", call. = FALSE)

x <- as.matrix(pca[, ..dist_pc_cols]); storage.mode(x) <- "double"
centers <- as.matrix(med[, ..dist_pc_cols]); storage.mode(centers) <- "double"
center_names <- toupper(as.character(med[[pop_col]]))
rownames(centers) <- center_names

dist_mat <- vapply(seq_len(nrow(centers)), function(i) {
	sqrt(rowSums(sweep(x, 2L, centers[i, ], FUN = "-") ^ 2))
}, numeric(nrow(pca)))
if (is.null(dim(dist_mat))) dist_mat <- matrix(dist_mat, ncol = nrow(centers))
colnames(dist_mat) <- center_names
nearest_i <- max.col( - dist_mat, ties.method = "first")
nearest_dist <- dist_mat[cbind(seq_len(nrow(dist_mat)), nearest_i)]
sorted_dist <- t(apply(dist_mat, 1L, sort, partial = 1:2))
distance_margin <- sorted_dist[, 2L] - sorted_dist[, 1L]
relative_margin <- distance_margin / pmax(sorted_dist[, 2L], sqrt(.Machine$double.eps))

out_distance <- data.table(
	IID = pca$IID,
	closest_reference = center_names[nearest_i],
	nearest_euclidean_distance = nearest_dist,
	second_minus_first_distance = distance_margin,
	relative_distance_margin = relative_margin
)
out_distance <- cbind(out_distance, as.data.table(dist_mat))
fwrite(out_distance, file.path(data_outdir, "ygb_reference_distances.tsv.gz"), sep = "\t", quote = FALSE)

pc_summary <- rbindlist(lapply(all_pc_cols, function(pc) {
	z <- pca[[pc]]
	q <- quantile(z, c(0, .01, .25, .5, .75, .99, 1), names = FALSE)
	data.table(PC = pc, n = length(z), mean = mean(z), sd = sd(z), min = q[1L], q01 = q[2L],
						 q25 = q[3L], median = q[4L], q75 = q[5L], q99 = q[6L], max = q[7L])
}))
nearest_counts <- out_distance[, .(N = .N, percent = 100 * .N / nrow(out_distance)), by = closest_reference][order( - N)]
center_dist <- as.data.table(as.matrix(dist(centers, upper = TRUE, diag = TRUE)), keep.rownames = "from")
setnames(center_dist, c("from", center_names))

score_dir <- get_arg("--score-dir", dir)
match_files <- if (!is.null(score_dir)) file.path(score_dir, paste0("chr", 1:22, ".sscore.vars")) else character()
match_qc <- if (length(match_files) && all(file.exists(match_files))) {
	rbindlist(lapply(1:22, function(chr) {
		data.table(chr = chr, matched_pca_variants = nrow(fread(match_files[chr], header = FALSE, showProgress = FALSE)))
	}))
} else data.table(chr = integer(), matched_pca_variants = integer())

run_info <- data.table(
	item = c("target_n", "projected_pcs", "distance_pcs", "reference_groups", "pca_file", "med_file"),
	value = c(nrow(pca), n_pc, actual_distance_pcs, paste(center_names, collapse = ","),
					normalizePath(pca_file), normalizePath(med_file))
)

wb <- createWorkbook()
header_style <- createStyle(fontColour = "white", fgFill = "#1F4E78", textDecoration = "bold", halign = "center")
write_sheet <- function(name, z) {
	name <- substr(name, 1L, 31L)
	addWorksheet(wb, name)
	if (!nrow(z)) { writeData(wb, name, "No rows"); return(invisible(NULL)) }
	writeDataTable(wb, name, z, tableStyle = "TableStyleMedium2")
	addStyle(wb, name, header_style, rows = rep.int(1L, ncol(z)), cols = seq_len(ncol(z)))
	freezePane(wb, name, firstRow = TRUE)
	setColWidths(wb, name, cols = seq_len(ncol(z)), widths = "auto")
}
write_sheet("Run_info", run_info)
write_sheet("Target_PC_summary", pc_summary)
write_sheet("Reference_centers", med[, c(pop_col, dist_pc_cols), with = FALSE])
write_sheet("Closest_counts", nearest_counts)
write_sheet("Center_distances", center_dist)
write_sheet("Variant_match", match_qc)
saveWorkbook(wb, file.path(outdir, "projection.xlsx"), overwrite = TRUE)

set.seed(107)
idx <- if (nrow(pca) > 50000L) sample.int(nrow(pca), 50000L) else seq_len(nrow(pca))
plot_dt <- data.table(PC1 = pca$PC1[idx], PC2 = pca$PC2[idx])
center_dt <- data.table(reference = center_names, PC1 = centers[, "PC1"], PC2 = centers[, "PC2"])
theme_qc <- theme_bw(base_size = 11)
numeric_axes <- list(scale_x_continuous(minor_breaks = NULL), scale_y_continuous(minor_breaks = NULL))

p1 <- ggplot(plot_dt, aes(PC1, PC2)) + geom_point(alpha = .10, size = .30) +
	geom_point(data = center_dt, aes(PC1, PC2), shape = 21, fill = "white", size = 3, stroke = 1) +
	geom_text(data = center_dt, aes(PC1, PC2, label = reference), vjust =  - 1, fontface = "bold") +
	labs(title = "A. Target projection and 1KG reference centers",
			 subtitle = "Random sample of up to 50,000 target participants", x = "PC1", y = "PC2") + numeric_axes + theme_qc
p2 <- ggplot(out_distance, aes(nearest_euclidean_distance)) + geom_histogram(bins = 70) +
	labs(title = "B. Distance to closest reference center", x = paste0("Euclidean distance using PC1-PC", actual_distance_pcs), y = "Participants") + numeric_axes + theme_qc
p3 <- ggplot(nearest_counts, aes(reorder(closest_reference, - N), N)) + geom_col() +
	geom_text(aes(label = paste0(format(N, big.mark = ","), " (", sprintf("%.1f", percent), "%)")), vjust =  - .3, size = 3.2) +
	labs(title = "C. Closest reference center", subtitle = "QC fallback only; not a formal ancestry assignment", x = NULL, y = "Participants") +
	scale_y_continuous(minor_breaks = NULL, expand = expansion(mult = c(0, .16))) + theme_qc
heat <- melt(center_dist, id.vars = "from", variable.name = "to", value.name = "distance")
p4 <- ggplot(heat, aes(from, to, fill = distance)) + geom_tile() + geom_text(aes(label = sprintf("%.1f", distance)), size = 3) +
	labs(title = "D. Distances among reference centers", x = NULL, y = NULL, fill = "Distance") + theme_qc
p5 <- if (nrow(match_qc)) {
	ggplot(match_qc, aes(chr, matched_pca_variants)) + geom_col() +
		labs(title = "E. PCA variants matched by chromosome", x = "Chromosome", y = "Matched variants") + numeric_axes + theme_qc
} else {
	ggplot() + annotate("text", x = 0, y = 0, label = "Variant-match files unavailable") +
		labs(title = "E. PCA variants matched by chromosome") + theme_void()
}
p6 <- ggplot(pc_summary, aes(as.integer(sub("PC", "", PC)), sd)) + geom_line() + geom_point() +
	labs(title = "F. Scale of projected PCs", x = "PC", y = "Standard deviation") + numeric_axes + theme_qc
fig <- (p1 | p2) / (p3 | p4) / (p5 | p6) + plot_annotation(title = "DiscoDivas PCA projection quality control")
ggsave(file.path(outdir, "projection.png"), fig, width = 14, height = 13, dpi = 220, bg = "white")

cat("Target PCA samples:", nrow(pca), "\n")
cat("Projected PCs:", n_pc, "\n")
cat("Distance PCs:", actual_distance_pcs, "\n")
print(nearest_counts)

}

if (.pca_mode == "ancestry") {

suppressPackageStartupMessages({
	library(data.table)
	library(ggplot2)
	library(openxlsx)
	library(patchwork)
})

args <- .pca_args
get_arg <- function(key, default = NULL) {
	i <- match(key, args)
	if (is.na(i)) return(default)
	if (i == length(args) || startsWith(args[i + 1L], "--")) stop("Missing value after ", key, call. = FALSE)
	args[[i + 1L]]
}
as_bool <- function(x) toupper(x) %in% c("TRUE", "T", "1", "YES", "Y")

phe_file <- get_arg("--phe")
pca_file <- get_arg("--pca")
med_file <- get_arg("--med")
out_file <- get_arg("--out")
outdir <- get_arg("--outdir", dirname(out_file))
ethnicity_requested <- get_arg("--ethnicity-col", "auto")
n_pc <- as.integer(get_arg("--n-pc", "20"))
distance_n_pc <- as.integer(get_arg("--distance-pcs", "10"))
prob_threshold <- as.numeric(get_arg("--prob-threshold", "0.90"))
fine_prob_threshold <- as.numeric(get_arg("--fine-prob-threshold", "0.999999"))
anchor_max <- as.integer(get_arg("--anchor-max-per-group", "10000"))
anchor_margin_quantile <- as.numeric(get_arg("--anchor-margin-quantile", "0.25"))
seed <- as.integer(get_arg("--seed", "20260803"))
allow_geometry_fallback <- as_bool(get_arg("--allow-geometry-fallback", "TRUE"))

if (any(vapply(list(phe_file, pca_file, med_file, out_file), is.null, logical(1)))) {
	stop("Required: --phe FILE --pca FILE --med FILE --out FILE", call. = FALSE)
}
for (f in c(phe_file, pca_file, med_file)) if (!file.exists(f)) stop("Missing input: ", f, call. = FALSE)
if (!is.finite(n_pc) || n_pc < 5L || !is.finite(distance_n_pc) || distance_n_pc < 5L || distance_n_pc > n_pc) {
	stop("Invalid --n-pc/--distance-pcs", call. = FALSE)
}
if (!is.finite(prob_threshold) || prob_threshold <= 0.5 || prob_threshold >= 1) stop("--prob-threshold must be in (0.5,1)", call. = FALSE)
if (!is.finite(fine_prob_threshold) || fine_prob_threshold < prob_threshold || fine_prob_threshold > 1) stop("Invalid --fine-prob-threshold", call. = FALSE)
if (!is.finite(anchor_max) || anchor_max < 100L) stop("--anchor-max-per-group must be >=100", call. = FALSE)
if (!is.finite(anchor_margin_quantile) || anchor_margin_quantile < 0 || anchor_margin_quantile >= 0.9) stop("Invalid --anchor-margin-quantile", call. = FALSE)

dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
set.seed(seed)
POP4 <- c("AFR", "EAS", "EUR", "SAS")

map_ygb_ethnicity <- function(x) {
	raw <- trimws(as.character(x))
	z <- toupper(raw)
	z <- gsub("[_-]", " ", z)
	code <- suppressWarnings(as.integer(sub("[.]0+$", "", z)))
	out <- rep(NA_character_, length(z))

	out[code %in% c(1L, 1001L, 1002L, 1003L)] <- "EUR"
	out[code %in% c(2L, 2001L, 2002L, 2003L, 2004L)] <- "OTH"
	out[code %in% c(3L, 3001L, 3002L, 3003L, 3004L)] <- "SAS"
	out[code %in% c(4L, 4001L, 4002L, 4003L)] <- "AFR"
	out[code %in% 5L] <- "EAS"
	out[code %in% 6L] <- "OTH"

	set_missing <- function(pattern, value) {
		hit <- is.na(out) & grepl(pattern, z)
		out[hit] <<- value
	}
	set_missing("^(EUR|EUROPEAN|WHITE|BRITISH|IRISH)", "EUR")
	set_missing("^(AFR|AFRICAN|BLACK|CARIBBEAN)", "AFR")
	set_missing("^(EAS|EAST ASIAN|CHINESE|JAPANESE|KOREAN)", "EAS")
	set_missing("^(SAS|SOUTH ASIAN|ASIAN|INDIAN|PAKISTANI|BANGLADESHI)", "SAS")
	set_missing("^(AMR|ADMIXED AMERICAN|LATIN|LATINO|HISPANIC|MIXED|OTHER|OTH|UNKNOWN|UNCLASS)", "OTH")
	out[z %in% c("", "NA", "NAN", "NULL", "PREFER NOT TO ANSWER", "DO NOT KNOW", "-1", "-3")] <- NA_character_
	out
}

find_ethnicity_column <- function(d, requested = "auto") {
	if (!identical(tolower(requested), "auto")) {
		if (!requested %in% names(d)) stop("Requested ethnicity column is absent: ", requested, call. = FALSE)
		return(requested)
	}
	preferred <- c("ethnicity", "ethnic.c", "ethnic", "self_report_ancestry", "self_report_ethnicity",
					"p21000", "p21000_i0", "p21000_a1", "f21000_0_0", "field21000")
	regex_hits <- grep("(^|[._])ethnic|21000", names(d), value = TRUE, ignore.case = TRUE)
	candidates <- unique(c(preferred[preferred %in% names(d)], regex_hits))
	if (!length(candidates)) return(NA_character_)
	score <- vapply(candidates, function(v) sum(!is.na(map_ygb_ethnicity(d[[v]]))), numeric(1))
	candidates[which.max(score)]
}

row_euclidean <- function(X, centers) {
	X <- as.matrix(X); centers <- as.matrix(centers)
	out <- vapply(seq_len(nrow(centers)), function(j) sqrt(rowSums(sweep(X, 2L, centers[j, ], FUN = "-") ^ 2)), numeric(nrow(X)))
	if (is.null(dim(out))) out <- matrix(out, ncol = nrow(centers))
	colnames(out) <- rownames(centers)
	out
}

geometry_posterior <- function(dist_mat, anchors = NULL) {
	powers <- seq(1, 20, by = 0.5)
	chosen <- 4
	if (!is.null(anchors) && nrow(anchors)) {
		quality <- vapply(powers, function(p) {
			inv <- 1 / pmax(dist_mat[anchors$row_id, , drop = FALSE], sqrt(.Machine$double.eps)) ^ p
			pr <- inv / rowSums(inv)
			true_j <- match(anchors$group, colnames(pr))
			true_p <- pr[cbind(seq_len(nrow(pr)), true_j)]
			abs(unname(quantile(true_p, 0.05, na.rm = TRUE)) - 0.90)
		}, numeric(1))
		chosen <- powers[which.min(quality)]
	}
	inv <- 1 / pmax(dist_mat, sqrt(.Machine$double.eps)) ^ chosen
	pr <- inv / rowSums(inv)
	list(posterior = pr, power = chosen)
}

message("Reading phenotype and automatically locating YGB self-reported ethnicity ...")
phe0 <- readRDS(phe_file)
if (!"eid" %in% names(phe0)) stop("Phenotype RDS lacks eid", call. = FALSE)
ethnicity_col <- find_ethnicity_column(phe0, ethnicity_requested)
if (is.na(ethnicity_col)) {
	message("No usable ethnicity column was found; ancestry will use a geometry-only fallback.")
	phe <- data.table(eid = as.character(phe0$eid), self_report_ancestry = NA_character_)
} else {
	message("Using self-reported ethnicity column: ", ethnicity_col)
	phe <- data.table(eid = as.character(phe0$eid), self_report_ancestry = map_ygb_ethnicity(phe0[[ethnicity_col]]))
}
if (anyDuplicated(phe$eid)) stop("Duplicate eid in phenotype RDS", call. = FALSE)
rm(phe0); invisible(gc())

message("Reading projected PCs and released 1KG centers ...")
pca <- fread(pca_file, showProgress = FALSE)
id_col <- intersect(c("IID", "#IID", "eid"), names(pca))[1L]
if (length(id_col) != 1L || is.na(id_col)) stop("PCA file needs IID/#IID/eid", call. = FALSE)
setnames(pca, id_col, "eid"); pca[, eid := as.character(eid)]
pc_cols <- paste0("PC", seq_len(n_pc)); dist_pc_cols <- paste0("PC", seq_len(distance_n_pc))
if (!all(pc_cols %in% names(pca))) stop("PCA file lacks: ", paste(setdiff(pc_cols, names(pca)), collapse = ", "), call. = FALSE)
if (anyDuplicated(pca$eid)) stop("Duplicate eid in PCA file", call. = FALSE)

med <- fread(med_file, showProgress = FALSE)
pop_col <- names(med)[1L]
if (!all(dist_pc_cols %in% names(med))) stop("Median file lacks distance PCs", call. = FALSE)
med[, (pop_col) := toupper(as.character(get(pop_col)))]
if (!all(POP4 %in% med[[pop_col]])) stop("Median file must contain AFR,EAS,EUR,SAS", call. = FALSE)
centers <- as.matrix(med[match(POP4, get(pop_col)), ..dist_pc_cols]); storage.mode(centers) <- "double"; rownames(centers) <- POP4

dat <- merge(pca[, c("eid", pc_cols), with = FALSE], phe, by = "eid", all.x = TRUE, sort = FALSE)
pc_dist <- as.matrix(dat[, ..dist_pc_cols]); storage.mode(pc_dist) <- "double"
dist_mat <- row_euclidean(pc_dist, centers)
nearest_j <- max.col( - dist_mat, ties.method = "first")
nearest <- POP4[nearest_j]
sorted_dist <- t(apply(dist_mat, 1L, sort, partial = 1:2))
nearest_distance <- dist_mat[cbind(seq_len(nrow(dist_mat)), nearest_j)]
second_distance <- sorted_dist[, 2L]
margin <- second_distance - nearest_distance
margin_ratio <- margin / pmax(second_distance, sqrt(.Machine$double.eps))

dat[, `:=`(nearest_1kg = nearest, nearest_1kg_distance = nearest_distance,
					 second_minus_first_distance = margin, relative_distance_margin = margin_ratio, row_id = .I)]

anchor_candidates <- dat[self_report_ancestry %chin% POP4 & self_report_ancestry == nearest_1kg & is.finite(relative_distance_margin),
				.(row_id, group = self_report_ancestry, relative_distance_margin)]
anchors <- rbindlist(lapply(POP4, function(g) {
	z <- anchor_candidates[group == g]
	if (!nrow(z)) return(z)
	cut <- unname(quantile(z$relative_distance_margin, anchor_margin_quantile, na.rm = TRUE))
	keep <- z[relative_distance_margin >= cut]
	if (nrow(keep) < 200L) keep <- z
	keep
}), use.names = TRUE)
anchor_counts_initial <- anchors[, .(available = .N), by = group]

classifier_method <- "geometry_only"
validation_confusion <- data.table()
validation_accuracy <- NA_real_
posterior <- NULL
model_note <- "No self-report anchors were available."

can_lda <- nrow(anchor_counts_initial) == 4L && min(anchor_counts_initial$available) >= 200L && requireNamespace("MASS", quietly = TRUE)
if (can_lda) {
	balanced_n <- min(anchor_max, min(anchor_counts_initial$available))
	balanced <- rbindlist(lapply(POP4, function(g) {
		z <- anchors[group == g]
		z[sample.int(nrow(z), balanced_n)]
	}))
	balanced[, fold_test := FALSE]
	balanced[, fold_test := seq_len(.N) <= max(50L, floor(.N * 0.2)), by = group]
	# Shuffle the test designation independently within group.
	balanced[, fold_test := sample(fold_test), by = group]
	# Use explicit predicates for compatibility with data.table >= 1.17, where a
	# lone symbol in i is resolved in calling scope instead of as a DT column.
	train_ids <- balanced[fold_test == FALSE, row_id]
	test_ids <- balanced[fold_test == TRUE, row_id]

	Xtrain <- as.matrix(dat[train_ids, ..pc_cols]); storage.mode(Xtrain) <- "double"
	mu <- colMeans(Xtrain); ss <- apply(Xtrain, 2L, sd)
	keep_pc <- is.finite(ss) & ss > 0
	Xtrain <- sweep(sweep(Xtrain[, keep_pc, drop = FALSE], 2L, mu[keep_pc], "-"), 2L, ss[keep_pc], "/")
	ytrain <- factor(dat$self_report_ancestry[train_ids], levels = POP4)
	fit0 <- tryCatch(MASS::lda(x = Xtrain, grouping = ytrain, prior = rep(0.25, 4), tol = 1e-8), error = function(e) e)

	if (!inherits(fit0, "error")) {
		Xtest <- as.matrix(dat[test_ids, ..pc_cols]); storage.mode(Xtest) <- "double"
		Xtest <- sweep(sweep(Xtest[, keep_pc, drop = FALSE], 2L, mu[keep_pc], "-"), 2L, ss[keep_pc], "/")
		pred_test <- predict(fit0, Xtest)
		validation_confusion <- data.table(truth = dat$self_report_ancestry[test_ids], predicted = as.character(pred_test$class))[, .N, by = .(truth, predicted)]
		validation_accuracy <- mean(as.character(pred_test$class) == dat$self_report_ancestry[test_ids])

		# Refit on all balanced anchors, then predict the entire cohort.
		all_ids <- balanced$row_id
		Xall_train <- as.matrix(dat[all_ids, ..pc_cols]); storage.mode(Xall_train) <- "double"
		mu <- colMeans(Xall_train); ss <- apply(Xall_train, 2L, sd); keep_pc <- is.finite(ss) & ss > 0
		Xall_train <- sweep(sweep(Xall_train[, keep_pc, drop = FALSE], 2L, mu[keep_pc], "-"), 2L, ss[keep_pc], "/")
		yall <- factor(dat$self_report_ancestry[all_ids], levels = POP4)
		fit <- tryCatch(MASS::lda(x = Xall_train, grouping = yall, prior = rep(0.25, 4), tol = 1e-8), error = function(e) e)
		if (!inherits(fit, "error")) {
			Xall <- as.matrix(dat[, ..pc_cols]); storage.mode(Xall) <- "double"
			Xall <- sweep(sweep(Xall[, keep_pc, drop = FALSE], 2L, mu[keep_pc], "-"), 2L, ss[keep_pc], "/")
			posterior <- predict(fit, Xall)$posterior
			posterior <- posterior[, POP4, drop = FALSE]
			classifier_method <- "balanced_LDA_from_self_report_and_1KG_concordant_anchors"
			model_note <- paste0("Balanced anchors per group=", balanced_n, "; holdout accuracy=", sprintf("%.4f", validation_accuracy),
							"; PCs=", paste(pc_cols[keep_pc], collapse = ","))
		}
	} else {
		model_note <- paste0("LDA failed: ", conditionMessage(fit0))
	}
}

if (is.null(posterior)) {
	if (!allow_geometry_fallback) stop("Automatic ancestry model could not be trained and geometry fallback is disabled", call. = FALSE)
	gp <- geometry_posterior(dist_mat, if (nrow(anchors)) anchors else NULL)
	posterior <- gp$posterior[, POP4, drop = FALSE]
	classifier_method <- paste0("1KG_center_inverse_distance_power_", gp$power)
	model_note <- paste0(model_note, " Geometry-only fallback used.")
}

pred_j <- max.col(posterior, ties.method = "first")
pred_core <- POP4[pred_j]
max_prob <- posterior[cbind(seq_len(nrow(posterior)), pred_j)]
genetic_ancestry <- ifelse(max_prob >= prob_threshold, pred_core, "OTH")

out <- data.table(
	eid = dat$eid,
	genetic_ancestry = genetic_ancestry,
	ancestry_probability = max_prob,
	predicted_core_ancestry = pred_core,
	self_report_ancestry = dat$self_report_ancestry,
	nearest_1kg = dat$nearest_1kg,
	nearest_1kg_distance = dat$nearest_1kg_distance,
	second_minus_first_distance = dat$second_minus_first_distance,
	relative_distance_margin = dat$relative_distance_margin,
	classifier_method = classifier_method
)
for (g in POP4) out[, (paste0("prob_", g)) := posterior[, g]]
out[, ancestry_self_report_match := genetic_ancestry == self_report_ancestry]
out[, fine_tune_eligible := genetic_ancestry %chin% POP4 & ancestry_probability >= fine_prob_threshold &
				!is.na(self_report_ancestry) & genetic_ancestry == self_report_ancestry]
if (anyDuplicated(out$eid)) stop("Internal duplicate output IDs", call. = FALSE)
fwrite(out, out_file, sep = "\t", quote = FALSE)

counts <- out[, .(N = .N, percent = 100 * .N / nrow(out), mean_probability = mean(ancestry_probability),
					median_probability = median(ancestry_probability), self_report_available = sum(!is.na(self_report_ancestry)),
					self_report_match = sum(ancestry_self_report_match, na.rm = TRUE), fine_tune_eligible = sum(fine_tune_eligible)),
				by = genetic_ancestry]
counts[, order := match(genetic_ancestry, c(POP4, "OTH"))]; setorder(counts, order); counts[, order := NULL]
self_confusion <- out[!is.na(self_report_ancestry), .N, by = .(self_report_ancestry, genetic_ancestry)]
nearest_confusion <- out[, .N, by = .(nearest_1kg, genetic_ancestry)]
model_info <- data.table(
	item = c("method", "ethnicity_column", "probability_threshold", "fine_probability_threshold", "anchor_margin_quantile",
					 "anchor_max_per_group", "holdout_accuracy", "n_pc", "distance_n_pc", "note"),
	value = c(classifier_method, ifelse(is.na(ethnicity_col), "NONE", ethnicity_col), prob_threshold, fine_prob_threshold,
					anchor_margin_quantile, anchor_max, validation_accuracy, n_pc, distance_n_pc, model_note)
)

wb <- createWorkbook()
write_sheet <- function(name, x) {
	addWorksheet(wb, name)
	if (!nrow(x)) { writeData(wb, name, "No rows"); return(invisible(NULL)) }
	writeDataTable(wb, name, x, tableStyle = "TableStyleMedium2")
	freezePane(wb, name, firstRow = TRUE)
	setColWidths(wb, name, cols = seq_len(ncol(x)), widths = "auto")
}
write_sheet("Model", model_info)
write_sheet("Assigned_counts", counts)
write_sheet("Anchor_counts", anchor_counts_initial)
write_sheet("Holdout_confusion", validation_confusion)
write_sheet("Selfreport_confusion", self_confusion)
write_sheet("Nearest1KG_confusion", nearest_confusion)
saveWorkbook(wb, file.path(outdir, "ancestry.xlsx"), overwrite = TRUE)

plot_theme <- theme_bw(base_size = 11)
numeric_axes <- list(scale_x_continuous(minor_breaks = NULL), scale_y_continuous(minor_breaks = NULL))
p1 <- ggplot(counts, aes(genetic_ancestry, N)) + geom_col() +
	geom_text(aes(label = format(N, big.mark = ",")), vjust =  - 0.3, size = 3) +
	scale_y_continuous(minor_breaks = NULL, expand = expansion(mult = c(0, .12))) +
	labs(title = "A. Automatically assigned genetic ancestry", x = NULL, y = "Participants") + plot_theme

p2 <- ggplot(out, aes(genetic_ancestry, ancestry_probability)) + geom_boxplot(outlier.alpha = .08) +
	geom_hline(yintercept = prob_threshold, linetype = 2) +
	labs(title = "B. Assignment probability", subtitle = paste0("Dashed line: classification threshold ", prob_threshold), x = NULL, y = "Maximum posterior probability") + scale_y_continuous(minor_breaks = NULL) + plot_theme

heat <- copy(self_confusion)
if (nrow(heat)) heat[, pct := 100 * N / sum(N), by = self_report_ancestry]
p3 <- if (nrow(heat)) {
	ggplot(heat, aes(self_report_ancestry, genetic_ancestry, fill = pct)) + geom_tile() +
		geom_text(aes(label = sprintf("%.1f", pct)), size = 3) +
		labs(title = "C. Self-report versus automatic assignment", x = "Self-reported ancestry", y = "Automatic genetic ancestry", fill = "% within self-report") + plot_theme
} else {
	ggplot() + annotate("text", x = 0, y = 0, label = "No self-reported ethnicity column found") +
		labs(title = "C. Self-report versus automatic assignment") + theme_void()
}

set.seed(seed + 1L)
idx <- if (nrow(dat) > 50000L) sample.int(nrow(dat), 50000L) else seq_len(nrow(dat))
plot_pc <- data.table(PC1 = dat$PC1[idx], PC2 = dat$PC2[idx], group = genetic_ancestry[idx])
center_dt <- data.table(group = POP4, PC1 = centers[, "PC1"], PC2 = centers[, "PC2"])
p4 <- ggplot(plot_pc, aes(PC1, PC2, shape = group)) + geom_point(alpha = .15, size = .45) +
	geom_point(data = center_dt, aes(PC1, PC2), inherit.aes = FALSE, shape = 21, fill = "white", size = 3, stroke = 1) +
	geom_text(data = center_dt, aes(PC1, PC2, label = group), inherit.aes = FALSE, vjust =  - 1, fontface = "bold") +
	labs(title = "D. PC projection and assigned groups", subtitle = "Random sample of up to 50,000 participants", shape = NULL) + numeric_axes + plot_theme

fig <- (p1 | p2) / (p3 | p4) + plot_annotation(title = "Automatic UK Biobank ancestry construction")
ggsave(file.path(outdir, "ancestry.png"), fig, width = 14, height = 10, dpi = 220, bg = "white")

cat("Automatic ancestry file:", out_file, "\n")
cat("Classifier:", classifier_method, "\n")
cat("Self-reported ethnicity column:", ifelse(is.na(ethnicity_col), "NONE", ethnicity_col), "\n")
cat("Holdout accuracy:", validation_accuracy, "\n")
print(counts)

}

