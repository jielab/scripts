# GWAS-export rules shared by the pipeline and small synthetic regressions.
ygb_gwas_traits <- c("ad", "amr", "cvd_afib", "cvd_cad", "cvd_hfail",
    "cvd_pad", "depress", "dementia", "epilepsy", "mi", "ra", "sle2",
    "stroke", "stroke0", "stroke_i", "stroke_i_raw", "stroke_i_clinical",
    "stroke_ih", "stroke_sh", "stroke_o", "stroke_tia")
ygb_gwas_direct_traits <- c("bald", "bald12", "bald13", "bald14", "bmi", "height")

ygb_gwas_batch <- function(gen_batch) {
    value <- trimws(as.character(gen_batch))
    value[is.na(gen_batch) | value %in% c("", "NA")] <- NA_character_
    if (any(!is.na(value) & !grepl("^-?[0-9]+$", value)))
        stop("gen_batch must contain integer YGB genotyping batch codes", call. = FALSE)
    # Negative UK BiLEVE batch codes are valid. Missing values remain NA.
    factor(ifelse(is.na(value), NA_character_, paste0("b", value)))
}

ygb_gwas_events <- function(dat, end_date) {
    required <- c("gen_batch", paste0("PC", 1:10),
        paste0("fod_icd10_", ygb_gwas_traits), paste0("cnt_icd10_", ygb_gwas_traits))
    missing <- setdiff(required, names(dat))
    if (length(missing)) stop("Missing GWAS inputs: ", paste(missing, collapse = ", "),
        ". Rebuild the corresponding vip_phe/hla_pca/icd/merge stages first.", call. = FALSE)
    dat$batch <- ygb_gwas_batch(dat$gen_batch)
    for (trait in ygb_gwas_traits) {
        # Preserve the existing CVD definitions. New traits use their own
        # evidence counts, exactly as t2dm does, including undated diagnoses.
        domain <- if (trait %in% c("cvd_cad", "stroke_i", "stroke_i_clinical", "stroke_o"))
            "cvd" else paste0("cnt_icd10_", trait)
        dat <- t2e(dat, domain, paste0("fod_icd10_", trait), "birth_date",
            "date_attend", "date_lost", "date_death", end_date, trait, "year",
            include_r2e = FALSE)
    }
    dat
}

ygb_gwas_columns <- function(dat) {
    # Explicit trait selection prevents stale outcomes in all.rds leaking into GWAS.
    outcomes <- unlist(lapply(ygb_gwas_traits, function(trait)
        paste0(trait, c(".t2e", ".Yt2e"))), use.names = FALSE)
    # Case-insensitive alphabetical ordering keeps each disease's columns together.
    phenotypes <- c(ygb_gwas_direct_traits, outcomes,
        intersect(paste0(ygb_gwas_traits, ".adu"), names(dat)))
    phenotypes <- phenotypes[order(tolower(phenotypes), method = "radix")]
    dat %>% mutate(center = factor(center)) %>%
        dplyr::select(FID, IID, ethnic.c, center, batch, tdi, edu.sco, age, sex,
            drug.lipid, drug.dm, drug.htn, all_of(paste0("PC", 1:10)),
            all_of(phenotypes))
}
