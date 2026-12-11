source(file.path(Sys.getenv("FLT_CODE"),"runtime.R"))
library(data.table)
infile <- file.path(Sys.getenv("FLT_NATIVE"),"leadSNPs.txt")
outdir <- file.path(flt_root,"03phewas")
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
cache_dir <- file.path(Sys.getenv("FLT_TMP"),"phewas-records")
p_limit <- 1e-5
# 表型标准化、分类及汇总：仅在分析阶段执行。
# Match the same phenotype across sources, and count each local LD region once per term/category.
# Source with data.table loaded. Keep source-specific phenotype labels and study IDs.
classify_phewas <- function(d, dictionary) {
  text_or_na <- function(x) {
    x <- trimws(as.character(x))
    x[!nzchar(x) | is.na(x)] <- NA_character_
    x
  }
  key <- function(x) {
    # Catalog/cache TSV text is UTF-8 even when fread marks its encoding unknown.
    x <- iconv(as.character(x), from = "UTF-8", to = "UTF-8", sub = "byte")
    x <- tolower(gsub("[[:space:]]+", " ", trimws(x)))
    x <- gsub("[\u2010-\u2015]", "-", x)
    trimws(x)
  }
  column <- function(x, col) {
    if (col %in% names(x)) as.character(x[[col]]) else rep(NA_character_, nrow(x))
  }
  raw <- copy(d)
  if (!"legacy_trait_class" %in% names(raw)) raw[, legacy_trait_class := column(d, "trait_class")]
  raw[, atlas_domain := column(d, "atlas_domain")]
  raw[, trait := trimws(as.character(trait))]
  if (anyNA(raw$trait) || any(!nzchar(raw$trait))) stop("Missing phenotype names.")
  one <- function(x) {
    x <- unique(na.omit(text_or_na(x)))
    if (length(x) == 1L) x else NA_character_
  }
  if (!nrow(raw)) {
    raw[, (c("canonical_trait", "trait_class", "classification_basis", "analysis_scope")) := character()]
    raw[, input_trait := logical()]
    return(raw)
  }
  traits <- raw[, .(legacy = one(legacy_trait_class), domain = one(atlas_domain)), by = trait]
  traits[, trait_key := key(trait)]
  # Strip only clear metadata wrappers. Preserve clinical definitions, contrasts,
  # side of the body, timepoints and measurement types in the phenotype name.
  suffix <- " [(](ygb data field [0-9_]+|firth correction|spa correction|saige|univariate|ma gwama|two-way meta|three-way meta|mtag)[)]$"
  previous <- NULL
  while (!identical(previous, traits$trait_key)) {
    previous <- traits$trait_key
    traits[, trait_key := sub(suffix, "", trait_key, perl = TRUE)]
  }
  traits[, trait_key := sub("^impedance measures *- *", "", trait_key)]
  traits[grepl("^non-cancer illness code[, ]*self-reported:", trait_key),
         trait_key := sub("^non-cancer illness code[, ]*self-reported: *", "self-reported ", trait_key)]
  traits[, canonical_key := trait_key]

  alias <- c(
    "Body mass index" = "^(bmi|body mass index( [(]bmi[)])?|adult bmi (sex-combined|females|males)|body mass index [(](female|male|sex-combined)[)])$",
    "Body weight" = "^(weight|body weight)$",
    "Standing height" = "^(height|standing height)$",
    "Body fat percentage" = "^((whole )?body fat percentage|body fat percent)$",
    "Waist-to-hip ratio" = "^(waist[- ]hip ratio|waist-to-hip ratio|waist to hip ratio|whr)$",
    "Major depressive disorder" = "^(major depression|major depressive disorder|mdd)$",
    "Broad depression" = "^(broad depression|depression [(]broad[)])$",
    "Depressive symptoms" = "^depressive symptoms$",
    "Neuroticism" = "^(neuroticism( (sum )?score)?|neurociticism)$",
    "Mood swings" = "^(experiencing mood swings|mood swings( [(]mood[)])?)$",
    "Years of education" = "^(years of schooling|years of education|educational attainment [(]years of education[)])$",
    "College or university completion" = "^(educational attainment [(]college completion[)]|qualifications: college or university degree)$",
    "Glycated haemoglobin (HbA1c)" = "^(hba1c( levels?)?|glycated ha?emoglobin( hba1c)?( levels?)?)$",
    "HDL cholesterol" = "^(hdl cholesterol|high[- ]density[- ]lipoprotein cholesterol)( levels?)?$",
    "LDL cholesterol" = "^(ldl cholesterol|low[- ]density[- ]lipoprotein cholesterol)( levels?)?$",
    "Forced vital capacity (FVC)" = "^(fvc|forced vital capacity|lung function [(]fvc[)])$",
    "Age at first sexual intercourse" = "^age (at first|first had) sexual intercourse$",
    "Ever had prolonged loss of interest" = "^(depression - )?ever had prolonged loss of interest in normal activities$"
  )
  for (label in names(alias)) {
    ix <- grepl(alias[[label]], traits$trait_key, perl = TRUE)
    traits[ix, canonical_key := key(label)]
  }

  # Named rules use a shared vocabulary. Specific phenotypes outrank source labels.
  patterns <- c(
    "Composite / multivariate" = "pleiotropy|multivariate analysis|^multi-trait|^first pc of|\\bbipolar and major depression status\\b|^(adhd|bipolar disorder|schizophrenia|major depressive disorder) vs |\\basthma and major depressive disorder\\b|\\bbipolar disorder or major depressive disorder\\b",
    "Administrative / participation" = "^time to (complete round|answer)$|^duration (to entering value|of questionnaire|screen displayed)|^duration to first press|questionnaires? completed|participation in .*questionnaire|acceptance of an invitation|^main speciality|^methods of (admission|discharge)|^destinations on discharge|^operation code|^operative procedures|^number of operations|^interpolated year|^intended management of patient|^home location|^any icdmain",
    "Gene expression" = "^ensg[0-9]+([.][0-9]+)?$",
    "Brain imaging" = "^(idp_|aparc-|aseg_|amygnuclei_|hippsubfield_|ba-exvivo_|brainstem_|wg_[lr]h_|a2009s |rfmri)|^volume of (left|right) (medial|central) nucleus",
    "Sleep / circadian rhythm" = "\\binsomnia\\b|\\bchronotype\\b|\\bsleep (duration|length|timing|quality|apnoea|apnea)\\b|^morning person$|\\bnap(ping|s)?\\b",
    "Psychiatric / mental health" = "depress|neurotic|neurocit|well-being|mood swings|miserableness|feeling miserable|life satisfaction|positive affect|\\badhd\\b|\\bautism\\b|schizophren|\\bbipolar\\b|post-traumatic stress|prolonged loss of interest|\\bmanic\\b|substance use disorder|\\banxiety\\b|externalizing behavio",
    "Cognition" = "\\bintelligence\\b|cognitive (ability|performance|function)|^fi[0-9]+ *:|symbol digit|digits remembered|puzzles correctly|numeric path|correct(ly)? (identify )?matches|self-reported math ability",
    "Education / socioeconomic" = "education|schooling|school performance|math class|^qualifications:|college or university|household income|deprivation|year immigrated|length of time at current address",
    "Diet / food preference" = "\\bliking\\b|^vegetarianism$|^spread type:|^(coffee|tea|beef|lamb|pork|cereal|bread|vegetable|fruit|salt|cheese|fish|poultry|chicken|cooked vegetable|added salt|dried fruit|fresh fruit)s? (consumption|intake|type:)",
    "Body size / composition" = "body mass index|\\bbmi\\b|^(body )?weight$|^standing height$|^sitting height$|^height$|\\b(fat mass|fat percentage|fat-free mass|lean mass|predicted mass|body water mass|obesity|adiposity)\\b|\\bfat ratio\\b|\\b(waist|hip) circumference\\b|waist.to.hip ratio|^impedance of |^comparative body size",
    "Glycaemia / lipids / metabolites" = "diabet|hba1c|glycated ha?emoglobin|\\bcholesterol\\b|triglyceride|lipoprotein|hyperlipid|\\bglucose\\b|\\binsulin\\b|\\blinoleic acid\\b|\\btyrosine\\b|\\bleucine\\b|\\bmannose\\b|hydroxyvitamin d|hydroxybutyrate|apolipo|\\burate\\b|phosphatidylcholin|phosphoglycerid|\\bcholines\\b|basal metabolic rate",
    "Cardiovascular" = "hypertension|antihypertensive|arterial pressure|blood pressure|\\bangina\\b|coronary|myocardial infarction|heart failure|\\bvaricose veins\\b|\\bstroke\\b",
    "Blood cells / haematology" = "white blood cell|\\bleukocyte|lymphocyte|reticulocyte|erythrocyte|platelet|red (blood )?cell|neutrophil|eosinophil|granulocyte|basophil|ha?ematocrit|ha?emoglobin|ha?ematopoiesis|\\bferritin\\b|transferrin saturation",
    "Immune / inflammation" = "baff-r|cd16-cd56|\\bcd8 on|natural killer|sj(.|<u[+]00f6>)gren|\\bsicca syndrome|\\bsle\\b|lupus|sarcoidosis|connective tissue disorder|c-reactive protein|immunological or systemic disorder|epstein-barr virus.*antibody",
    "Respiratory" = "asthma|\\bcopd\\b|forced vital capacity|\\bfvc\\b|\\bfev1\\b|cough on most days|impaired spr[i]?ometry",
    "Reproduction" = "hysterectomy|contraceptive pill|menarche|menopause|first sexual intercourse|first (live )?birth|number of children|age of first facial hair",
    "Activity / lifestyle / environment" = "physical activity|sedentary|screen time|time spent watching|plays computer games|smoking|\\balcohol\\b|\\bair pollution\\b|driv(e|ing) faster|duration of walks|log acceleration|time spent using computer|mobile phone use|solarium|sunlamp|inhaled tobacco|workplace very cold",
    "Endocrine" = "thyrotoxic|thyroid|graves' disease|\\bigf[ -]?1\\b|sex hormone.binding globulin|\\bshbg\\b",
    "Renal / urinary" = "nephropathy|estimated glomerular filtration|\\bcreatinine\\b|urinary tract",
    "Neurological" = "myasthenia gravis|\\bmigraine\\b|\\bheadache syndromes\\b|parkinson|alzheimer|dementia|epilepsy",
    "Cancer" = "\\bcancer\\b|\\bcarcinoma\\b|\\bneoplasm\\b|\\badenocarcinoma\\b",
    "Musculoskeletal" = "fibromyalgia|dorsalgia|soft tissue disorders|bone mineral density|osteoarthritis|heel broadband ultrasound|disc herniation|injuries to the knee",
    "Other clinical phenotypes" = "corneal|\\bkeratitis\\b|short-sightedness|intra-ocular pressure|bullous disorder|\\bgout\\b|\\bhernia\\b|heel broadband ultrasound|fibromyalgia|dorsalgia|\\bfrailty index\\b|haemorrhoidal disease|lichen planus",
    "Proteins / molecular traits" = "measurement$|\\bneurofilament light chain|tensin-2|trypsin-3|beta-defensin|\\bcomplement c[24]\\b|beta-crystallin|kallikrein-8|plexin-b2|serotransferrin|neurexin|^otu[0-9_]+|abundance in stool"
  )
  traits[, `:=`(trait_class = NA_character_, classification_basis = NA_character_)]
  for (name in names(patterns)) {
    ix <- is.na(traits$trait_class) & grepl(patterns[[name]], traits$canonical_key, perl = TRUE)
    traits[ix, `:=`(trait_class = name, classification_basis = "phenotype_rule")]
  }

  # Existing labels and Atlas domains are fallback hints, never separate categories.
  legacy_map <- c(
    "Anthropometry / body composition" = "Body size / composition",
    "Psychiatric / psychological" = "Psychiatric / mental health",
    "Lipids / metabolism" = "Glycaemia / lipids / metabolites",
    "Blood cells" = "Blood cells / haematology", "Education / cognition" = "Cognition",
    "Food preference / intake" = "Diet / food preference", "Sleep" = "Sleep / circadian rhythm",
    "General health / healthcare" = "Other clinical phenotypes", "Neurological" = "Neurological",
    "Cancer" = "Cancer", "Endocrine" = "Endocrine",
    "Gastrointestinal / liver" = "Gastrointestinal / liver", "Kidney / urinary" = "Renal / urinary",
    "Musculoskeletal" = "Musculoskeletal", "Skin / pigmentation" = "Other clinical phenotypes",
    "Eye / hearing" = "Other clinical phenotypes", "Ageing / mortality" = "Other clinical phenotypes",
    "Cardiovascular" = "Cardiovascular", "Respiratory" = "Respiratory", "Reproduction" = "Reproduction",
    "Gene expression" = "Gene expression", "Molecular traits / proteins" = "Proteins / molecular traits",
    "Immune / inflammatory" = "Immune / inflammation", "Socioeconomic / social" = "Education / socioeconomic",
    "Smoking" = "Activity / lifestyle / environment", "Alcohol" = "Activity / lifestyle / environment",
    "Physical activity / sedentary behaviour" = "Activity / lifestyle / environment"
  )
  atlas_map <- c(
    Psychiatric = "Psychiatric / mental health", Cognitive = "Cognition",
    Activities = "Activity / lifestyle / environment", Environment = "Activity / lifestyle / environment",
    Environmental = "Activity / lifestyle / environment", Metabolic = "Glycaemia / lipids / metabolites",
    Nutritional = "Diet / food preference", Immunological = "Immune / inflammation",
    Respiratory = "Respiratory", Reproduction = "Reproduction", Cardiovascular = "Cardiovascular",
    `Social Interactions` = "Education / socioeconomic", `Body Structures` = "Body size / composition",
    Skeletal = "Musculoskeletal", Muscular = "Musculoskeletal",
    `Connective Tissue` = "Other clinical phenotypes", Gastrointestinal = "Gastrointestinal / liver",
    Dermatological = "Other clinical phenotypes", Neurological = "Neurological",
    Endocrine = "Endocrine", Mortality = "Other clinical phenotypes"
  )
  traits[, domain := fcoalesce(domain, fifelse(startsWith(legacy, "Atlas: "), sub("^Atlas: ", "", legacy), NA_character_))]
  traits[is.na(trait_class) & !is.na(legacy_map[legacy]),
         `:=`(trait_class = unname(legacy_map[legacy]), classification_basis = "legacy_class_crosswalk")]
  traits[is.na(trait_class) & !is.na(atlas_map[domain]),
         `:=`(trait_class = unname(atlas_map[domain]), classification_basis = "atlas_domain_crosswalk")]

  # Reuse the best resolved category for equivalent names; flag disagreements.
  traits[, priority := match(classification_basis, c("phenotype_rule", "legacy_class_crosswalk", "atlas_domain_crosswalk"))]
  best <- traits[!is.na(priority)][order(priority), {
    same_rank <- unique(trait_class[priority == priority[1L]])
    .(resolved = if (length(same_rank) == 1L) same_rank else NA_character_,
      basis = if (length(same_rank) == 1L) classification_basis[1L] else "category_conflict")
  }, by = canonical_key]
  traits[best, on = "canonical_key", `:=`(trait_class = i.resolved, classification_basis = i.basis)]
  display <- setNames(names(alias), key(names(alias)))
  traits[, canonical_trait := fcoalesce(unname(display[canonical_key]), canonical_key)]
  traits[, manual_class := FALSE]
  if (file.exists(dictionary)) {
    dict <- fread(dictionary, colClasses = "character", na.strings = c("", "NA"), encoding = "UTF-8")
    stopifnot(all(c("trait", "trait_class") %in% names(dict)))
    dict[, `:=`(trait = trimws(trait), trait_class = text_or_na(trait_class))]
    if (!"canonical_trait" %in% names(dict)) dict[, canonical_trait := NA_character_]
    dict[, canonical_trait := text_or_na(canonical_trait)]
    if (anyDuplicated(dict$trait)) stop("phenotype_dictionary.tsv contains duplicate trait names.")
    message("Manual dictionary: ", dictionary, "; rows: ", nrow(dict),
            "; matched raw terms: ", sum(dict$trait %chin% traits$trait))
    traits[dict, on = "trait", `:=`(
      canonical_trait = fcoalesce(i.canonical_trait, canonical_trait),
      trait_class = fcoalesce(i.trait_class, trait_class), manual_class = !is.na(i.trait_class),
      classification_basis = fifelse(!is.na(i.trait_class) | !is.na(i.canonical_trait),
                                     "manual_dictionary", classification_basis))]
  }
  traits[, canonical_key := key(canonical_trait)]
  # Manual decisions apply to all aliases of the same final concept. Different
  # classes assigned manually to one concept must be resolved in the dictionary.
  decisions <- traits[!is.na(trait_class), {
    manual <- unique(trait_class[manual_class])
    all_classes <- unique(trait_class)
    .(resolved = if (length(manual) == 1L) manual else if (length(all_classes) == 1L) all_classes else NA_character_,
      manual_conflict = length(manual) > 1L)
  }, by = canonical_key]
  if (any(decisions$manual_conflict)) stop("Conflicting manual classes assigned to one canonical trait.")
  traits[decisions, on = "canonical_key", `:=`(
    classification_basis = fifelse(is.na(i.resolved), "category_conflict",
      fifelse(is.na(trait_class) | trait_class != i.resolved, "canonical_trait_consensus", classification_basis)),
    trait_class = i.resolved)]
  # Use consistent spelling for all aliases of a concept.
  labels <- traits[order(classification_basis != "manual_dictionary", canonical_trait),
                   .(label = canonical_trait[1L]), by = canonical_key]
  traits[labels, on = "canonical_key", canonical_trait := i.label]
  traits[is.na(trait_class), trait_class := "Unclassified"]
  traits[is.na(classification_basis), classification_basis := "unclassified"]
  traits[, analysis_scope := fcase(
    trait_class == "Unclassified", "unclassified",
    trait_class == "Administrative / participation", "administrative",
    trait_class == "Composite / multivariate", "composite",
    trait_class %chin% c("Gene expression", "Proteins / molecular traits"), "molecular",
    default = "phenotype")]
  for (col in intersect(names(raw), c("canonical_trait", "canonical_key", "trait_class", "classification_basis", "analysis_scope", "input_trait")))
    raw[, (col) := NULL]
  raw <- merge(raw, traits[, .(trait, canonical_trait, trait_class, classification_basis, analysis_scope)],
               by = "trait", all.x = TRUE, sort = FALSE)
  raw[, input_trait := key(canonical_trait) %chin% key(c(Sys.getenv("FLT_FOOD_LABEL"),
      paste(Sys.getenv("FLT_FOOD_LABEL"),"liking"),Sys.getenv("FLT_OUTCOME_LABEL")))]
  raw
}

summarise_phewas <- function(d, write_tsv) {
  trait_counts <- d[, .(n_records = .N, n_leads = uniqueN(lead_snp),
                        n_loci = uniqueN(locus), n_sources = uniqueN(source),
                        n_raw_terms = uniqueN(trait), min_p = min(p)),
                    by = .(pair, canonical_trait, trait_class, analysis_scope, input_trait)]
  class_counts <- d[, .(n_records = .N, n_leads = uniqueN(lead_snp),
                        n_loci = uniqueN(locus), n_traits = uniqueN(canonical_trait),
                        n_sources = uniqueN(source)),
                    by = .(pair, trait_class, analysis_scope)]
  audit <- d[, .(n_records = .N, n_raw_terms = uniqueN(trait),
                 n_canonical_traits = uniqueN(canonical_trait), n_loci = uniqueN(locus)),
             by = .(pair, source, analysis_scope)]
  write_tsv(trait_counts[order(pair, -n_loci, canonical_trait)], "trait_counts.tsv")
  write_tsv(class_counts[order(pair, -n_loci, trait_class)], "trait_class_locus_counts.tsv")
  write_tsv(audit, "classification_summary.tsv")
  write_tsv(d[analysis_scope == "unclassified",
             .(n_loci = uniqueN(locus), n_records = .N, sources = paste(sort(unique(source)), collapse = ";")),
             by = .(trait, canonical_trait, classification_basis)][order(-n_loci, -n_records, trait)],
            "classification_needs_review.tsv")
  write_tsv(unique(d[, .(trait, canonical_trait, trait_class, classification_basis, analysis_scope)]),
            "phenotype_classification_auto.tsv")
  invisible(list(traits = trait_counts, classes = class_counts))
}


# 2. 辅助函数：三种来源统一成相同列，缓存只承认成功完成的查询。
num <- function(x) suppressWarnings(as.numeric(x))
# 主结果独立保存，中间查询/导入核查表集中保存，减少零散文件。
run_audit <- list()
main_tables <- c("query_snps.tsv", "lead_phewas_results.tsv", "source_coverage.tsv", "phenotype_classification_auto.tsv",
                 "classification_needs_review.tsv", "classification_summary.tsv", "trait_counts.tsv", "trait_class_locus_counts.tsv")
write_tsv <- function(x, name) {
  if (name %in% main_tables || name == "phenotype_dictionary.tsv")
    fwrite(x, file.path(outdir, name), sep="\t", na="", bom=TRUE)
  else run_audit[[name]] <<- copy(x)
}
init_tsv <- function(x, name) if (!file.exists(file.path(outdir, name))) write_tsv(x, name)
field <- function(d, ...) {
  nm <- intersect(c(...), names(d))
  if (length(nm)) d[[nm[1]]] else rep(NA_character_, nrow(d))
}
empty_hits <- function() data.table(query_snp = character(), source = character(),
  study_id = character(), trait = character(), p = double(), beta = double(),
  se = double(), n = character(), ea = character(), nea = character(), record_id = character())
normalise <- function(d, source, expected_snp = NULL) {
  d <- as.data.table(d)
  if (!nrow(d)) return(empty_hits())
  h <- data.table(query_snp = as.character(field(d, "query_snp", "rsid", "SNP", "variant")),
    source = source, study_id = as.character(field(d, "study_id", "id", "STUDY ACCESSION")),
    trait = as.character(field(d, "trait", "DISEASE/TRAIT")), p = num(field(d, "p", "P-VALUE")),
    beta = num(field(d, "beta")), se = num(field(d, "se")),
    n = as.character(field(d, "n", "sample_size", "INITIAL SAMPLE SIZE")),
    ea = as.character(field(d, "ea", "effect_allele")),
    nea = as.character(field(d, "nea", "other_allele")),
    record_id = as.character(field(d, "record_id", "study_id", "id")))
  if (anyNA(h$query_snp) || any(!grepl("^rs[0-9]+$", h$query_snp)) ||
      any(!is.finite(h$p) | h$p < 0 | h$p > 1) || anyNA(h$trait) || any(!nzchar(h$trait)))
    stop(source, "：返回数据缺少有效 SNP、表型或 P 值。")
  if (!is.null(expected_snp) && any(h$query_snp != expected_snp)) stop("查询 SNP 与返回 SNP 不一致。")
  unique(h[p < p_limit])
}
raw_lead <- fread(infile)
stopifnot(all(c("rsID", "GenomicLocus", "chr", "pos", "p", "uniqID") %in% names(raw_lead)))
lead <- raw_lead[, .(pair = paste(Sys.getenv("FLT_PAIR_FLT"),Sys.getenv("FLT_PAIR_BRAIN"),sep="-"), locus = as.character(GenomicLocus), snp = rsID, chromosome = chr, pos = pos, uniqID = uniqID, p_placo = num(p))]
stopifnot(nrow(lead) > 0, !anyDuplicated(lead$snp), all(grepl("^rs[0-9]+$", lead$snp)), all(is.finite(lead$p_placo)))
query_snps <- sort(unique(lead$snp))

write_tsv(lead, "lead.tsv")
write_tsv(data.table(query_snp = query_snps), "query_snps.tsv")
message("本次 lead SNP 数量：", length(query_snps))

todo <- query_snps
tab <- file.path(Sys.getenv("FLT_REFERENCE_CACHE"),"catalog.tsv")
  hdr <- names(fread(tab, nrows = 0)); required <- c("SNPS", "P-VALUE", "DISEASE/TRAIT", "STUDY ACCESSION")
  stopifnot(all(required %in% hdr))
  d <- fread(tab, select = intersect(c(required, "INITIAL SAMPLE SIZE", "SNP_ID_CURRENT"), hdr), colClasses = "character")
  d[, `:=`(p = num(`P-VALUE`), record_id = paste0("catalog_row_", seq_len(.N)))]
  d <- d[is.finite(p) & p >= 0 & p < p_limit & !grepl("\\s[xX]\\s", SNPS)]
  current_id <- as.character(field(d, "SNP_ID_CURRENT"))
  current_id <- ifelse(grepl("^[0-9]+$", current_id), paste0("rs", current_id), current_id)
  keep <- grepl(paste0("\\b(", paste(todo, collapse = "|"), ")\\b"), d$SNPS) | current_id %chin% todo
  d <- d[keep]; current_id <- current_id[keep]
  ids <- Map(function(a, b) intersect(unique(c(a, b)), todo), regmatches(d$SNPS, gregexpr("rs[0-9]+", d$SNPS)), current_id)
  ix <- data.table(query_snp = as.character(unlist(ids)), row_id = rep(seq_len(nrow(d)), lengths(ids)))
  h <- if (nrow(ix)) normalise(cbind(ix[, .(query_snp)], d[ix$row_id]), "GWASCatalog") else empty_hits()
raw <- fread(file.path(cache_dir,"records.tsv"),colClasses="character")
raw[,p:=as.numeric(p)]
for (col in c("beta","se")) set(raw,j=col,value=as.numeric(raw[[col]]))
hits <- unique(rbindlist(list(h,raw),fill=TRUE))
coverage <- rbindlist(list(fread(file.path(cache_dir,"coverage.tsv")),
     data.table(query_snp=query_snps,source="GWASCatalog",status="complete",database_status="local full catalog")),fill=TRUE)
result <- merge(lead,hits,by.x="snp",by.y="query_snp",allow.cartesian=TRUE)
setnames(result,"snp","query_snp")
result[, `:=`(lead_snp=query_snp,is_fallback=FALSE,coordinate_build="GRCh37_EUR")]
decisions <- lead[,.(pair,locus,lead_snp=snp,query_snp=snp,decision=ifelse(snp %in% hits$query_snp,"hits_in_available_sources","no_hits_in_available_sources"))]
result <- classify_phewas(result, file.path(Sys.getenv("FLT_CONFIG"), "phenotype_dictionary.tsv"))
summarise_phewas(result, write_tsv)
write_tsv(coverage, "source_coverage.tsv")
write_tsv(decisions, "representative_decisions.tsv")
write_tsv(hits, "current_all_sources.tsv")
write_tsv(result, "lead_phewas_results.tsv")
writeLines(c(paste("Report:", Sys.time()), paste("All-source complete SNPs:", coverage[,all(status=="complete"),by=query_snp][,sum(V1)], "/", length(query_snps)),
  "Lead SNPs only. Coordinates are local LD GRCh37; queries use rsID. Effects remain source-reported.",
  "Association records are retained by source. Phenotype and category summaries count distinct local LD loci."), file.path(outdir, "run_notes.txt"))
message("当前关联记录：", nrow(result), "；三来源全部完成：", coverage[,all(status=="complete"),by=query_snp][,sum(V1)], "/", length(query_snps))

saveRDS(run_audit, file.path(cache_dir, "run_audit.rds"))
message("输出目录：", normalizePath(outdir, winslash = "/"))
