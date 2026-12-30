source(file.path(Sys.getenv("FLT_CODE"),"runtime.R"))
library(data.table)
infile <- file.path(Sys.getenv("FLT_NATIVE"),"leadSNPs.txt")
outdir <- file.path(flt_root,"03phewas")
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
cache_dir <- file.path(Sys.getenv("FLT_TMP"),"phewas-records")
# Standardize Catalog trait names and count each LD region once per term or category.
classify_phewas <- function(d, dictionary) {
  text_or_na <- function(x) {
    x <- trimws(as.character(x))
    x[!nzchar(x) | is.na(x)] <- NA_character_
    x
  }
  key <- function(x) {
    # Catalog text is UTF-8 even when fread marks its encoding unknown.
    x <- iconv(as.character(x), from = "UTF-8", to = "UTF-8", sub = "byte")
    x <- tolower(gsub("[[:space:]]+", " ", trimws(x)))
    x <- gsub("[\u2010-\u2015]", "-", x)
    trimws(x)
  }
  raw <- copy(d)
  raw[, trait := trimws(as.character(trait))]
  if (anyNA(raw$trait) || any(!nzchar(raw$trait))) stop("Missing phenotype names.")
  if (!nrow(raw)) {
    for (col in c("canonical_trait", "trait_class", "classification_basis", "analysis_scope"))
      set(raw, j = col, value = character())
    set(raw, j = "input_trait", value = logical())
    return(raw)
  }
  traits <- unique(raw[, .(trait)])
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
                        n_raw_terms = uniqueN(trait), min_p = if (.N) min(p) else NA_real_),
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


# All inputs to this step are local records generated in the current run.
write_tsv <- function(x, name) {
  fwrite(x, file.path(outdir, name), sep = "\t", na = "", bom = TRUE)
}
raw_lead <- fread(infile)
stopifnot(all(c("rsID", "GenomicLocus", "chr", "pos", "p", "uniqID") %in% names(raw_lead)))
lead <- raw_lead[, .(pair = paste(Sys.getenv("FLT_PAIR_FLT"),Sys.getenv("FLT_PAIR_BRAIN"),sep="-"), locus = as.character(GenomicLocus), snp = rsID, chromosome = chr, pos = pos, uniqID = uniqID, p_placo = as.numeric(p))]
stopifnot(nrow(lead) > 0, !anyDuplicated(lead$snp), all(grepl("^rs[0-9]+$", lead$snp)), all(is.finite(lead$p_placo)))
query_snps <- sort(unique(lead$snp))

write_tsv(lead, "lead.tsv")
write_tsv(data.table(query_snp = query_snps), "query_snps.tsv")
message("本次 lead SNP 数量：", length(query_snps))

hits <- fread(file.path(cache_dir,"records.tsv"), sep="\t", colClasses="character", encoding="UTF-8")
coverage <- fread(file.path(cache_dir,"coverage.tsv"), sep="\t", colClasses="character", encoding="UTF-8")
hits[, p := as.numeric(p)]
coverage[, records_returned := as.integer(records_returned)]
stopifnot(all(hits$source == "GWASCatalog"), all(hits$query_snp %chin% query_snps),
          all(is.finite(hits$p) & hits$p >= 0 & hits$p < 1e-5),
          all(coverage$source == "GWASCatalog"), all(coverage$status == "complete"),
          !anyDuplicated(coverage$query_snp), setequal(coverage$query_snp, query_snps),
          all(coverage$records_returned == tabulate(match(hits$query_snp, coverage$query_snp), nrow(coverage))))
# Catalog reports a combined OR or BETA column without a uniform direction or scale.
# Preserve the study, PMID and sample description. Do not impute an effect or alleles.
result <- merge(lead, hits, by.x="snp", by.y="query_snp", allow.cartesian=TRUE)
setnames(result, "snp", "query_snp")
result[, lead_snp := query_snp]
result[, coordinate_build := rep("GRCh37_EUR", .N)]
result <- classify_phewas(result, file.path(Sys.getenv("FLT_CONFIG"), "phenotype_dictionary.tsv"))
summarise_phewas(result, write_tsv)
write_tsv(coverage, "source_coverage.tsv")
write_tsv(result, "lead_phewas_results.tsv")
writeLines(c("GWAS Catalog only. Exact lead rsIDs from SNPS and SNP_ID_CURRENT at P < 1e-5.",
             "Coordinates refer to the local GRCh37 EUR LD panel. Multi-SNP interaction rows are excluded.",
             "Phenotype and category summaries count distinct LD loci. No external API was queried.",
             paste("Lead rsIDs:", nrow(coverage)), paste("Association records:", nrow(result))),
           file.path(outdir, "run_notes.txt"))
message("GWAS Catalog lead rsIDs = ", nrow(coverage), ", association records = ", nrow(result))
