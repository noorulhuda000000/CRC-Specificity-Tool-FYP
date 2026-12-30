
# Install only if needed
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

if (!requireNamespace("curatedMetagenomicData",
                      quietly = TRUE)) {
  BiocManager::install("curatedMetagenomicData")
}

# Load the package
library(curatedMetagenomicData)

# Load the metadata table
data("sampleMetadata")

# Check its dimensions
dim(sampleMetadata)

# Inspect the column names
names(sampleMetadata)

# Look at the first few rows
head(sampleMetadata)

# View the full table in RStudio
View(sampleMetadata)




# Find metadata fields that might be relevant
grep(
  "disease|diagnos|condition|phenotype|health|case|control|cohort|study|body_site|country|age|sex|antibiotic|medication",
  names(sampleMetadata),
  ignore.case = TRUE,
  value = TRUE
)




# Number of samples per study
sort(table(sampleMetadata$study_name),
     decreasing = TRUE)

# Inspect the study names
sort(unique(sampleMetadata$study_name))

# Look for possible diagnosis-related columns
diagnosis_cols <- grep(
  "disease|diagnos|condition|phenotype|health|case|control",
  names(sampleMetadata),
  ignore.case = TRUE,
  value = TRUE
)

# Inspect the distinct values in each candidate column
for (col in diagnosis_cols) {
  cat("\n---", col, "---\n")
  print(head(sort(table(sampleMetadata[[col]],
                        useNA = "ifany"),
                  decreasing = TRUE), 30))
}



library(dplyr)

# Example: inspect one study after choosing its name
study_name_to_check <- "AsnicarF_2017"

study_metadata <- sampleMetadata %>%
  filter(study_name == study_name_to_check)

# Missing values and completeness for every column
metadata_quality <- data.frame(
  field = names(study_metadata),
  total_samples = nrow(study_metadata),
  missing = sapply(study_metadata, function(x) {
    sum(is.na(x) | trimws(as.character(x)) == "")
  })
)

metadata_quality$complete_percent <-
  round(
    100 * (metadata_quality$total_samples -
             metadata_quality$missing) /
      metadata_quality$total_samples,
    1
  )

metadata_quality <- metadata_quality %>%
  arrange(desc(complete_percent))

View(metadata_quality)




# Replace with a real study name from your table
curatedMetagenomicData(
  pattern = "AsnicarF_2017",
  dryrun = TRUE
)



library(dplyr)

# How many samples are recorded for each study?
study_summary <- sampleMetadata %>%
  count(study_name, name = "total_samples",
        sort = TRUE)

print(study_summary, n = Inf)

# See the disease labels associated with each study
disease_by_study <- sampleMetadata %>%
  count(study_name, study_condition, disease,
        name = "sample_count", sort = TRUE)

View(disease_by_study)


library(curatedMetagenomicData)
data("sampleMetadata", package = "curatedMetagenomicData")
options(na.print = "NA")


library(dplyr)

# How many samples are recorded for each study?
study_summary <- sampleMetadata %>%
  count(study_name, name = "total_samples",
        sort = TRUE)

print(study_summary, n = Inf)

# See the disease labels associated with each study
disease_by_study <- sampleMetadata %>%
  count(study_name, study_condition, disease,
        name = "sample_count", sort = TRUE)

View(disease_by_study)

options(na.print = "NA")


library(dplyr)

# Count samples in each study
study_summary <- sampleMetadata %>%
  count(study_name, name = "total_samples",
        sort = TRUE)

View(study_summary)


disease_by_study <- sampleMetadata %>%
  count(study_name, study_condition, disease,
        name = "sample_count", sort = TRUE)

View(disease_by_study)



# ============================================================
# FYP: curatedMetagenomicData - Dataset Browsing and Inventory
# ============================================================

library(dplyr)

# 0. Check that the metadata is loaded
stopifnot(exists("sampleMetadata"))

meta <- as.data.frame(sampleMetadata)

# Make printing of missing values behave normally
options(na.print = "NA")

# 1. Check the dataset overview
overview <- data.frame(
  metric = c(
    "Total metadata rows",
    "Total metadata columns",
    "Unique studies",
    "Unique sample IDs",
    "Unique subject IDs"
  ),
  value = c(
    nrow(meta),
    ncol(meta),
    length(unique(na.omit(meta$study_name))),
    length(unique(na.omit(meta$sample_id))),
    length(unique(na.omit(meta$subject_id)))
  )
)

print(overview)
cat("Package version: ",
    as.character(packageVersion("curatedMetagenomicData")),
    "\n")

# 2. Count samples in each study
study_summary <- meta %>%
  count(study_name, name = "total_samples",
        sort = TRUE)

# 3. Build a combined searchable diagnosis text per sample
get_column <- function(column_name) {
  if (column_name %in% names(meta)) {
    x <- as.character(meta[[column_name]])
    x[is.na(x)] <- ""
    x
  } else {
    rep("", nrow(meta))
  }
}

condition <- get_column("study_condition")
disease <- get_column("disease")
subtype <- get_column("disease_subtype")

search_text <- paste(condition, disease, subtype, sep = " | ")

# 4. Define our six target disease groups
# Note: obesity may be recorded as BMI rather than diagnosis.
patterns <- c(
  CRC = "CRC|colorectal",
  IBD = "IBD|Crohn|ulcerative.colitis|undetermined_colitis",
  T2D = "(^|[^A-Za-z])T2D([^A-Za-z]|$)|type.2.diabet",
  Cirrhosis = "cirrhosis",
  RA = "rheumatoid.arthritis|(^|[^A-Za-z])RA([^A-Za-z]|$)",
  Obesity = "obes|BMI"
)

# 5. Create a disease inventory for every target
target_results <- lapply(names(patterns), function(target) {
  hits <- grepl(patterns[[target]], search_text,
                ignore.case = TRUE, perl = TRUE)
  
  matched <- meta[hits, , drop = FALSE]
  
  if (nrow(matched) == 0) {
    return(tibble::tibble(
      target_group = target,
      study_name = character(),
      matching_rows = integer(),
      unique_subjects = integer(),
      conditions = character(),
      disease_labels = character(),
      subtypes = character()
    ))
  }
  
  matched %>%
    group_by(study_name) %>%
    summarise(
      matching_rows = n(),
      unique_subjects = n_distinct(subject_id, na.rm = TRUE),
      conditions = paste(
        unique(na.omit(study_condition)),
        collapse = "; "
      ),
      disease_labels = paste(
        unique(na.omit(disease)),
        collapse = "; "
      ),
      subtypes = paste(
        unique(na.omit(disease_subtype)),
        collapse = "; "
      ),
      .groups = "drop"
    ) %>%
    mutate(target_group = target, .before = 1)
})

target_inventory <- bind_rows(target_results)
# 6. Add healthy/control counts and stool-site counts per study
study_details <- meta %>%
  group_by(study_name) %>%
  summarise(
    total_rows = n(),
    unique_subjects = n_distinct(subject_id, na.rm = TRUE),
    healthy_label_rows = sum(
      grepl("healthy", disease, ignore.case = TRUE) &
        !is.na(disease)
    ),
    control_condition_rows = sum(
      grepl("^control$", study_condition, ignore.case = TRUE) &
        !is.na(study_condition)
    ),
    stool_site_rows = if ("body_site" %in% names(meta)) {
      sum(grepl("stool|faeces|feces|faecal|fecal",
                body_site, ignore.case = TRUE),
          na.rm = TRUE)
    } else {
      NA_integer_
    },
    .groups = "drop"
  )

target_inventory <- target_inventory %>%
  left_join(study_details, by = "study_name") %>%
  arrange(target_group, desc(matching_rows))

# 7. Show all study/condition/disease combinations
disease_by_study <- meta %>%
  count(study_name, study_condition, disease,
        name = "sample_count", sort = TRUE)

# 8. Check availability of key metadata fields
key_fields <- c(
  "study_name", "sample_id", "subject_id",
  "body_site", "study_condition", "disease",
  "disease_subtype", "age_category", "gender",
  "country", "antibiotics_current_use",
  "sequencing_platform", "DNA_extraction_kit",
  "number_reads"
)

key_fields <- intersect(key_fields, names(meta))

metadata_quality <- data.frame(
  field = key_fields,
  total_rows = nrow(meta),
  missing = sapply(meta[key_fields], function(x) {
    sum(is.na(x) | trimws(as.character(x)) == "")
  })
)

metadata_quality$complete_percent <- round(
  100 * (metadata_quality$total_rows -
           metadata_quality$missing) /
    metadata_quality$total_rows,
  1
)

metadata_quality <- metadata_quality %>%
  arrange(complete_percent)

# 9. Check demographic and technical variation by study
fields_to_summarise <- intersect(
  c("study_name", "country", "body_site",
    "sequencing_platform", "DNA_extraction_kit"),
  names(meta)
)

study_characteristics <- meta %>%
  group_by(study_name) %>%
  summarise(
    across(
      all_of(setdiff(fields_to_summarise, "study_name")),
      ~ paste(unique(na.omit(as.character(.x))),
              collapse = "; ")
    ),
    .groups = "drop"
  )

# 10. Export the results
write.csv(overview, "01_dataset_overview.csv",
          row.names = FALSE)
write.csv(study_summary, "02_all_study_counts.csv",
          row.names = FALSE)
write.csv(target_inventory, "03_target_disease_inventory.csv",
          row.names = FALSE)
write.csv(disease_by_study, "04_disease_by_study.csv",
          row.names = FALSE)
write.csv(metadata_quality, "05_metadata_completeness.csv",
          row.names = FALSE)
write.csv(study_characteristics,
          "06_study_characteristics.csv",
          row.names = FALSE)

# 11. Display the key results
View(overview)
View(target_inventory)
View(metadata_quality)

cat("\nDONE: Six CSV files have been saved in:\n")
cat(getwd(), "\n")



grep(
  "obes|BMI|body.mass|body_weight",
  names(sampleMetadata),
  ignore.case = TRUE,
  value = TRUE
)








options(na.print = NULL)


# Resume script: re-creates the setup, then runs from the
# non-healthy controls table to the end (files 09 to 14).
# ============================================================
# FYP step 2: verify candidate studies from 03_target_disease_inventory
# Run after the first exploration script (sampleMetadata loaded).
# Outputs: 07_ to 13_ CSV files in the working directory.
# ============================================================

library(curatedMetagenomicData)
library(dplyr)
library(tidyr)

data("sampleMetadata", package = "curatedMetagenomicData")
meta <- as.data.frame(sampleMetadata)
options(na.print = NULL)  # reset: a custom na.print breaks printing tables with NA text

# ---- Candidate studies taken from your inventory ----------------
candidates <- c(
  # CRC
  "YachidaS_2019", "YuJ_2015", "WirbelJ_2018", "ZellerG_2014",
  "VogtmannE_2016", "FengQ_2015", "ThomasAM_2019_c", "ThomasAM_2018b",
  "GuptaA_2019", "ThomasAM_2018a", "HanniganGD_2017",
  # Cirrhosis
  "QinN_2014", "LoombaR_2017",
  # IBD
  "HMP_2019_ibdmdb", "VilaAV_2018", "HallAB_2017", "NielsenHB_2014",
  "LiJ_2014", "IjazUZ_2017", "IaniroG_2022",
  # RA / AS
  "ChengpingW_2017",
  # T2D
  "MetaCardis_2020_a", "QinJ_2012", "KarlssonFH_2013",
  "SankaranarayananK_2015", "HMP_2019_t2d"
)

cand <- meta %>% filter(study_name %in% candidates)
cat("Candidate rows found:", nrow(cand), "of", nrow(meta), "\n")
missing_studies <- setdiff(candidates, unique(meta$study_name))
if (length(missing_studies) > 0) {
  cat("WARNING, not found in sampleMetadata:",
      paste(missing_studies, collapse = ", "), "\n")
}


# What are the non-healthy "controls"?
nonhealthy_controls <- cand %>%
  filter(study_condition %in% "control", !(disease %in% "healthy")) %>%
  count(study_name, disease, name = "n") %>%
  arrange(study_name, desc(n))
write.csv(nonhealthy_controls, "09_nonhealthy_controls.csv",
          row.names = FALSE)
print(nonhealthy_controls, n = Inf)

# Rows labelled healthy but NOT study_condition == control
healthy_not_control <- cand %>%
  filter(!(study_condition %in% "control"), disease %in% "healthy") %>%
  count(study_name, study_condition, name = "n")
print(healthy_not_control, n = Inf)

# ---- 3. Repeated sampling per subject ---------------------------
subject_structure <- cand %>%
  group_by(study_name, subject_id) %>%
  summarise(n_samples = n(), .groups = "drop") %>%
  group_by(study_name) %>%
  summarise(
    subjects = n(),
    repeated_subjects = sum(n_samples > 1),
    max_samples_per_subject = max(n_samples),
    .groups = "drop"
  ) %>%
  arrange(desc(max_samples_per_subject))
write.csv(subject_structure, "10_subject_structure.csv",
          row.names = FALSE)
print(subject_structure, n = Inf)

# ---- 4. Covariate availability per candidate study --------------
cov_fields <- intersect(
  c("age", "age_category", "gender", "BMI", "country",
    "antibiotics_current_use", "sequencing_platform",
    "DNA_extraction_kit", "number_reads"),
  names(meta)
)
covariates <- cand %>%
  group_by(study_name) %>%
  summarise(
    n = n(),
    across(all_of(cov_fields),
           ~ round(100 * mean(!is.na(.x) & trimws(as.character(.x)) != ""), 1)),
    .groups = "drop"
  )
write.csv(covariates, "11_candidate_covariates_pct_complete.csv",
          row.names = FALSE)
print(covariates, n = Inf, width = Inf)

# ---- 5. Possible sample overlap between studies -----------------
# LiJ_2014 appears under both IBD and T2D, so check whether the same
# subject IDs occur in other candidate studies.
study_ids <- split(cand$subject_id, cand$study_name)
pairs <- combn(names(study_ids), 2, simplify = FALSE)
overlap <- bind_rows(lapply(pairs, function(p) {
  data.frame(study_a = p[1], study_b = p[2],
             shared_subject_ids = length(intersect(study_ids[[p[1]]],
                                                   study_ids[[p[2]]])))
})) %>% filter(shared_subject_ids > 0)
write.csv(overlap, "12_subject_id_overlap.csv", row.names = FALSE)
cat("\nStudy pairs sharing subject IDs:\n")
print(overlap)
# Note: matching IDs is strong evidence of reuse, but no match does
# not prove independence. Confirm LiJ_2014 against its paper.

# ---- 6. Scan ALL diseases for extra comparators -----------------
# Which study_condition values have at least 10 cases and 10 controls
# in the same stool study? Counts are rows, not subjects.
non_adult <- c("child", "newborn", "schoolage")
cond_counts <- meta %>%
  filter(grepl("stool", body_site, ignore.case = TRUE),
         !is.na(study_condition),
         !(age_category %in% non_adult)) %>%
  count(study_name, study_condition, name = "n")

ctrl <- cond_counts %>%
  filter(study_condition == "control") %>%
  select(study_name, n_control = n)

availability <- cond_counts %>%
  filter(study_condition != "control") %>%
  inner_join(ctrl, by = "study_name") %>%
  filter(n >= 10, n_control >= 10) %>%
  group_by(study_condition) %>%
  summarise(
    n_studies = n(),
    total_case_rows = sum(n),
    studies = paste(study_name, collapse = "; "),
    .groups = "drop"
  ) %>%
  arrange(desc(n_studies), desc(total_case_rows))
write.csv(availability, "13_disease_availability_scan.csv",
          row.names = FALSE)
print(availability, n = Inf)

# ---- 7. Obesity via BMI -----------------------------------------
if ("BMI" %in% names(meta)) {
  bmi_by_study <- meta %>%
    mutate(BMI = suppressWarnings(as.numeric(BMI))) %>%
    filter(!is.na(BMI),
           grepl("stool", body_site, ignore.case = TRUE),
           !(age_category %in% non_adult)) %>%
    group_by(study_name) %>%
    summarise(
      n_with_bmi = n(),
      n_obese_ge30 = sum(BMI >= 30),
      n_lean_18.5_to_25 = sum(BMI >= 18.5 & BMI < 25),
      .groups = "drop"
    ) %>%
    filter(n_obese_ge30 >= 10, n_lean_18.5_to_25 >= 10) %>%
    arrange(desc(n_obese_ge30))
  write.csv(bmi_by_study, "14_obesity_candidates_by_BMI.csv",
            row.names = FALSE)
  print(bmi_by_study, n = Inf)
} else {
  cat("\nNo column called BMI. Columns matching BMI/body mass:\n")
  print(grep("bmi|body.mass", names(meta), ignore.case = TRUE,
             value = TRUE))
}

cat("\nDONE. CSV files 07 to 14 saved in:\n", getwd(), "\n")






# Resume script: setup, then files 09 to 14.
# ============================================================
# FYP step 2: verify candidate studies from 03_target_disease_inventory
# Run after the first exploration script (sampleMetadata loaded).
# Outputs: 07_ to 13_ CSV files in the working directory.
# ============================================================

library(curatedMetagenomicData)
library(dplyr)
library(tidyr)

data("sampleMetadata", package = "curatedMetagenomicData")
meta <- as.data.frame(sampleMetadata)
# Safe table printer: tibble printing fails on this machine when a
# text column contains NA, so write tables to the console directly.
show <- function(x) {
  utils::write.table(as.data.frame(x), sep = " | ", quote = FALSE,
                     row.names = FALSE, na = "NA")
  cat("\n")
}

# ---- Candidate studies taken from your inventory ----------------
candidates <- c(
  # CRC
  "YachidaS_2019", "YuJ_2015", "WirbelJ_2018", "ZellerG_2014",
  "VogtmannE_2016", "FengQ_2015", "ThomasAM_2019_c", "ThomasAM_2018b",
  "GuptaA_2019", "ThomasAM_2018a", "HanniganGD_2017",
  # Cirrhosis
  "QinN_2014", "LoombaR_2017",
  # IBD
  "HMP_2019_ibdmdb", "VilaAV_2018", "HallAB_2017", "NielsenHB_2014",
  "LiJ_2014", "IjazUZ_2017", "IaniroG_2022",
  # RA / AS
  "ChengpingW_2017",
  # T2D
  "MetaCardis_2020_a", "QinJ_2012", "KarlssonFH_2013",
  "SankaranarayananK_2015", "HMP_2019_t2d"
)

cand <- meta %>% filter(study_name %in% candidates)
cat("Candidate rows found:", nrow(cand), "of", nrow(meta), "\n")
missing_studies <- setdiff(candidates, unique(meta$study_name))
if (length(missing_studies) > 0) {
  cat("WARNING, not found in sampleMetadata:",
      paste(missing_studies, collapse = ", "), "\n")
}


# What are the non-healthy "controls"?
nonhealthy_controls <- cand %>%
  filter(study_condition %in% "control", !(disease %in% "healthy")) %>%
  count(study_name, disease, name = "n") %>%
  arrange(study_name, desc(n))
write.csv(nonhealthy_controls, "09_nonhealthy_controls.csv",
          row.names = FALSE)
show(nonhealthy_controls)

# Rows labelled healthy but NOT study_condition == control
healthy_not_control <- cand %>%
  filter(!(study_condition %in% "control"), disease %in% "healthy") %>%
  count(study_name, study_condition, name = "n")
show(healthy_not_control)

# ---- 3. Repeated sampling per subject ---------------------------
subject_structure <- cand %>%
  group_by(study_name, subject_id) %>%
  summarise(n_samples = n(), .groups = "drop") %>%
  group_by(study_name) %>%
  summarise(
    subjects = n(),
    repeated_subjects = sum(n_samples > 1),
    max_samples_per_subject = max(n_samples),
    .groups = "drop"
  ) %>%
  arrange(desc(max_samples_per_subject))
write.csv(subject_structure, "10_subject_structure.csv",
          row.names = FALSE)
show(subject_structure)

# ---- 4. Covariate availability per candidate study --------------
cov_fields <- intersect(
  c("age", "age_category", "gender", "BMI", "country",
    "antibiotics_current_use", "sequencing_platform",
    "DNA_extraction_kit", "number_reads"),
  names(meta)
)
covariates <- cand %>%
  group_by(study_name) %>%
  summarise(
    n = n(),
    across(all_of(cov_fields),
           ~ round(100 * mean(!is.na(.x) & trimws(as.character(.x)) != ""), 1)),
    .groups = "drop"
  )
write.csv(covariates, "11_candidate_covariates_pct_complete.csv",
          row.names = FALSE)
show(covariates)

# ---- 5. Possible sample overlap between studies -----------------
# LiJ_2014 appears under both IBD and T2D, so check whether the same
# subject IDs occur in other candidate studies.
study_ids <- split(cand$subject_id, cand$study_name)
pairs <- combn(names(study_ids), 2, simplify = FALSE)
overlap <- bind_rows(lapply(pairs, function(p) {
  data.frame(study_a = p[1], study_b = p[2],
             shared_subject_ids = length(intersect(study_ids[[p[1]]],
                                                   study_ids[[p[2]]])))
})) %>% filter(shared_subject_ids > 0)
write.csv(overlap, "12_subject_id_overlap.csv", row.names = FALSE)
cat("\nStudy pairs sharing subject IDs:\n")
show(overlap)
# Note: matching IDs is strong evidence of reuse, but no match does
# not prove independence. Confirm LiJ_2014 against its paper.

# ---- 6. Scan ALL diseases for extra comparators -----------------
# Which study_condition values have at least 10 cases and 10 controls
# in the same stool study? Counts are rows, not subjects.
non_adult <- c("child", "newborn", "schoolage")
cond_counts <- meta %>%
  filter(grepl("stool", body_site, ignore.case = TRUE),
         !is.na(study_condition),
         !(age_category %in% non_adult)) %>%
  count(study_name, study_condition, name = "n")

ctrl <- cond_counts %>%
  filter(study_condition == "control") %>%
  select(study_name, n_control = n)

availability <- cond_counts %>%
  filter(study_condition != "control") %>%
  inner_join(ctrl, by = "study_name") %>%
  filter(n >= 10, n_control >= 10) %>%
  group_by(study_condition) %>%
  summarise(
    n_studies = n(),
    total_case_rows = sum(n),
    studies = paste(study_name, collapse = "; "),
    .groups = "drop"
  ) %>%
  arrange(desc(n_studies), desc(total_case_rows))
write.csv(availability, "13_disease_availability_scan.csv",
          row.names = FALSE)
show(availability)

# ---- 7. Obesity via BMI -----------------------------------------
if ("BMI" %in% names(meta)) {
  bmi_by_study <- meta %>%
    mutate(BMI = suppressWarnings(as.numeric(BMI))) %>%
    filter(!is.na(BMI),
           grepl("stool", body_site, ignore.case = TRUE),
           !(age_category %in% non_adult)) %>%
    group_by(study_name) %>%
    summarise(
      n_with_bmi = n(),
      n_obese_ge30 = sum(BMI >= 30),
      n_lean_18.5_to_25 = sum(BMI >= 18.5 & BMI < 25),
      .groups = "drop"
    ) %>%
    filter(n_obese_ge30 >= 10, n_lean_18.5_to_25 >= 10) %>%
    arrange(desc(n_obese_ge30))
  write.csv(bmi_by_study, "14_obesity_candidates_by_BMI.csv",
            row.names = FALSE)
  show(bmi_by_study)
} else {
  cat("\nNo column called BMI. Columns matching BMI/body mass:\n")
  print(grep("bmi|body.mass", names(meta), ignore.case = TRUE,
             value = TRUE))
}

cat("\nDONE. CSV files 07 to 14 saved in:\n", getwd(), "\n")







# ============================================================
# FYP step 3: subject-level counts, obesity check, age check
# Outputs: 15_ to 18_ CSV files in the working directory.
# ============================================================

library(curatedMetagenomicData)
library(dplyr)

data("sampleMetadata", package = "curatedMetagenomicData")
meta <- as.data.frame(sampleMetadata)

# Safe table printer (tibble printing failed earlier on NA text)
show <- function(x) {
  utils::write.table(as.data.frame(x), sep = " | ", quote = FALSE,
                     row.names = FALSE, na = "NA")
  cat("\n")
}

non_adult <- c("child", "newborn", "schoolage")

# One row per subject: adult, stool only. The first listed sample is
# kept, which is fine for counting; the real sample choice comes later.
one_per_subject <- meta %>%
  filter(grepl("stool", body_site, ignore.case = TRUE),
         !(age_category %in% non_adult)) %>%
  distinct(study_name, subject_id, .keep_all = TRUE)

cat("Adult stool subjects (one row each):", nrow(one_per_subject), "\n")

# ---- A. Cases and controls per study, counted as SUBJECTS --------
case_conditions <- c("CRC", "IBD", "T2D", "cirrhosis", "adenoma",
                     "IGT", "ACVD", "hypertension")

cases <- one_per_subject %>%
  filter(study_condition %in% case_conditions) %>%
  count(study_name, study_condition, name = "cases")

controls <- one_per_subject %>%
  filter(study_condition %in% "control") %>%
  count(study_name, name = "controls")

subject_counts <- cases %>%
  left_join(controls, by = "study_name") %>%
  mutate(controls = ifelse(is.na(controls), 0L, controls),
         usable = cases >= 10 & controls >= 10) %>%
  arrange(study_condition, desc(cases))
write.csv(subject_counts, "15_subject_level_counts.csv", row.names = FALSE)
cat("\n--- Cases and controls per study (subjects) ---\n")
show(subject_counts)

summary_by_condition <- subject_counts %>%
  filter(usable) %>%
  group_by(study_condition) %>%
  summarise(
    n_studies = n(),
    case_subjects = sum(cases),
    control_subjects = sum(controls),
    studies = paste(study_name, collapse = "; "),
    .groups = "drop"
  ) %>%
  arrange(desc(n_studies), desc(case_subjects))
write.csv(summary_by_condition, "16_summary_by_condition.csv",
          row.names = FALSE)
cat("\n--- Usable studies per condition (>= 10 cases, >= 10 controls) ---\n")
show(summary_by_condition)

# ---- B. Obesity among otherwise healthy people -------------------
# Restrict to controls / healthy-labelled adults so BMI is not mixed
# up with disease. Obese = BMI >= 30, lean = BMI 18.5 to < 25.
healthy_bmi <- one_per_subject %>%
  filter(study_condition %in% "control" | disease %in% "healthy") %>%
  mutate(BMI = suppressWarnings(as.numeric(BMI))) %>%
  filter(!is.na(BMI))

obesity <- healthy_bmi %>%
  group_by(study_name) %>%
  summarise(
    subjects_with_bmi = n(),
    obese_ge30 = sum(BMI >= 30),
    lean_18.5_to_25 = sum(BMI >= 18.5 & BMI < 25),
    countries = paste(unique(na.omit(country)), collapse = "; "),
    .groups = "drop"
  ) %>%
  filter(obese_ge30 >= 10, lean_18.5_to_25 >= 10) %>%
  arrange(desc(obese_ge30))
write.csv(obesity, "17_obesity_among_healthy.csv", row.names = FALSE)
cat("\n--- Obesity candidates (healthy/control adults only) ---\n")
show(obesity)

# What disease labels do the obese people in those studies carry?
obese_labels <- one_per_subject %>%
  mutate(BMI = suppressWarnings(as.numeric(BMI))) %>%
  filter(BMI >= 30, study_name %in% obesity$study_name) %>%
  count(study_name, study_condition, disease, name = "n") %>%
  arrange(study_name, desc(n))
write.csv(obese_labels, "17b_obese_subject_labels.csv", row.names = FALSE)
cat("\n--- Labels carried by obese subjects in those studies ---\n")
show(obese_labels)

# ---- C. Why did some IBD studies drop out of the earlier scan? ---
age_check <- meta %>%
  filter(study_name %in% c("IjazUZ_2017", "HMP_2019_ibdmdb",
                           "HallAB_2017", "NielsenHB_2014",
                           "LiJ_2014", "HMP_2019_t2d")) %>%
  count(study_name, age_category, study_condition, name = "n") %>%
  arrange(study_name, desc(n))
write.csv(age_check, "18_age_category_check.csv", row.names = FALSE)
cat("\n--- Age category by study and condition ---\n")
show(age_check)

cat("\nDONE. CSV files 15 to 18 saved in:\n", getwd(), "\n")







# ============================================================
# FYP step 4: subject-level recount with healthy-only controls
# Rules applied to every study:
#   stool samples only, adults only (no child/newborn/schoolage),
#   controls = study_condition "control" AND disease "healthy",
#   one sample per subject (the sample with the most reads).
# Outputs: 19_ to 21_ CSV files in the working directory.
# ============================================================

library(curatedMetagenomicData)
library(dplyr)

data("sampleMetadata", package = "curatedMetagenomicData")
meta <- as.data.frame(sampleMetadata)

# Safe table printer (tibble printing failed earlier on NA text)
show <- function(x) {
  utils::write.table(as.data.frame(x), sep = " | ", quote = FALSE,
                     row.names = FALSE, na = "NA")
  cat("\n")
}

num <- function(x) suppressWarnings(as.numeric(x))
meta$number_reads <- num(meta$number_reads)
meta$BMI_num <- if ("BMI" %in% names(meta)) num(meta$BMI) else NA_real_

non_adult <- c("child", "newborn", "schoolage")

base <- meta %>%
  filter(grepl("stool", body_site, ignore.case = TRUE),
         !(age_category %in% non_adult))

# ---- Which studies and which case label -------------------------
spec <- bind_rows(
  tibble(group = "CRC", case_cond = "CRC", status = "included",
         study_name = c("YachidaS_2019", "YuJ_2015", "WirbelJ_2018",
                        "ZellerG_2014", "VogtmannE_2016", "FengQ_2015",
                        "ThomasAM_2019_c", "ThomasAM_2018b", "GuptaA_2019",
                        "ThomasAM_2018a", "HanniganGD_2017")),
  tibble(group = "IBD", case_cond = "IBD", status = "included",
         study_name = c("HMP_2019_ibdmdb", "HallAB_2017", "NielsenHB_2014")),
  tibble(group = "IBD", case_cond = "IBD", status = "held_back",
         study_name = "LiJ_2014"),
  tibble(group = "T2D", case_cond = "T2D", status = "included",
         study_name = c("MetaCardis_2020_a", "QinJ_2012",
                        "KarlssonFH_2013", "SankaranarayananK_2015")),
  tibble(group = "T2D", case_cond = "T2D", status = "held_back",
         study_name = "LiJ_2014"),
  tibble(group = "cirrhosis", case_cond = "cirrhosis",
         status = "exploratory", study_name = "QinN_2014"),
  tibble(group = "ACVD", case_cond = "ACVD",
         status = "exploratory", study_name = "JieZ_2017"),
  tibble(group = "hypertension", case_cond = "hypertension",
         status = "exploratory", study_name = "LiJ_2017")
)

# ---- Pick cases and healthy controls, one sample per subject ----
pick <- function(study, case_cond) {
  base %>%
    filter(study_name == study) %>%
    mutate(role = case_when(
      study_condition %in% case_cond ~ "case",
      (study_condition %in% "control") & (disease %in% "healthy") ~ "control",
      TRUE ~ NA_character_
    )) %>%
    filter(!is.na(role)) %>%
    arrange(desc(number_reads)) %>%
    distinct(subject_id, .keep_all = TRUE)
}

selected_disease <- bind_rows(lapply(seq_len(nrow(spec)), function(i) {
  pick(spec$study_name[i], spec$case_cond[i]) %>%
    mutate(group = spec$group[i], status = spec$status[i])
}))

# ---- Obesity: BMI contrast among healthy adults ------------------
ob_studies <- c("ZeeviD_2015", "LeChatelierE_2013", "AsnicarF_2021",
                "LifeLinesDeep_2016", "KeohaneDM_2020")

selected_obesity <- base %>%
  filter(study_name %in% ob_studies,
         (study_condition %in% "control") & (disease %in% "healthy"),
         !is.na(BMI_num)) %>%
  mutate(role = case_when(
    BMI_num >= 30 ~ "case",
    BMI_num >= 18.5 & BMI_num < 25 ~ "control",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(role)) %>%
  arrange(desc(number_reads)) %>%
  distinct(study_name, subject_id, .keep_all = TRUE) %>%
  mutate(group = "obesity",
         status = ifelse(study_name == "KeohaneDM_2020",
                         "borderline", "included"))

selected <- bind_rows(selected_disease, selected_obesity)

# ---- Subject IDs that appear in more than one study -------------
dup_ids <- selected %>%
  distinct(study_name, subject_id) %>%
  count(subject_id) %>%
  filter(n > 1) %>%
  pull(subject_id)
selected <- selected %>%
  mutate(subject_in_other_study = subject_id %in% dup_ids)

# Rows labelled healthy but NOT study_condition "control" (inspect)
hnc <- base %>%
  filter(!(study_condition %in% "control"), disease %in% "healthy") %>%
  count(study_name, name = "healthy_not_control")

# ---- Final counts per study --------------------------------------
pure_labels <- c("CRC", "IBD", "T2D", "cirrhosis", "ACVD", "hypertension")

final_counts <- selected %>%
  group_by(group, study_name, status) %>%
  summarise(
    cases = sum(role == "case"),
    controls = sum(role == "control"),
    cases_with_comorbidity = if (group[1] == "obesity") NA_integer_ else
      sum(role == "case" & !(disease %in% pure_labels)),
    subjects_in_other_study = sum(subject_in_other_study),
    .groups = "drop"
  ) %>%
  left_join(hnc, by = "study_name") %>%
  mutate(healthy_not_control = ifelse(is.na(healthy_not_control), 0L,
                                      healthy_not_control),
         usable = cases >= 10 & controls >= 10) %>%
  arrange(group, desc(cases))
write.csv(final_counts, "19_final_subject_counts.csv", row.names = FALSE)
cat("\n--- Final counts per study (subjects) ---\n")
show(final_counts)

summary_final <- final_counts %>%
  filter(status != "held_back", usable) %>%
  group_by(group) %>%
  summarise(
    n_studies = n(),
    cases = sum(cases),
    controls = sum(controls),
    studies = paste(study_name, collapse = "; "),
    .groups = "drop"
  ) %>%
  arrange(desc(n_studies), desc(cases))
write.csv(summary_final, "20_final_summary_by_group.csv", row.names = FALSE)
cat("\n--- Usable studies per group (held-back studies excluded) ---\n")
show(summary_final)

# ---- The harmonised sample list (one row per subject) -----------
keep <- intersect(
  c("group", "status", "study_name", "sample_id", "subject_id", "role",
    "study_condition", "disease", "age", "age_category", "gender",
    "BMI_num", "country", "antibiotics_current_use", "number_reads",
    "sequencing_platform", "DNA_extraction_kit",
    "subject_in_other_study"),
  names(selected)
)
write.csv(selected[, keep], "21_selected_samples.csv", row.names = FALSE)
cat("Selected subjects:", nrow(selected), "\n")

cat("\nDONE. CSV files 19 to 21 saved in:\n", getwd(), "\n")


dir.create("C:/Users/hp/AppData/Local/R/cache/R/ExperimentHub",
           recursive = TRUE, showWarnings = FALSE)
crc_profile <- curatedMetagenomicData(
  pattern = "2021-10-14.YachidaS_2019.relative_abundance",
  dryrun = FALSE
)


ibd_profile <- curatedMetagenomicData(
  pattern = "2021-10-14.HMP_2019_ibdmdb.relative_abundance",
  dryrun = FALSE
)




# Check the structure of both downloaded results
class(crc_profile)
class(ibd_profile)

length(crc_profile)
length(ibd_profile)

names(crc_profile)
names(ibd_profile)




# Extract the first profile from each returned list
crc_data <- crc_profile[[1]]
ibd_data <- ibd_profile[[1]]

# Check their formats and dimensions
class(crc_data)
class(ibd_data)

dim(crc_data)
dim(ibd_data)

# Inspect sample IDs and taxon names
head(colnames(crc_data))
head(colnames(ibd_data))

head(rownames(crc_data))
head(rownames(ibd_data))




# Confirm metadata exists
exists("sampleMetadata")

# Check metadata dimensions and available columns
dim(sampleMetadata)
head(colnames(sampleMetadata))

# Count profile sample IDs that match metadata sample IDs
crc_ids <- colnames(crc_data)
ibd_ids <- colnames(ibd_data)

crc_metadata_match <- sum(crc_ids %in% rownames(sampleMetadata))
ibd_metadata_match <- sum(ibd_ids %in% rownames(sampleMetadata))

cat("CRC profile samples:", length(crc_ids), "\n")
cat("CRC matches in metadata:", crc_metadata_match, "\n\n")

cat("IBD profile samples:", length(ibd_ids), "\n")
cat("IBD matches in metadata:", ibd_metadata_match, "\n")







# Check whether profile IDs match the metadata's sample_id column
crc_metadata_match <- sum(
  crc_ids %in% as.character(sampleMetadata$sample_id)
)

ibd_metadata_match <- sum(
  ibd_ids %in% as.character(sampleMetadata$sample_id)
)

cat("CRC profile samples:", length(crc_ids), "\n")
cat("CRC matches in metadata:", crc_metadata_match, "\n\n")

cat("IBD profile samples:", length(ibd_ids), "\n")
cat("IBD matches in metadata:", ibd_metadata_match, "\n")

# Inspect a few IDs from both sources
cat("\nCRC profile IDs:\n")
print(head(crc_ids))

cat("\nMetadata sample IDs:\n")
print(head(sampleMetadata$sample_id))




# Get metadata for the downloaded CRC and IBD samples
crc_meta <- sampleMetadata[
  sampleMetadata$sample_id %in% crc_ids,
  ,
  drop = FALSE
]

ibd_meta <- sampleMetadata[
  sampleMetadata$sample_id %in% ibd_ids,
  ,
  drop = FALSE
]

# Check study names and disease labels
cat("CRC study names:\n")
print(table(crc_meta$study_name))

cat("\nCRC study conditions:\n")
print(table(crc_meta$study_condition, useNA = "ifany"))

cat("\nCRC disease labels:\n")
print(table(crc_meta$disease, useNA = "ifany"))

cat("\nIBD study names:\n")
print(table(ibd_meta$study_name))

cat("\nIBD study conditions:\n")
print(table(ibd_meta$study_condition, useNA = "ifany"))

cat("\nIBD disease labels:\n")
print(table(ibd_meta$disease, useNA = "ifany"))





# Select only CRC cases and healthy controls
crc_keep <- crc_meta$study_condition == "CRC" |
  (crc_meta$study_condition == "control" &
     crc_meta$disease == "healthy")

crc_meta_filtered <- crc_meta[crc_keep, , drop = FALSE]

# Select only IBD cases and healthy controls
ibd_keep <- ibd_meta$study_condition == "IBD" |
  (ibd_meta$study_condition == "control" &
     ibd_meta$disease == "healthy")

ibd_meta_filtered <- ibd_meta[ibd_keep, , drop = FALSE]

# Extract abundance matrices
crc_abundance <- assay(crc_data)
ibd_abundance <- assay(ibd_data)

# Match matrix columns to metadata sample IDs and order them
crc_abundance_filtered <- crc_abundance[
  ,
  match(crc_meta_filtered$sample_id, colnames(crc_abundance)),
  drop = FALSE
]

ibd_abundance_filtered <- ibd_abundance[
  ,
  match(ibd_meta_filtered$sample_id, colnames(ibd_abundance)),
  drop = FALSE
]

# Check counts and dimensions
cat("CRC metadata rows:", nrow(crc_meta_filtered), "\n")
cat("CRC abundance dimensions:",
    paste(dim(crc_abundance_filtered), collapse = " x "), "\n")
cat("CRC IDs aligned:",
    identical(colnames(crc_abundance_filtered),
              crc_meta_filtered$sample_id), "\n\n")

cat("IBD metadata rows:", nrow(ibd_meta_filtered), "\n")
cat("IBD abundance dimensions:",
    paste(dim(ibd_abundance_filtered), collapse = " x "), "\n")
cat("IBD IDs aligned:",
    identical(colnames(ibd_abundance_filtered),
              ibd_meta_filtered$sample_id), "\n")





# Count unique subjects and samples
cat("CRC samples:", nrow(crc_meta_filtered), "\n")
cat("CRC unique subjects:",
    length(unique(crc_meta_filtered$subject_id)), "\n")

cat("IBD samples:", nrow(ibd_meta_filtered), "\n")
cat("IBD unique subjects:",
    length(unique(ibd_meta_filtered$subject_id)), "\n\n")

# Count samples per subject
cat("CRC subjects with multiple samples:\n")
print(sum(table(crc_meta_filtered$subject_id) > 1))

cat("IBD subjects with multiple samples:\n")
print(sum(table(ibd_meta_filtered$subject_id) > 1))

# Inspect abundance values
cat("\nCRC abundance range:\n")
print(range(crc_abundance_filtered, na.rm = TRUE))

cat("\nIBD abundance range:\n")
print(range(ibd_abundance_filtered, na.rm = TRUE))

# Check missing values
cat("\nCRC missing values:", sum(is.na(crc_abundance_filtered)), "\n")
cat("IBD missing values:", sum(is.na(ibd_abundance_filtered)), "\n")





# Find metadata columns that may describe visits or sampling
grep(
  "visit|time|week|month|day|longitudinal|subject|condition|disease",
  colnames(ibd_meta_filtered),
  ignore.case = TRUE,
  value = TRUE
)

# Check how many unique subjects are in each group
ibd_meta_filtered$group <- ifelse(
  ibd_meta_filtered$study_condition == "IBD",
  "IBD",
  "Healthy"
)

cat("Unique subjects per group:\n")
print(sapply(
  split(ibd_meta_filtered$subject_id, ibd_meta_filtered$group),
  function(x) length(unique(x))
))

# Check subjects whose samples have multiple group labels
subject_groups <- tapply(
  ibd_meta_filtered$group,
  ibd_meta_filtered$subject_id,
  function(x) length(unique(x))
)

cat("\nSubjects appearing in more than one group:\n")
print(sum(subject_groups > 1))

# Check abundance assay information
cat("\nCRC assay names:\n")
print(assayNames(crc_data))

cat("\nIBD assay names:\n")
print(assayNames(ibd_data))

# Check whether sample abundances sum to about 100
cat("\nCRC sample-sum summary:\n")
print(summary(colSums(crc_abundance_filtered)))

cat("\nIBD sample-sum summary:\n")
print(summary(colSums(ibd_abundance_filtered)))











# Summarize repeated sampling by group
ibd_subject_summary <- aggregate(
  cbind(
    sample_count = rep(1, nrow(ibd_meta_filtered)),
    visit_number = ibd_meta_filtered$visit_number
  ),
  by = list(
    subject_id = ibd_meta_filtered$subject_id,
    group = ibd_meta_filtered$group
  ),
  FUN = function(x) length(x)
)

# Number of samples per subject
samples_per_subject <- table(ibd_meta_filtered$subject_id)

cat("Distribution of samples per subject:\n")
print(summary(as.numeric(samples_per_subject)))

cat("\nMost frequently sampled subjects:\n")
print(head(sort(samples_per_subject, decreasing = TRUE), 15))

# Inspect visit and collection-day fields
cat("\nVisit number distribution:\n")
print(table(ibd_meta_filtered$visit_number, useNA = "ifany"))

cat("\nDays from first collection summary:\n")
print(summary(ibd_meta_filtered$days_from_first_collection))

# Inspect the subject-level disease labels
cat("\nDisease subtype distribution:\n")
print(table(
  ibd_meta_filtered$disease_subtype,
  useNA = "ifany"
))








# Select the first recorded sample for each subject
ibd_meta_filtered <- ibd_meta_filtered[
  order(
    ibd_meta_filtered$subject_id,
    ibd_meta_filtered$days_from_first_collection
  ),
]

ibd_first <- ibd_meta_filtered[
  !duplicated(ibd_meta_filtered$subject_id),
  ,
  drop = FALSE
]

# Check the resulting groups
cat("Unique subjects:", length(unique(ibd_first$subject_id)), "\n")
print(table(ibd_first$group))
print(table(ibd_first$disease_subtype, useNA = "ifany"))



ibd_abundance_first <- ibd_abundance[
  ,
  match(ibd_first$sample_id, colnames(ibd_abundance)),
  drop = FALSE
]

# Confirm that the samples align correctly
stopifnot(
  identical(colnames(ibd_abundance_first), ibd_first$sample_id)
)

dim(ibd_abundance_first)




# Check CRC groups
print(table(crc_meta_filtered$study_condition))
print(table(crc_meta_filtered$disease))

# Confirm dimensions
dim(crc_abundance_filtered)

# Confirm sample alignment
stopifnot(
  identical(
    colnames(crc_abundance_filtered),
    crc_meta_filtered$sample_id
  )
)

cat("CRC samples:", ncol(crc_abundance_filtered), "\n")
cat("Unique CRC subjects:",
    length(unique(crc_meta_filtered$subject_id)), "\n")



# Create an output folder
dir.create("FYP_clean_data", showWarnings = FALSE)

# Save CRC data
write.csv(
  crc_abundance_filtered,
  "FYP_clean_data/CRC_abundance.csv",
  quote = FALSE
)

write.csv(
  crc_meta_filtered,
  "FYP_clean_data/CRC_metadata.csv",
  row.names = FALSE
)

# Save IBD data (one first sample per subject)
write.csv(
  ibd_abundance_first,
  "FYP_clean_data/IBD_abundance.csv",
  quote = FALSE
)

write.csv(
  ibd_first,
  "FYP_clean_data/IBD_metadata.csv",
  row.names = FALSE
)

cat("Files saved in:", normalizePath("FYP_clean_data"), "\n")








# Download functional profiles for CRC
crc_genes <- curatedMetagenomicData(
  pattern = "2021-10-14.YachidaS_2019.gene_families",
  dryrun = FALSE
)

crc_pathways <- curatedMetagenomicData(
  pattern = "2021-10-14.YachidaS_2019.pathway_abundance",
  dryrun = FALSE
)

# Download functional profiles for IBD
ibd_genes <- curatedMetagenomicData(
  pattern = "2021-10-14.HMP_2019_ibdmdb.gene_families",
  dryrun = FALSE
)

ibd_pathways <- curatedMetagenomicData(
  pattern = "2021-10-14.HMP_2019_ibdmdb.pathway_abundance",
  dryrun = FALSE
)

# Check what was downloaded
assayNames(crc_genes[[1]])
assayNames(crc_pathways[[1]])
assayNames(ibd_genes[[1]])
assayNames(ibd_pathways[[1]])




tools::R_user_dir("ExperimentHub", which = "cache")



free_space <- 
  (system("powershell -NoProfile -Command \"[math]::Round((Get-PSDrive C).Free / 1GB, 2)\"", intern = TRUE))

print(free_space)






free_space <- system(
  "powershell -NoProfile -Command \"[math]::Round((Get-PSDrive C).Free / 1GB, 2)\"",
  intern = TRUE
)
print(free_space)





exists("crc_data")
exists("ibd_data")
exists("crc_abundance_filtered")
exists("ibd_abundance_first")






# Create a new cache folder on D:
dir.create("D:/R_ExperimentHub_Cache",
           recursive = TRUE,
           showWarnings = FALSE)

# Check that the folder exists
dir.exists("D:/R_ExperimentHub_Cache")

# Point ExperimentHub to the new folder
ExperimentHub::setExperimentHubOption(
  "CACHE",
  "D:/R_ExperimentHub_Cache"
)

# Confirm the new cache location
ExperimentHub::getExperimentHubOption("CACHE")



system(
  "powershell -NoProfile -Command \"[math]::Round((Get-PSDrive D).Free / 1GB, 2)\"",
  intern = TRUE
)





crc_genes <- curatedMetagenomicData(
  pattern = "2021-10-14.YachidaS_2019.gene_families",
  dryrun = FALSE
)



exists("crc_genes")


class(crc_genes[[1]])
assayNames(crc_genes[[1]])
dim(crc_genes[[1]])











# Extract the gene-family assay
crc_gene_assay <- assay(crc_genes[[1]], "gene_families")

# Match the 504 selected CRC samples
crc_gene_idx <- match(
  crc_meta_filtered$sample_id,
  colnames(crc_gene_assay)
)

# Confirm all samples are present
stopifnot(!anyNA(crc_gene_idx))

# Select samples first, then convert the sparse matrix
crc_gene_selected <- crc_gene_assay[
  ,
  crc_gene_idx,
  drop = FALSE
]

# Export as CSV
write.csv(
  as.matrix(crc_gene_selected),
  "D:/CRC_gene_families_selected.csv"
)

cat("CRC gene-family profile exported successfully.\n")









# Release memory from temporary objects
gc()

# If the selected sparse matrix wasn't retained, recreate it
if (!exists("crc_gene_selected")) {
  crc_gene_assay <- assay(crc_genes[[1]], "gene_families")
  
  crc_gene_idx <- match(
    crc_meta_filtered$sample_id,
    colnames(crc_gene_assay)
  )
  
  stopifnot(!anyNA(crc_gene_idx))
  
  crc_gene_selected <- crc_gene_assay[
    ,
    crc_gene_idx,
    drop = FALSE
  ]
}

# Save without expanding the sparse matrix
saveRDS(
  crc_gene_selected,
  "D:/CRC_gene_families_selected.rds",
  compress = FALSE
)

# Confirm that the file exists and check its size
file.info("D:/CRC_gene_families_selected.rds")$size / 1024^3





file.exists("D:/CRC_gene_families_selected.rds")

dim(crc_gene_selected)
class(crc_gene_selected)





# 1. Check which objects are still in memory
objects_to_check <- c(
  "crc_genes",
  "crc_gene_selected",
  "crc_abundance_filtered",
  "crc_meta_filtered",
  "ibd_abundance_first",
  "ibd_first"
)

data.frame(
  object = objects_to_check,
  exists = vapply(objects_to_check, exists, logical(1))
)

# 2. Confirm the ExperimentHub cache location
ExperimentHub::getExperimentHubOption("CACHE")

# 3. Check free space on D: and C:
drive_space <- function(drive) {
  x <- system2(
    "cmd",
    c("/c", paste0("fsutil volume diskfree ", drive, ":")),
    stdout = TRUE,
    stderr = TRUE
  )
  cat("\n", drive, "drive:\n", paste(x, collapse = "\n"), "\n")
}

drive_space("D")
drive_space("C")

# 4. Check whether the selected CRC gene-family file exists
file.exists("D:/CRC_gene_families_selected.rds")
file.info("D:/CRC_gene_families_selected.rds")$size / 1024^3







# Check available profiles for the CRC study
crc_available <- curatedMetagenomicData(
  pattern = "2021-10-14.YachidaS_2019",
  dryrun = TRUE
)

# Check available profiles for the IBD study
ibd_available <- curatedMetagenomicData(
  pattern = "2021-10-14.HMP_2019_ibdmdb",
  dryrun = TRUE
)

# Display the available datasets
crc_available
ibd_available







crc_pathways <- curatedMetagenomicData(
  pattern = "2021-10-14.YachidaS_2019.pathway_abundance",
  dryrun = FALSE
)

# Check the downloaded object
length(crc_pathways)
class(crc_pathways[[1]])
assayNames(crc_pathways[[1]])

crc_pathway_assay <- assay(
  crc_pathways[[1]],
  "pathway_abundance"
)

dim(crc_pathway_assay)
class(crc_pathway_assay)









# Match the selected CRC samples
crc_pathway_idx <- match(
  crc_meta_filtered$sample_id,
  colnames(crc_pathway_assay)
)






crc_coverage <- curatedMetagenomicData(
  pattern = "2021-10-14.YachidaS_2019.pathway_coverage",
  dryrun = FALSE
)

# Check the downloaded profile
length(crc_coverage)
assayNames(crc_coverage[[1]])

crc_coverage_assay <- assay(
  crc_coverage[[1]],
  "pathway_coverage"
)

dim(crc_coverage_assay)
class(crc_coverage_assay)

# Confirm all samples were found
sum(is.na(crc_pathway_idx))

# Select the 504 samples
stopifnot(!anyNA(crc_pathway_idx))

crc_pathway_selected <- crc_pathway_assay[
  , crc_pathway_idx,
  drop = FALSE
]

# Verify dimensions and sample alignment
dim(crc_pathway_selected)

identical(
  colnames(crc_pathway_selected),
  crc_meta_filtered$sample_id
)

# Save on D: drive
saveRDS(
  crc_pathway_selected,
  "D:/CRC_pathway_abundance_selected.rds",
  compress = FALSE
)

# Verify the saved file
file.exists("D:/CRC_pathway_abundance_selected.rds")
file.info("D:/CRC_pathway_abundance_selected.rds")$size / 1024^3




# Match the 504 selected CRC samples
crc_coverage_idx <- match(
  crc_meta_filtered$sample_id,
  colnames(crc_coverage_assay)
)

# Check for missing matches
sum(is.na(crc_coverage_idx))
stopifnot(!anyNA(crc_coverage_idx))

# Select the samples
crc_coverage_selected <- crc_coverage_assay[
  , crc_coverage_idx,
  drop = FALSE
]

# Verify dimensions and sample alignment
dim(crc_coverage_selected)

identical(
  colnames(crc_coverage_selected),
  crc_meta_filtered$sample_id
)

# Save on D: drive
saveRDS(
  crc_coverage_selected,
  "D:/CRC_pathway_coverage_selected.rds",
  compress = FALSE
)

# Verify the file
file.exists("D:/CRC_pathway_coverage_selected.rds")
file.info("D:/CRC_pathway_coverage_selected.rds")$size / 1024^3




ibd_pathways <- curatedMetagenomicData(
  pattern = "2021-10-14.HMP_2019_ibdmdb.pathway_abundance",
  dryrun = FALSE
)

length(ibd_pathways)

assayNames(ibd_pathways[[1]])

ibd_pathway_assay <- assay(
  ibd_pathways[[1]],
  "pathway_abundance"
)

dim(ibd_pathway_assay)





# Match the 130 selected IBD samples
ibd_pathway_idx <- match(
  ibd_first$sample_id,
  colnames(ibd_pathway_assay)
)

# Check for missing matches
sum(is.na(ibd_pathway_idx))
stopifnot(!anyNA(ibd_pathway_idx))

# Select the samples
ibd_pathway_selected <- ibd_pathway_assay[
  , ibd_pathway_idx,
  drop = FALSE
]

# Verify dimensions and sample alignment
dim(ibd_pathway_selected)

identical(
  colnames(ibd_pathway_selected),
  ibd_first$sample_id
)

# Save on D: drive
saveRDS(
  ibd_pathway_selected,
  "D:/IBD_pathway_abundance_selected.rds",
  compress = FALSE
)

# Verify the file
file.exists("D:/IBD_pathway_abundance_selected.rds")
file.info("D:/IBD_pathway_abundance_selected.rds")$size / 1024^3







ibd_coverage <- curatedMetagenomicData(
  pattern = "2021-10-14.HMP_2019_ibdmdb.pathway_coverage",
  dryrun = FALSE
)

length(ibd_coverage)

assayNames(ibd_coverage[[1]])

ibd_coverage_assay <- assay(
  ibd_coverage[[1]],
  "pathway_coverage"
)

dim(ibd_coverage_assay)




# Match the 130 selected IBD samples
ibd_coverage_idx <- match(
  ibd_first$sample_id,
  colnames(ibd_coverage_assay)
)

# Check for missing matches
sum(is.na(ibd_coverage_idx))
stopifnot(!anyNA(ibd_coverage_idx))

# Select the samples
ibd_coverage_selected <- ibd_coverage_assay[
  , ibd_coverage_idx,
  drop = FALSE
]

# Verify dimensions and sample alignment
dim(ibd_coverage_selected)

identical(
  colnames(ibd_coverage_selected),
  ibd_first$sample_id
)

# Save on D: drive
saveRDS(
  ibd_coverage_selected,
  "D:/IBD_pathway_coverage_selected.rds",
  compress = FALSE
)

# Verify the file
file.exists("D:/IBD_pathway_coverage_selected.rds")
file.info("D:/IBD_pathway_coverage_selected.rds")$size / 1024^3












ibd_genes <- curatedMetagenomicData(
  pattern = "2021-10-14.HMP_2019_ibdmdb.gene_families",
  dryrun = FALSE
)

length(ibd_genes)

assayNames(ibd_genes[[1]])

ibd_gene_assay <- assay(
  ibd_genes[[1]],
  "gene_families"
)

dim(ibd_gene_assay)

class(ibd_gene_assay)


gc()
exists("ibd_genes")



class(ibd_genes)
length(ibd_genes)


if (length(ibd_genes) > 0) {
  class(ibd_genes[[1]])
}


assayNames(ibd_genes[[1]])


dim(ibd_genes[[1]])
class(assays(ibd_genes[[1]])[[1]])





# Access the existing sparse assay
ibd_gene_assay <- assays(ibd_genes[[1]])[[1]]

# Match the 130 first-visit samples
ibd_gene_idx <- match(
  ibd_first$sample_id,
  colnames(ibd_gene_assay)
)

# Check for missing matches
sum(is.na(ibd_gene_idx))
stopifnot(!anyNA(ibd_gene_idx))

# Select the samples
ibd_gene_selected <- ibd_gene_assay[
  , ibd_gene_idx,
  drop = FALSE
]

# Verify dimensions and format
dim(ibd_gene_selected)
class(ibd_gene_selected)

# Verify sample alignment
identical(
  colnames(ibd_gene_selected),
  ibd_first$sample_id
)



saveRDS(
  ibd_gene_selected,
  "D:/IBD_gene_families_selected.rds",
  compress = FALSE
)

# Verify the saved file
file.exists("D:/IBD_gene_families_selected.rds")

file.info(
  "D:/IBD_gene_families_selected.rds"
)$size / 1024^3








# Find disease labels containing "obes"
obesity_labels <- unique(
  sampleMetadata$disease[
    grepl(
      "obes",
      sampleMetadata$disease,
      ignore.case = TRUE
    )
  ]
)

obesity_labels



# Count samples for each matching disease label
obesity_rows <- grepl(
  "obes",
  sampleMetadata$disease,
  ignore.case = TRUE
)

table(
  sampleMetadata$disease[obesity_rows],
  useNA = "ifany"
)




# Search all metadata columns for obesity-related terms
for (col in names(sampleMetadata)) {
  x <- sampleMetadata[[col]]
  
  if (is.character(x) || is.factor(x)) {
    hits <- unique(
      as.character(x)[
        grepl(
          "obes|BMI|body mass index",
          as.character(x),
          ignore.case = TRUE
        )
      ]
    )
    
    hits <- hits[!is.na(hits)]
    
    if (length(hits) > 0) {
      cat("\nCOLUMN:", col, "\n")
      print(head(hits, 30))
    }
  }
}





grep(
  "obes|bmi|body mass",
  names(sampleMetadata),
  ignore.case = TRUE,
  value = TRUE
)


head(
  sampleMetadata[, c("study_name", "study_condition", "disease")],
  10
)




summary(sampleMetadata$BMI)
# How many BMI values are missing?
sum(is.na(sampleMetadata$BMI))

# See the range of BMI values
range(sampleMetadata$BMI, na.rm = TRUE)
bmi_studies <- aggregate(
  !is.na(BMI) ~ study_name,
  data = sampleMetadata,
  FUN = sum
)

bmi_studies <- bmi_studies[
  order(bmi_studies[[2]], decreasing = TRUE),
]

head(bmi_studies, 20)




# Check conditions and diseases in MetaCardis
meta_bmi <- sampleMetadata[
  sampleMetadata$study_name == "MetaCardis_2020_a" &
    !is.na(sampleMetadata$BMI),
]

table(meta_bmi$study_condition, useNA = "ifany")
table(meta_bmi$disease, useNA = "ifany")

# Inspect BMI values by condition
aggregate(
  BMI ~ study_condition,
  data = meta_bmi,
  FUN = function(x) {
    c(
      n = length(x),
      min = min(x),
      median = median(x),
      max = max(x)
    )
  }
)




lifelines_bmi <- sampleMetadata[
  sampleMetadata$study_name == "LifeLinesDeep_2016" &
    !is.na(sampleMetadata$BMI),
]

table(lifelines_bmi$study_condition, useNA = "ifany")
table(lifelines_bmi$disease, useNA = "ifany")

summary(lifelines_bmi$BMI)




table(sampleMetadata$study_name[
  grepl("obes|weight|BMI", sampleMetadata$study_condition,
        ignore.case = TRUE)
], useNA = "ifany")



grep(
  "obes|weight|BMI|body|overweight",
  names(sampleMetadata),
  ignore.case = TRUE,
  value = TRUE
)



table(
  sampleMetadata$study_condition[
    sampleMetadata$study_name == "MetaCardis_2020_a"
  ],
  useNA = "ifany"
)



ra_studies <- unique(
  sampleMetadata$study_name[
    grepl("rheumatoid arthritis",
          sampleMetadata$disease,
          ignore.case = TRUE)
  ]
)

ra_studies




unique(
  sampleMetadata$disease[
    grepl("arthritis|rheuma|\\bRA\\b",
          sampleMetadata$disease,
          ignore.case = TRUE)
  ]
)



ra_studies <- unique(
  sampleMetadata$study_name[
    sampleMetadata$disease == "RA"
  ]
)

ra_studies

table(
  sampleMetadata$study_condition[
    sampleMetadata$study_name %in% ra_studies
  ],
  useNA = "ifany"
)


table(
  sampleMetadata$disease[
    sampleMetadata$study_name == "ChengpingW_2017"
  ],
  useNA = "ifany"
)




ra_rows <- sampleMetadata[
  sampleMetadata$disease == "RA",
]

table(ra_rows$study_name, ra_rows$study_condition)



cirrhosis_rows <- sampleMetadata[
  grepl("cirrhosis|cirrhotic",
        sampleMetadata$disease,
        ignore.case = TRUE),
]

table(cirrhosis_rows$study_name,
      cirrhosis_rows$disease)



cirrhosis_studies <- c("QinN_2014", "LoombaR_2017")

table(
  sampleMetadata$study_name[
    sampleMetadata$study_name %in% cirrhosis_studies
  ],
  sampleMetadata$disease[
    sampleMetadata$study_name %in% cirrhosis_studies
  ]
)



table(
  sampleMetadata$study_condition[
    sampleMetadata$study_name == "QinN_2014"
  ],
  useNA = "ifany"
)

qin_meta <- sampleMetadata[
  sampleMetadata$study_name == "QinN_2014",
]

table(qin_meta$study_condition, qin_meta$disease)


library(curatedMetagenomicData)

availableData(
  "QinN_2014",
  dryrun = TRUE
)





grep(
  "QinN_2014",
  rownames(data.frame(study_name = sampleMetadata$study_name)),
  value = TRUE
)
grep(
  "available|study|profile",
  getNamespaceExports("curatedMetagenomicData"),
  value = TRUE,
  ignore.case = TRUE
)
packageVersion("curatedMetagenomicData")

curatedMetagenomicData(
  pattern = "QinN_2014",
  dryrun = TRUE
)



qin_tax <- curatedMetagenomicData(
  pattern = "2021-03-31.QinN_2014",
  dataType = "relative_abundance",
  dryrun = FALSE
)



qin_tax <- curatedMetagenomicData(
  pattern = "2021-03-31.QinN_2014.relative_abundance",
  dryrun = FALSE
)

names(qin_tax)





qin_tax_obj <- qin_tax[[1]]

dim(qin_tax_obj)
class(qin_tax_obj)




# Extract sample metadata for QinN_2014
qin_meta <- sampleMetadata[
  sampleMetadata$study_name == "QinN_2014",
]

# Get sample IDs from the profile
qin_sample_ids <- colnames(qin_tax_obj)

# Match metadata to profile column order
qin_meta_matched <- qin_meta[
  match(qin_sample_ids, qin_meta$sample_id),
]

# Check for unmatched samples
sum(is.na(qin_meta_matched$sample_id))

# Check group counts
table(qin_meta_matched$study_condition, useNA = "ifany")




library(TreeSummarizedExperiment)

# Save the taxonomic profile
saveRDS(
  qin_tax_obj,
  "FYP_clean_data/Cirrhosis_abundance.rds"
)

# Save metadata in the same sample order
write.csv(
  qin_meta_matched,
  "FYP_clean_data/Cirrhosis_metadata.csv",
  row.names = FALSE
)

# Verify both files exist
file.exists("FYP_clean_data/Cirrhosis_abundance.rds")
file.exists("FYP_clean_data/Cirrhosis_metadata.csv")






# Check your current working directory
getwd()

# Create the folder if it doesn't exist
dir.create("FYP_clean_data", showWarnings = FALSE, recursive = TRUE)

# Save the taxonomic profile
saveRDS(
  qin_tax_obj,
  "FYP_clean_data/Cirrhosis_abundance.rds"
)

# Save metadata
write.csv(
  qin_meta_matched,
  "FYP_clean_data/Cirrhosis_metadata.csv",
  row.names = FALSE
)

# Verify
file.exists("FYP_clean_data/Cirrhosis_abundance.rds")
file.exists("FYP_clean_data/Cirrhosis_metadata.csv")




qin_genes <- curatedMetagenomicData(
  pattern = "2021-03-31.QinN_2014.gene_families",
  dryrun = FALSE
)

names(qin_genes)




qin_gene_obj <- qin_genes[[1]]

dim(qin_gene_obj)
class(qin_gene_obj)


# Extract the sparse gene-family matrix
qin_gene_assay <- assays(qin_gene_obj)[[1]]

dim(qin_gene_assay)
class(qin_gene_assay)





library(Matrix)

# Convert to compressed sparse column format
qin_gene_sparse <- as(qin_gene_assay, "dgCMatrix")

# Verify
dim(qin_gene_sparse)
class(qin_gene_sparse)



saveRDS(
  qin_gene_assay,
  "D:/QinN_2014_gene_families.rds",
  compress = FALSE
)

file.exists("D:/QinN_2014_gene_families.rds")





qin_pathways <- curatedMetagenomicData(
  pattern = "2021-03-31.QinN_2014.pathway_abundance",
  dryrun = FALSE
)

qin_pathway_obj <- qin_pathways[[1]]

dim(qin_pathway_obj)
class(qin_pathway_obj)



saveRDS(
  qin_pathway_obj,
  "D:/QinN_2014_pathway_abundance.rds",
  compress = FALSE
)

file.exists("D:/QinN_2014_pathway_abundance.rds")




qin_coverage <- curatedMetagenomicData(
  pattern = "2021-03-31.QinN_2014.pathway_coverage",
  dryrun = FALSE
)

qin_coverage_obj <- qin_coverage[[1]]

dim(qin_coverage_obj)


saveRDS(
  qin_coverage_obj,
  "D:/QinN_2014_pathway_coverage.rds",
  compress = FALSE
)

file.exists("D:/QinN_2014_pathway_coverage.rds")



files_to_check <- c(
  "D:/QinN_2014_gene_families.rds",
  "D:/QinN_2014_pathway_abundance.rds",
  "D:/QinN_2014_pathway_coverage.rds",
  "FYP_clean_data/Cirrhosis_abundance.rds",
  "FYP_clean_data/Cirrhosis_metadata.csv"
)

data.frame(
  file = files_to_check,
  exists = file.exists(files_to_check)
)







lechat_meta <- sampleMetadata[
  sampleMetadata$study_name == "LeChatelierE_2013" &
    !is.na(sampleMetadata$BMI),
]

table(lechat_meta$study_condition, useNA = "ifany")
table(lechat_meta$disease, useNA = "ifany")
summary(lechat_meta$BMI)






table(
  sampleMetadata$study_condition[
    sampleMetadata$study_name == "LeChatelierE_2013"
  ],
  useNA = "ifany"
)

table(
  sampleMetadata$disease[
    sampleMetadata$study_name == "LeChatelierE_2013"
  ],
  useNA = "ifany"
)

summary(
  sampleMetadata$BMI[
    sampleMetadata$study_name == "LeChatelierE_2013"
  ]
)




sampleMetadata[
  sampleMetadata$study_name == "LeChatelierE_2013",
  c("study_name", "study_condition", "disease", "BMI")
] |> head(10)





grep(
  "LeChatelierE_2013",
  names(sampleMetadata),
  value = TRUE
)




schirmer_meta <- sampleMetadata[
  sampleMetadata$study_name == "SchirmerM_2016",
]

table(schirmer_meta$study_condition, useNA = "ifany")
table(schirmer_meta$disease, useNA = "ifany")

summary(schirmer_meta$BMI)

sum(!is.na(schirmer_meta$BMI))





bmi_studies <- aggregate(
  !is.na(BMI) ~ study_name,
  data = sampleMetadata,
  FUN = sum
)

names(bmi_studies) <- c("study_name", "BMI_samples")

bmi_studies <- bmi_studies[
  bmi_studies$BMI_samples >= 50,
]

bmi_studies[order(-bmi_studies$BMI_samples), ]



candidate_studies <- c(
  "NielsenHB_2014",
  "QinJ_2012",
  "JieZ_2017"
)

for (s in candidate_studies) {
  cat("\n---", s, "---\n")
  
  x <- sampleMetadata[
    sampleMetadata$study_name == s,
  ]
  
  cat("BMI available:", sum(!is.na(x$BMI)), "\n")
  
  print(table(x$study_condition, useNA = "ifany"))
  print(table(x$disease, useNA = "ifany"))
}






grep(
  "obes|overweight|body.weight",
  paste(
    sampleMetadata$study_name,
    sampleMetadata$disease,
    sampleMetadata$study_condition,
    sep = " "
  ),
  ignore.case = TRUE,
  value = TRUE
) |>
  unique()




grep(
  "body_site|body_site_name|sequencing_platform|country",
  names(sampleMetadata),
  value = TRUE
)





bmi_stool <- sampleMetadata[
  !is.na(sampleMetadata$BMI) &
    grepl("stool|faeces|feces", sampleMetadata$body_site, ignore.case = TRUE),
]

sort(
  table(bmi_stool$study_name),
  decreasing = TRUE
)




candidate_studies <- c(
  "AsnicarF_2021",
  "ZeeviD_2015",
  "XieH_2016"
)

for (s in candidate_studies) {
  cat("\n---", s, "---\n")
  
  x <- sampleMetadata[
    sampleMetadata$study_name == s &
      !is.na(sampleMetadata$BMI),
  ]
  
  cat("BMI records:", nrow(x), "\n")
  cat("BMI summary:\n")
  print(summary(x$BMI))
  
  cat("Study conditions:\n")
  print(table(x$study_condition, useNA = "ifany"))
  
  cat("Disease labels:\n")
  print(table(x$disease, useNA = "ifany"))
}






names(
  sampleMetadata[
    sampleMetadata$study_name == "AsnicarF_2021",
  ]
)

unique(
  sampleMetadata$study_title[
    sampleMetadata$study_name == "AsnicarF_2021"
  ]
)





unique(
  sampleMetadata$PMID[
    sampleMetadata$study_name == "AsnicarF_2021"
  ]
)



asnicar_bmi <- sampleMetadata[
  sampleMetadata$study_name == "AsnicarF_2021" &
    !is.na(sampleMetadata$BMI),
]

cat("BMI < 25:", sum(asnicar_bmi$BMI < 25), "\n")
cat("BMI 25–29.9:", sum(asnicar_bmi$BMI >= 25 & asnicar_bmi$BMI < 30), "\n")
cat("BMI >= 30:", sum(asnicar_bmi$BMI >= 30), "\n")




asnicar_bmi$BMI_group <- ifelse(
  asnicar_bmi$BMI >= 30,
  "BMI_30_plus",
  ifelse(asnicar_bmi$BMI < 25, "BMI_under_25", "BMI_25_to_29.9")
)

table(asnicar_bmi$BMI_group, useNA = "ifany")

aggregate(
  age ~ BMI_group,
  data = asnicar_bmi,
  FUN = function(x) sum(!is.na(x))
)

table(asnicar_bmi$gender, asnicar_bmi$BMI_group, useNA = "ifany")






aggregate(
  age ~ BMI_group,
  data = asnicar_bmi,
  FUN = function(x) c(
    n = sum(!is.na(x)),
    mean = mean(x, na.rm = TRUE),
    median = median(x, na.rm = TRUE),
    sd = sd(x, na.rm = TRUE)
  )
)









sum(duplicated(asnicar_bmi$sample_id))

head(asnicar_bmi$sample_id)





library(curatedMetagenomicData)

asnicar_tax <- curatedMetagenomicData(
  pattern = "2021-03-31.AsnicarF_2021.relative_abundance",
  dryrun = FALSE
)

asnicar_tax




asnicar_tax_obj <- asnicar_tax[[1]]

tax_sample_ids <- colnames(asnicar_tax_obj)

cat("Profile samples:", length(tax_sample_ids), "\n")
cat("Metadata samples:", nrow(asnicar_bmi), "\n")

cat(
  "BMI metadata samples found in profile:",
  sum(asnicar_bmi$sample_id %in% tax_sample_ids),
  "\n"
)

cat(
  "Profile samples missing BMI:",
  sum(!tax_sample_ids %in% asnicar_bmi$sample_id),
  "\n"
)


getwd()
dir.exists("D:/FYP_clean_data")


dir.exists("D:/")
dir.exists("D:/FYP_clean_data")
list.files("D:/", pattern = "FYP|CRC|IBD|QinN", ignore.case = TRUE)




dir.create("D:/FYP_clean_data", showWarnings = FALSE)

dir.exists("D:/FYP_clean_data")






# Keep the 1,097 samples with BMI data
asnicar_ids <- asnicar_bmi$sample_id

# Match metadata order to abundance-profile order
asnicar_ids <- tax_sample_ids[
  tax_sample_ids %in% asnicar_ids
]

asnicar_metadata_final <- asnicar_bmi[
  match(asnicar_ids, asnicar_bmi$sample_id),
]

# Subset the taxonomic profile to the same samples
asnicar_tax_final <- asnicar_tax_obj[
  ,
  asnicar_ids
]

# Save both files
saveRDS(
  asnicar_tax_final,
  "D:/FYP_clean_data/AsnicarF_2021_BMI_abundance.rds"
)

write.csv(
  asnicar_metadata_final,
  "D:/FYP_clean_data/AsnicarF_2021_BMI_metadata.csv",
  row.names = FALSE
)

# Verify
file.exists(
  "D:/FYP_clean_data/AsnicarF_2021_BMI_abundance.rds"
)

file.exists(
  "D:/FYP_clean_data/AsnicarF_2021_BMI_metadata.csv"
)


dim(asnicar_tax_final)

nrow(asnicar_metadata_final)

identical(
  colnames(asnicar_tax_final),
  asnicar_metadata_final$sample_id
)

file.info(c(
  "D:/FYP_clean_data/AsnicarF_2021_BMI_abundance.rds",
  "D:/FYP_clean_data/AsnicarF_2021_BMI_metadata.csv"
))$size



file.exists(c(
  "FYP_clean_data/Cirrhosis_abundance.rds",
  "FYP_clean_data/Cirrhosis_metadata.csv",
  "D:/FYP_clean_data/Cirrhosis_abundance.rds",
  "D:/FYP_clean_data/Cirrhosis_metadata.csv"
))



dir.create("D:/FYP_clean_data", showWarnings = FALSE)

file.copy(
  "FYP_clean_data/Cirrhosis_abundance.rds",
  "D:/FYP_clean_data/Cirrhosis_abundance.rds",
  overwrite = TRUE
)

file.copy(
  "FYP_clean_data/Cirrhosis_metadata.csv",
  "D:/FYP_clean_data/Cirrhosis_metadata.csv",
  overwrite = TRUE
)


file.exists(c(
  "D:/FYP_clean_data/Cirrhosis_abundance.rds",
  "D:/FYP_clean_data/Cirrhosis_metadata.csv"
))







# 1. List everything in your permanent FYP data folder
fyp_files <- list.files(
  "D:/FYP_clean_data",
  full.names = TRUE,
  recursive = TRUE
)

data_inventory <- data.frame(
  File = basename(fyp_files),
  Location = fyp_files,
  Size_MB = round(file.info(fyp_files)$size / 1024^2, 2)
)

print(data_inventory, row.names = FALSE)

# 2. Check the large functional files saved directly on D:/
functional_files <- c(
  "D:/CRC_gene_families_selected.rds",
  "D:/CRC_pathway_abundance_selected.rds",
  "D:/CRC_pathway_coverage_selected.rds",
  "D:/IBD_gene_families_selected.rds",
  "D:/IBD_pathway_abundance_selected.rds",
  "D:/IBD_pathway_coverage_selected.rds",
  "D:/QinN_2014_gene_families.rds",
  "D:/QinN_2014_pathway_abundance.rds",
  "D:/QinN_2014_pathway_coverage.rds"
)

functional_inventory <- data.frame(
  File = basename(functional_files),
  Exists = file.exists(functional_files),
  Size_GB = ifelse(
    file.exists(functional_files),
    round(file.info(functional_files)$size / 1024^3, 3),
    NA
  )
)

print(functional_inventory, row.names = FALSE)

# Search the permanent project folder
list.files(
  "D:/FYP_clean_data",
  pattern = "CRC|IBD",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

# Search the top level of D:/
list.files(
  "D:/",
  pattern = "CRC|IBD",
  full.names = TRUE,
  ignore.case = TRUE
)

# Check the current working directory
getwd()

# Search likely folders on D: for the saved taxonomic profiles
list.files(
  "D:/",
  pattern = "CRC_abundance|CRC_metadata|IBD_abundance|IBD_metadata",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)




# Check all known taxonomic and metadata files
taxonomic_files <- c(
  "D:/abundance/CRC_abundance.csv",
  "D:/abundance/CRC_metadata.csv",
  "D:/abundance/IBD_abundance.csv",
  "D:/abundance/IBD_metadata.csv",
  "D:/FYP_clean_data/Cirrhosis_abundance.rds",
  "D:/FYP_clean_data/Cirrhosis_metadata.csv",
  "D:/FYP_clean_data/AsnicarF_2021_BMI_abundance.rds",
  "D:/FYP_clean_data/AsnicarF_2021_BMI_metadata.csv"
)

data.frame(
  File = basename(taxonomic_files),
  Exists = file.exists(taxonomic_files),
  Size_MB = ifelse(
    file.exists(taxonomic_files),
    round(file.info(taxonomic_files)$size / 1024^2, 2),
    NA
  )
)







# Search all relevant metadata columns for RA-related terms
ra_hits <- sampleMetadata[
  grepl(
    "rheumatoid arthritis|\\bRA\\b",
    apply(
      sampleMetadata[, c("disease", "study_condition")],
      1,
      function(x) paste(x, collapse = " ")
    ),
    ignore.case = TRUE
  ),
  c("study_name", "disease", "study_condition")
]

# Summarize candidate studies and group labels
ra_hits <- unique(ra_hits)

print(ra_hits, row.names = FALSE)






# Search all character columns for rheumatoid arthritis-related terms
char_cols <- names(sampleMetadata)[
  vapply(sampleMetadata, is.character, logical(1))
]

ra_rows <- apply(
  sampleMetadata[, char_cols, drop = FALSE],
  1,
  function(x) any(
    grepl(
      "rheumatoid|\\bRA\\b",
      x,
      ignore.case = TRUE
    ),
    na.rm = TRUE
  )
)

ra_all <- unique(sampleMetadata[
  ra_rows,
  c("study_name", "disease", "study_condition")
])

print(ra_all, row.names = FALSE)




# Load the saved metadata files
crc_meta <- read.csv("D:/abundance/CRC_metadata.csv")
ibd_meta <- read.csv("D:/abundance/IBD_metadata.csv")
cir_meta <- read.csv("D:/FYP_clean_data/Cirrhosis_metadata.csv")
asn_meta <- read.csv("D:/FYP_clean_data/AsnicarF_2021_BMI_metadata.csv")

# Inspect their dimensions and column names
lapply(
  list(
    CRC = crc_meta,
    IBD = ibd_meta,
    Cirrhosis = cir_meta,
    Asnicar_BMI = asn_meta
  ),
  function(x) list(
    dimensions = dim(x),
    columns = names(x)
  )
)





# Summarize group labels and sample IDs for each dataset
metadata_list <- list(
  CRC = crc_meta,
  IBD = ibd_meta,
  Cirrhosis = cir_meta,
  Asnicar_BMI = asn_meta
)

for (nm in names(metadata_list)) {
  x <- metadata_list[[nm]]
  
  cat("\n==========", nm, "==========\n")
  cat("Rows:", nrow(x), "\n")
  cat("Unique sample IDs:", length(unique(x$sample_id)), "\n")
  cat("Duplicate sample IDs:", sum(duplicated(x$sample_id)), "\n")
  
  cat("\nStudy conditions:\n")
  print(table(x$study_condition, useNA = "ifany"))
  
  cat("\nDisease labels:\n")
  print(table(x$disease, useNA = "ifany"))
  
  if ("BMI" %in% names(x)) {
    cat("\nBMI available:", sum(!is.na(x$BMI)), "of", nrow(x), "\n")
  }
}




table(asn_meta$BMI_group, useNA = "ifany")


aggregate(
  age ~ BMI_group,
  data = asn_meta,
  FUN = function(x) c(
    n = sum(!is.na(x)),
    mean = mean(x, na.rm = TRUE),
    median = median(x, na.rm = TRUE)
  )
)




with(asn_meta, table(BMI_group, gender, useNA = "ifany"))



data <- readRDS("D:/CRC_gene_families_selected.rds")

class(data)
dim(data)
data[1:10, 1:5]

colnames(data)[1:10]

head(rownames(data), 20)


Matrix::nnzero(data)

range(data@x)










# =====================================================
# CRC DATA INSPECTION
# No raw data downloads. Uses files already generated.
# =====================================================

# 1. Create output folder
out_dir <- "D:/CRC_inspection"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 2. Load taxonomic abundance table and metadata
crc_abundance <- read.csv(
  "D:/abundance/CRC_abundance.csv",
  check.names = FALSE
)

crc_metadata <- read.csv(
  "D:/abundance/CRC_metadata.csv",
  check.names = FALSE
)

# 3. Inspect dimensions and column names
cat("TAXONOMIC ABUNDANCE TABLE\n")
print(dim(crc_abundance))
print(head(crc_abundance[, 1:min(6, ncol(crc_abundance))]))

cat("\nMETADATA TABLE\n")
print(dim(crc_metadata))
print(head(crc_metadata))

# 4. Set first column as taxon names
rownames(crc_abundance) <- crc_abundance[[1]]
crc_abundance[[1]] <- NULL

# Convert abundance values to numeric matrix
crc_abundance <- as.matrix(
  data.frame(lapply(
    as.data.frame(crc_abundance),
    as.numeric
  ), check.names = FALSE)
)

# FIX: Restore taxon names from the original CSV

# Reload original file
crc_original <- read.csv(
  "D:/abundance/CRC_abundance.csv",
  check.names = FALSE
)

# Store taxon names
taxon_names <- crc_original[[1]]

# Restore row names
rownames(crc_abundance) <- taxon_names

# Confirm
head(rownames(crc_abundance))

# Generate taxa summary table
taxa_table <- data.frame(
  Taxon = rownames(crc_abundance),
  Mean_abundance = rowMeans(crc_abundance, na.rm = TRUE),
  Median_abundance = apply(crc_abundance, 1, median, na.rm = TRUE),
  Prevalence = rowMeans(crc_abundance > 0, na.rm = TRUE) * 100
)

# Sort by mean abundance
taxa_table <- taxa_table[
  order(-taxa_table$Mean_abundance),
]

# Save
write.csv(
  taxa_table,
  "D:/CRC_inspection/CRC_taxa_summary.csv",
  row.names = FALSE
)

# View first 20 taxa
head(taxa_table, 20)

# 5. Basic taxonomic table summary
cat("\nTAXONOMIC TABLE SUMMARY\n")
cat("Number of taxa:", nrow(crc_abundance), "\n")
cat("Number of samples:", ncol(crc_abundance), "\n")
cat("Missing values:", sum(is.na(crc_abundance)), "\n")
cat("Zero values:", sum(crc_abundance == 0, na.rm = TRUE), "\n")

# 6. Create a readable taxa table
taxa_table <- data.frame(
  Taxon = rownames(crc_abundance),
  Mean_abundance = rowMeans(crc_abundance, na.rm = TRUE),
  Median_abundance = apply(crc_abundance, 1, median, na.rm = TRUE),
  Prevalence = rowMeans(crc_abundance > 0, na.rm = TRUE) * 100,
  check.names = FALSE
)

taxa_table <- taxa_table[
  order(-taxa_table$Mean_abundance),
]

write.csv(
  taxa_table,
  file.path(out_dir, "CRC_taxa_summary.csv"),
  row.names = FALSE
)

# 7. Export the complete abundance table
complete_table <- data.frame(
  Taxon = rownames(crc_abundance),
  crc_abundance,
  check.names = FALSE
)

write.csv(
  complete_table,
  file.path(out_dir, "CRC_complete_taxonomic_table.csv"),
  row.names = FALSE
)

# 8. Generate a small subset: first 20 taxa and first 10 samples
taxa_subset <- crc_abundance[
  seq_len(min(20, nrow(crc_abundance))),
  seq_len(min(10, ncol(crc_abundance))),
  drop = FALSE
]

subset_table <- data.frame(
  Taxon = rownames(taxa_subset),
  taxa_subset,
  check.names = FALSE
)

write.csv(
  subset_table,
  file.path(out_dir, "CRC_taxa_subset.csv"),
  row.names = FALSE
)

# 9. Identify the 20 most prevalent taxa
top_prevalent <- taxa_table[
  order(-taxa_table$Prevalence),
][seq_len(min(20, nrow(taxa_table))), ]

write.csv(
  top_prevalent,
  file.path(out_dir, "CRC_top_prevalent_taxa.csv"),
  row.names = FALSE
)

# 10. Inspect metadata categories
for (column in names(crc_metadata)) {
  cat("\nMetadata column:", column, "\n")
  print(head(table(crc_metadata[[column]]), 15))
}

# 11. Check functional RDS files
gene_families <- readRDS("D:/CRC_gene_families_selected.rds")
pathway_abundance <- readRDS("D:/CRC_pathway_abundance_selected.rds")
pathway_coverage <- readRDS("D:/CRC_pathway_coverage_selected.rds")

cat("\nFUNCTIONAL DATA DIMENSIONS\n")
cat("Gene families:", dim(gene_families), "\n")
cat("Pathway abundance:", dim(pathway_abundance), "\n")
cat("Pathway coverage:", dim(pathway_coverage), "\n")

# 12. Inspect small functional subsets
gene_subset <- as.matrix(
  gene_families[
    seq_len(min(10, nrow(gene_families))),
    seq_len(min(10, ncol(gene_families))),
    drop = FALSE
  ]
)

pathway_subset <- as.matrix(
  pathway_abundance[
    seq_len(min(20, nrow(pathway_abundance))),
    seq_len(min(10, ncol(pathway_abundance))),
    drop = FALSE
  ]
)

write.csv(
  gene_subset,
  file.path(out_dir, "CRC_gene_family_subset.csv")
)

write.csv(
  pathway_subset,
  file.path(out_dir, "CRC_pathway_subset.csv")
)

# 13. Save metadata copy for inspection
write.csv(
  crc_metadata,
  file.path(out_dir, "CRC_metadata_inspection.csv"),
  row.names = FALSE
)

cat("\nCRC INSPECTION COMPLETE!\n")
cat("Output folder:", out_dir, "\n")









# ==========================================================
# CRC CASE vs HEALTHY CONTROL INSPECTION
# Descriptive summaries only - no statistical testing
# ==========================================================

# 1. Output folder
out_dir <- "D:/CRC_inspection"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 2. Load original files
crc_original <- read.csv(
  "D:/abundance/CRC_abundance.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

crc_metadata <- read.csv(
  "D:/abundance/CRC_metadata.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# 3. Extract taxon names and sample IDs
taxon_names <- crc_original[[1]]
abundance_sample_ids <- colnames(crc_original)[-1]
metadata_sample_ids <- crc_metadata$sample_id

# 4. Check sample ID uniqueness
stopifnot(!anyDuplicated(abundance_sample_ids))
stopifnot(!anyDuplicated(metadata_sample_ids))

# 5. Match metadata to abundance table sample order
metadata_match <- match(
  abundance_sample_ids,
  metadata_sample_ids
)

if (anyNA(metadata_match)) {
  stop("Some abundance sample IDs are missing from metadata.")
}

crc_metadata_aligned <- crc_metadata[metadata_match, ]

stopifnot(
  identical(
    abundance_sample_ids,
    crc_metadata_aligned$sample_id
  )
)

# 6. Convert abundance values into a numeric matrix
crc_abundance <- as.matrix(
  data.frame(
    lapply(crc_original[-1], as.numeric),
    check.names = FALSE
  )
)

rownames(crc_abundance) <- taxon_names

# 7. Identify CRC and control samples
cat("\nGROUP COUNTS:\n")
print(table(crc_metadata_aligned$study_condition))

crc_samples <- which(
  crc_metadata_aligned$study_condition == "CRC"
)

control_samples <- which(
  crc_metadata_aligned$study_condition == "control"
)

if (length(crc_samples) == 0 || length(control_samples) == 0) {
  stop("Could not identify both CRC and control groups.")
}

# 8. Split abundance matrix by group
crc_case_abundance <- crc_abundance[
  , crc_samples, drop = FALSE
]

crc_control_abundance <- crc_abundance[
  , control_samples, drop = FALSE
]

cat("\nGROUP MATRIX DIMENSIONS:\n")
cat("CRC cases:", dim(crc_case_abundance), "\n")
cat("Healthy controls:", dim(crc_control_abundance), "\n")

# 9. Export complete group-specific abundance tables
case_table <- data.frame(
  Taxon = rownames(crc_case_abundance),
  crc_case_abundance,
  check.names = FALSE
)

control_table <- data.frame(
  Taxon = rownames(crc_control_abundance),
  crc_control_abundance,
  check.names = FALSE
)

write.csv(
  case_table,
  file.path(out_dir, "CRC_cases_abundance.csv"),
  row.names = FALSE
)

write.csv(
  control_table,
  file.path(out_dir, "CRC_controls_abundance.csv"),
  row.names = FALSE
)

# 10. Calculate descriptive summaries for each group
summarise_group <- function(mat, group_name) {
  data.frame(
    Taxon = rownames(mat),
    Group = group_name,
    Number_of_samples = ncol(mat),
    Mean_abundance = rowMeans(mat, na.rm = TRUE),
    Median_abundance = apply(mat, 1, median, na.rm = TRUE),
    Prevalence_percent = rowMeans(mat > 0, na.rm = TRUE) * 100,
    check.names = FALSE
  )
}

case_summary <- summarise_group(
  crc_case_abundance,
  "CRC"
)

control_summary <- summarise_group(
  crc_control_abundance,
  "Healthy_control"
)

# 11. Combine both group summaries
group_summary <- rbind(
  case_summary,
  control_summary
)

write.csv(
  group_summary,
  file.path(out_dir, "CRC_group_summaries.csv"),
  row.names = FALSE
)

# 12. Create side-by-side comparison table
comparison_table <- merge(
  case_summary,
  control_summary,
  by = "Taxon",
  suffixes = c("_CRC", "_Control")
)

comparison_table$Mean_abundance_difference <-
  comparison_table$Mean_abundance_CRC -
  comparison_table$Mean_abundance_Control

comparison_table$Prevalence_difference <-
  comparison_table$Prevalence_percent_CRC -
  comparison_table$Prevalence_percent_Control

write.csv(
  comparison_table,
  file.path(out_dir, "CRC_case_control_comparison.csv"),
  row.names = FALSE
)

# 13. Display a small preview
cat("\nTOP 15 TAXA BY MEAN ABUNDANCE IN CRC CASES:\n")
print(
  head(
    case_summary[
      order(-case_summary$Mean_abundance),
    ],
    15
  )
)

cat("\nTOP 15 TAXA BY MEAN ABUNDANCE IN CONTROLS:\n")
print(
  head(
    control_summary[
      order(-control_summary$Mean_abundance),
    ],
    15
  )
)

cat("\nTOP 15 TAXA BY PREVALENCE IN CRC CASES:\n")
print(
  head(
    case_summary[
      order(-case_summary$Prevalence_percent),
    ],
    15
  )
)

cat("\nTOP 15 TAXA BY PREVALENCE IN CONTROLS:\n")
print(
  head(
    control_summary[
      order(-control_summary$Prevalence_percent),
    ],
    15
  )
)

cat("\nCRC CASE-CONTROL INSPECTION COMPLETE.\n")
cat("Files saved in:", out_dir, "\n")















# ============================================================
# FYP: IBD DATASET - INITIAL INSPECTION
# Study: HMP_2019_ibdmdb
# ============================================================

# 1. Create output folder
output_dir <- "D:/IBD_inspection"

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# 2. Load processed files
ibd_original <- read.csv(
  "D:/abundance/IBD_abundance.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

ibd_metadata <- read.csv(
  "D:/abundance/IBD_metadata.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# 3. Inspect dimensions and column names
cat("\n--- DATASET DIMENSIONS ---\n")
cat("Abundance:", nrow(ibd_original), "taxa x",
    ncol(ibd_original) - 1, "samples\n")

cat("Metadata:", nrow(ibd_metadata), "samples x",
    ncol(ibd_metadata), "variables\n")

cat("\n--- METADATA COLUMNS ---\n")
print(names(ibd_metadata))

# 4. Check sample IDs
if (!"sample_id" %in% names(ibd_metadata)) {
  stop("sample_id column not found in metadata.")
}

taxon_names <- ibd_original[[1]]
abundance_sample_ids <- names(ibd_original)[-1]
metadata_sample_ids <- ibd_metadata$sample_id

cat("\n--- SAMPLE ID VALIDATION ---\n")
cat("Unique abundance sample IDs:",
    length(unique(abundance_sample_ids)), "\n")

cat("Unique metadata sample IDs:",
    length(unique(metadata_sample_ids)), "\n")

cat("Duplicate abundance IDs:",
    sum(duplicated(abundance_sample_ids)), "\n")

cat("Duplicate metadata IDs:",
    sum(duplicated(metadata_sample_ids)), "\n")

# 5. Match metadata to abundance sample order
if (anyDuplicated(abundance_sample_ids) > 0 ||
    anyDuplicated(metadata_sample_ids) > 0) {
  stop("Duplicate sample IDs detected. Resolve before proceeding.")
}

metadata_order <- match(
  abundance_sample_ids,
  metadata_sample_ids
)

if (any(is.na(metadata_order))) {
  stop("Some abundance sample IDs are missing from metadata.")
}

ibd_metadata <- ibd_metadata[metadata_order, , drop = FALSE]

stopifnot(
  identical(
    as.character(abundance_sample_ids),
    as.character(ibd_metadata$sample_id)
  )
)

cat("Sample IDs successfully matched and aligned.\n")

# 6. Convert abundance data into numeric matrix
ibd_abundance <- as.data.frame(
  lapply(ibd_original[-1], as.numeric),
  check.names = FALSE
)

ibd_abundance <- as.matrix(ibd_abundance)
rownames(ibd_abundance) <- taxon_names

# 7. Basic abundance checks
cat("\n--- ABUNDANCE VALIDATION ---\n")
cat("Missing values:", sum(is.na(ibd_abundance)), "\n")
cat("Zero abundance entries:", sum(ibd_abundance == 0, na.rm = TRUE), "\n")
cat("Negative values:", sum(ibd_abundance < 0, na.rm = TRUE), "\n")

# 8. Generate taxonomic summary
ibd_taxa_summary <- data.frame(
  Taxon = rownames(ibd_abundance),
  Mean_abundance = rowMeans(ibd_abundance, na.rm = TRUE),
  Median_abundance = apply(ibd_abundance, 1, median, na.rm = TRUE),
  Prevalence_percent =
    rowMeans(ibd_abundance > 0, na.rm = TRUE) * 100
)

ibd_taxa_summary <- ibd_taxa_summary[
  order(-ibd_taxa_summary$Mean_abundance),
]

# 9. Top prevalent taxa
ibd_top_prevalent <- ibd_taxa_summary[
  order(-ibd_taxa_summary$Prevalence_percent),
]

# 10. Export complete taxonomic table
ibd_complete_table <- data.frame(
  Taxon = rownames(ibd_abundance),
  ibd_abundance,
  check.names = FALSE
)

write.csv(
  ibd_complete_table,
  file.path(output_dir, "IBD_complete_taxonomic_table.csv"),
  row.names = FALSE
)

# 11. Export taxonomic summaries
write.csv(
  ibd_taxa_summary,
  file.path(output_dir, "IBD_taxa_summary.csv"),
  row.names = FALSE
)

write.csv(
  head(ibd_top_prevalent, 50),
  file.path(output_dir, "IBD_top_prevalent_taxa.csv"),
  row.names = FALSE
)

# 12. Export a small taxonomic subset
ibd_taxa_subset <- data.frame(
  Taxon = rownames(ibd_abundance)[1:min(20, nrow(ibd_abundance))],
  ibd_abundance[1:min(20, nrow(ibd_abundance)), 
                1:min(10, ncol(ibd_abundance)), drop = FALSE],
  check.names = FALSE
)

write.csv(
  ibd_taxa_subset,
  file.path(output_dir, "IBD_taxa_subset.csv"),
  row.names = FALSE
)

# 13. Metadata inspection
metadata_overview <- data.frame(
  Variable = names(ibd_metadata),
  Non_missing_values = sapply(
    ibd_metadata,
    function(x) sum(!is.na(x) & x != "")
  ),
  Missing_values = sapply(
    ibd_metadata,
    function(x) sum(is.na(x) | x == "")
  )
)

write.csv(
  metadata_overview,
  file.path(output_dir, "IBD_metadata_inspection.csv"),
  row.names = FALSE
)

# 14. Print important metadata distributions
cat("\n--- STUDY CONDITION ---\n")
if ("study_condition" %in% names(ibd_metadata)) {
  print(table(ibd_metadata$study_condition, useNA = "ifany"))
}

cat("\n--- DISEASE ---\n")
if ("disease" %in% names(ibd_metadata)) {
  print(table(ibd_metadata$disease, useNA = "ifany"))
}

cat("\n--- SAMPLE TYPE ---\n")
if ("sample_type" %in% names(ibd_metadata)) {
  print(table(ibd_metadata$sample_type, useNA = "ifany"))
}

cat("\n--- TAXONOMIC SUMMARY: TOP 15 ---\n")
print(head(ibd_taxa_summary, 15))

cat("\n--- METADATA OVERVIEW ---\n")
print(metadata_overview)

cat("\nIBD INITIAL INSPECTION COMPLETED.\n")
cat("Files saved in:", output_dir, "\n")










# ============================================================
# FYP: IBD CASE-CONTROL SEPARATION
# ============================================================

output_dir <- "D:/IBD_inspection"

# 1. Reload and align data
ibd_original <- read.csv(
  "D:/abundance/IBD_abundance.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

ibd_metadata <- read.csv(
  "D:/abundance/IBD_metadata.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

taxon_names <- ibd_original[[1]]
sample_ids <- names(ibd_original)[-1]

metadata_order <- match(sample_ids, ibd_metadata$sample_id)

if (any(is.na(metadata_order))) {
  stop("Sample IDs do not match.")
}

ibd_metadata <- ibd_metadata[metadata_order, , drop = FALSE]

stopifnot(identical(
  as.character(sample_ids),
  as.character(ibd_metadata$sample_id)
))

ibd_abundance <- as.matrix(
  data.frame(
    lapply(ibd_original[-1], as.numeric),
    check.names = FALSE
  )
)

rownames(ibd_abundance) <- taxon_names

# 2. Inspect important metadata
cat("\n--- DISEASE SUBTYPE ---\n")
print(table(ibd_metadata$disease_subtype, useNA = "ifany"))

cat("\n--- BODY SITE ---\n")
print(table(ibd_metadata$body_site, useNA = "ifany"))

cat("\n--- SUBJECT ID CHECK ---\n")
cat("Unique subjects:", length(unique(ibd_metadata$subject_id)), "\n")
cat("Duplicate subject IDs:", sum(duplicated(ibd_metadata$subject_id)), "\n")

cat("\n--- GROUP ---\n")
print(table(ibd_metadata$group, useNA = "ifany"))

# 3. Identify case and control samples
ibd_cases <- which(ibd_metadata$study_condition == "IBD")
ibd_controls <- which(ibd_metadata$study_condition == "control")

if (length(ibd_cases) == 0 || length(ibd_controls) == 0) {
  stop("Could not identify both IBD and control groups.")
}

# 4. Split abundance matrix
ibd_case_abundance <- ibd_abundance[, ibd_cases, drop = FALSE]
ibd_control_abundance <- ibd_abundance[, ibd_controls, drop = FALSE]

cat("\n--- GROUP DIMENSIONS ---\n")
cat("IBD cases:", nrow(ibd_case_abundance), "taxa x",
    ncol(ibd_case_abundance), "samples\n")

cat("Controls:", nrow(ibd_control_abundance), "taxa x",
    ncol(ibd_control_abundance), "samples\n")

# 5. Export separate abundance matrices
write.csv(
  data.frame(Taxon = rownames(ibd_case_abundance),
             ibd_case_abundance, check.names = FALSE),
  file.path(output_dir, "IBD_cases_abundance.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(Taxon = rownames(ibd_control_abundance),
             ibd_control_abundance, check.names = FALSE),
  file.path(output_dir, "IBD_controls_abundance.csv"),
  row.names = FALSE
)

# 6. Function for descriptive group summaries
summarise_group <- function(mat, group_name) {
  data.frame(
    Taxon = rownames(mat),
    Group = group_name,
    Number_of_samples = ncol(mat),
    Mean_abundance = rowMeans(mat, na.rm = TRUE),
    Median_abundance = apply(mat, 1, median, na.rm = TRUE),
    Prevalence_percent =
      rowMeans(mat > 0, na.rm = TRUE) * 100
  )
}

ibd_case_summary <- summarise_group(
  ibd_case_abundance, "IBD"
)

ibd_control_summary <- summarise_group(
  ibd_control_abundance, "Control"
)

# 7. Combine summaries
ibd_group_summaries <- rbind(
  ibd_case_summary,
  ibd_control_summary
)

write.csv(
  ibd_group_summaries,
  file.path(output_dir, "IBD_group_summaries.csv"),
  row.names = FALSE
)

# 8. Side-by-side comparison
ibd_comparison <- merge(
  ibd_case_summary,
  ibd_control_summary,
  by = "Taxon",
  suffixes = c("_IBD", "_Control")
)

ibd_comparison$Mean_abundance_difference <-
  ibd_comparison$Mean_abundance_IBD -
  ibd_comparison$Mean_abundance_Control

ibd_comparison$Prevalence_difference <-
  ibd_comparison$Prevalence_percent_IBD -
  ibd_comparison$Prevalence_percent_Control

write.csv(
  ibd_comparison,
  file.path(output_dir, "IBD_case_control_comparison.csv"),
  row.names = FALSE
)

# 9. Print top taxa for inspection
cat("\n--- TOP 15 IBD TAXA BY MEAN ABUNDANCE ---\n")
print(head(
  ibd_case_summary[
    order(-ibd_case_summary$Mean_abundance), ],
  15
))

cat("\n--- TOP 15 CONTROL TAXA BY MEAN ABUNDANCE ---\n")
print(head(
  ibd_control_summary[
    order(-ibd_control_summary$Mean_abundance), ],
  15
))

cat("\n--- TOP 15 IBD TAXA BY PREVALENCE ---\n")
print(head(
  ibd_case_summary[
    order(-ibd_case_summary$Prevalence_percent), ],
  15
))

cat("\nIBD CASE-CONTROL SEPARATION COMPLETED.\n")
cat("Files saved in:", output_dir, "\n")











# ============================================================
# FYP: IBD CASE-CONTROL SEPARATION
# ============================================================

output_dir <- "D:/IBD_inspection"

# 1. Reload and align data
ibd_original <- read.csv(
  "D:/abundance/IBD_abundance.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

ibd_metadata <- read.csv(
  "D:/abundance/IBD_metadata.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

taxon_names <- ibd_original[[1]]
sample_ids <- names(ibd_original)[-1]

metadata_order <- match(sample_ids, ibd_metadata$sample_id)

if (any(is.na(metadata_order))) {
  stop("Sample IDs do not match.")
}

ibd_metadata <- ibd_metadata[metadata_order, , drop = FALSE]

stopifnot(identical(
  as.character(sample_ids),
  as.character(ibd_metadata$sample_id)
))

ibd_abundance <- as.matrix(
  data.frame(
    lapply(ibd_original[-1], as.numeric),
    check.names = FALSE
  )
)

rownames(ibd_abundance) <- taxon_names

# 2. Inspect important metadata
cat("\n--- DISEASE SUBTYPE ---\n")
print(table(ibd_metadata$disease_subtype, useNA = "ifany"))

cat("\n--- BODY SITE ---\n")
print(table(ibd_metadata$body_site, useNA = "ifany"))

cat("\n--- SUBJECT ID CHECK ---\n")
cat("Unique subjects:", length(unique(ibd_metadata$subject_id)), "\n")
cat("Duplicate subject IDs:", sum(duplicated(ibd_metadata$subject_id)), "\n")

cat("\n--- GROUP ---\n")
print(table(ibd_metadata$group, useNA = "ifany"))

# 3. Identify case and control samples
ibd_cases <- which(ibd_metadata$study_condition == "IBD")
ibd_controls <- which(ibd_metadata$study_condition == "control")

if (length(ibd_cases) == 0 || length(ibd_controls) == 0) {
  stop("Could not identify both IBD and control groups.")
}

# 4. Split abundance matrix
ibd_case_abundance <- ibd_abundance[, ibd_cases, drop = FALSE]
ibd_control_abundance <- ibd_abundance[, ibd_controls, drop = FALSE]

cat("\n--- GROUP DIMENSIONS ---\n")
cat("IBD cases:", nrow(ibd_case_abundance), "taxa x",
    ncol(ibd_case_abundance), "samples\n")

cat("Controls:", nrow(ibd_control_abundance), "taxa x",
    ncol(ibd_control_abundance), "samples\n")

# 5. Export separate abundance matrices
write.csv(
  data.frame(Taxon = rownames(ibd_case_abundance),
             ibd_case_abundance, check.names = FALSE),
  file.path(output_dir, "IBD_cases_abundance.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(Taxon = rownames(ibd_control_abundance),
             ibd_control_abundance, check.names = FALSE),
  file.path(output_dir, "IBD_controls_abundance.csv"),
  row.names = FALSE
)

# 6. Function for descriptive group summaries
summarise_group <- function(mat, group_name) {
  data.frame(
    Taxon = rownames(mat),
    Group = group_name,
    Number_of_samples = ncol(mat),
    Mean_abundance = rowMeans(mat, na.rm = TRUE),
    Median_abundance = apply(mat, 1, median, na.rm = TRUE),
    Prevalence_percent =
      rowMeans(mat > 0, na.rm = TRUE) * 100
  )
}

ibd_case_summary <- summarise_group(
  ibd_case_abundance, "IBD"
)

ibd_control_summary <- summarise_group(
  ibd_control_abundance, "Control"
)

# 7. Combine summaries
ibd_group_summaries <- rbind(
  ibd_case_summary,
  ibd_control_summary
)

write.csv(
  ibd_group_summaries,
  file.path(output_dir, "IBD_group_summaries.csv"),
  row.names = FALSE
)

# 8. Side-by-side comparison
ibd_comparison <- merge(
  ibd_case_summary,
  ibd_control_summary,
  by = "Taxon",
  suffixes = c("_IBD", "_Control")
)

ibd_comparison$Mean_abundance_difference <-
  ibd_comparison$Mean_abundance_IBD -
  ibd_comparison$Mean_abundance_Control

ibd_comparison$Prevalence_difference <-
  ibd_comparison$Prevalence_percent_IBD -
  ibd_comparison$Prevalence_percent_Control

write.csv(
  ibd_comparison,
  file.path(output_dir, "IBD_case_control_comparison.csv"),
  row.names = FALSE
)

# 9. Print top taxa for inspection
cat("\n--- TOP 15 IBD TAXA BY MEAN ABUNDANCE ---\n")
print(head(
  ibd_case_summary[
    order(-ibd_case_summary$Mean_abundance), ],
  15
))

cat("\n--- TOP 15 CONTROL TAXA BY MEAN ABUNDANCE ---\n")
print(head(
  ibd_control_summary[
    order(-ibd_control_summary$Mean_abundance), ],
  15
))

cat("\n--- TOP 15 IBD TAXA BY PREVALENCE ---\n")
print(head(
  ibd_case_summary[
    order(-ibd_case_summary$Prevalence_percent), ],
  15
))

cat("\nIBD CASE-CONTROL SEPARATION COMPLETED.\n")
cat("Files saved in:", output_dir, "\n")







# ============================================================
# FYP: IBD CASE-CONTROL SEPARATION
# ============================================================

output_dir <- "D:/IBD_inspection"

# 1. Reload and align data
ibd_original <- read.csv(
  "D:/abundance/IBD_abundance.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

ibd_metadata <- read.csv(
  "D:/abundance/IBD_metadata.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

taxon_names <- ibd_original[[1]]
sample_ids <- names(ibd_original)[-1]

metadata_order <- match(sample_ids, ibd_metadata$sample_id)

if (any(is.na(metadata_order))) {
  stop("Sample IDs do not match.")
}

ibd_metadata <- ibd_metadata[metadata_order, , drop = FALSE]

stopifnot(identical(
  as.character(sample_ids),
  as.character(ibd_metadata$sample_id)
))

ibd_abundance <- as.matrix(
  data.frame(
    lapply(ibd_original[-1], as.numeric),
    check.names = FALSE
  )
)

rownames(ibd_abundance) <- taxon_names

# 2. Inspect important metadata
cat("\n--- DISEASE SUBTYPE ---\n")
print(table(ibd_metadata$disease_subtype, useNA = "ifany"))

cat("\n--- BODY SITE ---\n")
print(table(ibd_metadata$body_site, useNA = "ifany"))

cat("\n--- SUBJECT ID CHECK ---\n")
cat("Unique subjects:", length(unique(ibd_metadata$subject_id)), "\n")
cat("Duplicate subject IDs:", sum(duplicated(ibd_metadata$subject_id)), "\n")

cat("\n--- GROUP ---\n")
print(table(ibd_metadata$group, useNA = "ifany"))

# 3. Identify case and control samples
ibd_cases <- which(ibd_metadata$study_condition == "IBD")
ibd_controls <- which(ibd_metadata$study_condition == "control")

if (length(ibd_cases) == 0 || length(ibd_controls) == 0) {
  stop("Could not identify both IBD and control groups.")
}

# 4. Split abundance matrix
ibd_case_abundance <- ibd_abundance[, ibd_cases, drop = FALSE]
ibd_control_abundance <- ibd_abundance[, ibd_controls, drop = FALSE]

cat("\n--- GROUP DIMENSIONS ---\n")
cat("IBD cases:", nrow(ibd_case_abundance), "taxa x",
    ncol(ibd_case_abundance), "samples\n")

cat("Controls:", nrow(ibd_control_abundance), "taxa x",
    ncol(ibd_control_abundance), "samples\n")

# 5. Export separate abundance matrices
write.csv(
  data.frame(Taxon = rownames(ibd_case_abundance),
             ibd_case_abundance, check.names = FALSE),
  file.path(output_dir, "IBD_cases_abundance.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(Taxon = rownames(ibd_control_abundance),
             ibd_control_abundance, check.names = FALSE),
  file.path(output_dir, "IBD_controls_abundance.csv"),
  row.names = FALSE
)

# 6. Function for descriptive group summaries
summarise_group <- function(mat, group_name) {
  data.frame(
    Taxon = rownames(mat),
    Group = group_name,
    Number_of_samples = ncol(mat),
    Mean_abundance = rowMeans(mat, na.rm = TRUE),
    Median_abundance = apply(mat, 1, median, na.rm = TRUE),
    Prevalence_percent =
      rowMeans(mat > 0, na.rm = TRUE) * 100
  )
}

ibd_case_summary <- summarise_group(
  ibd_case_abundance, "IBD"
)

ibd_control_summary <- summarise_group(
  ibd_control_abundance, "Control"
)

# 7. Combine summaries
ibd_group_summaries <- rbind(
  ibd_case_summary,
  ibd_control_summary
)

write.csv(
  ibd_group_summaries,
  file.path(output_dir, "IBD_group_summaries.csv"),
  row.names = FALSE
)

# 8. Side-by-side comparison
ibd_comparison <- merge(
  ibd_case_summary,
  ibd_control_summary,
  by = "Taxon",
  suffixes = c("_IBD", "_Control")
)

ibd_comparison$Mean_abundance_difference <-
  ibd_comparison$Mean_abundance_IBD -
  ibd_comparison$Mean_abundance_Control

ibd_comparison$Prevalence_difference <-
  ibd_comparison$Prevalence_percent_IBD -
  ibd_comparison$Prevalence_percent_Control

write.csv(
  ibd_comparison,
  file.path(output_dir, "IBD_case_control_comparison.csv"),
  row.names = FALSE
)

# 9. Print top taxa for inspection
cat("\n--- TOP 15 IBD TAXA BY MEAN ABUNDANCE ---\n")
print(head(
  ibd_case_summary[
    order(-ibd_case_summary$Mean_abundance), ],
  15
))

cat("\n--- TOP 15 CONTROL TAXA BY MEAN ABUNDANCE ---\n")
print(head(
  ibd_control_summary[
    order(-ibd_control_summary$Mean_abundance), ],
  15
))

cat("\n--- TOP 15 IBD TAXA BY PREVALENCE ---\n")
print(head(
  ibd_case_summary[
    order(-ibd_case_summary$Prevalence_percent), ],
  15
))

cat("\nIBD CASE-CONTROL SEPARATION COMPLETED.\n")
cat("Files saved in:", output_dir, "\n")






list.files("D:/IBD_inspection")








# Load abundance data
abundance <- readRDS("D:/FYP_clean_data/Cirrhosis_abundance.rds")
# Inspect object structure
class(abundance)
typeof(abundance)
dim(abundance)
names(abundance)

# Inspect first few levels of structure
str(abundance, max.level = 2)

# Check row and column names
head(rownames(abundance))
head(colnames(abundance))









# Check the assay name
assayNames(abundance)

# Check dimensions and data type
dim(assay(abundance))
class(assay(abundance))

# Inspect a small section of the abundance matrix
assay(abundance)[1:5, 1:5]

# Check abundance value distribution
summary(as.vector(assay(abundance)))








# Load the package
library(SummarizedExperiment)

# Check assay names
SummarizedExperiment::assayNames(abundance)

# Check the assay directly
dim(SummarizedExperiment::assay(abundance))
class(SummarizedExperiment::assay(abundance))

# Inspect a small section
SummarizedExperiment::assay(abundance)[1:5, 1:5]

# Check abundance values
summary(as.vector(SummarizedExperiment::assay(abundance)))





# Check metadata columns
colnames(as.data.frame(colData(abundance)))

# Inspect first few metadata rows
head(as.data.frame(colData(abundance)))

# Check sample IDs
head(colnames(abundance), 10)

# Check whether sample IDs are unique
anyDuplicated(colnames(abundance))






metadata <- as.data.frame(colData(abundance))

# Study distribution
table(metadata$study_name)

# Case/control distribution
table(metadata$study_condition, useNA = "ifany")

# Disease labels
table(metadata$disease, useNA = "ifany")

# Disease subtype labels
table(metadata$disease_subtype, useNA = "ifany")

# Cross-check condition against disease
table(metadata$study_condition, metadata$disease, useNA = "ifany")

# Check subject duplication
sum(duplicated(metadata$subject_id))




# Check whether metadata rownames match abundance columns
identical(rownames(metadata), colnames(abundance))

# Check whether subject IDs match sample IDs
identical(metadata$subject_id, colnames(abundance))

# Check sample ID differences
setdiff(colnames(abundance), rownames(metadata))
setdiff(rownames(metadata), colnames(abundance))

# Check relative abundance totals per sample
summary(colSums(SummarizedExperiment::assay(abundance)))








# Extract relative abundance matrix
abundance_matrix <- SummarizedExperiment::assay(abundance)

# Identify groups
cirrhosis_samples <- rownames(metadata)[metadata$study_condition == "cirrhosis"]
control_samples <- rownames(metadata)[metadata$study_condition == "control"]

# Separate abundance matrices
cirrhosis_cases <- abundance_matrix[, cirrhosis_samples, drop = FALSE]
cirrhosis_controls <- abundance_matrix[, control_samples, drop = FALSE]

# Check dimensions
dim(cirrhosis_cases)
dim(cirrhosis_controls)

# Confirm sample counts
length(cirrhosis_samples)
length(control_samples)

# Verify no samples were lost
ncol(cirrhosis_cases) + ncol(cirrhosis_controls)









# Function to calculate taxonomic summaries
calculate_summary <- function(mat, group_name) {
  data.frame(
    Taxon = rownames(mat),
    Group = group_name,
    Mean_abundance = rowMeans(mat, na.rm = TRUE),
    Median_abundance = apply(mat, 1, median, na.rm = TRUE),
    Prevalence_percent = rowMeans(mat > 0, na.rm = TRUE) * 100
  )
}

# Generate summaries
case_summary <- calculate_summary(cirrhosis_cases, "Cirrhosis")
control_summary <- calculate_summary(cirrhosis_controls, "Healthy_Control")

# Combine summaries
cirrhosis_summary <- rbind(case_summary, control_summary)

# Inspect
head(cirrhosis_summary)

# Top 15 prevalent taxa in cases
cirrhosis_top15 <- case_summary[
  order(-case_summary$Prevalence_percent),
]

head(cirrhosis_top15, 15)

# Top 15 prevalent taxa in controls
control_top15 <- control_summary[
  order(-control_summary$Prevalence_percent),
]

head(control_top15, 15)






# Combine case and control summaries side by side
cirrhosis_comparison <- merge(
  case_summary,
  control_summary,
  by = "Taxon",
  suffixes = c("_Cirrhosis", "_Control")
)

# Calculate descriptive prevalence difference
cirrhosis_comparison$Prevalence_difference <-
  cirrhosis_comparison$Prevalence_percent_Cirrhosis -
  cirrhosis_comparison$Prevalence_percent_Control

# Sort by largest positive prevalence difference
cirrhosis_comparison <- cirrhosis_comparison[
  order(-cirrhosis_comparison$Prevalence_difference),
]

# Inspect top 15
head(cirrhosis_comparison, 15)
dir.create("D:/Cirrhosis_inspection", showWarnings = FALSE)
write.csv(cirrhosis_cases,
          "D:/Cirrhosis_inspection/Cirrhosis_cases_abundance.csv")

write.csv(cirrhosis_controls,
          "D:/Cirrhosis_inspection/Cirrhosis_controls_abundance.csv")

write.csv(cirrhosis_summary,
          "D:/Cirrhosis_inspection/Cirrhosis_group_summaries.csv",
          row.names = FALSE)

write.csv(cirrhosis_comparison,
          "D:/Cirrhosis_inspection/Cirrhosis_case_control_comparison.csv",
          row.names = FALSE)




list.files("D:/Cirrhosis_inspection")











list.files(
  "D:/FYP_clean_data",
  pattern = "\\.rds$",
  full.names = TRUE,
  ignore.case = TRUE
)




list.files(
  "D:/FYP_clean_data",
  pattern = "MetaCardis",
  full.names = TRUE,
  ignore.case = TRUE
)




list.files(
  "D:/FYP_clean_data",
  full.names = FALSE
)


list.files(
  "D:/",
  pattern = "IBD",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)







obesity_metadata <- read.csv(
  "D:/FYP_clean_data/AsnicarF_2021_BMI_metadata.csv"
)

dim(obesity_metadata)

colnames(obesity_metadata)

head(obesity_metadata)

str(obesity_metadata)
table(obesity_metadata$study_condition, useNA = "ifany")
table(obesity_metadata$disease, useNA = "ifany")
table(obesity_metadata$BMI_group, useNA = "ifany")
table(
  obesity_metadata$study_condition,
  obesity_metadata$BMI_group,
  useNA = "ifany"
)

summary(obesity_metadata$BMI)

length(unique(obesity_metadata$sample_id))
length(unique(obesity_metadata$subject_id))

sum(is.na(obesity_metadata$BMI))
sum(is.na(obesity_metadata$subject_id))

sum(duplicated(obesity_metadata$sample_id))
sum(duplicated(obesity_metadata$subject_id))
list.files(
  "D:/FYP_clean_data",
  pattern = "AsnicarF_2021_BMI",
  full.names = TRUE
)

obesity_abundance <- readRDS(
  "D:/FYP_clean_data/AsnicarF_2021_BMI_abundance.rds"
)

class(obesity_abundance)
dim(obesity_abundance)



assayNames(obesity_abundance)

head(rownames(obesity_abundance))

head(colnames(obesity_abundance))

head(assay(obesity_abundance))



obesity_samples <- colnames(obesity_abundance)
metadata_samples <- obesity_metadata$sample_id

length(obesity_samples)
length(metadata_samples)

sum(obesity_samples %in% metadata_samples)
sum(metadata_samples %in% obesity_samples)

identical(obesity_samples, metadata_samples)





obesity_matrix <- assay(obesity_abundance, "relative_abundance")

range(obesity_matrix, na.rm = TRUE)

summary(colSums(obesity_matrix, na.rm = TRUE))

sum(is.na(obesity_matrix))



obesity_metadata$BMI_group_final <- NA

obesity_metadata$BMI_group_final[
  obesity_metadata$BMI >= 30
] <- "obesity"

obesity_metadata$BMI_group_final[
  obesity_metadata$BMI < 25
] <- "reference"

table(obesity_metadata$BMI_group_final, useNA = "ifany")




# Confirm group dimensions
dim(obesity_cases)
dim(obesity_controls)

# Calculate statistics for obesity group
obesity_mean <- rowMeans(obesity_cases)
obesity_median <- apply(obesity_cases, 1, median)
obesity_prevalence <- rowMeans(obesity_cases > 0) * 100

# Calculate statistics for reference group
reference_mean <- rowMeans(obesity_controls)
reference_median <- apply(obesity_controls, 1, median)
reference_prevalence <- rowMeans(obesity_controls > 0) * 100

# Combine into one comparison table
obesity_comparison <- data.frame(
  Taxon = rownames(obesity_matrix),
  Obesity_Mean = obesity_mean,
  Obesity_Median = obesity_median,
  Obesity_Prevalence = obesity_prevalence,
  Reference_Mean = reference_mean,
  Reference_Median = reference_median,
  Reference_Prevalence = reference_prevalence,
  Prevalence_Difference = obesity_prevalence - reference_prevalence
)

# Sort by prevalence difference
obesity_comparison <- obesity_comparison[
  order(-obesity_comparison$Prevalence_Difference),
]

head(obesity_comparison, 15)



obesity_ids <- obesity_metadata$sample_id[
  obesity_metadata$BMI_group_final == "obesity"
]

reference_ids <- obesity_metadata$sample_id[
  obesity_metadata$BMI_group_final == "reference"
]

obesity_cases <- obesity_matrix[, obesity_ids, drop = FALSE]

obesity_controls <- obesity_matrix[, reference_ids, drop = FALSE]

dim(obesity_cases)
dim(obesity_controls)






head(colnames(obesity_matrix))
head(obesity_ids)

length(obesity_ids)
sum(obesity_ids %in% colnames(obesity_matrix))

identical(colnames(obesity_matrix), colnames(obesity_abundance))





obesity_ids <- obesity_metadata$sample_id[
  !is.na(obesity_metadata$BMI_group_final) &
    obesity_metadata$BMI_group_final == "obesity"
]

reference_ids <- obesity_metadata$sample_id[
  !is.na(obesity_metadata$BMI_group_final) &
    obesity_metadata$BMI_group_final == "reference"
]

length(obesity_ids)
length(reference_ids)

obesity_cases <- obesity_matrix[, obesity_ids, drop = FALSE]
obesity_controls <- obesity_matrix[, reference_ids, drop = FALSE]

dim(obesity_cases)
dim(obesity_controls)




obesity_comparison <- data.frame(
  Taxon = rownames(obesity_matrix),
  
  Obesity_Mean = rowMeans(obesity_cases),
  Obesity_Median = apply(obesity_cases, 1, median),
  Obesity_Prevalence = rowMeans(obesity_cases > 0) * 100,
  
  Reference_Mean = rowMeans(obesity_controls),
  Reference_Median = apply(obesity_controls, 1, median),
  Reference_Prevalence = rowMeans(obesity_controls > 0) * 100
)

obesity_comparison$Prevalence_Difference <-
  obesity_comparison$Obesity_Prevalence -
  obesity_comparison$Reference_Prevalence

obesity_comparison <- obesity_comparison[
  order(-obesity_comparison$Prevalence_Difference),
]

head(obesity_comparison, 15)






obesity_group_summaries <- data.frame(
  Group = c("Obesity", "Reference"),
  Sample_Count = c(160, 582),
  Mean_Abundance = c(mean(obesity_cases), mean(obesity_controls)),
  Median_Abundance = c(
    median(as.vector(obesity_cases)),
    median(as.vector(obesity_controls))
  )
)

dir.create("D:/Obesity_inspection", showWarnings = FALSE)

write.csv(
  obesity_comparison,
  "D:/Obesity_inspection/Obesity_case_control_comparison.csv",
  row.names = FALSE
)

write.csv(
  obesity_group_summaries,
  "D:/Obesity_inspection/Obesity_group_summaries.csv",
  row.names = FALSE
)

write.csv(
  obesity_cases,
  "D:/Obesity_inspection/Obesity_cases_abundance.csv"
)

write.csv(
  obesity_controls,
  "D:/Obesity_inspection/Obesity_reference_abundance.csv"
)

list.files("D:/Obesity_inspection")




head(obesity_comparison, 15)
obesity_group_summaries



library(curatedMetagenomicData)
library(dplyr)

target_studies <- c(
  "HMP_2019_t2d",
  "KarlssonFH_2013",
  "QinJ_2012",
  "LiSS_2016",
  "MetaCardis_2020_a",
  "HallAB_2017",
  "NielsenHB_2014",
  "IjazUZ_2017",
  "Heitz-BuschartA_2016",
  "LoombaR_2017"
)

available <- curatedMetagenomicData::sampleMetadata

study_check <- available %>%
  filter(study_name %in% target_studies) %>%
  group_by(study_name, study_condition) %>%
  summarise(
    sample_count = n(),
    .groups = "drop"
  ) %>%
  arrange(study_name, study_condition)

print(study_check, n = Inf)







library(curatedMetagenomicData)

candidate_studies <- c(
  "MetaCardis_2020_a",
  "QinJ_2012",
  "KarlssonFH_2013",
  "HallAB_2017",
  "NielsenHB_2014",
  "IjazUZ_2017",
  "LoombaR_2017",
  "HMP_2019_t2d",
  "LiSS_2016"
)

resource_check <- lapply(candidate_studies, function(study) {
  
  cat("\nChecking:", study, "\n")
  
  resources <- curatedMetagenomicData(
    paste0(study, "\\.relative_abundance$"),
    dryrun = TRUE
  )
  
  print(resources)
  
  data.frame(
    study_name = study,
    relative_abundance_available = length(resources) > 0
  )
})

resource_summary <- do.call(rbind, resource_check)

print(resource_summary)






library(curatedMetagenomicData)
library(SummarizedExperiment)
library(TreeSummarizedExperiment)
library(dplyr)

study_id <- "2022-10-19.MetaCardis_2020_a.relative_abundance"

# Download selected resource
metacardis_download <- curatedMetagenomicData(
  study_id,
  dryrun = FALSE
)

# Extract the dataset
if (inherits(metacardis_download, "SummarizedExperiment")) {
  metacardis <- metacardis_download
} else {
  metacardis <- metacardis_download[[1]]
}

# Save downloaded object
saveRDS(
  metacardis,
  "D:/FYP_clean_data/MetaCardis_2020_a_relative_abundance.rds"
)

# Basic inspection
cat("Dataset class:\n")
print(class(metacardis))

cat("\nDimensions:\n")
print(dim(metacardis))

cat("\nAvailable assays:\n")
print(assayNames(metacardis))

cat("\nMetadata columns:\n")
print(colnames(as.data.frame(colData(metacardis))))

cat("\nSample conditions:\n")
meta <- as.data.frame(colData(metacardis))

if ("study_condition" %in% colnames(meta)) {
  print(table(meta$study_condition, useNA = "ifany"))
}

cat("\nSample ID matching:\n")
print(head(colnames(metacardis)))
print(head(rownames(meta)))






library(SummarizedExperiment)
library(TreeSummarizedExperiment)
library(dplyr)

# Extract abundance matrix and metadata
abund <- assay(metacardis, "relative_abundance")
meta <- as.data.frame(colData(metacardis))

# 1. Verify complete sample ID alignment
cat("Exact sample ID alignment:\n")
print(identical(colnames(abund), rownames(meta)))

# 2. Check study and body site
cat("\nStudy names:\n")
print(table(meta$study_name, useNA = "ifany"))

cat("\nBody sites:\n")
print(table(meta$body_site, useNA = "ifany"))

# 3. Check abundance values
cat("\nAbundance matrix summary:\n")
print(summary(as.numeric(abund)))

cat("\nMissing abundance values:\n")
print(sum(is.na(abund)))

cat("\nNegative abundance values:\n")
print(sum(abund < 0, na.rm = TRUE))

# 4. Check sample abundance totals
sample_totals <- colSums(abund, na.rm = TRUE)

cat("\nSample abundance totals:\n")
print(summary(sample_totals))

cat("\nSamples with totals outside 95-105:\n")
print(sum(sample_totals < 95 | sample_totals > 105))

# 5. Check missingness in important metadata
important_columns <- c(
  "study_condition",
  "disease",
  "age",
  "gender",
  "BMI",
  "hba1c",
  "body_site"
)

missing_metadata <- sapply(
  meta[, intersect(important_columns, colnames(meta)), drop = FALSE],
  function(x) sum(is.na(x))
)

cat("\nMissing metadata values:\n")
print(missing_metadata)

# 6. Check T2D and control sample counts
cat("\nSelected group counts:\n")
print(table(
  meta$study_condition[
    meta$study_condition %in% c("T2D", "control")
  ]
))







# Identify samples with unusual abundance totals
low_total_samples <- names(sample_totals[
  sample_totals < 95 | sample_totals > 105
])

low_total_inspection <- data.frame(
  sample_id = low_total_samples,
  abundance_total = sample_totals[low_total_samples],
  study_condition = meta[low_total_samples, "study_condition"],
  disease = meta[low_total_samples, "disease"]
)

print(low_total_inspection)

# Check abundance totals separately by group
group_total_summary <- data.frame(
  sample_id = names(sample_totals),
  abundance_total = as.numeric(sample_totals),
  condition = meta$study_condition
) %>%
  filter(condition %in% c("T2D", "control")) %>%
  group_by(condition) %>%
  summarise(
    sample_count = n(),
    minimum_total = min(abundance_total),
    median_total = median(abundance_total),
    maximum_total = max(abundance_total),
    samples_below_95 = sum(abundance_total < 95),
    .groups = "drop"
  )

print(group_total_summary)







# Cross-tabulate the two disease-related metadata fields
cat("Study condition vs disease:\n")

print(
  table(
    meta$study_condition,
    meta$disease,
    useNA = "ifany"
  )
)

# Inspect all samples labelled control
control_metadata <- meta %>%
  filter(study_condition == "control") %>%
  select(
    subject_id,
    study_condition,
    disease,
    age,
    gender,
    BMI,
    hba1c
  )

print(control_metadata, n = 30)





# Reset missing-value printing option
options(na.print = "NA")

# Add sample IDs and inspect control metadata
control_metadata <- meta %>%
  mutate(sample_id = rownames(meta)) %>%
  filter(study_condition == "control") %>%
  select(
    sample_id,
    subject_id,
    study_condition,
    disease,
    age,
    gender,
    BMI,
    hba1c,
    treatment
  )

# Count disease labels within controls
print(
  control_metadata %>%
    count(disease, sort = TRUE),
  n = Inf
)

# Inspect samples labelled IGT or MS
control_metadata_flagged <- control_metadata %>%
  filter(disease != "healthy")

print(as.data.frame(control_metadata_flagged), row.names = FALSE)




# Count disease labels in the control group
control_counts <- as.data.frame(
  table(control_metadata$disease, useNA = "ifany")
)

colnames(control_counts) <- c("disease_label", "sample_count")

print(control_counts, row.names = FALSE)

# Inspect a few flagged samples
flagged_samples <- as.data.frame(
  control_metadata[control_metadata$disease != "healthy", ]
)

print(head(flagged_samples, 20), row.names = FALSE)

# Check current printing option
getOption("na.print")







# Compare clinical characteristics across control disease labels

control_characteristics <- meta %>%
  mutate(sample_id = rownames(meta)) %>%
  filter(study_condition == "control") %>%
  group_by(disease) %>%
  summarise(
    sample_count = n(),
    
    BMI_available = sum(!is.na(BMI)),
    median_BMI = median(BMI, na.rm = TRUE),
    
    HbA1c_available = sum(!is.na(hba1c)),
    median_HbA1c = median(hba1c, na.rm = TRUE),
    
    age_available = sum(!is.na(age)),
    median_age = median(age, na.rm = TRUE),
    
    .groups = "drop"
  )

print(as.data.frame(control_characteristics), row.names = FALSE)



# Add sample IDs to metadata
meta$sample_id <- rownames(meta)

# Define groups using the disease labels
t2d_samples <- meta %>%
  filter(
    study_condition == "T2D",
    disease == "T2D"
  )

healthy_samples <- meta %>%
  filter(
    disease == "healthy"
  )

ms_samples <- meta %>%
  filter(
    disease == "MS"
  )

igt_samples <- meta %>%
  filter(
    disease == "IGT"
  )

# Verify group sizes
group_counts <- data.frame(
  group = c("T2D", "Healthy", "Metabolic_syndrome", "IGT"),
  samples = c(
    nrow(t2d_samples),
    nrow(healthy_samples),
    nrow(ms_samples),
    nrow(igt_samples)
  )
)

print(group_counts, row.names = FALSE)

# Extract corresponding abundance matrices
t2d_abund <- abund[, t2d_samples$sample_id, drop = FALSE]

healthy_abund <- abund[
  , healthy_samples$sample_id, drop = FALSE
]

ms_abund <- abund[, ms_samples$sample_id, drop = FALSE]

igt_abund <- abund[, igt_samples$sample_id, drop = FALSE]

# Verify dimensions
cat("\nT2D dimensions:\n")
print(dim(t2d_abund))

cat("\nHealthy dimensions:\n")
print(dim(healthy_abund))

cat("\nMetabolic syndrome dimensions:\n")
print(dim(ms_abund))

cat("\nIGT dimensions:\n")
print(dim(igt_abund))









# Strict group definitions
t2d_samples <- meta %>%
  filter(
    study_condition == "T2D",
    disease == "T2D"
  )

healthy_samples <- meta %>%
  filter(
    study_condition == "control",
    disease == "healthy"
  )

ms_samples <- meta %>%
  filter(
    study_condition == "control",
    disease == "MS"
  )

igt_samples <- meta %>%
  filter(
    study_condition == "control",
    disease == "IGT"
  )

# Group counts
group_counts <- data.frame(
  group = c("T2D", "Healthy", "Metabolic_syndrome", "IGT"),
  samples = c(
    nrow(t2d_samples),
    nrow(healthy_samples),
    nrow(ms_samples),
    nrow(igt_samples)
  )
)

print(group_counts, row.names = FALSE)

# Extract abundance matrices
t2d_abund <- abund[, t2d_samples$sample_id, drop = FALSE]
healthy_abund <- abund[, healthy_samples$sample_id, drop = FALSE]
ms_abund <- abund[, ms_samples$sample_id, drop = FALSE]
igt_abund <- abund[, igt_samples$sample_id, drop = FALSE]

# Verify dimensions
print(dim(t2d_abund))
print(dim(healthy_abund))
print(dim(ms_abund))
print(dim(igt_abund))






library(dplyr)

# Create output directory
output_dir <- "D:/MetaCardis_inspection"

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# Helper function for taxonomic summaries
summarise_taxa <- function(x, group_name) {
  
  data.frame(
    taxon = rownames(x),
    group = group_name,
    mean_abundance = rowMeans(x, na.rm = TRUE),
    median_abundance = apply(x, 1, median, na.rm = TRUE),
    prevalence = rowMeans(x > 0, na.rm = TRUE) * 100,
    detected_samples = rowSums(x > 0, na.rm = TRUE)
  )
}

# Calculate summaries
t2d_summary <- summarise_taxa(t2d_abund, "T2D")
healthy_summary <- summarise_taxa(
  healthy_abund,
  "Healthy_control"
)

# Combine summaries
taxa_summary <- bind_rows(
  t2d_summary,
  healthy_summary
)

# Case-control comparison
comparison <- data.frame(
  taxon = rownames(abund),
  T2D_mean_abundance = rowMeans(t2d_abund, na.rm = TRUE),
  Healthy_mean_abundance = rowMeans(healthy_abund, na.rm = TRUE),
  T2D_median_abundance = apply(t2d_abund, 1, median, na.rm = TRUE),
  Healthy_median_abundance = apply(healthy_abund, 1, median, na.rm = TRUE),
  T2D_prevalence = rowMeans(t2d_abund > 0, na.rm = TRUE) * 100,
  Healthy_prevalence = rowMeans(healthy_abund > 0, na.rm = TRUE) * 100
)

comparison$prevalence_difference <- (
  comparison$T2D_prevalence -
    comparison$Healthy_prevalence
)

# Sort by prevalence difference
comparison <- comparison %>%
  arrange(desc(prevalence_difference))

# Group summaries
group_summaries <- data.frame(
  group = c("T2D", "Healthy_control"),
  sample_count = c(ncol(t2d_abund), ncol(healthy_abund)),
  taxa_count = c(nrow(t2d_abund), nrow(healthy_abund)),
  mean_sample_abundance_total = c(
    mean(colSums(t2d_abund)),
    mean(colSums(healthy_abund))
  ),
  median_sample_abundance_total = c(
    median(colSums(t2d_abund)),
    median(colSums(healthy_abund))
  )
)

# Export raw abundance matrices
write.csv(
  data.frame(taxon = rownames(t2d_abund), t2d_abund),
  file.path(output_dir, "MetaCardis_T2D_cases_abundance.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(taxon = rownames(healthy_abund), healthy_abund),
  file.path(output_dir, "MetaCardis_T2D_healthy_controls_abundance.csv"),
  row.names = FALSE
)

# Export summaries
write.csv(
  taxa_summary,
  file.path(output_dir, "MetaCardis_T2D_taxa_summary.csv"),
  row.names = FALSE
)

write.csv(
  comparison,
  file.path(output_dir, "MetaCardis_T2D_case_control_comparison.csv"),
  row.names = FALSE
)

write.csv(
  group_summaries,
  file.path(output_dir, "MetaCardis_T2D_group_summaries.csv"),
  row.names = FALSE
)

cat("Export completed!\n")
cat("Files saved in:", output_dir, "\n")

print(group_summaries)
print(head(comparison, 10))




colnames(comparison)

tail(names(comparison), 5)
comparison %>%
  filter(grepl("Fusobacterium_nucleatum|Parvimonas_micra", taxon))


list.files(output_dir)




library(curatedMetagenomicData)
library(SummarizedExperiment)
library(TreeSummarizedExperiment)
library(dplyr)

study_id <- "2021-10-14.QinJ_2012.relative_abundance"

qin_download <- curatedMetagenomicData(
  study_id,
  dryrun = FALSE
)

if (inherits(qin_download, "SummarizedExperiment")) {
  qin <- qin_download
} else {
  qin <- qin_download[[1]]
}

saveRDS(
  qin,
  "D:/FYP_clean_data/QinJ_2012_relative_abundance.rds"
)

dim(qin)
assayNames(qin)





# Extract abundance and metadata
qin_abund <- assay(qin, "relative_abundance")
qin_meta <- as.data.frame(colData(qin))

# Basic dimensions
cat("Abundance dimensions:\n")
print(dim(qin_abund))

cat("\nMetadata dimensions:\n")
print(dim(qin_meta))

# Metadata columns
cat("\nMetadata columns:\n")
print(colnames(qin_meta))

# Study condition counts
cat("\nStudy condition counts:\n")
print(table(qin_meta$study_condition, useNA = "ifany"))

# Disease counts
cat("\nDisease counts:\n")
print(table(qin_meta$disease, useNA = "ifany"))

# Body site
cat("\nBody site counts:\n")
print(table(qin_meta$body_site, useNA = "ifany"))

# Check sample ID matching
cat("\nSample IDs match:\n")
print(identical(colnames(qin_abund), rownames(qin_meta)))

# Check missing values
cat("\nMissing abundance values:\n")
print(sum(is.na(qin_abund)))

cat("\nMissing study condition:\n")
print(sum(is.na(qin_meta$study_condition)))



# Cross-tabulate study condition and disease
print(table(
  qin_meta$study_condition,
  qin_meta$disease,
  useNA = "ifany"
))

# Inspect samples with missing study condition
missing_condition <- qin_meta[
  is.na(qin_meta$study_condition),
  c("subject_id", "study_condition", "disease",
    "age", "gender", "BMI", "treatment")
]

print(as.data.frame(missing_condition), row.names = FALSE)

# Check sample abundance totals
sample_totals <- colSums(qin_abund, na.rm = TRUE)

cat("\nSample total summary:\n")
print(summary(sample_totals))

cat("\nSamples outside 95-105:\n")
print(sum(sample_totals < 95 | sample_totals > 105))






# Add sample IDs
qin_meta$sample_id <- rownames(qin_meta)

# Define primary groups
t2d_samples <- qin_meta %>%
  filter(study_condition == "T2D")

healthy_samples <- qin_meta %>%
  filter(study_condition == "control")

# Confirm group counts
group_counts <- data.frame(
  group = c("T2D", "Healthy_control"),
  samples = c(nrow(t2d_samples), nrow(healthy_samples))
)

print(group_counts, row.names = FALSE)

# Extract abundance matrices
t2d_abund <- qin_abund[, t2d_samples$sample_id, drop = FALSE]
healthy_abund <- qin_abund[, healthy_samples$sample_id, drop = FALSE]

# Taxon summary function
summarize_taxa <- function(mat, group_name) {
  data.frame(
    taxon = rownames(mat),
    mean_abundance = rowMeans(mat),
    median_abundance = apply(mat, 1, median),
    prevalence = rowMeans(mat > 0),
    stringsAsFactors = FALSE
  ) %>%
    rename_with(
      ~ paste0(group_name, "_", .x),
      -taxon
    )
}

t2d_summary <- summarize_taxa(t2d_abund, "T2D")
healthy_summary <- summarize_taxa(healthy_abund, "Healthy")

# Combine comparison
comparison <- t2d_summary %>%
  inner_join(healthy_summary, by = "taxon") %>%
  mutate(
    prevalence_difference =
      T2D_prevalence - Healthy_prevalence
  ) %>%
  arrange(desc(abs(prevalence_difference)))

# Group summaries
group_summaries <- data.frame(
  group = c("T2D", "Healthy_control"),
  sample_count = c(ncol(t2d_abund), ncol(healthy_abund)),
  taxa_count = c(nrow(t2d_abund), nrow(healthy_abund)),
  mean_sample_abundance_total = c(
    mean(colSums(t2d_abund)),
    mean(colSums(healthy_abund))
  ),
  median_sample_abundance_total = c(
    median(colSums(t2d_abund)),
    median(colSums(healthy_abund))
  )
)

# Output directory
output_dir <- "D:/QinJ_2012_inspection"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Export files
write.csv(
  as.data.frame(t2d_abund),
  file.path(output_dir, "QinJ_T2D_cases_abundance.csv")
)

write.csv(
  as.data.frame(healthy_abund),
  file.path(output_dir, "QinJ_healthy_controls_abundance.csv")
)

write.csv(
  t2d_summary,
  file.path(output_dir, "QinJ_T2D_taxa_summary.csv"),
  row.names = FALSE
)

write.csv(
  healthy_summary,
  file.path(output_dir, "QinJ_healthy_taxa_summary.csv"),
  row.names = FALSE
)

write.csv(
  comparison,
  file.path(output_dir, "QinJ_T2D_case_control_comparison.csv"),
  row.names = FALSE
)

write.csv(
  group_summaries,
  file.path(output_dir, "QinJ_T2D_group_summaries.csv"),
  row.names = FALSE
)

# Verify exports
cat("Export completed!\n")
cat("Files saved in:", output_dir, "\n")
print(group_summaries)
print(head(comparison, 10))












comparison %>%
  filter(grepl(
    "Fusobacterium_nucleatum|Parvimonas_micra",
    taxon
  ))










study_id <- "2021-10-14.KarlssonFH_2013.relative_abundance"

karlsson_download <- curatedMetagenomicData(
  study_id,
  dryrun = FALSE
)

if (inherits(karlsson_download, "SummarizedExperiment")) {
  karlsson <- karlsson_download
} else {
  karlsson <- karlsson_download[[1]]
}

saveRDS(
  karlsson,
  "D:/FYP_clean_data/KarlssonFH_2013_relative_abundance.rds"
)

dim(karlsson)
assayNames(karlsson)





karlsson_abund <- assay(karlsson, "relative_abundance")
karlsson_meta <- as.data.frame(colData(karlsson))

cat("Abundance dimensions:\n")
print(dim(karlsson_abund))

cat("\nMetadata dimensions:\n")
print(dim(karlsson_meta))

cat("\nMetadata columns:\n")
print(colnames(karlsson_meta))

cat("\nStudy condition counts:\n")
print(table(karlsson_meta$study_condition, useNA = "ifany"))

cat("\nDisease counts:\n")
print(table(karlsson_meta$disease, useNA = "ifany"))

cat("\nBody site counts:\n")
print(table(karlsson_meta$body_site, useNA = "ifany"))

cat("\nSample IDs match:\n")
print(identical(colnames(karlsson_abund), rownames(karlsson_meta)))

cat("\nMissing abundance values:\n")
print(sum(is.na(karlsson_abund)))

cat("\nMissing study condition:\n")
print(sum(is.na(karlsson_meta$study_condition)))


# Add sample IDs
karlsson_meta$sample_id <- rownames(karlsson_meta)

# Define groups
t2d_samples <- karlsson_meta %>%
  filter(study_condition == "T2D", disease == "T2D")

healthy_samples <- karlsson_meta %>%
  filter(study_condition == "control", disease == "healthy")

igt_samples <- karlsson_meta %>%
  filter(study_condition == "IGT", disease == "IGT")

# Confirm counts
group_counts <- data.frame(
  group = c("T2D", "Healthy", "IGT"),
  samples = c(
    nrow(t2d_samples),
    nrow(healthy_samples),
    nrow(igt_samples)
  )
)

print(group_counts, row.names = FALSE)

# Extract abundance matrices
t2d_abund <- karlsson_abund[, t2d_samples$sample_id, drop = FALSE]
healthy_abund <- karlsson_abund[, healthy_samples$sample_id, drop = FALSE]
igt_abund <- karlsson_abund[, igt_samples$sample_id, drop = FALSE]

# Summary function
summarize_taxa <- function(mat, group_name) {
  data.frame(
    taxon = rownames(mat),
    mean_abundance = rowMeans(mat),
    median_abundance = apply(mat, 1, median),
    prevalence = rowMeans(mat > 0),
    stringsAsFactors = FALSE
  ) %>%
    rename_with(
      ~ paste0(group_name, "_", .x),
      -taxon
    )
}

# Primary T2D vs healthy comparison
t2d_summary <- summarize_taxa(t2d_abund, "T2D")
healthy_summary <- summarize_taxa(healthy_abund, "Healthy")

comparison <- t2d_summary %>%
  inner_join(healthy_summary, by = "taxon") %>%
  mutate(
    prevalence_difference =
      T2D_prevalence - Healthy_prevalence
  ) %>%
  arrange(desc(abs(prevalence_difference)))

# Group summaries
group_summaries <- data.frame(
  group = c("T2D", "Healthy_control", "IGT"),
  sample_count = c(
    ncol(t2d_abund),
    ncol(healthy_abund),
    ncol(igt_abund)
  ),
  taxa_count = c(
    nrow(t2d_abund),
    nrow(healthy_abund),
    nrow(igt_abund)
  ),
  mean_sample_abundance_total = c(
    mean(colSums(t2d_abund)),
    mean(colSums(healthy_abund)),
    mean(colSums(igt_abund))
  ),
  median_sample_abundance_total = c(
    median(colSums(t2d_abund)),
    median(colSums(healthy_abund)),
    median(colSums(igt_abund))
  )
)

# Export
output_dir <- "D:/KarlssonFH_2013_inspection"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

write.csv(as.data.frame(t2d_abund),
          file.path(output_dir, "Karlsson_T2D_cases_abundance.csv"))

write.csv(as.data.frame(healthy_abund),
          file.path(output_dir, "Karlsson_healthy_controls_abundance.csv"))

write.csv(as.data.frame(igt_abund),
          file.path(output_dir, "Karlsson_IGT_abundance.csv"))

write.csv(t2d_summary,
          file.path(output_dir, "Karlsson_T2D_taxa_summary.csv"),
          row.names = FALSE)

write.csv(healthy_summary,
          file.path(output_dir, "Karlsson_healthy_taxa_summary.csv"),
          row.names = FALSE)

write.csv(comparison,
          file.path(output_dir, "Karlsson_T2D_case_control_comparison.csv"),
          row.names = FALSE)

write.csv(group_summaries,
          file.path(output_dir, "Karlsson_group_summaries.csv"),
          row.names = FALSE)

cat("Export completed!\n")
cat("Files saved in:", output_dir, "\n")

print(group_summaries)
print(head(comparison, 10))



comparison %>%
  filter(grepl(
    "Fusobacterium_nucleatum|Parvimonas_micra",
    taxon
  ))






library(curatedMetagenomicData)
library(SummarizedExperiment)

study_id <- "2021-10-14.LoombaR_2017.relative_abundance"

loomba_download <- curatedMetagenomicData(
  study_id,
  dryrun = FALSE
)

if (inherits(loomba_download, "SummarizedExperiment")) {
  loomba <- loomba_download
} else {
  loomba <- loomba_download[[1]]
}

saveRDS(
  loomba,
  "D:/FYP_clean_data/LoombaR_2017_relative_abundance.rds"
)

# Inspect dataset structure
dim(loomba)
assayNames(loomba)
class(loomba)






# Extract relative abundance matrix and metadata
loomba_abund <- assay(loomba, "relative_abundance")
loomba_meta <- as.data.frame(colData(loomba))

# Inspect dimensions
dim(loomba_abund)
dim(loomba_meta)

# Inspect metadata variables
colnames(loomba_meta)

# Examine sample groups
table(loomba_meta$study_condition, useNA = "ifany")
table(loomba_meta$disease, useNA = "ifany")

# Check body site
table(loomba_meta$body_site, useNA = "ifany")







# Check relationship between study condition and disease labels
table(
  loomba_meta$study_condition,
  loomba_meta$disease,
  useNA = "ifany"
)

# Check sample ID matching
identical(
  colnames(loomba_abund),
  rownames(loomba_meta)
)

# Check missing abundance values
sum(is.na(loomba_abund))

# Check negative abundance values
sum(loomba_abund < 0, na.rm = TRUE)

# Check missing metadata values
colSums(is.na(loomba_meta))

# Calculate total abundance per sample
sample_totals <- colSums(loomba_abund, na.rm = TRUE)

summary(sample_totals)

# Count samples outside the expected 95–105 range
sum(sample_totals < 95 | sample_totals > 105)






# Define groups using study_condition
fatty_cases <- loomba_meta$study_condition == "fatty_liver"
healthy_controls <- loomba_meta$study_condition == "control"
cirrhosis_samples <- loomba_meta$study_condition == "cirrhosis"

# Extract abundance matrices
fatty_abund <- loomba_abund[, fatty_cases, drop = FALSE]
healthy_abund <- loomba_abund[, healthy_controls, drop = FALSE]
cirrhosis_abund <- loomba_abund[, cirrhosis_samples, drop = FALSE]

# Function for taxon-level descriptive summaries
get_taxa_summary <- function(x) {
  data.frame(
    taxon = rownames(x),
    mean_abundance = rowMeans(x),
    median_abundance = apply(x, 1, median),
    prevalence = rowMeans(x > 0)
  )
}

# Generate group-specific summaries
fatty_summary <- get_taxa_summary(fatty_abund)
healthy_summary <- get_taxa_summary(healthy_abund)

# Combine case and control summaries
fatty_comparison <- merge(
  fatty_summary,
  healthy_summary,
  by = "taxon",
  suffixes = c("_fatty_liver", "_healthy")
)

# Calculate descriptive differences
fatty_comparison$mean_abundance_difference <-
  fatty_comparison$mean_abundance_fatty_liver -
  fatty_comparison$mean_abundance_healthy

fatty_comparison$prevalence_difference <-
  fatty_comparison$prevalence_fatty_liver -
  fatty_comparison$prevalence_healthy

# Group-level summaries
group_summaries <- data.frame(
  group = c("Fatty liver", "Healthy control", "Cirrhosis"),
  samples = c(
    ncol(fatty_abund),
    ncol(healthy_abund),
    ncol(cirrhosis_abund)
  ),
  taxa = c(
    nrow(fatty_abund),
    nrow(healthy_abund),
    nrow(cirrhosis_abund)
  ),
  mean_sample_abundance_total = c(
    mean(colSums(fatty_abund)),
    mean(colSums(healthy_abund)),
    mean(colSums(cirrhosis_abund))
  ),
  median_sample_abundance_total = c(
    median(colSums(fatty_abund)),
    median(colSums(healthy_abund)),
    median(colSums(cirrhosis_abund))
  )
)

# Inspect results
print(group_summaries)
head(fatty_comparison, 10)

# Create output directory
output_dir <- "D:/LoombaR_2017_inspection"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Export abundance matrices
write.csv(fatty_abund,
          file.path(output_dir, "Loomba_fatty_liver_cases_abundance.csv"))

write.csv(healthy_abund,
          file.path(output_dir, "Loomba_healthy_controls_abundance.csv"))

write.csv(cirrhosis_abund,
          file.path(output_dir, "Loomba_cirrhosis_abundance.csv"))

# Export taxon summaries and comparison
write.csv(fatty_summary,
          file.path(output_dir, "Loomba_fatty_liver_taxa_summary.csv"),
          row.names = FALSE)

write.csv(healthy_summary,
          file.path(output_dir, "Loomba_healthy_taxa_summary.csv"),
          row.names = FALSE)

write.csv(fatty_comparison,
          file.path(output_dir, "Loomba_fatty_liver_case_control_comparison.csv"),
          row.names = FALSE)

write.csv(group_summaries,
          file.path(output_dir, "Loomba_group_summaries.csv"),
          row.names = FALSE)

# Confirm exported files
list.files(output_dir)







library(curatedMetagenomicData)
library(SummarizedExperiment)

study_id <- "2021-04-02.LiSS_2016.relative_abundance"

liss_download <- curatedMetagenomicData(
  study_id,
  dryrun = FALSE
)

if (inherits(liss_download, "SummarizedExperiment")) {
  liss <- liss_download
} else {
  liss <- liss_download[[1]]
}

saveRDS(
  liss,
  "D:/FYP_clean_data/LiSS_2016_relative_abundance.rds"
)

# Inspect dataset structure
dim(liss)
assayNames(liss)
class(liss)











# Extract abundance matrix and metadata
liss_abund <- assay(liss, "relative_abundance")
liss_meta <- as.data.frame(colData(liss))

# Inspect dimensions
dim(liss_abund)
dim(liss_meta)

# Inspect metadata variables
colnames(liss_meta)

# Examine sample groups
table(liss_meta$study_condition, useNA = "ifany")
table(liss_meta$disease, useNA = "ifany")

# Check body site
table(liss_meta$body_site, useNA = "ifany")






# Check relationship between study_condition and disease
table(
  liss_meta$study_condition,
  liss_meta$disease,
  useNA = "ifany"
)

# Check sample ID matching
identical(
  colnames(liss_abund),
  rownames(liss_meta)
)

# Check missing abundance values
sum(is.na(liss_abund))

# Check negative abundance values
sum(liss_abund < 0, na.rm = TRUE)

# Check missing metadata values
colSums(is.na(liss_meta))

# Calculate total abundance per sample
sample_totals <- colSums(liss_abund, na.rm = TRUE)

summary(sample_totals)

# Count samples outside expected 95–105 range
sum(sample_totals < 95 | sample_totals > 105)


# Number of unique subjects in each study condition
tapply(
  liss_meta$subject_id,
  liss_meta$study_condition,
  function(x) length(unique(x))
)

# Number of samples per subject
subject_counts <- as.data.frame(
  table(liss_meta$study_condition, liss_meta$subject_id)
)

# Show subjects with more than one sample
subset(subject_counts, Freq > 1)

# Check total number of unique subjects
length(unique(liss_meta$subject_id))








# Define groups
metabolic_cases <- liss_meta$study_condition == "metabolic_syndrome"
healthy_controls <- liss_meta$study_condition == "control"
fmt_samples <- liss_meta$study_condition == "FMT"

# Extract abundance matrices
metabolic_abund <- liss_abund[, metabolic_cases, drop = FALSE]
healthy_abund <- liss_abund[, healthy_controls, drop = FALSE]
fmt_abund <- liss_abund[, fmt_samples, drop = FALSE]

# Taxon-level descriptive summary function
get_taxa_summary <- function(x) {
  data.frame(
    taxon = rownames(x),
    mean_abundance = rowMeans(x),
    median_abundance = apply(x, 1, median),
    prevalence = rowMeans(x > 0)
  )
}

# Generate summaries for primary comparison
metabolic_summary <- get_taxa_summary(metabolic_abund)
healthy_summary <- get_taxa_summary(healthy_abund)

# Combine case and control summaries
metabolic_comparison <- merge(
  metabolic_summary,
  healthy_summary,
  by = "taxon",
  suffixes = c("_metabolic_syndrome", "_healthy")
)

# Calculate descriptive differences
metabolic_comparison$mean_abundance_difference <-
  metabolic_comparison$mean_abundance_metabolic_syndrome -
  metabolic_comparison$mean_abundance_healthy

metabolic_comparison$prevalence_difference <-
  metabolic_comparison$prevalence_metabolic_syndrome -
  metabolic_comparison$prevalence_healthy

# Group-level summaries
group_summaries <- data.frame(
  group = c("Metabolic syndrome", "Healthy control", "FMT"),
  samples = c(
    ncol(metabolic_abund),
    ncol(healthy_abund),
    ncol(fmt_abund)
  ),
  unique_subjects = c(
    length(unique(liss_meta$subject_id[metabolic_cases])),
    length(unique(liss_meta$subject_id[healthy_controls])),
    length(unique(liss_meta$subject_id[fmt_samples]))
  ),
  taxa = c(
    nrow(metabolic_abund),
    nrow(healthy_abund),
    nrow(fmt_abund)
  ),
  mean_sample_abundance_total = c(
    mean(colSums(metabolic_abund)),
    mean(colSums(healthy_abund)),
    mean(colSums(fmt_abund))
  ),
  median_sample_abundance_total = c(
    median(colSums(metabolic_abund)),
    median(colSums(healthy_abund)),
    median(colSums(fmt_abund))
  )
)

# Inspect results
print(group_summaries)
head(metabolic_comparison, 10)

# Create output directory
output_dir <- "D:/LiSS_2016_inspection"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Export abundance matrices
write.csv(metabolic_abund,
          file.path(output_dir, "LiSS_metabolic_syndrome_cases_abundance.csv"))

write.csv(healthy_abund,
          file.path(output_dir, "LiSS_healthy_controls_abundance.csv"))

write.csv(fmt_abund,
          file.path(output_dir, "LiSS_FMT_abundance.csv"))

# Export taxon summaries
write.csv(metabolic_summary,
          file.path(output_dir, "LiSS_metabolic_syndrome_taxa_summary.csv"),
          row.names = FALSE)

write.csv(healthy_summary,
          file.path(output_dir, "LiSS_healthy_taxa_summary.csv"),
          row.names = FALSE)

# Export comparison and group summaries
write.csv(metabolic_comparison,
          file.path(output_dir, "LiSS_metabolic_syndrome_case_control_comparison.csv"),
          row.names = FALSE)

write.csv(group_summaries,
          file.path(output_dir, "LiSS_group_summaries.csv"),
          row.names = FALSE)

# Confirm exported files
list.files(output_dir)






library(curatedMetagenomicData)
library(TreeSummarizedExperiment)
library(SummarizedExperiment)

# Check the available resource
heitz_resource <- curatedMetagenomicData(
  "Heitz-BuschartA_2016",
  dryrun = TRUE
)

heitz_resource



# Download relative abundance data
heitz <- curatedMetagenomicData(
  "Heitz-BuschartA_2016",
  dryrun = FALSE,
  counts = FALSE,
  rownames = "long"
)

# Save downloaded object
saveRDS(
  heitz,
  "D:/FYP_clean_data/Heitz-BuschartA_2016_relative_abundance.rds"
)

# Inspect object
heitz




# Increase download timeout to 10 minutes
options(timeout = 600)

# Request ONLY relative abundance
heitz <- curatedMetagenomicData(
  "2021-03-31.Heitz-BuschartA_2016.relative_abundance",
  dryrun = FALSE,
  counts = FALSE,
  rownames = "long"
)

# Save the downloaded dataset
saveRDS(
  heitz,
  "D:/FYP_clean_data/Heitz-BuschartA_2016_relative_abundance.rds"
)

# Inspect
dim(assay(heitz, "relative_abundance"))
heitz





# Inspect the returned list
names(heitz)
class(heitz)

# Extract the relative abundance object
heitz <- heitz[["2021-03-31.Heitz-BuschartA_2016.relative_abundance"]]

# Check the extracted object
class(heitz)
dim(assay(heitz, "relative_abundance"))





# Save the extracted TreeSummarizedExperiment
saveRDS(
  heitz,
  "D:/FYP_clean_data/Heitz-BuschartA_2016_relative_abundance.rds"
)

# Extract abundance matrix and metadata
heitz_abund <- assay(heitz, "relative_abundance")
heitz_meta <- as.data.frame(colData(heitz))

# Inspect dimensions
dim(heitz_abund)
dim(heitz_meta)

# Inspect metadata columns
colnames(heitz_meta)

# Inspect group labels
table(heitz_meta$study_condition, useNA = "ifany")
table(heitz_meta$disease, useNA = "ifany")





# Inspect body sites
table(heitz_meta$body_site, useNA = "ifany")

# Check sample ID matching
identical(colnames(heitz_abund), rownames(heitz_meta))

# Check missing abundance values
sum(is.na(heitz_abund))

# Check negative abundance values
sum(heitz_abund < 0, na.rm = TRUE)

# Check metadata missingness
colSums(is.na(heitz_meta))

# Calculate sample abundance totals
heitz_sample_totals <- colSums(heitz_abund)

summary(heitz_sample_totals)

# Count samples outside the 95–105 range
sum(heitz_sample_totals < 95 | heitz_sample_totals > 105)

# Inspect subject counts by study condition
tapply(
  heitz_meta$subject_id,
  heitz_meta$study_condition,
  function(x) length(unique(x))
)











# Count samples per subject within each group
subject_counts <- as.data.frame(
  table(heitz_meta$study_condition, heitz_meta$subject_id)
)

colnames(subject_counts) <- c(
  "study_condition",
  "subject_id",
  "samples"
)

# Keep subjects with more than one sample
repeated_subjects <- subset(subject_counts, samples > 1)

print(repeated_subjects)

# Number of samples per subject, by group
table(
  heitz_meta$study_condition,
  heitz_meta$subject_id
)





# Define groups using study_condition
t1d_cases <- heitz_meta$study_condition == "T1D"
healthy_controls <- heitz_meta$study_condition == "control"

# Extract abundance matrices
t1d_abund <- heitz_abund[, t1d_cases, drop = FALSE]
healthy_abund <- heitz_abund[, healthy_controls, drop = FALSE]

# Taxon-level descriptive summary function
get_taxa_summary <- function(x) {
  data.frame(
    taxon = rownames(x),
    mean_abundance = rowMeans(x),
    median_abundance = apply(x, 1, median),
    prevalence = rowMeans(x > 0)
  )
}

# Generate group summaries
t1d_summary <- get_taxa_summary(t1d_abund)
healthy_summary <- get_taxa_summary(healthy_abund)

# Combine summaries
t1d_comparison <- merge(
  t1d_summary,
  healthy_summary,
  by = "taxon",
  suffixes = c("_T1D", "_healthy")
)

# Calculate descriptive differences
t1d_comparison$mean_abundance_difference <-
  t1d_comparison$mean_abundance_T1D -
  t1d_comparison$mean_abundance_healthy

t1d_comparison$prevalence_difference <-
  t1d_comparison$prevalence_T1D -
  t1d_comparison$prevalence_healthy

# Group-level summaries
group_summaries <- data.frame(
  group = c("T1D", "Healthy control"),
  samples = c(
    ncol(t1d_abund),
    ncol(healthy_abund)
  ),
  unique_subjects = c(
    length(unique(heitz_meta$subject_id[t1d_cases])),
    length(unique(heitz_meta$subject_id[healthy_controls]))
  ),
  taxa = c(
    nrow(t1d_abund),
    nrow(healthy_abund)
  ),
  mean_sample_abundance_total = c(
    mean(colSums(t1d_abund)),
    mean(colSums(healthy_abund))
  ),
  median_sample_abundance_total = c(
    median(colSums(t1d_abund)),
    median(colSums(healthy_abund))
  )
)

# Inspect results
print(group_summaries)
head(t1d_comparison, 10)



# Create output directory
output_dir <- "D:/Heitz-BuschartA_2016_inspection"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Export abundance matrices
write.csv(
  t1d_abund,
  file.path(output_dir, "Heitz_T1D_cases_abundance.csv")
)

write.csv(
  healthy_abund,
  file.path(output_dir, "Heitz_healthy_controls_abundance.csv")
)

# Export taxon summaries
write.csv(
  t1d_summary,
  file.path(output_dir, "Heitz_T1D_taxa_summary.csv"),
  row.names = FALSE
)

write.csv(
  healthy_summary,
  file.path(output_dir, "Heitz_healthy_taxa_summary.csv"),
  row.names = FALSE
)

# Export case-control comparison
write.csv(
  t1d_comparison,
  file.path(output_dir, "Heitz_T1D_case_control_comparison.csv"),
  row.names = FALSE
)

# Export group summaries
write.csv(
  group_summaries,
  file.path(output_dir, "Heitz_group_summaries.csv"),
  row.names = FALSE
)

# Verify exported files
list.files(output_dir)





library(curatedMetagenomicData)

ra_datasets <- curatedMetagenomicData(
  pattern = "rheumatoid",
  dryrun = TRUE
)

ra_datasets



library(curatedMetagenomicData)

data("sampleMetadata")

ra_metadata <- sampleMetadata[
  apply(sampleMetadata, 1, function(x) {
    any(grepl(
      "rheumatoid|arthritis|rheumat",
      x,
      ignore.case = TRUE
    ))
  }),
]

ra_metadata[, intersect(
  c("study_name", "study_condition", "disease",
    "body_site", "sample_id"),
  colnames(ra_metadata)
)]
sort(unique(sampleMetadata$disease))




ra_samples <- sampleMetadata[
  grepl("(^|;)RA(;|$)", sampleMetadata$disease),
]

# Which studies contain RA samples?
table(ra_samples$study_name)

# Study, condition and body-site breakdown
with(
  ra_samples,
  table(study_name, study_condition, body_site)
)



# Inspect all samples from this study
chengping_meta <- sampleMetadata[
  sampleMetadata$study_name == "ChengpingW_2017",
]

# Check disease labels and conditions
table(chengping_meta$disease, useNA = "ifany")
table(chengping_meta$study_condition, useNA = "ifany")

# Check body sites
table(chengping_meta$body_site, useNA = "ifany")

# Inspect available metadata columns
colnames(chengping_meta)






# Search for the earlier control dataset
erp_controls <- sampleMetadata[
  grepl("ERP005860", sampleMetadata$NCBI_accession, ignore.case = TRUE) |
    sampleMetadata$disease == "healthy",
]

# Check which studies and sample groups appear
table(erp_controls$study_name, erp_controls$disease)



erp_match <- sampleMetadata[
  !is.na(sampleMetadata$NCBI_accession) &
    grepl(
      "ERP005860",
      sampleMetadata$NCBI_accession,
      ignore.case = TRUE
    ),
]

nrow(erp_match)

table(erp_match$study_name)
table(erp_match$disease)
table(erp_match$body_site)





candidate_diseases <- c(
  "schizophrenia", "PD", "ME/CFS", "BD",
  "AD", "migraine", "asthma", "coeliac",
  "psoriasis", "periodontitis"
)

for (d in candidate_diseases) {
  cat("\n\nDISEASE:", d, "\n")
  
  x <- sampleMetadata[
    grepl(
      paste0("(^|;)", d, "(;|$)"),
      sampleMetadata$disease,
      ignore.case = TRUE
    ) &
      sampleMetadata$body_site == "stool",
  ]
  
  print(table(x$study_name, x$study_condition))
}





gi_candidates <- c(
  "adenoma",
  "coeliac",
  "CDI",
  "acute_diarrhoea",
  "infectiousgastroenteritis",
  "salmonellosis",
  "STEC",
  "STH",
  "hepatitis"
)

for (d in gi_candidates) {
  cat("\n\nDISEASE:", d, "\n")
  
  x <- sampleMetadata[
    grepl(
      paste0("(^|;)", d, "(;|$)"),
      sampleMetadata$disease,
      ignore.case = TRUE
    ) &
      sampleMetadata$body_site == "stool",
  ]
  
  print(table(x$study_name, x$study_condition))
}




adenoma_studies <- c(
  "FengQ_2015",
  "HanniganGD_2017",
  "ThomasAM_2018a",
  "ZellerG_2014"
)

for (s in adenoma_studies) {
  
  cat("\n\n====================", s, "====================\n")
  
  x <- sampleMetadata[
    sampleMetadata$study_name == s &
      sampleMetadata$body_site == "stool",
  ]
  
  cat("Total stool samples:", nrow(x), "\n")
  cat("Unique subjects:", length(unique(x$subject_id)), "\n\n")
  
  print(table(x$study_condition, x$disease, useNA = "ifany"))
}




zeller_resources <- curatedMetagenomicData(
  pattern = "ZellerG_2014",
  dryrun = TRUE
)

zeller_resources




options(timeout = 600)

zeller <- curatedMetagenomicData(
  "2021-03-31.ZellerG_2014.relative_abundance",
  dryrun = FALSE,
  counts = FALSE,
  rownames = "long"
)

zeller





# Extract the TreeSummarizedExperiment
zeller <- zeller[["2021-03-31.ZellerG_2014.relative_abundance"]]

# Confirm object class and dimensions
class(zeller)
dim(zeller)

# Save the dataset
saveRDS(
  zeller,
  "D:/FYP_clean_data/ZellerG_2014_relative_abundance.rds"
)



zeller_meta <- as.data.frame(colData(zeller))

dim(zeller_meta)

table(zeller_meta$study_condition, useNA = "ifany")
table(zeller_meta$disease, useNA = "ifany")
table(zeller_meta$body_site, useNA = "ifany")

head(zeller_meta)






# 1. Check sample ID matching
all(colnames(zeller) == rownames(zeller_meta))

# 2. Check unique subjects and repeated samples
length(unique(zeller_meta$subject_id))
table(table(zeller_meta$subject_id))

# 3. Check metadata missingness
colSums(is.na(zeller_meta))

# 4. Extract relative abundance matrix
zeller_abund <- assay(zeller, "relative_abundance")

# 5. Check abundance dimensions
dim(zeller_abund)

# 6. Check missing and negative abundance values
sum(is.na(zeller_abund))
sum(zeller_abund < 0, na.rm = TRUE)

# 7. Check total abundance per sample
zeller_sample_totals <- colSums(zeller_abund, na.rm = TRUE)

summary(zeller_sample_totals)

# 8. Count samples outside the expected 95–105 range
sum(zeller_sample_totals < 95 | zeller_sample_totals > 105)



# Define groups
zeller_adenoma <- zeller_meta$study_condition == "adenoma"
zeller_control <- zeller_meta$study_condition == "control"
zeller_crc <- zeller_meta$study_condition == "CRC"

# Check group counts
table(zeller_meta$study_condition)

# Extract abundance matrices
zeller_adenoma_abund <- zeller_abund[, zeller_adenoma, drop = FALSE]
zeller_control_abund <- zeller_abund[, zeller_control, drop = FALSE]
zeller_crc_abund <- zeller_abund[, zeller_crc, drop = FALSE]

# Verify dimensions
dim(zeller_adenoma_abund)
dim(zeller_control_abund)
dim(zeller_crc_abund)



# Taxon-level summaries for each group

zeller_adenoma_summary <- data.frame(
  taxon = rownames(zeller_adenoma_abund),
  mean_abundance = rowMeans(zeller_adenoma_abund),
  median_abundance = apply(zeller_adenoma_abund, 1, median),
  prevalence = rowMeans(zeller_adenoma_abund > 0) * 100
)

zeller_control_summary <- data.frame(
  taxon = rownames(zeller_control_abund),
  mean_abundance = rowMeans(zeller_control_abund),
  median_abundance = apply(zeller_control_abund, 1, median),
  prevalence = rowMeans(zeller_control_abund > 0) * 100
)

zeller_crc_summary <- data.frame(
  taxon = rownames(zeller_crc_abund),
  mean_abundance = rowMeans(zeller_crc_abund),
  median_abundance = apply(zeller_crc_abund, 1, median),
  prevalence = rowMeans(zeller_crc_abund > 0) * 100
)

# Inspect summaries
head(zeller_adenoma_summary)
head(zeller_control_summary)
head(zeller_crc_summary)








# Combine group-level taxon summaries
zeller_comparison <- data.frame(
  taxon = rownames(zeller_abund),
  adenoma_mean = zeller_adenoma_summary$mean_abundance,
  control_mean = zeller_control_summary$mean_abundance,
  CRC_mean = zeller_crc_summary$mean_abundance,
  adenoma_prevalence = zeller_adenoma_summary$prevalence,
  control_prevalence = zeller_control_summary$prevalence,
  CRC_prevalence = zeller_crc_summary$prevalence
)

# Overall group summaries
zeller_group_summaries <- data.frame(
  group = c("Adenoma", "Healthy_control", "CRC"),
  samples = c(
    ncol(zeller_adenoma_abund),
    ncol(zeller_control_abund),
    ncol(zeller_crc_abund)
  ),
  taxa = c(
    nrow(zeller_adenoma_abund),
    nrow(zeller_control_abund),
    nrow(zeller_crc_abund)
  ),
  mean_sample_total = c(
    mean(colSums(zeller_adenoma_abund)),
    mean(colSums(zeller_control_abund)),
    mean(colSums(zeller_crc_abund))
  ),
  median_sample_total = c(
    median(colSums(zeller_adenoma_abund)),
    median(colSums(zeller_control_abund)),
    median(colSums(zeller_crc_abund))
  )
)

# Inspect results
head(zeller_comparison)
zeller_group_summaries






# Create output directory
output_dir <- "D:/ZellerG_2014_inspection"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Export abundance matrices
write.csv(zeller_adenoma_abund,
          file.path(output_dir, "Zeller_adenoma_cases_abundance.csv"))

write.csv(zeller_control_abund,
          file.path(output_dir, "Zeller_healthy_controls_abundance.csv"))

write.csv(zeller_crc_abund,
          file.path(output_dir, "Zeller_CRC_abundance.csv"))

# Export taxon summaries
write.csv(zeller_adenoma_summary,
          file.path(output_dir, "Zeller_adenoma_taxa_summary.csv"),
          row.names = FALSE)

write.csv(zeller_control_summary,
          file.path(output_dir, "Zeller_healthy_taxa_summary.csv"),
          row.names = FALSE)

write.csv(zeller_crc_summary,
          file.path(output_dir, "Zeller_CRC_taxa_summary.csv"),
          row.names = FALSE)

# Export comparison and group summaries
write.csv(zeller_comparison,
          file.path(output_dir, "Zeller_adenoma_case_control_comparison.csv"),
          row.names = FALSE)

write.csv(zeller_group_summaries,
          file.path(output_dir, "Zeller_group_summaries.csv"),
          row.names = FALSE)

# Verify exported files
list.files(output_dir)






# Candidate gastrointestinal diseases
gi_pattern <- paste0(
  "(^|;)",
  "CDI|acute_diarrhoea|infectiousgastroenteritis|",
  "STEC|STH|salmonellosis",
  "(;|$)"
)

# Identify relevant stool samples
gi_candidates <- sampleMetadata[
  sampleMetadata$body_site == "stool" &
    grepl(gi_pattern, sampleMetadata$disease),
]

# Count samples by study, condition and disease label
gi_group_counts <- aggregate(
  list(samples = rep(1, nrow(gi_candidates))),
  by = list(
    study = gi_candidates$study_name,
    condition = gi_candidates$study_condition,
    disease = gi_candidates$disease
  ),
  FUN = sum
)

gi_group_counts <- gi_group_counts[
  order(gi_group_counts$study, gi_group_counts$condition),
]

print(gi_group_counts, row.names = FALSE)





# Inspect all stool samples in candidate GI studies
candidate_studies <- c(
  "RubelMA_2020",
  "RosaBA_2018",
  "LomanNJ_2013",
  "DavidLA_2015",
  "KieserS_2018",
  "IaniroG_2022",
  "VincentC_2016"
)

gi_study_metadata <- sampleMetadata[
  sampleMetadata$body_site == "stool" &
    sampleMetadata$study_name %in% candidate_studies,
]

# Count all groups, including healthy controls
gi_full_counts <- aggregate(
  list(samples = rep(1, nrow(gi_study_metadata))),
  by = list(
    study = gi_study_metadata$study_name,
    condition = gi_study_metadata$study_condition,
    disease = gi_study_metadata$disease
  ),
  FUN = sum
)

gi_full_counts <- gi_full_counts[
  order(gi_full_counts$study, gi_full_counts$condition),
]

print(gi_full_counts, row.names = FALSE)




rubel_resources <- curatedMetagenomicData(
  "RubelMA_2020",
  dryrun = TRUE
)

print(rubel_resources)



options(timeout = 600)

rubel <- curatedMetagenomicData(
  "2021-10-14.RubelMA_2020.relative_abundance",
  dryrun = FALSE,
  counts = FALSE,
  rownames = "long"
)

print(class(rubel))





rubel <- rubel[["2021-10-14.RubelMA_2020.relative_abundance"]]

# Confirm extraction and inspect dimensions
print(class(rubel))
print(dim(rubel))

# Save the extracted dataset
saveRDS(
  rubel,
  "D:/FYP_clean_data/RubelMA_2020_relative_abundance.rds"
)




# Inspect the list structure and its exact names
print(names(rubel))
str(rubel, max.level = 1)


options(timeout = 600)

rubel_raw <- curatedMetagenomicData(
  "2021-10-14.RubelMA_2020.relative_abundance",
  dryrun = FALSE,
  counts = FALSE,
  rownames = "long"
)

# Inspect the returned object
print(class(rubel_raw))
print(names(rubel_raw))
str(rubel_raw, max.level = 1)







rubel <- rubel_raw[["2021-10-14.RubelMA_2020.relative_abundance"]]

# Confirm
print(class(rubel))
print(dim(rubel))

# Save
saveRDS(
  rubel,
  "D:/FYP_clean_data/RubelMA_2020_relative_abundance.rds"
)




# Extract metadata
rubel_meta <- as.data.frame(colData(rubel))

# Inspect dimensions and columns
print(dim(rubel_meta))
print(colnames(rubel_meta))

# Inspect study condition and disease groups
print(table(rubel_meta$study_condition, useNA = "ifany"))
print(table(rubel_meta$disease, useNA = "ifany"))

# Cross-tabulate both group variables
print(table(
  rubel_meta$study_condition,
  rubel_meta$disease,
  useNA = "ifany"
))



# Check body sites
print(table(rubel_meta$body_site, useNA = "ifany"))

# Check sample IDs against metadata row names
abundance_ids <- colnames(assay(rubel))
metadata_ids <- rownames(rubel_meta)

cat("Abundance samples:", length(abundance_ids), "\n")
cat("Metadata samples:", length(metadata_ids), "\n")
cat("Matching IDs:", sum(abundance_ids %in% metadata_ids), "\n")
cat("Unique metadata IDs:", length(unique(metadata_ids)), "\n")

# Check repeated samples per subject
subject_counts <- table(rubel_meta$subject_id)

print(summary(as.numeric(subject_counts)))
cat("Unique subjects:", length(subject_counts), "\n")
cat("Subjects with repeated samples:", sum(subject_counts > 1), "\n")


# Extract abundance matrix
rubel_abund <- assay(rubel)

# Check missing and negative values
cat("Missing abundance values:", sum(is.na(rubel_abund)), "\n")
cat("Negative abundance values:", sum(rubel_abund < 0, na.rm = TRUE), "\n")

# Check sample abundance totals
rubel_sample_totals <- colSums(rubel_abund, na.rm = TRUE)

print(summary(rubel_sample_totals))

# Identify samples outside the 95-105% range
cat(
  "Samples outside 95-105%:",
  sum(rubel_sample_totals < 95 | rubel_sample_totals > 105),
  "\n"
)

# Display any samples outside the expected range
print(
  rubel_sample_totals[
    rubel_sample_totals < 95 | rubel_sample_totals > 105
  ]
)





# Count missing values in each metadata column
rubel_missing <- colSums(is.na(rubel_meta))

rubel_missing_summary <- data.frame(
  variable = names(rubel_missing),
  missing_values = as.integer(rubel_missing),
  missing_percent = round(
    as.numeric(rubel_missing) / nrow(rubel_meta) * 100,
    2
  )
)

rubel_missing_summary <- rubel_missing_summary[
  order(-rubel_missing_summary$missing_values),
]

print(rubel_missing_summary, row.names = FALSE)



# Identify sample groups
rubel_sth_ids <- rownames(rubel_meta)[
  rubel_meta$study_condition == "STH" &
    rubel_meta$disease == "STH"
]

rubel_control_ids <- rownames(rubel_meta)[
  rubel_meta$study_condition == "control" &
    rubel_meta$disease == "healthy"
]

# Extract abundance matrices
rubel_sth_abund <- rubel_abund[, rubel_sth_ids, drop = FALSE]
rubel_control_abund <- rubel_abund[, rubel_control_ids, drop = FALSE]

# Verify dimensions
cat("STH cases:", dim(rubel_sth_abund), "\n")
cat("Healthy controls:", dim(rubel_control_abund), "\n")

# Calculate taxon-level summaries
rubel_sth_summary <- data.frame(
  taxon = rownames(rubel_sth_abund),
  mean_abundance = rowMeans(rubel_sth_abund),
  median_abundance = apply(rubel_sth_abund, 1, median),
  prevalence = rowMeans(rubel_sth_abund > 0) * 100
)

rubel_control_summary <- data.frame(
  taxon = rownames(rubel_control_abund),
  mean_abundance = rowMeans(rubel_control_abund),
  median_abundance = apply(rubel_control_abund, 1, median),
  prevalence = rowMeans(rubel_control_abund > 0) * 100
)

# Combine case-control summaries
rubel_comparison <- merge(
  rubel_sth_summary,
  rubel_control_summary,
  by = "taxon",
  suffixes = c("_STH", "_Healthy")
)

# Inspect results
print(head(rubel_comparison))
print(dim(rubel_comparison))





# Group-level summary
rubel_group_summaries <- data.frame(
  group = c("STH", "Healthy_control"),
  samples = c(
    ncol(rubel_sth_abund),
    ncol(rubel_control_abund)
  ),
  taxa = c(
    nrow(rubel_sth_abund),
    nrow(rubel_control_abund)
  ),
  mean_sample_total = c(
    mean(colSums(rubel_sth_abund)),
    mean(colSums(rubel_control_abund))
  ),
  median_sample_total = c(
    median(colSums(rubel_sth_abund)),
    median(colSums(rubel_control_abund))
  )
)

print(rubel_group_summaries)

# Create output directory
output_dir <- "D:/RubelMA_2020_inspection"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Export abundance matrices
write.csv(rubel_sth_abund,
          file.path(output_dir, "Rubel_STH_cases_abundance.csv"))

write.csv(rubel_control_abund,
          file.path(output_dir, "Rubel_healthy_controls_abundance.csv"))

# Export taxon summaries
write.csv(rubel_sth_summary,
          file.path(output_dir, "Rubel_STH_taxa_summary.csv"),
          row.names = FALSE)

write.csv(rubel_control_summary,
          file.path(output_dir, "Rubel_healthy_taxa_summary.csv"),
          row.names = FALSE)

# Export combined comparison and group summaries
write.csv(rubel_comparison,
          file.path(output_dir, "Rubel_STH_case_control_comparison.csv"),
          row.names = FALSE)

write.csv(rubel_group_summaries,
          file.path(output_dir, "Rubel_group_summaries.csv"),
          row.names = FALSE)

# Verify exported files
print(list.files(output_dir))






david_resources <- curatedMetagenomicData(
  "DavidLA_2015",
  dryrun = TRUE
)

print(david_resources)




options(timeout = 600)

david <- curatedMetagenomicData(
  "2021-03-31.DavidLA_2015.relative_abundance",
  dryrun = FALSE,
  counts = FALSE,
  rownames = "long"
)

print(class(david))
print(names(david))




# Extract the relative abundance dataset
david <- david[["2021-03-31.DavidLA_2015.relative_abundance"]]

# Check the extracted object
print(class(david))
print(dim(david))

# Save a clean copy
saveRDS(
  david,
  "D:/FYP_clean_data/DavidLA_2015_relative_abundance.rds"
)



# Extract metadata
david_meta <- as.data.frame(colData(david))

# Check metadata dimensions and available columns
dim(david_meta)
colnames(david_meta)

# Inspect the main grouping variables
table(david_meta$study_condition, useNA = "ifany")
table(david_meta$disease, useNA = "ifany")

# Check how the two grouping variables relate
table(
  study_condition = david_meta$study_condition,
  disease = david_meta$disease,
  useNA = "ifany"
)

# Check sample body sites
table(david_meta$body_site, useNA = "ifany")

# Inspect a few metadata rows
head(david_meta)


# Number of unique subjects in each group
tapply(
  david_meta$subject_id,
  david_meta$study_condition,
  function(x) length(unique(x))
)

# Number of samples contributed by each subject
subject_counts <- as.data.frame(
  table(
    subject_id = david_meta$subject_id,
    study_condition = david_meta$study_condition
  )
)

subject_counts[subject_counts$Freq > 0, ]

# Disease subtype distribution
table(david_meta$disease_subtype, useNA = "ifany")

# Collection site and sampling time
table(david_meta$body_subsite, useNA = "ifany")
table(david_meta$days_from_first_collection, useNA = "ifany")

# Check metadata missingness
colSums(is.na(david_meta))




# Extract abundance matrix
david_abund <- assay(david)

# Check dimensions
dim(david_abund)

# Check missing values
sum(is.na(david_abund))

# Check negative values
sum(david_abund < 0, na.rm = TRUE)

# Summary of abundance values
summary(as.vector(david_abund))

# Calculate total abundance per sample
david_sample_totals <- colSums(david_abund, na.rm = TRUE)

summary(david_sample_totals)

# Identify samples outside the 95–105 range
david_sample_totals[
  david_sample_totals < 95 | david_sample_totals > 105
]

# Check whether abundance matrix sample IDs match metadata
all(colnames(david_abund) == rownames(david_meta))



# Define groups
david_cases <- david_abund[
  ,
  david_meta$study_condition == "acute_diarrhoea",
  drop = FALSE
]

david_controls <- david_abund[
  ,
  david_meta$study_condition == "control",
  drop = FALSE
]

# Verify group dimensions
dim(david_cases)
dim(david_controls)

# Taxon-level summaries for cases
david_case_summary <- data.frame(
  taxon = rownames(david_cases),
  mean_abundance = rowMeans(david_cases),
  median_abundance = apply(david_cases, 1, median),
  prevalence = rowMeans(david_cases > 0) * 100
)

# Taxon-level summaries for controls
david_control_summary <- data.frame(
  taxon = rownames(david_controls),
  mean_abundance = rowMeans(david_controls),
  median_abundance = apply(david_controls, 1, median),
  prevalence = rowMeans(david_controls > 0) * 100
)

# Combined case-control comparison
david_comparison <- data.frame(
  taxon = rownames(david_abund),
  case_mean = rowMeans(david_cases),
  case_prevalence = rowMeans(david_cases > 0) * 100,
  control_mean = rowMeans(david_controls),
  control_prevalence = rowMeans(david_controls > 0) * 100
)

# Inspect summaries
head(david_case_summary)
head(david_control_summary)
head(david_comparison)
dim(david_comparison)



# Create output directory
output_dir <- "D:/DavidLA_2015_inspection"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Export abundance matrices
write.csv(
  david_cases,
  file.path(output_dir, "David_cholera_cases_abundance.csv")
)

write.csv(
  david_controls,
  file.path(output_dir, "David_healthy_controls_abundance.csv")
)

# Export taxon-level summaries
write.csv(
  david_case_summary,
  file.path(output_dir, "David_cholera_taxa_summary.csv"),
  row.names = FALSE
)

write.csv(
  david_control_summary,
  file.path(output_dir, "David_healthy_taxa_summary.csv"),
  row.names = FALSE
)

# Export combined comparison
write.csv(
  david_comparison,
  file.path(output_dir, "David_cholera_case_control_comparison.csv"),
  row.names = FALSE
)

# Group-level summary
david_group_summary <- data.frame(
  group = c("Cholera_associated_acute_diarrhoea", "Healthy_control"),
  samples = c(ncol(david_cases), ncol(david_controls)),
  taxa = c(nrow(david_cases), nrow(david_controls)),
  unique_subjects = c(21, 9),
  mean_sample_total = c(
    mean(david_sample_totals[colnames(david_cases)]),
    mean(david_sample_totals[colnames(david_controls)])
  ),
  median_sample_total = c(
    median(david_sample_totals[colnames(david_cases)]),
    median(david_sample_totals[colnames(david_controls)])
  )
)

write.csv(
  david_group_summary,
  file.path(output_dir, "David_group_summaries.csv"),
  row.names = FALSE
)

# Verify exports
list.files(output_dir)





# Extract stool samples from VincentC_2016
vincent_meta <- sampleMetadata[
  sampleMetadata$study_name == "VincentC_2016" &
    sampleMetadata$body_site == "stool",
]

# Check dataset size
dim(vincent_meta)

# Inspect grouping variables
table(vincent_meta$study_condition, useNA = "ifany")
table(vincent_meta$disease, useNA = "ifany")

# Cross-tabulate groups
table(
  vincent_meta$study_condition,
  vincent_meta$disease,
  useNA = "ifany"
)

# Check disease subtypes
table(vincent_meta$disease_subtype, useNA = "ifany")




options(timeout = 600)

vincent <- curatedMetagenomicData(
  "2021-03-31.VincentC_2016.relative_abundance",
  dryrun = FALSE,
  counts = FALSE,
  rownames = "long"
)






# Extract the relative-abundance dataset
vincent <- vincent[["2021-03-31.VincentC_2016.relative_abundance"]]

# Check object type and dimensions
class(vincent)
dim(vincent)

# Save the dataset
saveRDS(
  vincent,
  "D:/FYP_clean_data/VincentC_2016_relative_abundance.rds"
)




saveRDS(
  vincent,
  "D:/FYP_clean_data/VincentC_2016_relative_abundance.rds"
)
# Extract metadata
vincent_coldata <- as.data.frame(colData(vincent))

# Check dimensions
dim(vincent_coldata)

# Check sample IDs match
all(colnames(vincent) %in% rownames(vincent_coldata))
all(colnames(vincent) == rownames(vincent_coldata))

# Inspect grouping variables
table(vincent_coldata$study_condition, useNA = "ifany")
table(vincent_coldata$disease, useNA = "ifany")

# Check body sites
table(vincent_coldata$body_site, useNA = "ifany")
table(vincent_coldata$body_subsite, useNA = "ifany")





# Extract abundance matrix
vincent_abund <- assay(vincent)

# Check dimensions
dim(vincent_abund)

# Check missing and negative values
sum(is.na(vincent_abund))
sum(vincent_abund < 0, na.rm = TRUE)

# Check sample abundance totals
sample_totals <- colSums(vincent_abund, na.rm = TRUE)

summary(sample_totals)

# Identify samples outside the 95–105 range
sample_totals[sample_totals < 95 | sample_totals > 105]

# Check metadata missingness
colSums(is.na(vincent_coldata))




# Identify strict CDI cases and healthy controls
vincent_coldata$group <- NA_character_

vincent_coldata$group[
  vincent_coldata$disease == "CDI"
] <- "CDI"

vincent_coldata$group[
  vincent_coldata$disease == "healthy"
] <- "Healthy_control"

# Check group counts
table(vincent_coldata$group, useNA = "ifany")

# Check unique subjects in each group
tapply(
  vincent_coldata$subject_id,
  vincent_coldata$group,
  function(x) length(unique(x))
)

# Identify samples kept separate
table(
  vincent_coldata$study_condition,
  vincent_coldata$group,
  useNA = "ifany"
)



# Extract sample IDs for each primary group
cdi_samples <- rownames(vincent_coldata)[
  vincent_coldata$group == "CDI"
]

healthy_samples <- rownames(vincent_coldata)[
  vincent_coldata$group == "Healthy_control"
]

# Create abundance matrices
cdi_abund <- vincent_abund[, cdi_samples, drop = FALSE]

healthy_abund <- vincent_abund[, healthy_samples, drop = FALSE]

# Verify dimensions
dim(cdi_abund)
dim(healthy_abund)

# Verify sample counts
ncol(cdi_abund)
ncol(healthy_abund)




# Compare sample ID formats
head(colnames(vincent_abund))
head(rownames(vincent_coldata))

# Check whether all selected IDs exist in abundance columns
sum(cdi_samples %in% colnames(vincent_abund))
sum(healthy_samples %in% colnames(vincent_abund))

# Check ID differences
setdiff(cdi_samples, colnames(vincent_abund))[1:5]





# Extract sample IDs safely
cdi_samples <- rownames(vincent_coldata)[
  which(vincent_coldata$group == "CDI")
]

healthy_samples <- rownames(vincent_coldata)[
  which(vincent_coldata$group == "Healthy_control")
]

# Create abundance matrices
cdi_abund <- vincent_abund[, cdi_samples, drop = FALSE]

healthy_abund <- vincent_abund[, healthy_samples, drop = FALSE]

# Verify dimensions
dim(cdi_abund)
dim(healthy_abund)



# CDI taxon summary
cdi_summary <- data.frame(
  taxon = rownames(cdi_abund),
  mean_abundance = rowMeans(cdi_abund),
  median_abundance = apply(cdi_abund, 1, median),
  prevalence = rowMeans(cdi_abund > 0) * 100
)

# Healthy control taxon summary
healthy_summary <- data.frame(
  taxon = rownames(healthy_abund),
  mean_abundance = rowMeans(healthy_abund),
  median_abundance = apply(healthy_abund, 1, median),
  prevalence = rowMeans(healthy_abund > 0) * 100
)

# Verify dimensions
dim(cdi_summary)
dim(healthy_summary)

# Preview summaries
head(cdi_summary)
head(healthy_summary)







# Combine CDI and healthy-control summaries
vincent_comparison <- data.frame(
  taxon = cdi_summary$taxon,
  CDI_mean = cdi_summary$mean_abundance,
  CDI_median = cdi_summary$median_abundance,
  CDI_prevalence = cdi_summary$prevalence,
  Healthy_mean = healthy_summary$mean_abundance,
  Healthy_median = healthy_summary$median_abundance,
  Healthy_prevalence = healthy_summary$prevalence
)

# Verify dimensions and columns
dim(vincent_comparison)
colnames(vincent_comparison)

# Preview
head(vincent_comparison)



# Create group-level summary
vincent_group_summary <- data.frame(
  group = c("CDI", "Healthy_control"),
  samples = c(ncol(cdi_abund), ncol(healthy_abund)),
  unique_subjects = c(
    length(unique(vincent_coldata$subject_id[vincent_coldata$group == "CDI"])),
    length(unique(vincent_coldata$subject_id[vincent_coldata$group == "Healthy_control"]))
  ),
  taxa = c(nrow(cdi_abund), nrow(healthy_abund)),
  mean_sample_total = c(
    mean(colSums(cdi_abund)),
    mean(colSums(healthy_abund))
  ),
  median_sample_total = c(
    median(colSums(cdi_abund)),
    median(colSums(healthy_abund))
  )
)

# Inspect
vincent_group_summary




vincent_group_summary <- data.frame(
  group = c("CDI", "Healthy_control"),
  samples = c(ncol(cdi_abund), ncol(healthy_abund)),
  unique_subjects = c(
    length(unique(na.omit(
      vincent_coldata$subject_id[vincent_coldata$group == "CDI"]
    ))),
    length(unique(na.omit(
      vincent_coldata$subject_id[vincent_coldata$group == "Healthy_control"]
    )))
  ),
  taxa = c(nrow(cdi_abund), nrow(healthy_abund)),
  mean_sample_total = c(
    mean(colSums(cdi_abund)),
    mean(colSums(healthy_abund))
  ),
  median_sample_total = c(
    median(colSums(cdi_abund)),
    median(colSums(healthy_abund))
  )
)

vincent_group_summary







# Create output directory
output_dir <- "D:/VincentC_2016_inspection"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Export abundance matrices
write.csv(cdi_abund,
          file.path(output_dir, "Vincent_CDI_cases_abundance.csv"))

write.csv(healthy_abund,
          file.path(output_dir, "Vincent_healthy_controls_abundance.csv"))

# Export taxon summaries
write.csv(cdi_summary,
          file.path(output_dir, "Vincent_CDI_taxa_summary.csv"),
          row.names = FALSE)

write.csv(healthy_summary,
          file.path(output_dir, "Vincent_healthy_taxa_summary.csv"),
          row.names = FALSE)

# Export combined comparison
write.csv(vincent_comparison,
          file.path(output_dir, "Vincent_CDI_case_control_comparison.csv"),
          row.names = FALSE)

# Export group summary
write.csv(vincent_group_summary,
          file.path(output_dir, "Vincent_group_summaries.csv"),
          row.names = FALSE)

# Verify exported files
list.files(output_dir)



# Extract stool samples from LomanNJ_2013
loman_meta <- sampleMetadata[
  sampleMetadata$study_name == "LomanNJ_2013" &
    sampleMetadata$body_site == "stool",
]

# Dataset size
dim(loman_meta)

# Inspect grouping variables
table(loman_meta$study_condition, useNA = "ifany")
table(loman_meta$disease, useNA = "ifany")

# Cross-tabulate groups
table(
  loman_meta$study_condition,
  loman_meta$disease,
  useNA = "ifany"
)

# Check disease subtypes
table(loman_meta$disease_subtype, useNA = "ifany")



# Extract stool samples from KieserS_2018
kieser_meta <- sampleMetadata[
  sampleMetadata$study_name == "KieserS_2018" &
    sampleMetadata$body_site == "stool",
]

# Dataset size
dim(kieser_meta)

# Inspect grouping variables
table(kieser_meta$study_condition, useNA = "ifany")
table(kieser_meta$disease, useNA = "ifany")

# Cross-tabulate groups
table(
  kieser_meta$study_condition,
  kieser_meta$disease,
  useNA = "ifany"
)

# Check disease subtypes
table(kieser_meta$disease_subtype, useNA = "ifany")







# List all files in your CRC inspection folder
list.files(
  "D:/CRC_inspection",
  recursive = TRUE,
  full.names = TRUE
)





# Load case and control abundance matrices
crc_cases <- read.csv(
  "D:/CRC_inspection/CRC_cases_abundance.csv",
  row.names = 1,
  check.names = FALSE
)

crc_controls <- read.csv(
  "D:/CRC_inspection/CRC_controls_abundance.csv",
  row.names = 1,
  check.names = FALSE
)

# Check dimensions
dim(crc_cases)
dim(crc_controls)

# Inspect first few rows and columns
head(crc_cases[, 1:5])
head(crc_controls[, 1:5])

# Check column and row names
head(rownames(crc_cases))
head(colnames(crc_cases))

# Check data types
str(crc_cases[, 1:5])








# Combine cases and controls for this CRC study
crc_all <- cbind(crc_cases, crc_controls)

# 1. Check dimensions
dim(crc_all)

# 2. Check whether taxa match between groups
identical(rownames(crc_cases), rownames(crc_controls))

# 3. Check duplicate taxa and sample IDs
anyDuplicated(rownames(crc_all))
anyDuplicated(colnames(crc_all))

# 4. Check missing and negative values
sum(is.na(crc_all))
sum(crc_all < 0, na.rm = TRUE)

# 5. Check zero values
sum(crc_all == 0, na.rm = TRUE)

# Percentage of zero values
mean(crc_all == 0, na.rm = TRUE) * 100

# 6. Check positive abundance values
summary(as.vector(as.matrix(crc_all)))

# 7. Check total abundance per sample
sample_totals <- colSums(crc_all, na.rm = TRUE)

summary(sample_totals)

# 8. Identify samples with unusual totals
sample_totals[sample_totals < 95 | sample_totals > 105]

# 9. Save QC results
write.csv(
  data.frame(
    Sample_ID = names(sample_totals),
    Total_Abundance = sample_totals,
    Group = c(
      rep("CRC", ncol(crc_cases)),
      rep("Control", ncol(crc_controls))
    )
  ),
  "D:/CRC_inspection/CRC_sample_QC.csv",
  row.names = FALSE
)



# Identify which group the unusual samples belong to
crc_sample_QC <- data.frame(
  Sample_ID = names(sample_totals),
  Total_Abundance = as.numeric(sample_totals),
  Group = c(
    rep("CRC", ncol(crc_cases)),
    rep("Control", ncol(crc_controls))
  )
)

crc_sample_QC[
  crc_sample_QC$Sample_ID %in%
    c("SAMD00164727", "SAMD00164950"),
]

# Inspect their abundance distributions
summary(crc_all[, c("SAMD00164727", "SAMD00164950")])

# Check the smallest positive abundance values
positive_values <- as.numeric(as.matrix(crc_all))
positive_values <- positive_values[positive_values > 0]

summary(positive_values)
head(sort(unique(positive_values)), 20)

# Save the QC table
write.csv(
  crc_sample_QC,
  "D:/CRC_inspection/CRC_sample_QC.csv",
  row.names = FALSE
)




# Number of detected taxa in each sample
detected_taxa <- colSums(crc_all > 0)

# Overall distribution
summary(detected_taxa)

# Compare CRC and control samples
crc_group_detected <- data.frame(
  Sample_ID = colnames(crc_all),
  Group = c(
    rep("CRC", ncol(crc_cases)),
    rep("Control", ncol(crc_controls))
  ),
  Detected_Taxa = as.numeric(detected_taxa)
)

aggregate(
  Detected_Taxa ~ Group,
  data = crc_group_detected,
  FUN = summary
)

# Inspect the two flagged samples
crc_group_detected[
  crc_group_detected$Sample_ID %in%
    c("SAMD00164727", "SAMD00164950"),
]

# Save detected taxa information
write.csv(
  crc_group_detected,
  "D:/CRC_inspection/CRC_detected_taxa_QC.csv",
  row.names = FALSE
)






# Prevalence: number and percentage of samples containing each taxon
taxon_prevalence <- data.frame(
  Taxon = rownames(crc_all),
  Samples_Detected = rowSums(crc_all > 0),
  Prevalence_Percent = rowMeans(crc_all > 0) * 100
)

# Summary of prevalence
summary(taxon_prevalence$Prevalence_Percent)

# Count taxa by prevalence category
c(
  Absent = sum(taxon_prevalence$Samples_Detected == 0),
  Detected_1_to_5 = sum(taxon_prevalence$Samples_Detected >= 1 &
                          taxon_prevalence$Samples_Detected <= 5),
  Detected_6_to_25 = sum(taxon_prevalence$Samples_Detected >= 6 &
                           taxon_prevalence$Samples_Detected <= 25),
  Detected_26_to_50 = sum(taxon_prevalence$Samples_Detected >= 26 &
                            taxon_prevalence$Samples_Detected <= 50),
  Detected_over_50 = sum(taxon_prevalence$Samples_Detected > 50)
)

# Save prevalence table
write.csv(
  taxon_prevalence,
  "D:/CRC_inspection/CRC_taxon_prevalence_QC.csv",
  row.names = FALSE
)







# Correct prevalence category counts
prevalence_counts <- c(
  Absent = sum(taxon_prevalence$Samples_Detected == 0),
  
  Detected_1_to_5 = sum(
    taxon_prevalence$Samples_Detected >= 1 &
      taxon_prevalence$Samples_Detected <= 5
  ),
  
  Detected_6_to_25 = sum(
    taxon_prevalence$Samples_Detected >= 6 &
      taxon_prevalence$Samples_Detected <= 25
  ),
  
  Detected_26_to_50 = sum(
    taxon_prevalence$Samples_Detected >= 26 &
      taxon_prevalence$Samples_Detected <= 50
  ),
  
  Detected_over_50 = sum(
    taxon_prevalence$Samples_Detected > 50
  )
)

prevalence_counts
sum(prevalence_counts)




# Remove taxa absent from every sample
crc_filtered <- crc_all[
  rowSums(crc_all > 0) > 0,
  ,
  drop = FALSE
]

# Confirm dimensions
dim(crc_filtered)

# Confirm no completely absent taxa remain
sum(rowSums(crc_filtered > 0) == 0)

# Recalculate prevalence
crc_filtered_prevalence <- rowSums(crc_filtered > 0)

summary(crc_filtered_prevalence)

# Save filtered abundance matrix
write.csv(
  crc_filtered,
  "D:/CRC_inspection/CRC_filtered_696_taxa.csv"
)


if (!requireNamespace("zCompositions", quietly = TRUE)) {
  install.packages("zCompositions")
}

library(zCompositions)
packageVersion("zCompositions")




# Transpose: samples in rows, taxa in columns
crc_for_replacement <- t(as.matrix(crc_filtered))

# Apply multiplicative zero replacement
crc_replaced <- cmultRepl(
  crc_for_replacement,
  label = 0,
  method = "CZM",
  output = "prop"
)

# Transpose back: taxa in rows, samples in columns
crc_replaced <- t(as.matrix(crc_replaced))

# Restore names
rownames(crc_replaced) <- rownames(crc_filtered)
colnames(crc_replaced) <- colnames(crc_filtered)

# Check dimensions
dim(crc_replaced)

# Check remaining zeros and missing values
sum(crc_replaced == 0)
sum(is.na(crc_replaced))

# Check sample totals after replacement
summary(colSums(crc_replaced))

# Check minimum value
min(crc_replaced)





# Rebuild matrix: samples in rows, taxa in columns
crc_for_replacement <- t(as.matrix(crc_filtered))

# Multiplicative replacement
crc_replaced <- zCompositions::multRepl(
  X = crc_for_replacement,
  label = 0,
  frac = 0.65,
  closure = 100,
  z.warning = 0.8,
  z.delete = FALSE
)

# Check dimensions
dim(crc_replaced)

# Check zeros and missing values
sum(crc_replaced == 0)
sum(is.na(crc_replaced))

# Check sample totals
summary(rowSums(crc_replaced))

# Check minimum value
min(crc_replaced)

# Transpose back
crc_replaced <- t(as.matrix(crc_replaced))

# Check final dimensions and names
dim(crc_replaced)
identical(rownames(crc_replaced), rownames(crc_filtered))
identical(colnames(crc_replaced), colnames(crc_filtered))


# Check whether sample names were retained or changed
head(colnames(crc_filtered))
head(rownames(crc_replaced))

# Compare sample names
all(colnames(crc_filtered) %in% rownames(
  t(crc_replaced)
))

# Check original sample totals
summary(colSums(crc_filtered))

# Check replacement totals
summary(colSums(crc_replaced))

# Check whether all values are finite and positive
all(is.finite(crc_replaced))
all(crc_replaced > 0)

# Check range of original and replaced values
range(crc_filtered)
range(crc_replaced)



# Inspect the function arguments and documentation
args(zCompositions::multRepl)

# Check the output object structure
str(crc_replaced, max.level = 1)

# Check the original matrix scale
head(colSums(crc_filtered))

# Check the replacement matrix scale
head(colSums(crc_replaced))




# Start again from the original filtered matrix
crc_original <- as.matrix(crc_filtered)

# Store output matrix
crc_replaced <- matrix(
  NA_real_,
  nrow = nrow(crc_original),
  ncol = ncol(crc_original),
  dimnames = dimnames(crc_original)
)

# Multiplicative zero replacement, sample by sample
for (j in seq_len(ncol(crc_original))) {
  
  x <- crc_original[, j]
  
  # Close original sample to 100
  x <- x / sum(x) * 100
  
  # Identify zeros and positive values
  zero_idx <- x == 0
  positive_idx <- x > 0
  
  # Number of zeros
  z <- sum(zero_idx)
  
  if (z > 0) {
    
    # Replacement value: half the smallest positive abundance
    delta <- min(x[positive_idx]) / 2
    
    # Ensure total replacement is less than 100
    if (z * delta >= 100) {
      stop(paste("Replacement too large for sample:", colnames(crc_original)[j]))
    }
    
    # Replace zeros
    x[zero_idx] <- delta
    
    # Rescale originally positive values proportionally
    x[positive_idx] <- x[positive_idx] *
      ((100 - z * delta) /
         sum(x[positive_idx]))
  }
  
  crc_replaced[, j] <- x
}

# Verify dimensions
dim(crc_replaced)

# Verify names
identical(rownames(crc_replaced), rownames(crc_filtered))
identical(colnames(crc_replaced), colnames(crc_filtered))

# Verify no zeros or missing values
sum(crc_replaced == 0)
sum(is.na(crc_replaced))

# Verify sample totals
summary(colSums(crc_replaced))

# Check minimum replacement value
min(crc_replaced)






# CLR transformation
crc_clr <- apply(
  crc_replaced,
  2,
  function(x) {
    log(x) - mean(log(x))
  }
)

# Restore dimensions and names
dimnames(crc_clr) <- dimnames(crc_replaced)

# Check dimensions
dim(crc_clr)

# Check for missing or infinite values
sum(is.na(crc_clr))
sum(is.infinite(crc_clr))

# Check CLR properties
summary(as.vector(crc_clr))

# Verify CLR values sum approximately to zero
summary(colSums(crc_clr))

# Save CLR matrix
write.csv(
  crc_clr,
  "D:/CRC_inspection/CRC_CLR_matrix.csv"
)





# Separate CLR samples by group
crc_clr_cases <- crc_clr[, colnames(crc_cases), drop = FALSE]
crc_clr_controls <- crc_clr[, colnames(crc_controls), drop = FALSE]

# Function to calculate Hedges' g
calculate_hedges_g <- function(case_values, control_values) {
  
  n1 <- length(case_values)
  n2 <- length(control_values)
  
  mean1 <- mean(case_values)
  mean2 <- mean(control_values)
  
  sd1 <- sd(case_values)
  sd2 <- sd(control_values)
  
  pooled_sd <- sqrt(
    ((n1 - 1) * sd1^2 + (n2 - 1) * sd2^2) /
      (n1 + n2 - 2)
  )
  
  d <- (mean1 - mean2) / pooled_sd
  
  correction <- 1 - (3 / (4 * (n1 + n2) - 9))
  
  g <- correction * d
  
  se <- sqrt(
    (n1 + n2) / (n1 * n2) +
      (g^2 / (2 * (n1 + n2 - 2)))
  )
  
  z <- g / se
  p <- 2 * pnorm(-abs(z))
  
  data.frame(
    CRC_Mean = mean1,
    Control_Mean = mean2,
    Hedges_g = g,
    SE = se,
    CI_Lower = g - 1.96 * se,
    CI_Upper = g + 1.96 * se,
    P_Value = p
  )
}

# Calculate effect sizes for every taxon
crc_effect_sizes <- do.call(
  rbind,
  lapply(seq_len(nrow(crc_clr)), function(i) {
    
    result <- calculate_hedges_g(
      crc_clr_cases[i, ],
      crc_clr_controls[i, ]
    )
    
    result$Taxon <- rownames(crc_clr)[i]
    
    result
  })
)

# Adjust p-values for multiple testing
crc_effect_sizes$FDR <- p.adjust(
  crc_effect_sizes$P_Value,
  method = "BH"
)

# Arrange columns
crc_effect_sizes <- crc_effect_sizes[, c(
  "Taxon", "CRC_Mean", "Control_Mean",
  "Hedges_g", "SE", "CI_Lower", "CI_Upper",
  "P_Value", "FDR"
)]

# Sort by effect size
crc_effect_sizes <- crc_effect_sizes[
  order(-abs(crc_effect_sizes$Hedges_g)),
]

# Inspect results
head(crc_effect_sizes, 10)

# Count significant taxa
sum(crc_effect_sizes$FDR < 0.05, na.rm = TRUE)

# Save results
write.csv(
  crc_effect_sizes,
  "D:/CRC_inspection/CRC_Hedges_g_effect_sizes.csv",
  row.names = FALSE
)



# Recalculate p-values using Welch's t-test
crc_effect_sizes$P_Value <- sapply(
  seq_len(nrow(crc_effect_sizes)),
  function(i) {
    taxon <- crc_effect_sizes$Taxon[i]
    
    case_values <- as.numeric(crc_clr_cases[taxon, ])
    control_values <- as.numeric(crc_clr_controls[taxon, ])
    
    t.test(
      case_values,
      control_values,
      var.equal = FALSE
    )$p.value
  }
)

# Multiple-testing correction
crc_effect_sizes$FDR <- p.adjust(
  crc_effect_sizes$P_Value,
  method = "BH"
)

# Sort by absolute effect size
crc_effect_sizes <- crc_effect_sizes[
  order(-abs(crc_effect_sizes$Hedges_g)),
]

# Summary
cat("Total taxa tested:", nrow(crc_effect_sizes), "\n")
cat("FDR < 0.05:",
    sum(crc_effect_sizes$FDR < 0.05), "\n")

cat("Positive effects:",
    sum(crc_effect_sizes$Hedges_g > 0), "\n")

cat("Negative effects:",
    sum(crc_effect_sizes$Hedges_g < 0), "\n")

head(crc_effect_sizes, 10)

# Save updated results
write.csv(
  crc_effect_sizes,
  "D:/CRC_inspection/CRC_Hedges_g_effect_sizes.csv",
  row.names = FALSE
)








# Check available metadata columns
metadata <- read.csv(
  "D:/CRC_inspection/CRC_metadata_inspection.csv",
  check.names = FALSE
)

colnames(metadata)
head(metadata)







# Check repeated subjects
cat("Total metadata rows:", nrow(metadata), "\n")
cat("Unique sample IDs:", length(unique(metadata$sample_id)), "\n")
cat("Unique subjects:", length(unique(metadata$subject_id)), "\n")

# Count samples per subject
subject_counts <- table(metadata$subject_id)

cat("Subjects with multiple samples:",
    sum(subject_counts > 1), "\n")

cat("Maximum samples per subject:",
    max(subject_counts), "\n")

# Display repeated subjects, if any
repeated_subjects <- subject_counts[subject_counts > 1]
head(sort(repeated_subjects, decreasing = TRUE), 20)



# Check metadata group counts
table(metadata$study_condition)

# Compare metadata sample IDs with abundance matrix
cat("Metadata samples:", length(metadata$sample_id), "\n")
cat("Abundance samples:", ncol(crc_all), "\n")

cat("Samples missing from abundance matrix:",
    sum(!metadata$sample_id %in% colnames(crc_all)), "\n")

cat("Samples missing from metadata:",
    sum(!colnames(crc_all) %in% metadata$sample_id), "\n")



# Merge group labels with metadata
metadata$study_condition <- factor(
  metadata$study_condition,
  levels = c("control", "CRC")
)

# Age summary by group
aggregate(
  age ~ study_condition,
  data = metadata,
  FUN = function(x) c(
    n = sum(!is.na(x)),
    mean = mean(x, na.rm = TRUE),
    sd = sd(x, na.rm = TRUE),
    median = median(x, na.rm = TRUE)
  )
)

# Gender distribution by group
table(metadata$study_condition, metadata$gender)

# Missing values
colSums(is.na(metadata[, c("age", "gender", "BMI")]))


# Align metadata with CLR matrix
metadata_aligned <- metadata[
  match(colnames(crc_clr), metadata$sample_id),
]

stopifnot(
  all(metadata_aligned$sample_id == colnames(crc_clr))
)

# Ensure reference groups
metadata_aligned$study_condition <- relevel(
  factor(metadata_aligned$study_condition),
  ref = "control"
)

metadata_aligned$gender <- factor(metadata_aligned$gender)

# Adjusted linear model for every taxon
adjusted_results <- lapply(
  rownames(crc_clr),
  function(taxon) {
    
    df <- data.frame(
      CLR = as.numeric(crc_clr[taxon, ]),
      study_condition = metadata_aligned$study_condition,
      age = metadata_aligned$age,
      gender = metadata_aligned$gender
    )
    
    fit <- lm(CLR ~ study_condition + age + gender, data = df)
    
    result <- summary(fit)$coefficients[
      "study_conditionCRC", ]
    
    data.frame(
      Taxon = taxon,
      Adjusted_Effect = result["Estimate"],
      SE = result["Std. Error"],
      P_Value = result["Pr(>|t|)"]
    )
  }
)

adjusted_results <- do.call(rbind, adjusted_results)

# Multiple-testing correction
adjusted_results$FDR <- p.adjust(
  adjusted_results$P_Value,
  method = "BH"
)

# Summary
cat("Taxa tested:", nrow(adjusted_results), "\n")
cat("Significant after adjustment:",
    sum(adjusted_results$FDR < 0.05), "\n")

head(
  adjusted_results[
    order(adjusted_results$FDR),
  ],
  10
)



write.csv(
  adjusted_results,
  "D:/CRC_inspection/CRC_Adjusted_Results_Age_Gender.csv",
  row.names = FALSE
)

# Compare unadjusted and adjusted significance
comparison <- merge(
  crc_effect_sizes[, c("Taxon", "Hedges_g", "FDR")],
  adjusted_results[, c("Taxon", "Adjusted_Effect", "FDR")],
  by = "Taxon",
  suffixes = c("_Unadjusted", "_Adjusted")
)

comparison$Significant_Unadjusted <-
  comparison$FDR_Unadjusted < 0.05

comparison$Significant_Adjusted <-
  comparison$FDR_Adjusted < 0.05

cat("Significant in both:",
    sum(comparison$Significant_Unadjusted &
          comparison$Significant_Adjusted), "\n")

cat("Only unadjusted:",
    sum(comparison$Significant_Unadjusted &
          !comparison$Significant_Adjusted), "\n")

cat("Only adjusted:",
    sum(!comparison$Significant_Unadjusted &
          comparison$Significant_Adjusted), "\n")

write.csv(
  comparison,
  "D:/CRC_inspection/CRC_Adjusted_Unadjusted_Comparison.csv",
  row.names = FALSE
)



robust_crc_taxa <- comparison[
  comparison$Significant_Adjusted == TRUE,
]

robust_crc_taxa <- robust_crc_taxa[
  order(robust_crc_taxa$FDR_Adjusted),
]

robust_crc_taxa[, c(
  "Taxon",
  "Hedges_g",
  "FDR_Unadjusted",
  "Adjusted_Effect",
  "FDR_Adjusted"
)]

write.csv(
  robust_crc_taxa,
  "D:/CRC_inspection/CRC_9_Robust_Taxa.csv",
  row.names = FALSE
)





# ==========================================
# CRC ZERO-REPLACEMENT SENSITIVITY ANALYSIS
# Alternative: 0.25 x minimum positive value
# ==========================================

# 1. Start from the original filtered abundance matrix
crc_original <- as.matrix(crc_filtered)

# 2. Apply alternative multiplicative replacement
crc_alt_replaced <- matrix(
  NA_real_,
  nrow = nrow(crc_original),
  ncol = ncol(crc_original),
  dimnames = dimnames(crc_original)
)

for (j in seq_len(ncol(crc_original))) {
  
  x <- crc_original[, j]
  x <- x / sum(x) * 100
  
  zero_idx <- x == 0
  positive_idx <- x > 0
  z <- sum(zero_idx)
  
  if (z > 0) {
    delta <- min(x[positive_idx]) * 0.25
    
    x[zero_idx] <- delta
    
    x[positive_idx] <- x[positive_idx] *
      ((100 - z * delta) / sum(x[positive_idx]))
  }
  
  crc_alt_replaced[, j] <- x
}

# 3. Verify replacement
cat("Remaining zeros:", sum(crc_alt_replaced == 0), "\n")
cat("Remaining NAs:", sum(is.na(crc_alt_replaced)), "\n")
cat("Minimum abundance:", min(crc_alt_replaced), "\n")
cat("Sample total range:",
    range(colSums(crc_alt_replaced)), "\n")

# 4. Calculate alternative CLR matrix
crc_alt_clr <- apply(
  crc_alt_replaced,
  2,
  function(x) log(x) - mean(log(x))
)

dimnames(crc_alt_clr) <- dimnames(crc_alt_replaced)

# 5. Separate cases and controls
crc_alt_cases <- crc_alt_clr[
  , colnames(crc_cases), drop = FALSE
]

crc_alt_controls <- crc_alt_clr[
  , colnames(crc_controls), drop = FALSE
]

# 6. Calculate Hedges' g and Welch p-values
alt_effect_results <- lapply(
  rownames(crc_alt_clr),
  function(taxon) {
    
    x <- as.numeric(crc_alt_cases[taxon, ])
    y <- as.numeric(crc_alt_controls[taxon, ])
    
    n1 <- length(x)
    n2 <- length(y)
    
    pooled_sd <- sqrt(
      ((n1 - 1) * var(x) + (n2 - 1) * var(y)) /
        (n1 + n2 - 2)
    )
    
    d <- (mean(x) - mean(y)) / pooled_sd
    correction <- 1 - 3 / (4 * (n1 + n2) - 9)
    g <- correction * d
    
    se <- sqrt(
      (n1 + n2) / (n1 * n2) +
        g^2 / (2 * (n1 + n2 - 2))
    )
    
    p <- tryCatch(
      t.test(x, y, var.equal = FALSE)$p.value,
      error = function(e) NA_real_
    )
    
    data.frame(
      Taxon = taxon,
      Hedges_g = g,
      SE = se,
      CI_Lower = g - 1.96 * se,
      CI_Upper = g + 1.96 * se,
      P_Value = p
    )
  }
)

alt_effect_results <- do.call(rbind, alt_effect_results)

alt_effect_results$FDR <- p.adjust(
  alt_effect_results$P_Value,
  method = "BH"
)

# 7. Age/gender-adjusted regression
alt_adjusted_results <- lapply(
  rownames(crc_alt_clr),
  function(taxon) {
    
    df <- data.frame(
      CLR = as.numeric(crc_alt_clr[taxon, ]),
      study_condition = metadata_aligned$study_condition,
      age = metadata_aligned$age,
      gender = metadata_aligned$gender
    )
    
    fit <- lm(CLR ~ study_condition + age + gender, data = df)
    
    result <- summary(fit)$coefficients[
      "study_conditionCRC", ]
    
    data.frame(
      Taxon = taxon,
      Adjusted_Effect = result["Estimate"],
      P_Value = result["Pr(>|t|)"]
    )
  }
)

alt_adjusted_results <- do.call(rbind, alt_adjusted_results)

alt_adjusted_results$FDR <- p.adjust(
  alt_adjusted_results$P_Value,
  method = "BH"
)

# 8. Check whether the original nine taxa remain significant
alt_nine <- merge(
  robust_crc_taxa[, "Taxon", drop = FALSE],
  alt_adjusted_results,
  by = "Taxon"
)

cat("\nAlternative replacement results\n")
cat("Significant taxa before adjustment:",
    sum(alt_effect_results$FDR < 0.05), "\n")

cat("Significant taxa after adjustment:",
    sum(alt_adjusted_results$FDR < 0.05), "\n")

cat("Original nine still significant:",
    sum(alt_nine$FDR < 0.05), "out of 9\n")

print(alt_nine)

# 9. Save results
write.csv(
  alt_effect_results,
  "D:/CRC_inspection/CRC_Alternative_Replacement_Hedges_g.csv",
  row.names = FALSE
)

write.csv(
  alt_adjusted_results,
  "D:/CRC_inspection/CRC_Alternative_Replacement_Adjusted.csv",
  row.names = FALSE
)

write.csv(
  alt_nine,
  "D:/CRC_inspection/CRC_Alternative_Replacement_Original_9.csv",
  row.names = FALSE
)





# Compare original and alternative Hedges' g
effect_comparison <- merge(
  crc_effect_sizes[, c("Taxon", "Hedges_g", "FDR")],
  alt_effect_results[, c("Taxon", "Hedges_g", "FDR")],
  by = "Taxon",
  suffixes = c("_Original", "_Alternative")
)

cat("Correlation between Hedges' g estimates:",
    cor(
      effect_comparison$Hedges_g_Original,
      effect_comparison$Hedges_g_Alternative
    ), "\n")

cat("Same direction of effect:",
    sum(sign(effect_comparison$Hedges_g_Original) ==
          sign(effect_comparison$Hedges_g_Alternative)),
    "out of", nrow(effect_comparison), "\n")

cat("Significant taxa shared by both unadjusted analyses:",
    sum(effect_comparison$FDR_Original < 0.05 &
          effect_comparison$FDR_Alternative < 0.05), "\n")

# Compare adjusted coefficients
adjusted_comparison <- merge(
  adjusted_results[, c("Taxon", "Adjusted_Effect", "FDR")],
  alt_adjusted_results[, c("Taxon", "Adjusted_Effect", "FDR")],
  by = "Taxon",
  suffixes = c("_Original", "_Alternative")
)

cat("Correlation between adjusted effects:",
    cor(
      adjusted_comparison$Adjusted_Effect_Original,
      adjusted_comparison$Adjusted_Effect_Alternative
    ), "\n")

# Save comparison
write.csv(
  effect_comparison,
  "D:/CRC_inspection/CRC_Zero_Replacement_Effect_Comparison.csv",
  row.names = FALSE
)

write.csv(
  adjusted_comparison,
  "D:/CRC_inspection/CRC_Zero_Replacement_Adjusted_Comparison.csv",
  row.names = FALSE
)











td2_cases <- read.csv(
  "D:/FYP_clean_data/MetaCardis_2020_a_cases_abundance.csv",
  row.names = 1,
  check.names = FALSE
)

td2_controls <- read.csv(
  "D:/FYP_clean_data/MetaCardis_2020_a_controls_abundance.csv",
  row.names = 1,
  check.names = FALSE
)

dim(td2_cases)
dim(td2_controls)






list.files(
  "D:/",
  pattern = "MetaCardis",
  recursive = TRUE,
  full.names = TRUE
)




td2_cases <- read.csv(
  "D:/MetaCardis_inspection/MetaCardis_T2D_cases_abundance.csv",
  row.names = 1,
  check.names = FALSE
)

td2_controls <- read.csv(
  "D:/MetaCardis_inspection/MetaCardis_T2D_healthy_controls_abundance.csv",
  row.names = 1,
  check.names = FALSE
)

cat("Cases:", dim(td2_cases), "\n")
cat("Controls:", dim(td2_controls), "\n")

cat("Matching taxa:",
    identical(rownames(td2_cases), rownames(td2_controls)), "\n")



td2_all <- cbind(td2_cases, td2_controls)

cat("Combined dimensions:", dim(td2_all), "\n")
cat("Duplicate taxa:", anyDuplicated(rownames(td2_all)), "\n")
cat("Duplicate samples:", anyDuplicated(colnames(td2_all)), "\n")
cat("Missing values:", sum(is.na(td2_all)), "\n")
cat("Negative values:", sum(td2_all < 0, na.rm = TRUE), "\n")
cat("Zero values:", sum(td2_all == 0, na.rm = TRUE), "\n")

sample_totals <- colSums(td2_all)

cat("\nSample total summary:\n")
print(summary(sample_totals))

cat("\nSamples below 95%:", sum(sample_totals < 95), "\n")
cat("Samples above 105%:", sum(sample_totals > 105), "\n")




td2_prevalence <- rowSums(td2_all > 0)

cat("Completely absent taxa:",
    sum(td2_prevalence == 0), "\n")

cat("Taxa detected in 1-5 samples:",
    sum(td2_prevalence >= 1 & td2_prevalence <= 5), "\n")

cat("Taxa detected in 6-25 samples:",
    sum(td2_prevalence >= 6 & td2_prevalence <= 25), "\n")

cat("Taxa detected in 26-50 samples:",
    sum(td2_prevalence >= 26 & td2_prevalence <= 50), "\n")

cat("Taxa detected in more than 50 samples:",
    sum(td2_prevalence > 50), "\n")

td2_filtered <- td2_all[
  td2_prevalence > 0,
  ,
  drop = FALSE
]

cat("\nFiltered dimensions:", dim(td2_filtered), "\n")






write.csv(
  td2_filtered,
  "D:/MetaCardis_inspection/MetaCardis_T2D_filtered_614_taxa.csv"
)

write.csv(
  data.frame(
    Taxon = names(td2_prevalence),
    Prevalence = as.numeric(td2_prevalence)
  ),
  "D:/MetaCardis_inspection/MetaCardis_T2D_taxon_prevalence.csv",
  row.names = FALSE
)

list.files(
  "D:/MetaCardis_inspection",
  full.names = TRUE
)


list.files(
  "D:/",
  pattern = "MetaCardis|metadata",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)



metacardis_data <- readRDS(
  "D:/FYP_clean_data/MetaCardis_2020_a_relative_abundance.rds"
)

cat("Object class:\n")
print(class(metacardis_data))

cat("\nObject structure:\n")
str(metacardis_data, max.level = 1)

cat("\nObject dimensions:\n")
print(dim(metacardis_data))




library(SummarizedExperiment)

td2_metadata <- as.data.frame(
  colData(metacardis_data)
)

cat("Metadata dimensions:\n")
print(dim(td2_metadata))

cat("\nMetadata column names:\n")
print(names(td2_metadata))

cat("\nFirst 3 metadata rows:\n")
print(head(td2_metadata, 3))

cat("\nMetadata row names:\n")
print(head(rownames(td2_metadata)))







# Match abundance samples to metadata
td2_metadata_aligned <- td2_metadata[
  match(colnames(td2_all), rownames(td2_metadata)),
]

# Check matching
cat("Total abundance samples:", ncol(td2_all), "\n")

cat("Matched metadata samples:",
    sum(!is.na(td2_metadata_aligned$subject_id)), "\n")

cat("Unmatched samples:",
    sum(is.na(td2_metadata_aligned$subject_id)), "\n")

# Disease groups
cat("\nStudy condition distribution:\n")
print(table(td2_metadata_aligned$study_condition, useNA = "ifany"))

# Participant independence
cat("\nUnique subject IDs:",
    length(unique(td2_metadata_aligned$subject_id)), "\n")

cat("Repeated subject IDs:",
    sum(duplicated(td2_metadata_aligned$subject_id)), "\n")

# Sample characteristics
cat("\nBody site:\n")
print(table(td2_metadata_aligned$body_site, useNA = "ifany"))

cat("\nAge missing:", sum(is.na(td2_metadata_aligned$age)), "\n")
cat("Gender missing:", sum(is.na(td2_metadata_aligned$gender)), "\n")




# Missing covariates by disease group
cat("Age missing by group:\n")
print(table(
  td2_metadata_aligned$study_condition,
  is.na(td2_metadata_aligned$age)
))

cat("\nGender missing by group:\n")
print(table(
  td2_metadata_aligned$study_condition,
  is.na(td2_metadata_aligned$gender)
))

# Sequencing platform
cat("\nSequencing platforms:\n")
print(table(
  td2_metadata_aligned$sequencing_platform,
  useNA = "ifany"
))

# Antibiotic exposure
cat("\nCurrent antibiotic use:\n")
print(table(
  td2_metadata_aligned$antibiotics_current_use,
  useNA = "ifany"
))

# Identify samples with low abundance totals
low_samples <- names(sample_totals[sample_totals < 95])

cat("\nLow-total sample IDs:\n")
print(low_samples)

cat("\nTheir metadata:\n")
print(td2_metadata_aligned[
  match(low_samples, colnames(td2_all)),
  c("subject_id", "study_condition", "age",
    "gender", "sequencing_platform")
])






# Save aligned metadata
write.csv(
  td2_metadata_aligned,
  "D:/MetaCardis_inspection/MetaCardis_T2D_metadata_aligned.csv",
  row.names = TRUE
)

# Save low-total sample information
low_sample_summary <- data.frame(
  Sample_ID = low_samples,
  Sample_Total = sample_totals[low_samples],
  Group = td2_metadata_aligned[
    match(low_samples, colnames(td2_all)),
    "study_condition"
  ]
)

print(low_sample_summary)

write.csv(
  low_sample_summary,
  "D:/MetaCardis_inspection/MetaCardis_T2D_low_total_samples.csv",
  row.names = FALSE
)


# Convert filtered data to matrix
td2_original <- as.matrix(td2_filtered)

# Create matrix for replaced values
td2_replaced <- matrix(
  NA_real_,
  nrow = nrow(td2_original),
  ncol = ncol(td2_original),
  dimnames = dimnames(td2_original)
)

# Sample-wise multiplicative zero replacement
for (j in seq_len(ncol(td2_original))) {
  
  x <- td2_original[, j]
  
  # Normalize sample to 100
  x <- x / sum(x) * 100
  
  zero_idx <- x == 0
  positive_idx <- x > 0
  z <- sum(zero_idx)
  
  if (z > 0) {
    
    delta <- min(x[positive_idx]) / 2
    
    if (z * delta >= 100) {
      stop(paste("Replacement too large for sample:",
                 colnames(td2_original)[j]))
    }
    
    x[zero_idx] <- delta
    
    x[positive_idx] <- x[positive_idx] *
      ((100 - z * delta) / sum(x[positive_idx]))
  }
  
  td2_replaced[, j] <- x
}

# Check dimensions and values
cat("Dimensions:", dim(td2_replaced), "\n")
cat("Zeros:", sum(td2_replaced == 0), "\n")
cat("Missing values:", sum(is.na(td2_replaced)), "\n")

cat("Sample total summary:\n")
print(summary(colSums(td2_replaced)))

cat("Minimum abundance:", min(td2_replaced), "\n")

# Save
write.csv(
  td2_replaced,
  "D:/MetaCardis_inspection/MetaCardis_T2D_zero_replaced_primary.csv"
)








# Reload the T2D abundance files
td2_cases <- read.csv(
  "D:/MetaCardis_inspection/MetaCardis_T2D_cases_abundance.csv",
  row.names = 1,
  check.names = FALSE
)

td2_controls <- read.csv(
  "D:/MetaCardis_inspection/MetaCardis_T2D_healthy_controls_abundance.csv",
  row.names = 1,
  check.names = FALSE
)

# Combine cases and controls
td2_all <- cbind(td2_cases, td2_controls)

# Remove taxa absent from every sample
td2_prevalence <- rowSums(td2_all > 0)
td2_filtered <- td2_all[
  td2_prevalence > 0,
  ,
  drop = FALSE
]

# Confirm
cat("Original dimensions:", dim(td2_all), "\n")
cat("Filtered dimensions:", dim(td2_filtered), "\n")
cat("Completely absent taxa removed:",
    sum(td2_prevalence == 0), "\n")






td2_original <- as.matrix(td2_filtered)

td2_replaced <- matrix(
  NA_real_,
  nrow = nrow(td2_original),
  ncol = ncol(td2_original),
  dimnames = dimnames(td2_original)
)

for (j in seq_len(ncol(td2_original))) {
  
  x <- td2_original[, j]
  x <- x / sum(x) * 100
  
  zero_idx <- x == 0
  positive_idx <- x > 0
  z <- sum(zero_idx)
  
  if (z > 0) {
    delta <- min(x[positive_idx]) / 2
    
    if (z * delta >= 100) {
      stop(paste("Replacement too large for sample:",
                 colnames(td2_original)[j]))
    }
    
    x[zero_idx] <- delta
    
    x[positive_idx] <- x[positive_idx] *
      ((100 - z * delta) / sum(x[positive_idx]))
  }
  
  td2_replaced[, j] <- x
}

# QC
cat("Dimensions:", dim(td2_replaced), "\n")
cat("Zeros:", sum(td2_replaced == 0), "\n")
cat("Missing:", sum(is.na(td2_replaced)), "\n")
cat("Sample totals:\n")
print(summary(colSums(td2_replaced)))
cat("Minimum abundance:", min(td2_replaced), "\n")

# Save
write.csv(
  td2_replaced,
  "D:/MetaCardis_inspection/MetaCardis_T2D_zero_replaced_primary.csv"
)







# CLR transformation
td2_clr <- apply(
  td2_replaced,
  2,
  function(x) log(x) - mean(log(x))
)

# Restore dimension names
dimnames(td2_clr) <- dimnames(td2_replaced)

# QC
cat("Dimensions:", dim(td2_clr), "\n")
cat("Missing values:", sum(is.na(td2_clr)), "\n")
cat("Infinite values:", sum(is.infinite(td2_clr)), "\n")

cat("CLR column sums (should be approximately zero):\n")
print(summary(colSums(td2_clr)))

# Save
write.csv(
  td2_clr,
  "D:/MetaCardis_inspection/MetaCardis_T2D_CLR_matrix.csv"
)







# Identify case and control samples
td2_case_ids <- colnames(td2_cases)
td2_control_ids <- colnames(td2_controls)

td2_case_clr <- td2_clr[, td2_case_ids, drop = FALSE]
td2_control_clr <- td2_clr[, td2_control_ids, drop = FALSE]

# Sample sizes
n1 <- ncol(td2_case_clr)
n0 <- ncol(td2_control_clr)

cat("T2D samples:", n1, "\n")
cat("Control samples:", n0, "\n")

# Calculate effect sizes and statistical tests
td2_effect_results <- data.frame(
  Taxon = rownames(td2_clr),
  Mean_T2D = NA_real_,
  Mean_Control = NA_real_,
  Hedges_g = NA_real_,
  SE = NA_real_,
  CI_lower = NA_real_,
  CI_upper = NA_real_,
  Welch_p = NA_real_
)

for (i in seq_len(nrow(td2_clr))) {
  
  x <- as.numeric(td2_case_clr[i, ])
  y <- as.numeric(td2_control_clr[i, ])
  
  mean1 <- mean(x)
  mean0 <- mean(y)
  
  sd1 <- sd(x)
  sd0 <- sd(y)
  
  pooled_sd <- sqrt(
    ((n1 - 1) * sd1^2 + (n0 - 1) * sd0^2) /
      (n1 + n0 - 2)
  )
  
  d <- (mean1 - mean0) / pooled_sd
  
  J <- 1 - 3 / (4 * (n1 + n0) - 9)
  
  g <- J * d
  
  se <- sqrt(
    (n1 + n0) / (n1 * n0) +
      (g^2 / (2 * (n1 + n0 - 2)))
  )
  
  p <- tryCatch(
    t.test(x, y)$p.value,
    error = function(e) NA_real_
  )
  
  td2_effect_results$Mean_T2D[i] <- mean1
  td2_effect_results$Mean_Control[i] <- mean0
  td2_effect_results$Hedges_g[i] <- g
  td2_effect_results$SE[i] <- se
  td2_effect_results$CI_lower[i] <- g - 1.96 * se
  td2_effect_results$CI_upper[i] <- g + 1.96 * se
  td2_effect_results$Welch_p[i] <- p
}

# Multiple-testing correction
td2_effect_results$FDR <- p.adjust(
  td2_effect_results$Welch_p,
  method = "BH"
)

# Sort by absolute effect size
td2_effect_results <- td2_effect_results[
  order(abs(td2_effect_results$Hedges_g), decreasing = TRUE),
]

# Summary
cat("Total taxa tested:", nrow(td2_effect_results), "\n")
cat("FDR < 0.05:",
    sum(td2_effect_results$FDR < 0.05, na.rm = TRUE), "\n")
cat("Positive effects:",
    sum(td2_effect_results$Hedges_g > 0, na.rm = TRUE), "\n")
cat("Negative effects:",
    sum(td2_effect_results$Hedges_g < 0, na.rm = TRUE), "\n")

# Show strongest effects
head(td2_effect_results, 15)

# Save results
write.csv(
  td2_effect_results,
  "D:/MetaCardis_inspection/MetaCardis_T2D_Hedges_g_effect_sizes.csv",
  row.names = FALSE
)




# Reload metadata
metacardis_data <- readRDS(
  "D:/FYP_clean_data/MetaCardis_2020_a_relative_abundance.rds"
)

library(SummarizedExperiment)

td2_metadata <- as.data.frame(
  colData(metacardis_data)
)

# Align metadata with CLR matrix
td2_metadata_aligned <- td2_metadata[
  match(colnames(td2_clr), rownames(td2_metadata)),
  ,
  drop = FALSE
]

# Set factor reference levels
td2_metadata_aligned$study_condition <- relevel(
  factor(td2_metadata_aligned$study_condition),
  ref = "control"
)

td2_metadata_aligned$gender <- factor(
  td2_metadata_aligned$gender
)

# Identify complete cases
complete_idx <- complete.cases(
  td2_metadata_aligned[, c(
    "age", "gender", "study_condition"
  )]
)

td2_metadata_complete <- td2_metadata_aligned[
  complete_idx,
  ,
  drop = FALSE
]

td2_clr_complete <- td2_clr[
  ,
  complete_idx,
  drop = FALSE
]

cat("Complete samples:", ncol(td2_clr_complete), "\n")
cat("T2D:", sum(td2_metadata_complete$study_condition == "T2D"), "\n")
cat("Controls:", sum(td2_metadata_complete$study_condition == "control"), "\n")

# Adjusted regression for every taxon
td2_adjusted_results <- data.frame(
  Taxon = rownames(td2_clr_complete),
  Adjusted_Coefficient = NA_real_,
  SE = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(td2_clr_complete))) {
  
  model_data <- data.frame(
    CLR = as.numeric(td2_clr_complete[i, ]),
    study_condition = td2_metadata_complete$study_condition,
    age = td2_metadata_complete$age,
    gender = td2_metadata_complete$gender
  )
  
  model <- lm(
    CLR ~ study_condition + age + gender,
    data = model_data
  )
  
  model_summary <- summary(model)$coefficients
  
  td2_adjusted_results$Adjusted_Coefficient[i] <-
    model_summary["study_conditionT2D", "Estimate"]
  
  td2_adjusted_results$SE[i] <-
    model_summary["study_conditionT2D", "Std. Error"]
  
  td2_adjusted_results$P_value[i] <-
    model_summary["study_conditionT2D", "Pr(>|t|)"]
}

# FDR correction
td2_adjusted_results$FDR <- p.adjust(
  td2_adjusted_results$P_value,
  method = "BH"
)

# Sort by adjusted effect magnitude
td2_adjusted_results <- td2_adjusted_results[
  order(
    abs(td2_adjusted_results$Adjusted_Coefficient),
    decreasing = TRUE
  ),
]

# Summary
cat("Total taxa tested:", nrow(td2_adjusted_results), "\n")
cat("FDR < 0.05:",
    sum(td2_adjusted_results$FDR < 0.05), "\n")

head(td2_adjusted_results, 15)

# Save
write.csv(
  td2_adjusted_results,
  "D:/MetaCardis_inspection/MetaCardis_T2D_Adjusted_Results_Age_Gender.csv",
  row.names = FALSE
)



# Separate complete-case samples by group
case_idx <- td2_metadata_complete$study_condition == "T2D"
control_idx <- td2_metadata_complete$study_condition == "control"

case_complete <- td2_clr_complete[, case_idx, drop = FALSE]
control_complete <- td2_clr_complete[, control_idx, drop = FALSE]

n1 <- ncol(case_complete)
n0 <- ncol(control_complete)

# Unadjusted analysis on the same 656 samples
td2_complete_unadjusted <- data.frame(
  Taxon = rownames(td2_clr_complete),
  Mean_T2D = NA_real_,
  Mean_Control = NA_real_,
  Mean_Difference = NA_real_,
  Hedges_g = NA_real_,
  Welch_p = NA_real_
)

for (i in seq_len(nrow(td2_clr_complete))) {
  
  x <- as.numeric(case_complete[i, ])
  y <- as.numeric(control_complete[i, ])
  
  mean1 <- mean(x)
  mean0 <- mean(y)
  
  sd1 <- sd(x)
  sd0 <- sd(y)
  
  pooled_sd <- sqrt(
    ((n1 - 1) * sd1^2 + (n0 - 1) * sd0^2) /
      (n1 + n0 - 2)
  )
  
  d <- (mean1 - mean0) / pooled_sd
  J <- 1 - 3 / (4 * (n1 + n0) - 9)
  g <- J * d
  
  td2_complete_unadjusted$Mean_T2D[i] <- mean1
  td2_complete_unadjusted$Mean_Control[i] <- mean0
  td2_complete_unadjusted$Mean_Difference[i] <- mean1 - mean0
  td2_complete_unadjusted$Hedges_g[i] <- J * d
  td2_complete_unadjusted$Welch_p[i] <- t.test(x, y)$p.value
}

td2_complete_unadjusted$FDR <- p.adjust(
  td2_complete_unadjusted$Welch_p,
  method = "BH"
)

# Match unadjusted and adjusted results by taxon
td2_effect_comparison <- merge(
  td2_complete_unadjusted,
  td2_adjusted_results,
  by = "Taxon"
)

# Compare significance
unadjusted_sig <- td2_effect_comparison$FDR.x < 0.05
adjusted_sig <- td2_effect_comparison$FDR.y < 0.05

cat("Complete-case unadjusted significant:",
    sum(unadjusted_sig, na.rm = TRUE), "\n")

cat("Adjusted significant:",
    sum(adjusted_sig, na.rm = TRUE), "\n")

cat("Significant in both:",
    sum(unadjusted_sig & adjusted_sig, na.rm = TRUE), "\n")

cat("Only unadjusted significant:",
    sum(unadjusted_sig & !adjusted_sig, na.rm = TRUE), "\n")

cat("Only adjusted significant:",
    sum(!unadjusted_sig & adjusted_sig, na.rm = TRUE), "\n")

cat("Same direction:",
    sum(sign(td2_effect_comparison$Mean_Difference) ==
          sign(td2_effect_comparison$Adjusted_Coefficient),
        na.rm = TRUE),
    "out of", nrow(td2_effect_comparison), "\n")

# Save comparison
write.csv(
  td2_complete_unadjusted,
  "D:/MetaCardis_inspection/MetaCardis_T2D_Unadjusted_CompleteCases.csv",
  row.names = FALSE
)

write.csv(
  td2_effect_comparison,
  "D:/MetaCardis_inspection/MetaCardis_T2D_Adjusted_Unadjusted_Comparison.csv",
  row.names = FALSE
)




# Alternative zero replacement: quarter of minimum positive value
td2_replaced_alt <- matrix(
  NA_real_,
  nrow = nrow(td2_original),
  ncol = ncol(td2_original),
  dimnames = dimnames(td2_original)
)

for (j in seq_len(ncol(td2_original))) {
  
  x <- td2_original[, j]
  x <- x / sum(x) * 100
  
  zero_idx <- x == 0
  positive_idx <- x > 0
  z <- sum(zero_idx)
  
  if (z > 0) {
    
    delta <- min(x[positive_idx]) / 4
    
    if (z * delta >= 100) {
      stop(paste("Replacement too large for sample:",
                 colnames(td2_original)[j]))
    }
    
    x[zero_idx] <- delta
    
    x[positive_idx] <- x[positive_idx] *
      ((100 - z * delta) / sum(x[positive_idx]))
  }
  
  td2_replaced_alt[, j] <- x
}

# QC
cat("Dimensions:", dim(td2_replaced_alt), "\n")
cat("Zeros:", sum(td2_replaced_alt == 0), "\n")
cat("Missing:", sum(is.na(td2_replaced_alt)), "\n")
print(summary(colSums(td2_replaced_alt)))

# CLR transformation
td2_clr_alt <- apply(
  td2_replaced_alt,
  2,
  function(x) log(x) - mean(log(x))
)

dimnames(td2_clr_alt) <- dimnames(td2_replaced_alt)

cat("CLR missing:", sum(is.na(td2_clr_alt)), "\n")
cat("CLR infinite:", sum(is.infinite(td2_clr_alt)), "\n")

write.csv(
  td2_clr_alt,
  "D:/MetaCardis_inspection/MetaCardis_T2D_CLR_alternative_replacement.csv"
)



# Split alternative CLR matrix into groups
td2_case_alt <- td2_clr_alt[, td2_case_ids, drop = FALSE]
td2_control_alt <- td2_clr_alt[, td2_control_ids, drop = FALSE]

n1 <- ncol(td2_case_alt)
n0 <- ncol(td2_control_alt)

# Calculate alternative Hedges' g
td2_effect_alt <- data.frame(
  Taxon = rownames(td2_clr_alt),
  Hedges_g_Alternative = NA_real_,
  Welch_p_Alternative = NA_real_
)

for (i in seq_len(nrow(td2_clr_alt))) {
  
  x <- as.numeric(td2_case_alt[i, ])
  y <- as.numeric(td2_control_alt[i, ])
  
  pooled_sd <- sqrt(
    ((n1 - 1) * sd(x)^2 + (n0 - 1) * sd(y)^2) /
      (n1 + n0 - 2)
  )
  
  d <- (mean(x) - mean(y)) / pooled_sd
  J <- 1 - 3 / (4 * (n1 + n0) - 9)
  
  td2_effect_alt$Hedges_g_Alternative[i] <- J * d
  td2_effect_alt$Welch_p_Alternative[i] <- t.test(x, y)$p.value
}

td2_effect_alt$FDR_Alternative <- p.adjust(
  td2_effect_alt$Welch_p_Alternative,
  method = "BH"
)

# Compare with primary results
td2_replacement_comparison <- merge(
  td2_effect_results[, c("Taxon", "Hedges_g", "FDR")],
  td2_effect_alt,
  by = "Taxon"
)

cat("Correlation between Hedges' g estimates:\n")
print(cor(
  td2_replacement_comparison$Hedges_g,
  td2_replacement_comparison$Hedges_g_Alternative
))

cat("Same direction:",
    sum(sign(td2_replacement_comparison$Hedges_g) ==
          sign(td2_replacement_comparison$Hedges_g_Alternative)),
    "out of", nrow(td2_replacement_comparison), "\n")

cat("Primary significant:",
    sum(td2_replacement_comparison$FDR < 0.05), "\n")

cat("Alternative significant:",
    sum(td2_replacement_comparison$FDR_Alternative < 0.05), "\n")

cat("Significant in both:",
    sum(td2_replacement_comparison$FDR < 0.05 &
          td2_replacement_comparison$FDR_Alternative < 0.05), "\n")

write.csv(
  td2_replacement_comparison,
  "D:/MetaCardis_inspection/MetaCardis_T2D_Zero_Replacement_Effect_Comparison.csv",
  row.names = FALSE
)






# Alternative CLR: use the same 656 complete cases
td2_clr_alt_complete <- td2_clr_alt[
  ,
  complete_idx,
  drop = FALSE
]

# Calculate adjusted models using alternative CLR
td2_adjusted_alt <- data.frame(
  Taxon = rownames(td2_clr_alt_complete),
  Adjusted_Coefficient_Alternative = NA_real_,
  P_value_Alternative = NA_real_
)

for (i in seq_len(nrow(td2_clr_alt_complete))) {
  
  model_data <- data.frame(
    CLR = as.numeric(td2_clr_alt_complete[i, ]),
    study_condition = td2_metadata_complete$study_condition,
    age = td2_metadata_complete$age,
    gender = td2_metadata_complete$gender
  )
  
  model <- lm(
    CLR ~ study_condition + age + gender,
    data = model_data
  )
  
  model_summary <- summary(model)$coefficients
  
  td2_adjusted_alt$Adjusted_Coefficient_Alternative[i] <-
    model_summary["study_conditionT2D", "Estimate"]
  
  td2_adjusted_alt$P_value_Alternative[i] <-
    model_summary["study_conditionT2D", "Pr(>|t|)"]
}

# FDR correction
td2_adjusted_alt$FDR_Alternative <- p.adjust(
  td2_adjusted_alt$P_value_Alternative,
  method = "BH"
)

# Compare with primary adjusted results
td2_adjusted_sensitivity <- merge(
  td2_adjusted_results[, c(
    "Taxon",
    "Adjusted_Coefficient",
    "FDR"
  )],
  td2_adjusted_alt,
  by = "Taxon"
)

cat("Correlation between adjusted coefficients:\n")
print(cor(
  td2_adjusted_sensitivity$Adjusted_Coefficient,
  td2_adjusted_sensitivity$Adjusted_Coefficient_Alternative
))

cat("Same direction:",
    sum(sign(td2_adjusted_sensitivity$Adjusted_Coefficient) ==
          sign(td2_adjusted_sensitivity$Adjusted_Coefficient_Alternative)),
    "out of", nrow(td2_adjusted_sensitivity), "\n")

cat("Primary adjusted significant:",
    sum(td2_adjusted_sensitivity$FDR < 0.05), "\n")

cat("Alternative adjusted significant:",
    sum(td2_adjusted_sensitivity$FDR_Alternative < 0.05), "\n")

cat("Significant in both:",
    sum(td2_adjusted_sensitivity$FDR < 0.05 &
          td2_adjusted_sensitivity$FDR_Alternative < 0.05), "\n")

# Save
write.csv(
  td2_adjusted_sensitivity,
  "D:/MetaCardis_inspection/MetaCardis_T2D_Adjusted_Zero_Replacement_Sensitivity.csv",
  row.names = FALSE
)




sum(
  td2_adjusted_sensitivity$FDR < 0.05 &
    td2_adjusted_sensitivity$FDR_Alternative < 0.05
)






# Find the QinJ dataset file
list.files(
  "D:/FYP_clean_data",
  pattern = "QinJ.*relative_abundance.*rds",
  full.names = TRUE,
  ignore.case = TRUE
)



library(SummarizedExperiment)

qin_data <- readRDS(
  "D:/FYP_clean_data/QinJ_2012_relative_abundance.rds"
)

cat("Object class:\n")
print(class(qin_data))

cat("\nAbundance dimensions:\n")
print(dim(assay(qin_data)))

cat("\nMetadata dimensions:\n")
print(dim(colData(qin_data)))

cat("\nMetadata columns:\n")
print(colnames(colData(qin_data)))

cat("\nStudy conditions:\n")
print(table(colData(qin_data)$study_condition, useNA = "ifany"))

cat("\nBody sites:\n")
print(table(colData(qin_data)$body_site, useNA = "ifany"))



# Extract abundance matrix and metadata
qin_abundance <- as.matrix(assay(qin_data))
qin_metadata <- as.data.frame(colData(qin_data))

# Align metadata with abundance samples
qin_metadata <- qin_metadata[
  match(colnames(qin_abundance), rownames(qin_metadata)),
  ,
  drop = FALSE
]

# Keep only T2D and healthy controls
qin_keep <- qin_metadata$study_condition %in% c("T2D", "control")

qin_abundance <- qin_abundance[, qin_keep, drop = FALSE]
qin_metadata <- qin_metadata[qin_keep, , drop = FALSE]

# Separate groups
qin_cases <- qin_abundance[
  , qin_metadata$study_condition == "T2D",
  drop = FALSE
]

qin_controls <- qin_abundance[
  , qin_metadata$study_condition == "control",
  drop = FALSE
]

cat("Cases dimensions:\n")
print(dim(qin_cases))

cat("\nControls dimensions:\n")
print(dim(qin_controls))

cat("\nCombined dimensions:\n")
print(dim(qin_abundance))

cat("\nMetadata alignment:\n")
print(all(colnames(qin_abundance) == rownames(qin_metadata)))

cat("\nUnique subjects:\n")
print(length(unique(qin_metadata$subject_id)))

cat("\nRepeated subjects:\n")
print(sum(duplicated(qin_metadata$subject_id)))

cat("\nSequencing platforms:\n")
print(table(qin_metadata$sequencing_platform, useNA = "ifany"))

cat("\nAge missing:\n")
print(sum(is.na(qin_metadata$age)))

cat("\nGender missing:\n")
print(sum(is.na(qin_metadata$gender)))

cat("\nAntibiotic use:\n")
print(table(qin_metadata$antibiotics_current_use, useNA = "ifany"))







# ==========================================
# QINJ T2D: BASIC QUALITY CONTROL
# ==========================================

cat("Duplicate taxon IDs:", sum(duplicated(rownames(qin_abundance))), "\n")
cat("Duplicate sample IDs:", sum(duplicated(colnames(qin_abundance))), "\n")
cat("Missing values:", sum(is.na(qin_abundance)), "\n")
cat("Negative values:", sum(qin_abundance < 0, na.rm = TRUE), "\n")
cat("Zero entries:", sum(qin_abundance == 0, na.rm = TRUE), "\n")

# Sample abundance totals
qin_sample_totals <- colSums(qin_abundance, na.rm = TRUE)

cat("\nSample total summary:\n")
print(summary(qin_sample_totals))

cat("\nSamples below 95% total abundance:\n")
print(sum(qin_sample_totals < 95))

qin_low_samples <- data.frame(
  Sample_ID = names(qin_sample_totals[qin_sample_totals < 95]),
  Sample_Total = as.numeric(qin_sample_totals[qin_sample_totals < 95]),
  Group = qin_metadata[names(qin_sample_totals[qin_sample_totals < 95]),
                       "study_condition"]
)

print(qin_low_samples)

# Taxon prevalence
qin_prevalence <- rowSums(qin_abundance > 0)

cat("\nCompletely absent taxa:\n")
print(sum(qin_prevalence == 0))

cat("\nPrevalence distribution:\n")
print(table(cut(
  qin_prevalence,
  breaks = c(-1, 0, 5, 25, 50, 344),
  labels = c("Absent", "Detected 1-5", "Detected 6-25",
             "Detected 26-50", "Detected >50")
)))

# Remove completely absent taxa
qin_filtered <- qin_abundance[qin_prevalence > 0, , drop = FALSE]

cat("\nFiltered dimensions:\n")
print(dim(qin_filtered))

# Save QC outputs
dir.create("D:/QinJ_inspection", showWarnings = FALSE)

write.csv(
  qin_filtered,
  "D:/QinJ_inspection/QinJ_T2D_filtered_abundance.csv"
)

write.csv(
  qin_low_samples,
  "D:/QinJ_inspection/QinJ_T2D_low_total_samples.csv",
  row.names = FALSE
)

write.csv(
  data.frame(
    Taxon = names(qin_prevalence),
    Prevalence = as.numeric(qin_prevalence)
  ),
  "D:/QinJ_inspection/QinJ_T2D_taxon_prevalence.csv",
  row.names = FALSE
)

write.csv(
  qin_metadata,
  "D:/QinJ_inspection/QinJ_T2D_metadata_aligned.csv"
)





# ==========================================
# QINJ T2D: ZERO REPLACEMENT + CLR
# ==========================================

qin_original <- as.matrix(qin_filtered)

# Primary zero replacement:
# delta = half the smallest positive abundance per sample

qin_replaced <- qin_original

for (j in seq_len(ncol(qin_replaced))) {
  
  x <- qin_replaced[, j]
  
  positive_values <- x[x > 0]
  delta <- min(positive_values) / 2
  
  zero_indices <- which(x == 0)
  positive_indices <- which(x > 0)
  
  zero_count <- length(zero_indices)
  
  if (zero_count > 0) {
    x[zero_indices] <- delta
    
    x[positive_indices] <- x[positive_indices] *
      (sum(qin_original[, j]) -
         zero_count * delta) /
      sum(positive_values)
  }
  
  qin_replaced[, j] <- x
}

cat("Replaced matrix dimensions:\n")
print(dim(qin_replaced))

cat("\nRemaining zeros:\n")
print(sum(qin_replaced == 0))

cat("\nMissing values:\n")
print(sum(is.na(qin_replaced)))

cat("\nMinimum abundance:\n")
print(min(qin_replaced))

cat("\nSample total summary:\n")
print(summary(colSums(qin_replaced)))

# CLR transformation
qin_clr <- apply(
  qin_replaced,
  2,
  function(x) log(x) - mean(log(x))
)

dimnames(qin_clr) <- dimnames(qin_replaced)

cat("\nCLR dimensions:\n")
print(dim(qin_clr))

cat("\nCLR missing values:\n")
print(sum(is.na(qin_clr)))

cat("\nCLR infinite values:\n")
print(sum(is.infinite(qin_clr)))

cat("\nCLR column-sum range:\n")
print(range(colSums(qin_clr)))

# Save outputs
write.csv(
  qin_replaced,
  "D:/QinJ_inspection/QinJ_T2D_zero_replaced_primary.csv"
)

write.csv(
  qin_clr,
  "D:/QinJ_inspection/QinJ_T2D_CLR_matrix.csv"
)




# ==========================================
# QINJ T2D: UNADJUSTED EFFECT SIZE ANALYSIS
# ==========================================

qin_case_ids <- rownames(qin_metadata)[
  qin_metadata$study_condition == "T2D"
]

qin_control_ids <- rownames(qin_metadata)[
  qin_metadata$study_condition == "control"
]

qin_case_clr <- qin_clr[, qin_case_ids, drop = FALSE]
qin_control_clr <- qin_clr[, qin_control_ids, drop = FALSE]

n1 <- ncol(qin_case_clr)
n2 <- ncol(qin_control_clr)

qin_effect_results <- data.frame(
  Taxon = rownames(qin_clr),
  Mean_T2D = NA_real_,
  Mean_Control = NA_real_,
  Hedges_g = NA_real_,
  SE = NA_real_,
  CI_Lower = NA_real_,
  CI_Upper = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(qin_clr))) {
  
  x <- as.numeric(qin_case_clr[i, ])
  y <- as.numeric(qin_control_clr[i, ])
  
  mean1 <- mean(x)
  mean2 <- mean(y)
  
  sd1 <- sd(x)
  sd2 <- sd(y)
  
  pooled_sd <- sqrt(
    ((n1 - 1) * sd1^2 + (n2 - 1) * sd2^2) /
      (n1 + n2 - 2)
  )
  
  d <- (mean1 - mean2) / pooled_sd
  
  J <- 1 - (3 / (4 * (n1 + n2) - 9))
  
  g <- J * d
  
  se_g <- sqrt(
    (n1 + n2) / (n1 * n2) +
      (g^2 / (2 * (n1 + n2 - 2)))
  )
  
  welch_test <- t.test(x, y, var.equal = FALSE)
  
  qin_effect_results$Mean_T2D[i] <- mean1
  qin_effect_results$Mean_Control[i] <- mean2
  qin_effect_results$Hedges_g[i] <- g
  qin_effect_results$SE[i] <- se_g
  qin_effect_results$CI_Lower[i] <- g - 1.96 * se_g
  qin_effect_results$CI_Upper[i] <- g + 1.96 * se_g
  qin_effect_results$P_value[i] <- welch_test$p.value
}

qin_effect_results$FDR <- p.adjust(
  qin_effect_results$P_value,
  method = "BH"
)

# Summary
cat("Total taxa tested:", nrow(qin_effect_results), "\n")
cat("FDR < 0.05:",
    sum(qin_effect_results$FDR < 0.05), "\n")

cat("Positive effects:",
    sum(qin_effect_results$Hedges_g > 0), "\n")

cat("Negative effects:",
    sum(qin_effect_results$Hedges_g < 0), "\n")

# Top 15 taxa by absolute effect size
qin_top_taxa <- qin_effect_results[
  order(abs(qin_effect_results$Hedges_g), decreasing = TRUE),
][1:15, ]

print(qin_top_taxa)

# Save results
write.csv(
  qin_effect_results,
  "D:/QinJ_inspection/QinJ_T2D_Hedges_g_effect_sizes.csv",
  row.names = FALSE
)




# ==========================================
# QINJ T2D: AGE/GENDER-ADJUSTED REGRESSION
# ==========================================

# Prepare metadata
qin_metadata$study_condition <- factor(
  qin_metadata$study_condition,
  levels = c("control", "T2D")
)

qin_metadata$gender <- factor(qin_metadata$gender)

# Check covariate availability
cat("Age missing:", sum(is.na(qin_metadata$age)), "\n")
cat("Gender missing:", sum(is.na(qin_metadata$gender)), "\n")

# Complete cases
qin_complete_idx <- complete.cases(
  qin_metadata[, c("study_condition", "age", "gender")]
)

qin_metadata_complete <- qin_metadata[qin_complete_idx, , drop = FALSE]
qin_clr_complete <- qin_clr[
  , rownames(qin_metadata_complete),
  drop = FALSE
]

cat("Complete samples:", ncol(qin_clr_complete), "\n")
print(table(qin_metadata_complete$study_condition))

# Results table
qin_adjusted_results <- data.frame(
  Taxon = rownames(qin_clr_complete),
  Adjusted_Coefficient = NA_real_,
  SE = NA_real_,
  P_value = NA_real_
)

# Fit regression for each taxon
for (i in seq_len(nrow(qin_clr_complete))) {
  
  model_data <- data.frame(
    CLR = as.numeric(qin_clr_complete[i, ]),
    study_condition = qin_metadata_complete$study_condition,
    age = as.numeric(qin_metadata_complete$age),
    gender = qin_metadata_complete$gender
  )
  
  model <- lm(
    CLR ~ study_condition + age + gender,
    data = model_data
  )
  
  model_summary <- summary(model)$coefficients
  
  qin_adjusted_results$Adjusted_Coefficient[i] <-
    model_summary["study_conditionT2D", "Estimate"]
  
  qin_adjusted_results$SE[i] <-
    model_summary["study_conditionT2D", "Std. Error"]
  
  qin_adjusted_results$P_value[i] <-
    model_summary["study_conditionT2D", "Pr(>|t|)"]
}

# Multiple testing correction
qin_adjusted_results$FDR <- p.adjust(
  qin_adjusted_results$P_value,
  method = "BH"
)

# Summary
cat("\nTotal taxa tested:",
    nrow(qin_adjusted_results), "\n")

cat("Adjusted FDR < 0.05:",
    sum(qin_adjusted_results$FDR < 0.05), "\n")

cat("Positive adjusted coefficients:",
    sum(qin_adjusted_results$Adjusted_Coefficient > 0), "\n")

cat("Negative adjusted coefficients:",
    sum(qin_adjusted_results$Adjusted_Coefficient < 0), "\n")

# Top 15 adjusted associations
qin_adjusted_top <- qin_adjusted_results[
  order(abs(qin_adjusted_results$Adjusted_Coefficient),
        decreasing = TRUE),
][1:15, ]

print(qin_adjusted_top)

# Save
write.csv(
  qin_adjusted_results,
  "D:/QinJ_inspection/QinJ_T2D_Adjusted_Results_Age_Gender.csv",
  row.names = FALSE
)


# ==========================================
# QINJ T2D: ADJUSTED VS UNADJUSTED COMPARISON
# ==========================================

qin_comparison <- merge(
  qin_effect_results[, c("Taxon", "Hedges_g", "FDR")],
  qin_adjusted_results[, c(
    "Taxon", "Adjusted_Coefficient", "FDR"
  )],
  by = "Taxon"
)

# Significance comparison
qin_comparison$Unadjusted_Significant <-
  qin_comparison$FDR < 0.05

qin_comparison$Adjusted_Significant <-
  qin_comparison$FDR.y < 0.05

cat("Unadjusted significant:",
    sum(qin_comparison$Unadjusted_Significant), "\n")

cat("Adjusted significant:",
    sum(qin_comparison$Adjusted_Significant), "\n")

cat("Significant in both:",
    sum(qin_comparison$Unadjusted_Significant &
          qin_comparison$Adjusted_Significant), "\n")

cat("Only unadjusted:",
    sum(qin_comparison$Unadjusted_Significant &
          !qin_comparison$Adjusted_Significant), "\n")

cat("Only adjusted:",
    sum(!qin_comparison$Unadjusted_Significant &
          qin_comparison$Adjusted_Significant), "\n")

cat("Same effect direction:",
    sum(sign(qin_comparison$Hedges_g) ==
          sign(qin_comparison$Adjusted_Coefficient)),
    "out of", nrow(qin_comparison), "\n")

# Correlation between effect estimates
cat("Correlation between Hedges' g and adjusted coefficients:\n")
print(cor(
  qin_comparison$Hedges_g,
  qin_comparison$Adjusted_Coefficient
))

# Save comparison
write.csv(
  qin_comparison,
  "D:/QinJ_inspection/QinJ_T2D_Adjusted_Unadjusted_Comparison.csv",
  row.names = FALSE
)





# ==========================================
# QINJ T2D: ADJUSTED VS UNADJUSTED
# ==========================================

qin_comparison$Unadjusted_Significant <-
  qin_comparison$FDR.x < 0.05

qin_comparison$Adjusted_Significant <-
  qin_comparison$FDR.y < 0.05

cat("Unadjusted significant:",
    sum(qin_comparison$Unadjusted_Significant), "\n")

cat("Adjusted significant:",
    sum(qin_comparison$Adjusted_Significant), "\n")

cat("Significant in both:",
    sum(qin_comparison$Unadjusted_Significant &
          qin_comparison$Adjusted_Significant), "\n")

cat("Only unadjusted:",
    sum(qin_comparison$Unadjusted_Significant &
          !qin_comparison$Adjusted_Significant), "\n")

cat("Only adjusted:",
    sum(!qin_comparison$Unadjusted_Significant &
          qin_comparison$Adjusted_Significant), "\n")

cat("Same effect direction:",
    sum(sign(qin_comparison$Hedges_g) ==
          sign(qin_comparison$Adjusted_Coefficient)),
    "out of", nrow(qin_comparison), "\n")

cat("Correlation between effect estimates:\n")
print(cor(
  qin_comparison$Hedges_g,
  qin_comparison$Adjusted_Coefficient
))

write.csv(
  qin_comparison,
  "D:/QinJ_inspection/QinJ_T2D_Adjusted_Unadjusted_Comparison.csv",
  row.names = FALSE
)






# ==========================================
# QINJ T2D: ALTERNATIVE ZERO REPLACEMENT
# ==========================================

qin_original_alt <- qin_abundance[
  rowSums(qin_abundance) > 0, ,
  drop = FALSE
]

qin_replaced_alt <- apply(
  qin_original_alt,
  2,
  function(x) {
    positive <- x[x > 0]
    delta <- min(positive) * 0.25
    
    zero_count <- sum(x == 0)
    x[x == 0] <- delta
    
    if (zero_count > 0) {
      x[x > 0] <- x[x > 0] *
        (sum(qin_original_alt[, 1]) / sum(x))
    }
    
    x
  }
)

# Restore dimensions and names
qin_replaced_alt <- matrix(
  qin_replaced_alt,
  nrow = nrow(qin_original_alt),
  ncol = ncol(qin_original_alt),
  dimnames = dimnames(qin_original_alt)
)

# CLR transformation
qin_clr_alt <- apply(
  qin_replaced_alt,
  2,
  function(x) log(x) - mean(log(x))
)

dimnames(qin_clr_alt) <- dimnames(qin_replaced_alt)

# QC
cat("Dimensions:", dim(qin_replaced_alt), "\n")
cat("Zeros:", sum(qin_replaced_alt == 0), "\n")
cat("Missing values:", sum(is.na(qin_replaced_alt)), "\n")
cat("Infinite CLR values:", sum(is.infinite(qin_clr_alt)), "\n")
cat("Minimum abundance:", min(qin_replaced_alt), "\n")

cat("Sample total range:\n")
print(range(colSums(qin_replaced_alt)))

cat("CLR column sum range:\n")
print(range(colSums(qin_clr_alt)))

write.csv(
  qin_clr_alt,
  "D:/QinJ_inspection/QinJ_T2D_CLR_alternative_replacement.csv"
)



cat("Unadjusted significant:",
    sum(qin_comparison$Unadjusted_Significant), "\n")

cat("Adjusted significant:",
    sum(qin_comparison$Adjusted_Significant), "\n")

cat("Significant in both:",
    sum(qin_comparison$Unadjusted_Significant &
          qin_comparison$Adjusted_Significant), "\n")

cat("Only unadjusted:",
    sum(qin_comparison$Unadjusted_Significant &
          !qin_comparison$Adjusted_Significant), "\n")

cat("Only adjusted:",
    sum(!qin_comparison$Unadjusted_Significant &
          qin_comparison$Adjusted_Significant), "\n")



both <- qin_comparison$Unadjusted_Significant &
  qin_comparison$Adjusted_Significant

only_unadjusted <- qin_comparison$Unadjusted_Significant &
  !qin_comparison$Adjusted_Significant

only_adjusted <- !qin_comparison$Unadjusted_Significant &
  qin_comparison$Adjusted_Significant

cat("Significant in both:", sum(both), "\n")
cat("Only unadjusted:", sum(only_unadjusted), "\n")
cat("Only adjusted:", sum(only_adjusted), "\n")



both <- which(qin_comparison$Unadjusted_Significant)
both <- intersect(
  both,
  which(qin_comparison$Adjusted_Significant)
)

only_unadjusted <- setdiff(
  which(qin_comparison$Unadjusted_Significant),
  which(qin_comparison$Adjusted_Significant)
)

only_adjusted <- setdiff(
  which(qin_comparison$Adjusted_Significant),
  which(qin_comparison$Unadjusted_Significant)
)

cat("Significant in both:", length(both), "\n")
cat("Only unadjusted:", length(only_unadjusted), "\n")
cat("Only adjusted:", length(only_adjusted), "\n")


# ==========================================
# QINJ T2D: ALTERNATIVE REPLACEMENT EFFECTS
# ==========================================

qin_cases_alt <- qin_clr_alt[
  ,
  qin_metadata$study_condition == "T2D",
  drop = FALSE
]

qin_controls_alt <- qin_clr_alt[
  ,
  qin_metadata$study_condition == "control",
  drop = FALSE
]

qin_alt_results <- data.frame(
  Taxon = rownames(qin_clr_alt),
  Hedges_g = NA_real_,
  P_value = NA_real_
)

n1 <- ncol(qin_cases_alt)
n2 <- ncol(qin_controls_alt)

J <- 1 - (3 / (4 * (n1 + n2) - 9))

for (i in seq_len(nrow(qin_clr_alt))) {
  
  x <- qin_cases_alt[i, ]
  y <- qin_controls_alt[i, ]
  
  pooled_sd <- sqrt(
    ((n1 - 1) * var(x) + (n2 - 1) * var(y)) /
      (n1 + n2 - 2)
  )
  
  qin_alt_results$Hedges_g[i] <-
    J * (mean(x) - mean(y)) / pooled_sd
  
  qin_alt_results$P_value[i] <-
    t.test(x, y)$p.value
}

qin_alt_results$FDR <- p.adjust(
  qin_alt_results$P_value,
  method = "BH"
)

cat("Taxa tested:", nrow(qin_alt_results), "\n")
cat("FDR < 0.05:",
    sum(qin_alt_results$FDR < 0.05), "\n")

write.csv(
  qin_alt_results,
  "D:/QinJ_inspection/QinJ_T2D_Alternative_Hedges_g.csv",
  row.names = FALSE
)






# ==========================================
# QINJ T2D: ZERO-REPLACEMENT SENSITIVITY
# ==========================================

qin_sensitivity <- merge(
  qin_effect_results[, c("Taxon", "Hedges_g", "FDR")],
  qin_alt_results[, c("Taxon", "Hedges_g", "FDR")],
  by = "Taxon",
  suffixes = c("_Primary", "_Alternative")
)

primary_sig <- which(qin_sensitivity$FDR_Primary < 0.05)
alternative_sig <- which(qin_sensitivity$FDR_Alternative < 0.05)

cat("Correlation between Hedges' g estimates:\n")
print(cor(
  qin_sensitivity$Hedges_g_Primary,
  qin_sensitivity$Hedges_g_Alternative
))

cat("Same effect direction:",
    sum(sign(qin_sensitivity$Hedges_g_Primary) ==
          sign(qin_sensitivity$Hedges_g_Alternative)),
    "out of", nrow(qin_sensitivity), "\n")

cat("Primary significant:", length(primary_sig), "\n")
cat("Alternative significant:", length(alternative_sig), "\n")
cat("Significant in both:",
    length(intersect(primary_sig, alternative_sig)), "\n")
cat("Primary only:",
    length(setdiff(primary_sig, alternative_sig)), "\n")
cat("Alternative only:",
    length(setdiff(alternative_sig, primary_sig)), "\n")

write.csv(
  qin_sensitivity,
  "D:/QinJ_inspection/QinJ_T2D_Zero_Replacement_Sensitivity.csv",
  row.names = FALSE
)






# ==========================================
# QINJ T2D: ALTERNATIVE ADJUSTED MODEL
# ==========================================

qin_adjusted_alt <- data.frame(
  Taxon = rownames(qin_clr_alt),
  Adjusted_Coefficient = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(qin_clr_alt))) {
  
  model_data <- data.frame(
    CLR = as.numeric(qin_clr_alt[i, ]),
    study_condition = factor(
      qin_metadata$study_condition,
      levels = c("control", "T2D")
    ),
    age = qin_metadata$age,
    gender = factor(qin_metadata$gender)
  )
  
  model <- lm(CLR ~ study_condition + age + gender,
              data = model_data)
  
  model_summary <- summary(model)$coefficients
  
  qin_adjusted_alt$Adjusted_Coefficient[i] <-
    model_summary["study_conditionT2D", "Estimate"]
  
  qin_adjusted_alt$P_value[i] <-
    model_summary["study_conditionT2D", "Pr(>|t|)"]
}

qin_adjusted_alt$FDR <- p.adjust(
  qin_adjusted_alt$P_value,
  method = "BH"
)

cat("Taxa tested:", nrow(qin_adjusted_alt), "\n")
cat("Adjusted significant:",
    sum(qin_adjusted_alt$FDR < 0.05), "\n")

write.csv(
  qin_adjusted_alt,
  "D:/QinJ_inspection/QinJ_T2D_Adjusted_Alternative_Replacement.csv",
  row.names = FALSE
)


# ==========================================
# QINJ T2D: ADJUSTED SENSITIVITY COMPARISON
# ==========================================

qin_adjusted_sensitivity <- merge(
  qin_adjusted_results[, c(
    "Taxon", "Adjusted_Coefficient", "FDR"
  )],
  qin_adjusted_alt[, c(
    "Taxon", "Adjusted_Coefficient", "FDR"
  )],
  by = "Taxon",
  suffixes = c("_Primary", "_Alternative")
)

primary_sig <- which(
  qin_adjusted_sensitivity$FDR_Primary < 0.05
)

alternative_sig <- which(
  qin_adjusted_sensitivity$FDR_Alternative < 0.05
)

cat("Correlation between adjusted coefficients:\n")
print(cor(
  qin_adjusted_sensitivity$Adjusted_Coefficient_Primary,
  qin_adjusted_sensitivity$Adjusted_Coefficient_Alternative
))

cat("Same coefficient direction:",
    sum(sign(qin_adjusted_sensitivity$Adjusted_Coefficient_Primary) ==
          sign(qin_adjusted_sensitivity$Adjusted_Coefficient_Alternative)),
    "out of", nrow(qin_adjusted_sensitivity), "\n")

cat("Primary significant:", length(primary_sig), "\n")
cat("Alternative significant:", length(alternative_sig), "\n")
cat("Significant in both:",
    length(intersect(primary_sig, alternative_sig)), "\n")
cat("Primary only:",
    length(setdiff(primary_sig, alternative_sig)), "\n")
cat("Alternative only:",
    length(setdiff(alternative_sig, primary_sig)), "\n")

write.csv(
  qin_adjusted_sensitivity,
  "D:/QinJ_inspection/QinJ_T2D_Adjusted_Zero_Replacement_Sensitivity.csv",
  row.names = FALSE
)







qin_final_summary <- data.frame(
  Metric = c(
    "T2D samples",
    "Control samples",
    "Original taxa",
    "Filtered taxa",
    "Unadjusted significant taxa",
    "Adjusted significant taxa",
    "Alternative unadjusted significant taxa",
    "Alternative adjusted significant taxa",
    "Unadjusted sensitivity correlation",
    "Adjusted sensitivity correlation",
    "Unadjusted effect direction agreement",
    "Adjusted effect direction agreement"
  ),
  Result = c(
    170, 174, 651, 640,
    20, 9, 19, 9,
    0.9990125, 0.9990457,
    "634/640", "637/640"
  )
)

write.csv(
  qin_final_summary,
  "D:/QinJ_inspection/QinJ_T2D_Final_Summary.csv",
  row.names = FALSE
)

print(qin_final_summary)





library(SummarizedExperiment)

karlsson_data <- readRDS(
  "D:/FYP_clean_data/KarlssonFH_2013_relative_abundance.rds"
)

cat("Object class:\n")
print(class(karlsson_data))

cat("\nAssay dimensions:\n")
print(dim(assay(karlsson_data)))

cat("\nMetadata dimensions:\n")
print(dim(colData(karlsson_data)))

cat("\nMetadata columns:\n")
print(colnames(colData(karlsson_data)))

cat("\nStudy conditions:\n")
print(table(
  colData(karlsson_data)$study_condition,
  useNA = "ifany"
))


# ==========================================
# KARLSSON T2D: DATA EXTRACTION
# ==========================================

dir.create(
  "D:/Karlsson_inspection",
  showWarnings = FALSE
)

karlsson_abundance <- as.matrix(assay(karlsson_data))

karlsson_metadata <- as.data.frame(
  colData(karlsson_data)
)

# Align metadata with abundance matrix
karlsson_metadata <- karlsson_metadata[
  match(
    colnames(karlsson_abundance),
    rownames(karlsson_metadata)
  ),
  ,
  drop = FALSE
]

cat("Metadata alignment:",
    all(colnames(karlsson_abundance) ==
          rownames(karlsson_metadata)), "\n")

# Retain T2D and healthy controls only
karlsson_keep <- karlsson_metadata$study_condition %in%
  c("T2D", "control")

karlsson_abundance <- karlsson_abundance[
  ,
  karlsson_keep,
  drop = FALSE
]

karlsson_metadata <- karlsson_metadata[
  karlsson_keep,
  ,
  drop = FALSE
]

# Separate groups
karlsson_cases <- karlsson_abundance[
  ,
  karlsson_metadata$study_condition == "T2D",
  drop = FALSE
]

karlsson_controls <- karlsson_abundance[
  ,
  karlsson_metadata$study_condition == "control",
  drop = FALSE
]

karlsson_all <- cbind(
  karlsson_cases,
  karlsson_controls
)

cat("\nCase dimensions:\n")
print(dim(karlsson_cases))

cat("\nControl dimensions:\n")
print(dim(karlsson_controls))

cat("\nCombined dimensions:\n")
print(dim(karlsson_all))

cat("\nGroup counts:\n")
print(table(karlsson_metadata$study_condition))

cat("\nUnique subjects:",
    length(unique(karlsson_metadata$subject_id)), "\n")

cat("Repeated subject IDs:",
    sum(duplicated(karlsson_metadata$subject_id)), "\n")

cat("\nBody sites:\n")
print(table(karlsson_metadata$body_site, useNA = "ifany"))

cat("\nSequencing platforms:\n")
print(table(karlsson_metadata$sequencing_platform, useNA = "ifany"))

cat("\nMissing age:", sum(is.na(karlsson_metadata$age)), "\n")
cat("Missing gender:", sum(is.na(karlsson_metadata$gender)), "\n")
cat("Missing antibiotics:",
    sum(is.na(karlsson_metadata$antibiotics_current_use)), "\n")

write.csv(
  karlsson_all,
  "D:/Karlsson_inspection/Karlsson_T2D_control_abundance.csv"
)

write.csv(
  karlsson_metadata,
  "D:/Karlsson_inspection/Karlsson_T2D_metadata_aligned.csv"
)




# ==========================================
# KARLSSON T2D: QUALITY CONTROL
# ==========================================

cat("Duplicate taxa IDs:",
    sum(duplicated(rownames(karlsson_all))), "\n")

cat("Duplicate sample IDs:",
    sum(duplicated(colnames(karlsson_all))), "\n")

cat("Missing values:",
    sum(is.na(karlsson_all)), "\n")

cat("Negative values:",
    sum(karlsson_all < 0, na.rm = TRUE), "\n")

cat("Zero entries:",
    sum(karlsson_all == 0, na.rm = TRUE), "\n")

cat("\nSample total summary:\n")
print(summary(colSums(karlsson_all)))

cat("\nSamples below 95% total:\n")
karlsson_low_total <- data.frame(
  Sample_ID = colnames(karlsson_all),
  Sample_Total = colSums(karlsson_all),
  Group = karlsson_metadata$study_condition[
    match(colnames(karlsson_all),
          rownames(karlsson_metadata))
  ]
)

karlsson_low_total <- karlsson_low_total[
  karlsson_low_total$Sample_Total < 95,
]

print(karlsson_low_total)

write.csv(
  karlsson_low_total,
  "D:/Karlsson_inspection/Karlsson_T2D_low_total_samples.csv",
  row.names = FALSE
)


# ==========================================
# KARLSSON T2D: TAXON PREVALENCE
# ==========================================

karlsson_prevalence <- rowSums(karlsson_all > 0)

karlsson_prevalence_summary <- data.frame(
  Taxon = rownames(karlsson_all),
  Samples_Detected = karlsson_prevalence,
  Prevalence_Percent =
    (karlsson_prevalence / ncol(karlsson_all)) * 100
)

cat("Prevalence categories:\n")

print(table(cut(
  karlsson_prevalence,
  breaks = c(-1, 0, 5, 25, 50, Inf),
  labels = c(
    "Absent",
    "1-5 samples",
    "6-25 samples",
    "26-50 samples",
    "More than 50"
  )
)))

# Remove only completely absent taxa
karlsson_filtered <- karlsson_all[
  karlsson_prevalence > 0,
  ,
  drop = FALSE
]

cat("\nOriginal taxa:", nrow(karlsson_all), "\n")
cat("Retained taxa:", nrow(karlsson_filtered), "\n")
cat("Removed absent taxa:",
    sum(karlsson_prevalence == 0), "\n")

write.csv(
  karlsson_filtered,
  "D:/Karlsson_inspection/Karlsson_T2D_filtered_abundance.csv"
)

write.csv(
  karlsson_prevalence_summary,
  "D:/Karlsson_inspection/Karlsson_T2D_taxon_prevalence.csv",
  row.names = FALSE
)


# ==========================================
# KARLSSON T2D: ZERO REPLACEMENT
# ==========================================

karlsson_original <- as.matrix(karlsson_filtered)

# Sample-wise multiplicative replacement
karlsson_replaced <- apply(
  karlsson_original,
  2,
  function(x) {
    
    zero_positions <- which(x == 0)
    
    if (length(zero_positions) == 0) {
      return(x)
    }
    
    positive_positions <- which(x > 0)
    
    delta <- min(x[positive_positions]) / 2
    
    original_total <- sum(x)
    
    x[zero_positions] <- delta
    
    # Rescale positive values to preserve original sample total
    x[positive_positions] <-
      x[positive_positions] *
      ((original_total - length(zero_positions) * delta) /
         sum(x[positive_positions]))
    
    return(x)
  }
)

rownames(karlsson_replaced) <- rownames(karlsson_original)
colnames(karlsson_replaced) <- colnames(karlsson_original)

cat("Dimensions:\n")
print(dim(karlsson_replaced))

cat("Remaining zeros:",
    sum(karlsson_replaced == 0), "\n")

cat("Missing values:",
    sum(is.na(karlsson_replaced)), "\n")

cat("\nSample total summary:\n")
print(summary(colSums(karlsson_replaced)))

cat("\nMinimum abundance:\n")
print(min(karlsson_replaced))

write.csv(
  karlsson_replaced,
  "D:/Karlsson_inspection/Karlsson_T2D_zero_replaced_primary.csv"
)






# ==========================================
# KARLSSON T2D: CLR TRANSFORMATION
# ==========================================

karlsson_clr <- apply(
  karlsson_replaced,
  2,
  function(x) {
    log(x) - mean(log(x))
  }
)

rownames(karlsson_clr) <- rownames(karlsson_replaced)
colnames(karlsson_clr) <- colnames(karlsson_replaced)

cat("CLR dimensions:\n")
print(dim(karlsson_clr))

cat("Missing values:",
    sum(is.na(karlsson_clr)), "\n")

cat("Infinite values:",
    sum(is.infinite(karlsson_clr)), "\n")

cat("\nCLR column sum range:\n")
print(range(colSums(karlsson_clr)))

write.csv(
  karlsson_clr,
  "D:/Karlsson_inspection/Karlsson_T2D_CLR_matrix.csv"
)




# ==========================================
# KARLSSON T2D: UNADJUSTED EFFECT SIZES
# ==========================================

case_ids <- colnames(karlsson_clr)[
  karlsson_metadata$study_condition[
    match(colnames(karlsson_clr), rownames(karlsson_metadata))
  ] == "T2D"
]

control_ids <- colnames(karlsson_clr)[
  karlsson_metadata$study_condition[
    match(colnames(karlsson_clr), rownames(karlsson_metadata))
  ] == "control"
]

n1 <- length(case_ids)
n2 <- length(control_ids)

karlsson_effects <- data.frame(
  Taxon = rownames(karlsson_clr),
  Hedges_g = NA_real_,
  SE = NA_real_,
  CI_Lower = NA_real_,
  CI_Upper = NA_real_,
  Welch_p = NA_real_
)

J <- 1 - (3 / (4 * (n1 + n2) - 9))

for (i in seq_len(nrow(karlsson_clr))) {
  
  x <- karlsson_clr[i, case_ids]
  y <- karlsson_clr[i, control_ids]
  
  mean_diff <- mean(x) - mean(y)
  
  pooled_sd <- sqrt(
    ((n1 - 1) * var(x) + (n2 - 1) * var(y)) /
      (n1 + n2 - 2)
  )
  
  d <- mean_diff / pooled_sd
  g <- J * d
  
  se <- sqrt(
    (n1 + n2) / (n1 * n2) +
      (g^2 / (2 * (n1 + n2 - 2)))
  )
  
  p <- t.test(x, y)$p.value
  
  karlsson_effects$Hedges_g[i] <- g
  karlsson_effects$SE[i] <- se
  karlsson_effects$CI_Lower[i] <- g - 1.96 * se
  karlsson_effects$CI_Upper[i] <- g + 1.96 * se
  karlsson_effects$Welch_p[i] <- p
}

karlsson_effects$FDR <- p.adjust(
  karlsson_effects$Welch_p,
  method = "BH"
)

karlsson_effects <- karlsson_effects[
  order(abs(karlsson_effects$Hedges_g), decreasing = TRUE),
]

cat("Total taxa tested:", nrow(karlsson_effects), "\n")

cat("FDR < 0.05:",
    sum(karlsson_effects$FDR < 0.05), "\n")

cat("Positive effects:",
    sum(karlsson_effects$Hedges_g > 0), "\n")

cat("Negative effects:",
    sum(karlsson_effects$Hedges_g < 0), "\n")

cat("\nTop 15 taxa by absolute Hedges' g:\n")
print(head(karlsson_effects, 15))

write.csv(
  karlsson_effects,
  "D:/Karlsson_inspection/Karlsson_T2D_Hedges_g_effect_sizes.csv",
  row.names = FALSE
)



# ==========================================
# KARLSSON T2D: ADJUSTED REGRESSION
# ==========================================

karlsson_metadata_aligned <- karlsson_metadata[
  match(colnames(karlsson_clr),
        rownames(karlsson_metadata)),
  ,
  drop = FALSE
]

cat("Metadata alignment:",
    all(rownames(karlsson_metadata_aligned) ==
          colnames(karlsson_clr)), "\n")

cat("Missing age:",
    sum(is.na(karlsson_metadata_aligned$age)), "\n")

cat("Missing gender:",
    sum(is.na(karlsson_metadata_aligned$gender)), "\n")

karlsson_metadata_aligned$study_condition <- factor(
  karlsson_metadata_aligned$study_condition,
  levels = c("control", "T2D")
)

karlsson_metadata_aligned$gender <- factor(
  karlsson_metadata_aligned$gender
)

complete_rows <- complete.cases(
  karlsson_metadata_aligned[, c(
    "study_condition", "age", "gender"
  )]
)

karlsson_meta_complete <- karlsson_metadata_aligned[
  complete_rows, , drop = FALSE
]

karlsson_clr_complete <- karlsson_clr[
  , complete_rows, drop = FALSE
]

cat("\nComplete-case sample counts:\n")
print(table(karlsson_meta_complete$study_condition))

karlsson_adjusted <- data.frame(
  Taxon = rownames(karlsson_clr_complete),
  Adjusted_Coefficient = NA_real_,
  SE = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(karlsson_clr_complete))) {
  
  model_data <- data.frame(
    CLR = as.numeric(karlsson_clr_complete[i, ]),
    study_condition = karlsson_meta_complete$study_condition,
    age = karlsson_meta_complete$age,
    gender = karlsson_meta_complete$gender
  )
  
  fit <- lm(
    CLR ~ study_condition + age + gender,
    data = model_data
  )
  
  model_summary <- summary(fit)$coefficients
  
  karlsson_adjusted$Adjusted_Coefficient[i] <-
    model_summary["study_conditionT2D", "Estimate"]
  
  karlsson_adjusted$SE[i] <-
    model_summary["study_conditionT2D", "Std. Error"]
  
  karlsson_adjusted$P_value[i] <-
    model_summary["study_conditionT2D", "Pr(>|t|)"]
}

karlsson_adjusted$FDR <- p.adjust(
  karlsson_adjusted$P_value,
  method = "BH"
)

karlsson_adjusted <- karlsson_adjusted[
  order(abs(karlsson_adjusted$Adjusted_Coefficient),
        decreasing = TRUE),
]

cat("\nTotal taxa tested:",
    nrow(karlsson_adjusted), "\n")

cat("Adjusted significant (FDR < 0.05):",
    sum(karlsson_adjusted$FDR < 0.05), "\n")

cat("\nTop 15 adjusted results:\n")
print(head(karlsson_adjusted, 15))

write.csv(
  karlsson_adjusted,
  "D:/Karlsson_inspection/Karlsson_T2D_Adjusted_Results_Age_Gender.csv",
  row.names = FALSE
)






cat("Gender values:\n")
print(table(karlsson_metadata_aligned$gender, useNA = "ifany"))

cat("\nGender levels:\n")
print(levels(karlsson_metadata_aligned$gender))

cat("\nGender by disease group:\n")
print(table(
  karlsson_metadata_aligned$study_condition,
  karlsson_metadata_aligned$gender,
  useNA = "ifany"
))

cat("\nAge summary:\n")
print(summary(karlsson_metadata_aligned$age))





# ==========================================
# KARLSSON T2D: AGE-ADJUSTED REGRESSION
# ==========================================

karlsson_adjusted <- data.frame(
  Taxon = rownames(karlsson_clr_complete),
  Adjusted_Coefficient = NA_real_,
  SE = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(karlsson_clr_complete))) {
  
  model_data <- data.frame(
    CLR = as.numeric(karlsson_clr_complete[i, ]),
    study_condition = karlsson_meta_complete$study_condition,
    age = karlsson_meta_complete$age
  )
  
  fit <- lm(
    CLR ~ study_condition + age,
    data = model_data
  )
  
  model_summary <- summary(fit)$coefficients
  
  karlsson_adjusted$Adjusted_Coefficient[i] <-
    model_summary["study_conditionT2D", "Estimate"]
  
  karlsson_adjusted$SE[i] <-
    model_summary["study_conditionT2D", "Std. Error"]
  
  karlsson_adjusted$P_value[i] <-
    model_summary["study_conditionT2D", "Pr(>|t|)"]
}

karlsson_adjusted$FDR <- p.adjust(
  karlsson_adjusted$P_value,
  method = "BH"
)

karlsson_adjusted <- karlsson_adjusted[
  order(abs(karlsson_adjusted$Adjusted_Coefficient),
        decreasing = TRUE),
]

cat("Total taxa tested:",
    nrow(karlsson_adjusted), "\n")

cat("Age-adjusted significant (FDR < 0.05):",
    sum(karlsson_adjusted$FDR < 0.05), "\n")

cat("\nTop 15 age-adjusted results:\n")
print(head(karlsson_adjusted, 15))

write.csv(
  karlsson_adjusted,
  "D:/Karlsson_inspection/Karlsson_T2D_Adjusted_Results_Age_Only.csv",
  row.names = FALSE
)





# ==========================================
# KARLSSON T2D: ADJUSTED VS UNADJUSTED
# ==========================================

karlsson_comparison <- merge(
  karlsson_effects[, c("Taxon", "Hedges_g", "FDR")],
  karlsson_adjusted[, c(
    "Taxon", "Adjusted_Coefficient", "FDR"
  )],
  by = "Taxon",
  suffixes = c("_Unadjusted", "_Adjusted")
)

karlsson_comparison$Unadjusted_Significant <-
  karlsson_comparison$FDR_Unadjusted < 0.05

karlsson_comparison$Adjusted_Significant <-
  karlsson_comparison$FDR_Adjusted < 0.05

both <- intersect(
  which(karlsson_comparison$Unadjusted_Significant),
  which(karlsson_comparison$Adjusted_Significant)
)

only_unadjusted <- setdiff(
  which(karlsson_comparison$Unadjusted_Significant),
  which(karlsson_comparison$Adjusted_Significant)
)

only_adjusted <- setdiff(
  which(karlsson_comparison$Adjusted_Significant),
  which(karlsson_comparison$Unadjusted_Significant)
)

cat("Unadjusted significant:",
    sum(karlsson_comparison$Unadjusted_Significant), "\n")

cat("Age-adjusted significant:",
    sum(karlsson_comparison$Adjusted_Significant), "\n")

cat("Significant in both:", length(both), "\n")
cat("Only unadjusted:", length(only_unadjusted), "\n")
cat("Only age-adjusted:", length(only_adjusted), "\n")

cat("\nCorrelation between effect estimates:\n")
print(cor(
  karlsson_comparison$Hedges_g,
  karlsson_comparison$Adjusted_Coefficient
))

cat("\nSame direction of effect:\n")
print(sum(
  sign(karlsson_comparison$Hedges_g) ==
    sign(karlsson_comparison$Adjusted_Coefficient)
), "out of", nrow(karlsson_comparison))

write.csv(
  karlsson_comparison,
  "D:/Karlsson_inspection/Karlsson_T2D_Adjusted_Unadjusted_Comparison.csv",
  row.names = FALSE
)




same_direction <- sum(
  sign(karlsson_comparison$Hedges_g) ==
    sign(karlsson_comparison$Adjusted_Coefficient),
  na.rm = TRUE
)

cat("Same direction of effect:",
    same_direction, "out of",
    nrow(karlsson_comparison), "\n")






# ==========================================
# KARLSSON T2D: ALTERNATIVE ZERO REPLACEMENT
# ==========================================

karlsson_replaced_alt <- apply(
  karlsson_original,
  2,
  function(x) {
    
    zero_positions <- which(x == 0)
    
    if (length(zero_positions) == 0) {
      return(x)
    }
    
    positive_positions <- which(x > 0)
    
    delta <- min(x[positive_positions]) / 4
    
    original_total <- sum(x)
    
    x[zero_positions] <- delta
    
    x[positive_positions] <-
      x[positive_positions] *
      ((original_total - length(zero_positions) * delta) /
         sum(x[positive_positions]))
    
    return(x)
  }
)

rownames(karlsson_replaced_alt) <- rownames(karlsson_original)
colnames(karlsson_replaced_alt) <- colnames(karlsson_original)

cat("Dimensions:\n")
print(dim(karlsson_replaced_alt))

cat("Remaining zeros:",
    sum(karlsson_replaced_alt == 0), "\n")

cat("Missing values:",
    sum(is.na(karlsson_replaced_alt)), "\n")

cat("\nSample total summary:\n")
print(summary(colSums(karlsson_replaced_alt)))

write.csv(
  karlsson_replaced_alt,
  "D:/Karlsson_inspection/Karlsson_T2D_zero_replaced_alternative.csv"
)

# Alternative CLR
karlsson_clr_alt <- apply(
  karlsson_replaced_alt,
  2,
  function(x) log(x) - mean(log(x))
)

rownames(karlsson_clr_alt) <- rownames(karlsson_replaced_alt)
colnames(karlsson_clr_alt) <- colnames(karlsson_replaced_alt)

cat("\nAlternative CLR dimensions:\n")
print(dim(karlsson_clr_alt))

cat("Alternative CLR missing values:",
    sum(is.na(karlsson_clr_alt)), "\n")

cat("Alternative CLR infinite values:",
    sum(is.infinite(karlsson_clr_alt)), "\n")

write.csv(
  karlsson_clr_alt,
  "D:/Karlsson_inspection/Karlsson_T2D_CLR_alternative_replacement.csv"
)





# ==========================================
# KARLSSON T2D: ALTERNATIVE UNADJUSTED EFFECTS
# ==========================================

case_ids <- colnames(karlsson_clr_alt)[
  karlsson_metadata_aligned$study_condition == "T2D"
]

control_ids <- colnames(karlsson_clr_alt)[
  karlsson_metadata_aligned$study_condition == "control"
]

n1 <- length(case_ids)
n2 <- length(control_ids)

J <- 1 - (3 / (4 * (n1 + n2) - 9))

karlsson_effects_alt <- data.frame(
  Taxon = rownames(karlsson_clr_alt),
  Hedges_g_alt = NA_real_,
  Welch_p_alt = NA_real_
)

for (i in seq_len(nrow(karlsson_clr_alt))) {
  
  x <- karlsson_clr_alt[i, case_ids]
  y <- karlsson_clr_alt[i, control_ids]
  
  pooled_sd <- sqrt(
    ((n1 - 1) * var(x) + (n2 - 1) * var(y)) /
      (n1 + n2 - 2)
  )
  
  karlsson_effects_alt$Hedges_g_alt[i] <-
    J * (mean(x) - mean(y)) / pooled_sd
  
  karlsson_effects_alt$Welch_p_alt[i] <-
    t.test(x, y)$p.value
}

karlsson_effects_alt$FDR_alt <- p.adjust(
  karlsson_effects_alt$Welch_p_alt,
  method = "BH"
)

cat("Taxa tested:", nrow(karlsson_effects_alt), "\n")
cat("Alternative FDR < 0.05:",
    sum(karlsson_effects_alt$FDR_alt < 0.05), "\n")

karlsson_unadjusted_sensitivity <- merge(
  karlsson_effects[, c("Taxon", "Hedges_g", "FDR")],
  karlsson_effects_alt,
  by = "Taxon"
)

cat("\nCorrelation between primary and alternative Hedges' g:\n")
print(cor(
  karlsson_unadjusted_sensitivity$Hedges_g,
  karlsson_unadjusted_sensitivity$Hedges_g_alt
))

cat("\nSame direction:\n")
print(sum(
  sign(karlsson_unadjusted_sensitivity$Hedges_g) ==
    sign(karlsson_unadjusted_sensitivity$Hedges_g_alt)
), "out of", nrow(karlsson_unadjusted_sensitivity))

cat("\nSignificant in both:\n")
print(sum(
  karlsson_unadjusted_sensitivity$FDR < 0.05 &
    karlsson_unadjusted_sensitivity$FDR_alt < 0.05
))

write.csv(
  karlsson_unadjusted_sensitivity,
  "D:/Karlsson_inspection/Karlsson_T2D_Unadjusted_Zero_Replacement_Sensitivity.csv",
  row.names = FALSE
)


same_direction_alt <- sum(
  sign(karlsson_unadjusted_sensitivity$Hedges_g) ==
    sign(karlsson_unadjusted_sensitivity$Hedges_g_alt),
  na.rm = TRUE
)

both_significant_alt <- sum(
  karlsson_unadjusted_sensitivity$FDR < 0.05 &
    karlsson_unadjusted_sensitivity$FDR_alt < 0.05
)

cat("Same direction:",
    same_direction_alt, "out of",
    nrow(karlsson_unadjusted_sensitivity), "\n")

cat("Significant in both:",
    both_significant_alt, "\n")



# ==========================================
# KARLSSON T2D: ALTERNATIVE AGE-ADJUSTED MODEL
# ==========================================

karlsson_adjusted_alt <- data.frame(
  Taxon = rownames(karlsson_clr_alt),
  Adjusted_Coefficient_alt = NA_real_,
  P_value_alt = NA_real_
)

for (i in seq_len(nrow(karlsson_clr_alt))) {
  
  model_data <- data.frame(
    CLR = as.numeric(karlsson_clr_alt[i, ]),
    study_condition = karlsson_metadata_aligned$study_condition,
    age = karlsson_metadata_aligned$age
  )
  
  fit <- lm(
    CLR ~ study_condition + age,
    data = model_data
  )
  
  model_summary <- summary(fit)$coefficients
  
  karlsson_adjusted_alt$Adjusted_Coefficient_alt[i] <-
    model_summary["study_conditionT2D", "Estimate"]
  
  karlsson_adjusted_alt$P_value_alt[i] <-
    model_summary["study_conditionT2D", "Pr(>|t|)"]
}

karlsson_adjusted_alt$FDR_alt <- p.adjust(
  karlsson_adjusted_alt$P_value_alt,
  method = "BH"
)

cat("Taxa tested:", nrow(karlsson_adjusted_alt), "\n")

cat("Alternative age-adjusted significant:",
    sum(karlsson_adjusted_alt$FDR_alt < 0.05), "\n")

karlsson_adjusted_sensitivity <- merge(
  karlsson_adjusted[, c("Taxon", "Adjusted_Coefficient", "FDR")],
  karlsson_adjusted_alt,
  by = "Taxon"
)

cat("\nCorrelation between adjusted coefficients:\n")
print(cor(
  karlsson_adjusted_sensitivity$Adjusted_Coefficient,
  karlsson_adjusted_sensitivity$Adjusted_Coefficient_alt
))

cat("\nSame direction:\n")
same_adjusted_direction <- sum(
  sign(karlsson_adjusted_sensitivity$Adjusted_Coefficient) ==
    sign(karlsson_adjusted_sensitivity$Adjusted_Coefficient_alt),
  na.rm = TRUE
)

cat(same_adjusted_direction, "out of",
    nrow(karlsson_adjusted_sensitivity), "\n")

cat("\nSignificant in both:\n")
print(sum(
  karlsson_adjusted_sensitivity$FDR < 0.05 &
    karlsson_adjusted_sensitivity$FDR_alt < 0.05
))

write.csv(
  karlsson_adjusted_sensitivity,
  "D:/Karlsson_inspection/Karlsson_T2D_Adjusted_Zero_Replacement_Sensitivity.csv",
  row.names = FALSE
)





cat("Unadjusted same direction:",
    sum(
      sign(karlsson_unadjusted_sensitivity$Hedges_g) ==
        sign(karlsson_unadjusted_sensitivity$Hedges_g_alt),
      na.rm = TRUE
    ), "out of 433\n")

cat("Unadjusted significant in both:",
    sum(
      karlsson_unadjusted_sensitivity$FDR < 0.05 &
        karlsson_unadjusted_sensitivity$FDR_alt < 0.05
    ), "\n")

cat("Unadjusted primary-only:",
    sum(
      karlsson_unadjusted_sensitivity$FDR < 0.05 &
        karlsson_unadjusted_sensitivity$FDR_alt >= 0.05
    ), "\n")

cat("Unadjusted alternative-only:",
    sum(
      karlsson_unadjusted_sensitivity$FDR >= 0.05 &
        karlsson_unadjusted_sensitivity$FDR_alt < 0.05
    ), "\n")






# ==========================================
# KARLSSON T2D: FINAL SUMMARY
# ==========================================

karlsson_final_summary <- data.frame(
  Metric = c(
    "T2D samples",
    "Healthy control samples",
    "Original taxa",
    "Taxa after prevalence filtering",
    "Samples with low total abundance",
    "Unique subjects",
    "Repeated subjects",
    "Sequencing platform",
    "Unadjusted taxa tested",
    "Unadjusted significant taxa",
    "Age-adjusted taxa tested",
    "Age-adjusted significant taxa",
    "Alternative unadjusted significant taxa",
    "Alternative age-adjusted significant taxa",
    "Unadjusted Hedges g correlation",
    "Unadjusted direction agreement",
    "Unadjusted significant overlap",
    "Adjusted coefficient correlation",
    "Adjusted direction agreement",
    "Adjusted significant overlap"
  ),
  
  Value = c(
    53,
    43,
    499,
    433,
    0,
    96,
    0,
    "IlluminaHiSeq",
    433,
    6,
    433,
    1,
    6,
    1,
    0.998966,
    "430/433",
    "6/6",
    0.9990898,
    "426/433",
    "1/1"
  )
)

write.csv(
  karlsson_final_summary,
  "D:/Karlsson_inspection/Karlsson_T2D_Final_Summary.csv",
  row.names = FALSE
)

print(karlsson_final_summary)






# ==========================================
# T2D: LOAD THREE STUDY-LEVEL RESULTS
# ==========================================

metacardis_effects <- read.csv(
  "D:/MetaCardis_inspection/MetaCardis_T2D_Hedges_g_effect_sizes.csv",
  check.names = FALSE
)

qinj_effects <- read.csv(
  "D:/QinJ_inspection/QinJ_T2D_Hedges_g_effect_sizes.csv",
  check.names = FALSE
)

karlsson_effects <- read.csv(
  "D:/Karlsson_inspection/Karlsson_T2D_Hedges_g_effect_sizes.csv",
  check.names = FALSE
)

cat("MetaCardis dimensions:", dim(metacardis_effects), "\n")
cat("QinJ dimensions:", dim(qinj_effects), "\n")
cat("Karlsson dimensions:", dim(karlsson_effects), "\n")

cat("\nMetaCardis columns:\n")
print(names(metacardis_effects))

cat("\nQinJ columns:\n")
print(names(qinj_effects))

cat("\nKarlsson columns:\n")
print(names(karlsson_effects))




# ==========================================
# T2D: STANDARDISE AND COMPARE STUDIES
# ==========================================

# Standardise MetaCardis
meta_compare <- metacardis_effects[, c(
  "Taxon", "Hedges_g", "FDR"
)]

names(meta_compare)[2:3] <- c(
  "MetaCardis_Hedges_g",
  "MetaCardis_FDR"
)

# Standardise QinJ
qin_compare <- qinj_effects[, c(
  "Taxon", "Hedges_g", "FDR"
)]

names(qin_compare)[2:3] <- c(
  "QinJ_Hedges_g",
  "QinJ_FDR"
)

# Standardise Karlsson
karl_compare <- karlsson_effects[, c(
  "Taxon", "Hedges_g", "FDR"
)]

names(karl_compare)[2:3] <- c(
  "Karlsson_Hedges_g",
  "Karlsson_FDR"
)

# Merge by exact taxon name
td2_study_comparison <- merge(
  meta_compare,
  qin_compare,
  by = "Taxon",
  all = TRUE
)

td2_study_comparison <- merge(
  td2_study_comparison,
  karl_compare,
  by = "Taxon",
  all = TRUE
)

# Significance flags
td2_study_comparison$MetaCardis_Significant <-
  td2_study_comparison$MetaCardis_FDR < 0.05

td2_study_comparison$QinJ_Significant <-
  td2_study_comparison$QinJ_FDR < 0.05

td2_study_comparison$Karlsson_Significant <-
  td2_study_comparison$Karlsson_FDR < 0.05

# Number of studies in which each taxon was tested
td2_study_comparison$Studies_Tested <- rowSums(
  !is.na(td2_study_comparison[, c(
    "MetaCardis_Hedges_g",
    "QinJ_Hedges_g",
    "Karlsson_Hedges_g"
  )])
)

# Number of studies with significant results
td2_study_comparison$Studies_Significant <- rowSums(
  td2_study_comparison[, c(
    "MetaCardis_Significant",
    "QinJ_Significant",
    "Karlsson_Significant"
  )] == TRUE,
  na.rm = TRUE
)

# Save comparison
write.csv(
  td2_study_comparison,
  "D:/FYP_clean_data/T2D_Three_Study_Unadjusted_Comparison.csv",
  row.names = FALSE
)

cat("Total unique taxa across studies:",
    nrow(td2_study_comparison), "\n")

cat("\nTaxa tested in all three studies:",
    sum(td2_study_comparison$Studies_Tested == 3), "\n")

cat("\nSignificant taxa by study:\n")
cat("MetaCardis:",
    sum(meta_compare$MetaCardis_FDR < 0.05, na.rm = TRUE), "\n")
cat("QinJ:",
    sum(qin_compare$QinJ_FDR < 0.05, na.rm = TRUE), "\n")
cat("Karlsson:",
    sum(karl_compare$Karlsson_FDR < 0.05, na.rm = TRUE), "\n")

cat("\nTaxa significant in multiple studies:\n")
print(table(td2_study_comparison$Studies_Significant))

cat("\nTop taxa significant in at least two studies:\n")
print(
  td2_study_comparison[
    td2_study_comparison$Studies_Significant >= 2,
    c(
      "Taxon",
      "MetaCardis_Hedges_g",
      "MetaCardis_FDR",
      "QinJ_Hedges_g",
      "QinJ_FDR",
      "Karlsson_Hedges_g",
      "Karlsson_FDR",
      "Studies_Significant"
    )
  ]
)







# ==========================================
# T2D: CROSS-STUDY DIRECTION CONSISTENCY
# ==========================================

g_cols <- c(
  "MetaCardis_Hedges_g",
  "QinJ_Hedges_g",
  "Karlsson_Hedges_g"
)

# Keep taxa tested in all three studies
td2_common <- td2_study_comparison[
  td2_study_comparison$Studies_Tested == 3,
]

# Count positive and negative effects
td2_common$Positive_Studies <- rowSums(
  td2_common[, g_cols] > 0,
  na.rm = TRUE
)

td2_common$Negative_Studies <- rowSums(
  td2_common[, g_cols] < 0,
  na.rm = TRUE
)

# Direction agreement
td2_common$Direction_Consistent <- (
  td2_common$Positive_Studies == 3 |
    td2_common$Negative_Studies == 3
)

cat("Taxa tested in all three:", nrow(td2_common), "\n")

cat("Same direction in all three:",
    sum(td2_common$Direction_Consistent), "\n")

cat("Different directions across studies:",
    sum(!td2_common$Direction_Consistent), "\n")

# Examine the 20 taxa significant in at least two studies
replicated_taxa <- td2_study_comparison[
  td2_study_comparison$Studies_Significant >= 2,
]

replicated_taxa$Direction_Pattern <- apply(
  replicated_taxa[, g_cols],
  1,
  function(x) {
    paste(
      ifelse(is.na(x), "NA",
             ifelse(x > 0, "+", ifelse(x < 0, "-", "0"))
      ),
      collapse = " / "
    )
  }
)

replicated_taxa$Same_Direction_All_Tested <- apply(
  replicated_taxa[, g_cols],
  1,
  function(x) {
    all(!is.na(x)) &&
      (all(x > 0) || all(x < 0))
  }
)

print(
  replicated_taxa[, c(
    "Taxon",
    "MetaCardis_Hedges_g",
    "QinJ_Hedges_g",
    "Karlsson_Hedges_g",
    "Studies_Significant",
    "Direction_Pattern",
    "Same_Direction_All_Tested"
  )]
)

write.csv(
  replicated_taxa,
  "D:/FYP_clean_data/T2D_Significant_Cross_Study_Taxa.csv",
  row.names = FALSE
)






# ==========================================
# T2D: LOAD ADJUSTED RESULTS
# ==========================================

meta_adjusted <- read.csv(
  "D:/MetaCardis_inspection/MetaCardis_T2D_Adjusted_Results_Age_Gender.csv"
)

qin_adjusted <- read.csv(
  "D:/QinJ_inspection/QinJ_T2D_Adjusted_Results_Age_Gender.csv"
)

karl_adjusted <- read.csv(
  "D:/Karlsson_inspection/Karlsson_T2D_Adjusted_Results_Age_Only.csv"
)

cat("MetaCardis dimensions:", dim(meta_adjusted), "\n")
cat("QinJ dimensions:", dim(qin_adjusted), "\n")
cat("Karlsson dimensions:", dim(karl_adjusted), "\n")

cat("\nMetaCardis columns:\n")
print(names(meta_adjusted))

cat("\nQinJ columns:\n")
print(names(qin_adjusted))

cat("\nKarlsson columns:\n")
print(names(karl_adjusted))







# ==========================================
# T2D: MERGE ADJUSTED RESULTS ACROSS STUDIES
# ==========================================

meta_adj_compare <- meta_adjusted[, c(
  "Taxon", "Adjusted_Coefficient", "FDR"
)]
names(meta_adj_compare)[2:3] <- c(
  "MetaCardis_Adjusted", "MetaCardis_FDR"
)

qin_adj_compare <- qin_adjusted[, c(
  "Taxon", "Adjusted_Coefficient", "FDR"
)]
names(qin_adj_compare)[2:3] <- c(
  "QinJ_Adjusted", "QinJ_FDR"
)

karl_adj_compare <- karl_adjusted[, c(
  "Taxon", "Adjusted_Coefficient", "FDR"
)]
names(karl_adj_compare)[2:3] <- c(
  "Karlsson_Adjusted", "Karlsson_FDR"
)

# Merge by exact taxon name
td2_adjusted_comparison <- merge(
  meta_adj_compare,
  qin_adj_compare,
  by = "Taxon",
  all = TRUE
)

td2_adjusted_comparison <- merge(
  td2_adjusted_comparison,
  karl_adj_compare,
  by = "Taxon",
  all = TRUE
)

# Significance indicators
td2_adjusted_comparison$MetaCardis_Significant <-
  td2_adjusted_comparison$MetaCardis_FDR < 0.05

td2_adjusted_comparison$QinJ_Significant <-
  td2_adjusted_comparison$QinJ_FDR < 0.05

td2_adjusted_comparison$Karlsson_Significant <-
  td2_adjusted_comparison$Karlsson_FDR < 0.05

# Number of studies testing each taxon
adjusted_coef_cols <- c(
  "MetaCardis_Adjusted",
  "QinJ_Adjusted",
  "Karlsson_Adjusted"
)

td2_adjusted_comparison$Studies_Tested <-
  rowSums(!is.na(td2_adjusted_comparison[, adjusted_coef_cols]))

# Number of studies where taxon was significant
adjusted_sig_cols <- c(
  "MetaCardis_Significant",
  "QinJ_Significant",
  "Karlsson_Significant"
)

td2_adjusted_comparison$Studies_Significant <-
  rowSums(
    td2_adjusted_comparison[, adjusted_sig_cols] == TRUE,
    na.rm = TRUE
  )

# Summary
cat("Unique taxa across studies:",
    nrow(td2_adjusted_comparison), "\n")

cat("Taxa tested in all three:",
    sum(td2_adjusted_comparison$Studies_Tested == 3), "\n")

cat("\nSignificant taxa per study:\n")
cat("MetaCardis:",
    sum(td2_adjusted_comparison$MetaCardis_Significant, na.rm = TRUE), "\n")
cat("QinJ:",
    sum(td2_adjusted_comparison$QinJ_Significant, na.rm = TRUE), "\n")
cat("Karlsson:",
    sum(td2_adjusted_comparison$Karlsson_Significant, na.rm = TRUE), "\n")

cat("\nNumber of studies supporting each taxon:\n")
print(table(td2_adjusted_comparison$Studies_Significant))

# Save
write.csv(
  td2_adjusted_comparison,
  "D:/FYP_clean_data/T2D_Three_Study_Adjusted_Comparison.csv",
  row.names = FALSE
)








# ==========================================
# T2D: ADJUSTED CROSS-STUDY REPLICATION
# ==========================================

# Taxa significant in at least 2 studies
adjusted_replicated <- subset(
  td2_adjusted_comparison,
  Studies_Significant >= 2
)

replication_columns <- c(
  "Taxon",
  "MetaCardis_Adjusted", "MetaCardis_FDR",
  "QinJ_Adjusted", "QinJ_FDR",
  "Karlsson_Adjusted", "Karlsson_FDR",
  "Studies_Significant"
)

cat("Taxa significant in at least 2 studies:\n")
print(
  adjusted_replicated[, replication_columns],
  row.names = FALSE
)

# Check direction consistency among taxa tested in all 3
td2_adjusted_common <- subset(
  td2_adjusted_comparison,
  Studies_Tested == 3
)

coef_cols <- c(
  "MetaCardis_Adjusted",
  "QinJ_Adjusted",
  "Karlsson_Adjusted"
)

td2_adjusted_common$Positive_Studies <- rowSums(
  td2_adjusted_common[, coef_cols] > 0
)

td2_adjusted_common$Negative_Studies <- rowSums(
  td2_adjusted_common[, coef_cols] < 0
)

td2_adjusted_common$Direction_Consistent <- (
  td2_adjusted_common$Positive_Studies == 3 |
    td2_adjusted_common$Negative_Studies == 3
)

cat("\nDirection consistency among taxa tested in all 3:\n")
print(table(td2_adjusted_common$Direction_Consistent))

cat("\nSame direction in all 3 studies:",
    sum(td2_adjusted_common$Direction_Consistent), "out of",
    nrow(td2_adjusted_common), "\n")

# Save replicated taxa
write.csv(
  adjusted_replicated,
  "D:/FYP_clean_data/T2D_Adjusted_Replicated_Taxa.csv",
  row.names = FALSE
)



# ==========================================
# T2D: ADJUSTED VS UNADJUSTED DIRECTION
# ==========================================

comparison <- merge(
  td2_study_comparison,
  td2_adjusted_comparison,
  by = "Taxon",
  all = TRUE
)

studies <- c("MetaCardis", "QinJ", "Karlsson")

for (study in studies) {
  
  unadj <- paste0(study, "_Hedges_g")
  adj <- paste0(study, "_Adjusted")
  
  valid <- !is.na(comparison[[unadj]]) &
    !is.na(comparison[[adj]])
  
  same_direction <- (
    sign(comparison[[unadj]][valid]) ==
      sign(comparison[[adj]][valid])
  )
  
  cat("\n", study, "\n")
  cat("Taxa compared:", sum(valid), "\n")
  cat("Same direction:", sum(same_direction), "\n")
  cat("Changed direction:", sum(!same_direction), "\n")
  cat("Direction agreement:",
      round(mean(same_direction) * 100, 2), "%\n")
}







# ==========================================
# T2D: PAIRWISE EFFECT-SIZE AGREEMENT
# ==========================================

g_cols <- c(
  "MetaCardis_Hedges_g",
  "QinJ_Hedges_g",
  "Karlsson_Hedges_g"
)

study_pairs <- list(
  c("MetaCardis_Hedges_g", "QinJ_Hedges_g"),
  c("MetaCardis_Hedges_g", "Karlsson_Hedges_g"),
  c("QinJ_Hedges_g", "Karlsson_Hedges_g")
)

for (pair in study_pairs) {
  
  valid <- complete.cases(
    td2_study_comparison[, pair]
  )
  
  x <- td2_study_comparison[[pair[1]]][valid]
  y <- td2_study_comparison[[pair[2]]][valid]
  
  cat("\n====================================\n")
  cat(pair[1], "vs", pair[2], "\n")
  cat("Shared taxa:", length(x), "\n")
  
  cat("Pearson correlation:",
      round(cor(x, y, method = "pearson"), 4), "\n")
  
  cat("Spearman correlation:",
      round(cor(x, y, method = "spearman"), 4), "\n")
  
  cat("Same effect direction:",
      sum(sign(x) == sign(y)), "of", length(x), "\n")
  
  cat("Direction agreement:",
      round(mean(sign(x) == sign(y)) * 100, 2), "%\n")
  
  cat("\nSpearman correlation test:\n")
  print(cor.test(x, y, method = "spearman", exact = FALSE))
}






# ==========================================
# T2D: PAIRWISE EFFECT-SIZE SCATTERPLOTS
# ==========================================

pairs_to_plot <- list(
  c("MetaCardis_Hedges_g", "QinJ_Hedges_g"),
  c("MetaCardis_Hedges_g", "Karlsson_Hedges_g"),
  c("QinJ_Hedges_g", "Karlsson_Hedges_g")
)

plot_titles <- c(
  "MetaCardis vs QinJ",
  "MetaCardis vs Karlsson",
  "QinJ vs Karlsson"
)

par(mfrow = c(1, 3))

for (i in seq_along(pairs_to_plot)) {
  
  pair <- pairs_to_plot[[i]]
  
  valid <- complete.cases(
    td2_study_comparison[, pair]
  )
  
  x <- td2_study_comparison[[pair[1]]][valid]
  y <- td2_study_comparison[[pair[2]]][valid]
  
  plot(
    x, y,
    main = plot_titles[i],
    xlab = pair[1],
    ylab = pair[2],
    pch = 16,
    cex = 0.5
  )
  
  abline(lm(y ~ x), lwd = 2)
  
  abline(h = 0, v = 0, lty = 2)
}

par(mfrow = c(1, 1))







# ==========================================
# T2D: FINAL ANALYSIS SUMMARY AND REPORT
# ==========================================

output_dir <- "D:/FYP_clean_data"

# ------------------------------------------
# 1. STUDY-LEVEL SUMMARY TABLE
# ------------------------------------------

t2d_study_summary <- data.frame(
  Study = c("MetaCardis", "QinJ", "Karlsson"),
  
  Cases = c(549, 170, 53),
  Controls = c(234, 174, 43),
  
  Samples_Analyzed = c(783, 344, 96),
  
  Taxa_Tested = c(614, 640, 433),
  
  Unadjusted_Significant = c(388, 20, 6),
  Adjusted_Significant = c(312, 9, 1),
  
  Adjustment = c(
    "Age + gender",
    "Age + gender",
    "Age only"
  ),
  
  Same_Direction_After_Adjustment_Percent = c(
    94.46, 90.94, 99.31
  ),
  
  Alternative_Replacement_Unadjusted_Significant = c(
    390, 19, 6
  ),
  
  Alternative_Replacement_Adjusted_Significant = c(
    316, 9, 1
  )
)

print(t2d_study_summary)

write.csv(
  t2d_study_summary,
  file.path(output_dir, "T2D_Final_Study_Summary.csv"),
  row.names = FALSE
)


# ------------------------------------------
# 2. CROSS-STUDY SUMMARY
# ------------------------------------------

t2d_cross_study_summary <- data.frame(
  Metric = c(
    "Unique taxa across studies",
    "Taxa tested in all three studies",
    "Unadjusted taxa significant in at least two studies",
    "Unadjusted taxa significant in all three studies",
    "Adjusted taxa significant in at least two studies",
    "Adjusted taxa significant in all three studies",
    "Unadjusted same-direction taxa across all three",
    "Adjusted same-direction taxa across all three"
  ),
  
  Result = c(
    nrow(td2_study_comparison),
    sum(td2_study_comparison$Studies_Tested == 3),
    sum(td2_study_comparison$Studies_Significant >= 2),
    sum(td2_study_comparison$Studies_Significant == 3),
    sum(td2_adjusted_comparison$Studies_Significant >= 2),
    sum(td2_adjusted_comparison$Studies_Significant == 3),
    sum(td2_common$Direction_Consistent),
    sum(td2_adjusted_common$Direction_Consistent)
  )
)

print(t2d_cross_study_summary)

write.csv(
  t2d_cross_study_summary,
  file.path(output_dir, "T2D_Final_Cross_Study_Summary.csv"),
  row.names = FALSE
)


# ------------------------------------------
# 3. PAIRWISE EFFECT-SIZE AGREEMENT TABLE
# ------------------------------------------

pair_definitions <- list(
  c("MetaCardis_Hedges_g", "QinJ_Hedges_g"),
  c("MetaCardis_Hedges_g", "Karlsson_Hedges_g"),
  c("QinJ_Hedges_g", "Karlsson_Hedges_g")
)

pair_labels <- c(
  "MetaCardis vs QinJ",
  "MetaCardis vs Karlsson",
  "QinJ vs Karlsson"
)

pairwise_results <- data.frame()

for (i in seq_along(pair_definitions)) {
  
  pair <- pair_definitions[[i]]
  
  valid <- complete.cases(
    td2_study_comparison[, pair]
  )
  
  x <- td2_study_comparison[[pair[1]]][valid]
  y <- td2_study_comparison[[pair[2]]][valid]
  
  pearson <- cor(x, y, method = "pearson")
  spearman <- cor.test(
    x, y,
    method = "spearman",
    exact = FALSE
  )
  
  pairwise_results <- rbind(
    pairwise_results,
    data.frame(
      Study_Pair = pair_labels[i],
      Shared_Taxa = length(x),
      Pearson_r = pearson,
      Spearman_rho = unname(spearman$estimate),
      Spearman_p = spearman$p.value,
      Same_Direction = sum(sign(x) == sign(y)),
      Direction_Agreement_Percent =
        mean(sign(x) == sign(y)) * 100
    )
  )
}

print(pairwise_results)

write.csv(
  pairwise_results,
  file.path(output_dir, "T2D_Pairwise_Effect_Size_Agreement.csv"),
  row.names = FALSE
)


# ------------------------------------------
# 4. SAVE REPLICATED TAXA TABLES
# ------------------------------------------

write.csv(
  subset(td2_study_comparison, Studies_Significant >= 2),
  file.path(output_dir, "T2D_Unadjusted_Replicated_Taxa.csv"),
  row.names = FALSE
)

write.csv(
  adjusted_replicated,
  file.path(output_dir, "T2D_Adjusted_Replicated_Taxa.csv"),
  row.names = FALSE
)


# ------------------------------------------
# 5. GENERATE FINAL TEXT REPORT
# ------------------------------------------

report_file <- file.path(
  output_dir,
  "T2D_Final_Analysis_Report.txt"
)

sink(report_file)

cat("T2D CROSS-STUDY MICROBIOME ANALYSIS\n")
cat("====================================\n\n")

cat("STUDIES ANALYZED\n")
cat("----------------\n")

cat("1. MetaCardis: 549 T2D, 234 controls; 783 samples.\n")
cat("2. QinJ: 170 T2D, 174 controls; 344 samples.\n")
cat("3. Karlsson: 53 T2D, 43 controls; 96 samples.\n\n")

cat("All three cohorts underwent independent QC, prevalence filtering,")
cat(" zero replacement and CLR transformation.\n\n")

cat("EFFECT-SIZE ANALYSIS\n")
cat("--------------------\n")

cat("Unadjusted significant taxa:\n")
cat("MetaCardis: 388/614\n")
cat("QinJ: 20/640\n")
cat("Karlsson: 6/433\n\n")

cat("Adjusted significant taxa:\n")
cat("MetaCardis: 312/614 (age + gender)\n")
cat("QinJ: 9/640 (age + gender)\n")
cat("Karlsson: 1/433 (age only; all participants female)\n\n")

cat("ZERO-REPLACEMENT SENSITIVITY\n")
cat("----------------------------\n")

cat("Alternative replacement produced similar overall findings.\n")
cat("Unadjusted significant taxa under alternative replacement:\n")
cat("MetaCardis: 390\nQinJ: 19\nKarlsson: 6\n\n")

cat("Adjusted significant taxa under alternative replacement:\n")
cat("MetaCardis: 316\nQinJ: 9\nKarlsson: 1\n\n")

cat("CROSS-STUDY REPLICATION\n")
cat("-----------------------\n")

cat("Unique taxa across studies:",
    nrow(td2_study_comparison), "\n")

cat("Taxa tested in all three:",
    sum(td2_study_comparison$Studies_Tested == 3), "\n")

cat("Unadjusted significant in at least two studies:",
    sum(td2_study_comparison$Studies_Significant >= 2), "\n")

cat("Unadjusted significant in all three:",
    sum(td2_study_comparison$Studies_Significant == 3), "\n")

cat("Adjusted significant in at least two studies:",
    sum(td2_adjusted_comparison$Studies_Significant >= 2), "\n")

cat("Adjusted significant in all three:",
    sum(td2_adjusted_comparison$Studies_Significant == 3), "\n\n")

cat("The only taxon significant in all three unadjusted analyses was")
cat(" Streptococcus anginosus group.\n")

cat("No taxon was significant in all three adjusted analyses.\n\n")

cat("DIRECTION CONSISTENCY\n")
cat("---------------------\n")

cat("Unadjusted same-direction taxa:",
    sum(td2_common$Direction_Consistent), "of",
    nrow(td2_common), "\n")

cat("Adjusted same-direction taxa:",
    sum(td2_adjusted_common$Direction_Consistent), "of",
    nrow(td2_adjusted_common), "\n\n")

cat("Direction agreement after adjustment within each study:\n")

cat("MetaCardis: 94.46%\n")
cat("QinJ: 90.94%\n")
cat("Karlsson: 99.31%\n\n")

cat("PAIRWISE EFFECT-SIZE AGREEMENT\n")
cat("------------------------------\n")

print(pairwise_results, row.names = FALSE)

cat("\nINTERPRETATION\n")
cat("--------------\n")

cat(
  "Cross-study agreement was uneven. MetaCardis and Karlsson ",
  "showed moderate correlation in effect-size rankings, whereas ",
  "MetaCardis-QinJ and QinJ-Karlsson showed weak correlations.\n\n",
  sep = ""
)

cat(
  "Most taxa retained their effect direction after covariate ",
  "adjustment within each cohort. However, significance overlap ",
  "across studies was limited, particularly after adjustment.\n\n",
  sep = ""
)

cat(
  "These comparisons are descriptive. Differences in cohort size, ",
  "participant characteristics, available covariates, taxonomic ",
  "detection and study methods may contribute to between-study ",
  "variation.\n\n",
  sep = ""
)

cat(
  "No formal pooled meta-analysis or heterogeneity assessment ",
  "was performed. Exact taxon-name matching was used, so taxonomic ",
  "synonyms and naming differences may affect overlap estimates.\n"
)

sink()


# ------------------------------------------
# 6. CONFIRM SAVED FILES
# ------------------------------------------

cat("\n====================================\n")
cat("T2D FINAL SUMMARY FILES SAVED\n")
cat("====================================\n")

print(
  list.files(
    output_dir,
    pattern = "^T2D_.*(Summary|Agreement|Report|Replicated).*",
    full.names = TRUE
  )
)





t2d_study_summary$Adjusted_Samples <- c(
  656, 344, 96
)

t2d_study_summary$Adjusted_Cases <- c(
  502, 170, 53
)

t2d_study_summary$Adjusted_Controls <- c(
  154, 174, 43
)

write.csv(
  t2d_study_summary,
  "D:/FYP_clean_data/T2D_Final_Study_Summary.csv",
  row.names = FALSE
)

print(t2d_study_summary)


# ==========================================
# IBD: LOAD DATASET
# ==========================================

ibd_all <- readRDS(
  "D:/FYP_clean_data/HMP_2019_ibdmdb_relative_abundance.rds"
)

cat("IBD dataset dimensions:\n")
print(dim(ibd_all))

cat("\nFirst six taxa:\n")
print(head(rownames(ibd_all)))

cat("\nFirst six samples:\n")
print(head(colnames(ibd_all)))

cat("\nData structure:\n")
str(ibd_all)





# List files in the FYP data folder
list.files(
  "D:/FYP_clean_data",
  pattern = "HMP|IBD",
  ignore.case = TRUE,
  full.names = TRUE
)



# Check all RDS files in the FYP data folder
list.files(
  "D:/FYP_clean_data",
  pattern = "\\.rds$",
  ignore.case = TRUE,
  full.names = TRUE
)



# Search the local ExperimentHub cache for HMP / IBD files
list.files(
  "D:/R_ExperimentHub_Cache",
  recursive = TRUE,
  pattern = "ibdmdb|HMP",
  ignore.case = TRUE,
  full.names = TRUE
)


# List every RDS file on D:
all_rds_files <- list.files(
  "D:/",
  recursive = TRUE,
  pattern = "\\.rds$",
  ignore.case = TRUE,
  full.names = TRUE
)

cat("Total RDS files found:", length(all_rds_files), "\n\n")
print(all_rds_files)




# List all files and folders directly under D:/
list.files(
  "D:/",
  all.files = FALSE,
  recursive = FALSE,
  full.names = TRUE
)



# Inspect abundance and IBD inspection folders
cat("========== D:/abundance ==========\n")
print(list.files(
  "D:/abundance",
  recursive = TRUE,
  full.names = TRUE
))

cat("\n========== D:/IBD_inspection ==========\n")
print(list.files(
  "D:/IBD_inspection",
  recursive = TRUE,
  full.names = TRUE
))





# ==========================================
# IBD: LOAD EXISTING ABUNDANCE + METADATA
# ==========================================

ibd_all <- read.csv(
  "D:/abundance/IBD_abundance.csv",
  row.names = 1,
  check.names = FALSE
)

ibd_metadata <- read.csv(
  "D:/abundance/IBD_metadata.csv",
  check.names = FALSE
)

cat("Abundance dimensions:\n")
print(dim(ibd_all))

cat("\nMetadata dimensions:\n")
print(dim(ibd_metadata))

cat("\nAbundance preview:\n")
print(ibd_all[1:min(5, nrow(ibd_all)),
              1:min(5, ncol(ibd_all))])

cat("\nMetadata columns:\n")
print(colnames(ibd_metadata))

cat("\nMetadata preview:\n")
print(head(ibd_metadata))






# ==========================================
# IBD: INITIAL QUALITY CONTROL
# ==========================================

cat("Duplicate taxa IDs:",
    sum(duplicated(rownames(ibd_all))), "\n")

cat("Duplicate sample IDs:",
    sum(duplicated(colnames(ibd_all))), "\n")

cat("Missing abundance values:",
    sum(is.na(ibd_all)), "\n")

cat("Negative abundance values:",
    sum(ibd_all < 0, na.rm = TRUE), "\n")

cat("Zero abundance values:",
    sum(ibd_all == 0, na.rm = TRUE), "\n")

cat("\nStudy condition counts:\n")
print(table(ibd_metadata$study_condition, useNA = "ifany"))

cat("\nGroup column counts:\n")
print(table(ibd_metadata$group, useNA = "ifany"))

cat("\nDisease subtype counts:\n")
print(table(ibd_metadata$disease_subtype, useNA = "ifany"))

cat("\nBody site counts:\n")
print(table(ibd_metadata$body_site, useNA = "ifany"))

cat("\nUnique subjects:",
    length(unique(ibd_metadata$subject_id)), "\n")

cat("Repeated subject IDs:",
    sum(duplicated(ibd_metadata$subject_id)), "\n")




# ==========================================
# IBD: METADATA AND SAMPLE TOTALS
# ==========================================

cat("Sample total summary:\n")
print(summary(colSums(ibd_all)))

cat("\nSamples below 95% total:\n")
print(sum(colSums(ibd_all) < 95))

cat("\nSamples above 105% total:\n")
print(sum(colSums(ibd_all) > 105))

cat("\nAge summary:\n")
print(summary(ibd_metadata$age))

cat("\nMissing age:", sum(is.na(ibd_metadata$age)), "\n")

cat("\nGender counts:\n")
print(table(ibd_metadata$gender, useNA = "ifany"))

cat("\nAntibiotics counts:\n")
print(table(ibd_metadata$antibiotics_current_use,
            useNA = "ifany"))

cat("\nSequencing platform:\n")
print(table(ibd_metadata$sequencing_platform,
            useNA = "ifany"))

cat("\nAge category:\n")
print(table(ibd_metadata$age_category,
            useNA = "ifany"))








# ==========================================
# IBD: METADATA AND SAMPLE TOTALS
# ==========================================

cat("Sample total summary:\n")
print(summary(colSums(ibd_all)))

cat("\nSamples below 95% total:\n")
print(sum(colSums(ibd_all) < 95))

cat("\nSamples above 105% total:\n")
print(sum(colSums(ibd_all) > 105))

cat("\nAge summary:\n")
print(summary(ibd_metadata$age))

cat("\nMissing age:", sum(is.na(ibd_metadata$age)), "\n")

cat("\nGender counts:\n")
print(table(ibd_metadata$gender, useNA = "ifany"))

cat("\nAntibiotics counts:\n")
print(table(ibd_metadata$antibiotics_current_use,
            useNA = "ifany"))

cat("\nSequencing platform:\n")
print(table(ibd_metadata$sequencing_platform,
            useNA = "ifany"))

cat("\nAge category:\n")
print(table(ibd_metadata$age_category,
            useNA = "ifany"))



# ==========================================
# IBD: ADULT ELIGIBILITY AND SAMPLE MATCHING
# ==========================================

cat("Age category by study condition:\n")
print(table(
  ibd_metadata$age_category,
  ibd_metadata$study_condition,
  useNA = "ifany"
))

cat("\nAge missingness by study condition:\n")
print(table(
  ibd_metadata$study_condition,
  is.na(ibd_metadata$age)
))

cat("\nSample ID matching:\n")
cat("Metadata IDs duplicated:",
    sum(duplicated(ibd_metadata$sample_id)), "\n")

cat("Abundance samples missing from metadata:",
    sum(!colnames(ibd_all) %in% ibd_metadata$sample_id), "\n")

cat("Metadata samples missing from abundance:",
    sum(!ibd_metadata$sample_id %in% colnames(ibd_all)), "\n")

cat("\nAdult + senior sample counts:\n")
adult_check <- subset(
  ibd_metadata,
  age_category %in% c("adult", "senior")
)
print(table(adult_check$study_condition))







# ==========================================
# IBD: CREATE ADULT-ONLY DATASET
# ==========================================

ibd_metadata_adult <- subset(
  ibd_metadata,
  age_category %in% c("adult", "senior")
)

ibd_all_adult <- ibd_all[
  ,
  ibd_metadata_adult$sample_id,
  drop = FALSE
]

# Verify
cat("Adult-only abundance dimensions:\n")
print(dim(ibd_all_adult))

cat("\nAdult-only group counts:\n")
print(table(ibd_metadata_adult$study_condition))

cat("\nAge summary:\n")
print(summary(ibd_metadata_adult$age))

cat("\nGender counts:\n")
print(table(ibd_metadata_adult$gender, useNA = "ifany"))

cat("\nAntibiotics counts:\n")
print(table(
  ibd_metadata_adult$antibiotics_current_use,
  useNA = "ifany"
))

cat("\nUnique subjects:\n")
print(length(unique(ibd_metadata_adult$subject_id)))




# ==========================================
# IBD: PREVALENCE SUMMARY
# ==========================================

ibd_prevalence <- rowSums(ibd_all_adult > 0)

ibd_prevalence_summary <- data.frame(
  Prevalence_Category = c(
    "Absent",
    "1-5 samples",
    "6-25 samples",
    "26-50 samples",
    "More than 50 samples"
  ),
  Taxa_Count = c(
    sum(ibd_prevalence == 0),
    sum(ibd_prevalence >= 1 & ibd_prevalence <= 5),
    sum(ibd_prevalence >= 6 & ibd_prevalence <= 25),
    sum(ibd_prevalence >= 26 & ibd_prevalence <= 50),
    sum(ibd_prevalence > 50)
  )
)

print(ibd_prevalence_summary)

cat("\nTotal taxa:", nrow(ibd_all_adult), "\n")
cat("Entirely absent taxa:",
    sum(ibd_prevalence == 0), "\n")







# ==========================================
# IBD: REMOVE ABSENT TAXA + QC
# ==========================================

ibd_prevalent <- ibd_all_adult[
  ibd_prevalence > 0,
  ,
  drop = FALSE
]

cat("Dimensions after removing absent taxa:\n")
print(dim(ibd_prevalent))

cat("\nDuplicate taxa IDs:",
    sum(duplicated(rownames(ibd_prevalent))), "\n")

cat("Duplicate sample IDs:",
    sum(duplicated(colnames(ibd_prevalent))), "\n")

cat("Missing values:",
    sum(is.na(ibd_prevalent)), "\n")

cat("Negative values:",
    sum(ibd_prevalent < 0, na.rm = TRUE), "\n")

cat("Zero values:",
    sum(ibd_prevalent == 0, na.rm = TRUE), "\n")

ibd_sample_totals <- colSums(ibd_prevalent)

cat("\nSample total summary:\n")
print(summary(ibd_sample_totals))

cat("\nSamples below 95:\n")
print(sum(ibd_sample_totals < 95))

cat("Samples above 105:\n")
print(sum(ibd_sample_totals > 105))







# ==========================================
# IBD: MULTIPLICATIVE ZERO REPLACEMENT
# PRIMARY: HALF MINIMUM POSITIVE VALUE
# ==========================================

ibd_replaced <- ibd_prevalent

for (j in seq_len(ncol(ibd_replaced))) {
  
  x <- ibd_replaced[, j]
  
  zero_idx <- which(x == 0)
  positive_idx <- which(x > 0)
  
  if (length(zero_idx) > 0) {
    
    delta <- min(x[positive_idx]) / 2
    
    total_zero_replacement <- length(zero_idx) * delta
    
    positive_total <- sum(x[positive_idx])
    
    x[zero_idx] <- delta
    
    x[positive_idx] <- x[positive_idx] *
      (positive_total - total_zero_replacement) /
      positive_total
  }
  
  ibd_replaced[, j] <- x
}

cat("Remaining zeros:",
    sum(ibd_replaced == 0), "\n")

cat("Remaining missing values:",
    sum(is.na(ibd_replaced)), "\n")

cat("Remaining negative values:",
    sum(ibd_replaced < 0), "\n")

cat("\nSample total summary after replacement:\n")
print(summary(colSums(ibd_replaced)))







# ==========================================
# IBD: CENTERED LOG-RATIO TRANSFORMATION
# ==========================================

ibd_clr <- log(ibd_replaced) -
  colMeans(log(ibd_replaced))

cat("CLR dimensions:\n")
print(dim(ibd_clr))

cat("\nMissing values:", sum(is.na(ibd_clr)), "\n")
cat("Infinite values:", sum(is.infinite(ibd_clr)), "\n")

cat("\nCLR column-sum summary:\n")
print(summary(colSums(ibd_clr)))





# ==========================================
# IBD: ENSURE CLR IS A NUMERIC MATRIX
# ==========================================

ibd_replaced <- as.matrix(ibd_replaced)
storage.mode(ibd_replaced) <- "numeric"

ibd_clr <- log(ibd_replaced) -
  matrix(
    colMeans(log(ibd_replaced)),
    nrow = nrow(ibd_replaced),
    ncol = ncol(ibd_replaced),
    byrow = TRUE
  )

cat("Class:", class(ibd_clr), "\n")
cat("Dimensions:\n")
print(dim(ibd_clr))

cat("Missing values:", sum(is.na(ibd_clr)), "\n")
cat("Infinite values:", sum(is.infinite(ibd_clr)), "\n")

cat("\nCLR column-sum summary:\n")
print(summary(colSums(ibd_clr)))






# ==========================================
# IBD: DEMOGRAPHIC COMPARISON
# ==========================================

cat("Age by disease group:\n")

print(
  aggregate(
    age ~ study_condition,
    data = ibd_metadata_adult,
    FUN = function(x) c(
      n = sum(!is.na(x)),
      mean = mean(x, na.rm = TRUE),
      sd = sd(x, na.rm = TRUE),
      median = median(x, na.rm = TRUE)
    )
  )
)

cat("\nGender by disease group:\n")
print(table(
  ibd_metadata_adult$study_condition,
  ibd_metadata_adult$gender
))

cat("\nAntibiotic use by disease group:\n")
print(table(
  ibd_metadata_adult$study_condition,
  ibd_metadata_adult$antibiotics_current_use
))

cat("\nMissing age by disease group:\n")
print(table(
  ibd_metadata_adult$study_condition,
  is.na(ibd_metadata_adult$age)
))




# ==========================================
# IBD: UNADJUSTED EFFECT SIZES
# ==========================================

ibd_group <- ibd_metadata_adult$study_condition

ibd_results <- data.frame(
  Taxon = rownames(ibd_clr),
  Mean_IBD = NA_real_,
  Mean_Control = NA_real_,
  Hedges_g = NA_real_,
  SE = NA_real_,
  CI_Lower = NA_real_,
  CI_Upper = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(ibd_clr))) {
  
  x <- ibd_clr[i, ibd_group == "IBD"]
  y <- ibd_clr[i, ibd_group == "control"]
  
  n1 <- length(x)
  n0 <- length(y)
  
  m1 <- mean(x)
  m0 <- mean(y)
  
  s1 <- sd(x)
  s0 <- sd(y)
  
  pooled_sd <- sqrt(
    ((n1 - 1) * s1^2 + (n0 - 1) * s0^2) /
      (n1 + n0 - 2)
  )
  
  d <- (m1 - m0) / pooled_sd
  
  J <- 1 - (3 / (4 * (n1 + n0 - 2) - 1))
  
  g <- J * d
  
  se <- sqrt(
    (n1 + n0) / (n1 * n0) +
      (g^2 / (2 * (n1 + n0 - 2)))
  )
  
  test <- t.test(x, y)
  
  ibd_results$Mean_IBD[i] <- m1
  ibd_results$Mean_Control[i] <- m0
  ibd_results$Hedges_g[i] <- g
  ibd_results$SE[i] <- se
  ibd_results$CI_Lower[i] <- g - 1.96 * se
  ibd_results$CI_Upper[i] <- g + 1.96 * se
  ibd_results$P_value[i] <- test$p.value
}

ibd_results$FDR <- p.adjust(
  ibd_results$P_value,
  method = "BH"
)

cat("Taxa tested:", nrow(ibd_results), "\n")
cat("FDR < 0.05:",
    sum(ibd_results$FDR < 0.05), "\n")

cat("Positive effects:",
    sum(ibd_results$Hedges_g > 0), "\n")

cat("Negative effects:",
    sum(ibd_results$Hedges_g < 0), "\n")

cat("\nTop 10 by FDR:\n")

print(
  head(
    ibd_results[order(ibd_results$FDR),
                c("Taxon", "Hedges_g", "P_value", "FDR")],
    10
  )
)



# ==========================================
# IBD: VERIFY SAMPLE-GROUP ALIGNMENT
# ==========================================

cat("Sample IDs match in exact order:\n")
print(identical(
  colnames(ibd_clr),
  ibd_metadata_adult$sample_id
))

cat("\nGroup counts in metadata:\n")
print(table(ibd_metadata_adult$study_condition))

cat("\nGroup counts assigned to CLR columns:\n")
print(table(ibd_group))

cat("\nFirst six sample IDs:\n")
print(head(colnames(ibd_clr)))

cat("\nFirst six metadata sample IDs:\n")
print(head(ibd_metadata_adult$sample_id))




# ==========================================
# IBD: AGE + GENDER ADJUSTED ANALYSIS
# ==========================================

ibd_metadata_complete <- ibd_metadata_adult[
  complete.cases(
    ibd_metadata_adult[, c("age", "gender", "study_condition")]
  ),
]

ibd_clr_complete <- ibd_clr[
  ,
  ibd_metadata_complete$sample_id,
  drop = FALSE
]

cat("Complete-case dimensions:\n")
print(dim(ibd_clr_complete))

cat("\nGroup counts:\n")
print(table(ibd_metadata_complete$study_condition))

ibd_adjusted_results <- data.frame(
  Taxon = rownames(ibd_clr_complete),
  Adjusted_Coefficient = NA_real_,
  SE = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(ibd_clr_complete))) {
  
  model_data <- data.frame(
    CLR = as.numeric(ibd_clr_complete[i, ]),
    study_condition = factor(
      ibd_metadata_complete$study_condition,
      levels = c("control", "IBD")
    ),
    age = ibd_metadata_complete$age,
    gender = factor(ibd_metadata_complete$gender)
  )
  
  model <- lm(CLR ~ study_condition + age + gender,
              data = model_data)
  
  model_summary <- summary(model)$coefficients
  
  ibd_adjusted_results$Adjusted_Coefficient[i] <-
    model_summary["study_conditionIBD", "Estimate"]
  
  ibd_adjusted_results$SE[i] <-
    model_summary["study_conditionIBD", "Std. Error"]
  
  ibd_adjusted_results$P_value[i] <-
    model_summary["study_conditionIBD", "Pr(>|t|)"]
}

ibd_adjusted_results$FDR <- p.adjust(
  ibd_adjusted_results$P_value,
  method = "BH"
)

cat("\nTaxa tested:",
    nrow(ibd_adjusted_results), "\n")

cat("FDR < 0.05:",
    sum(ibd_adjusted_results$FDR < 0.05), "\n")

cat("\nTop 10 adjusted associations:\n")

print(
  head(
    ibd_adjusted_results[
      order(ibd_adjusted_results$FDR),
      c("Taxon", "Adjusted_Coefficient", "P_value", "FDR")
    ],
    10
  )
)







# ==========================================
# IBD: UNADJUSTED VS ADJUSTED COMPARISON
# ==========================================

ibd_comparison <- merge(
  ibd_results[, c("Taxon", "Hedges_g", "FDR")],
  ibd_adjusted_results[, c(
    "Taxon", "Adjusted_Coefficient", "FDR"
  )],
  by = "Taxon",
  suffixes = c("_Unadjusted", "_Adjusted")
)

cat("Total taxa compared:", nrow(ibd_comparison), "\n")

cat("Unadjusted significant:",
    sum(ibd_comparison$FDR_Unadjusted < 0.05), "\n")

cat("Adjusted significant:",
    sum(ibd_comparison$FDR_Adjusted < 0.05), "\n")

cat("Significant in both:",
    sum(
      ibd_comparison$FDR_Unadjusted < 0.05 &
        ibd_comparison$FDR_Adjusted < 0.05
    ), "\n")

cat("Only unadjusted significant:",
    sum(
      ibd_comparison$FDR_Unadjusted < 0.05 &
        ibd_comparison$FDR_Adjusted >= 0.05
    ), "\n")

cat("Only adjusted significant:",
    sum(
      ibd_comparison$FDR_Unadjusted >= 0.05 &
        ibd_comparison$FDR_Adjusted < 0.05
    ), "\n")

cat("\nDirection agreement:\n")

same_direction <- sign(ibd_comparison$Hedges_g) ==
  sign(ibd_comparison$Adjusted_Coefficient)

cat(
  sum(same_direction, na.rm = TRUE),
  "out of", sum(!is.na(same_direction)), "\n"
)

cat("\nCorrelation between effect estimates:\n")

print(cor(
  ibd_comparison$Hedges_g,
  ibd_comparison$Adjusted_Coefficient,
  use = "complete.obs"
))





# ==========================================
# IBD: ALTERNATIVE ZERO REPLACEMENT
# SENSITIVITY: QUARTER MINIMUM POSITIVE
# ==========================================

ibd_replaced_alt <- ibd_prevalent

for (j in seq_len(ncol(ibd_replaced_alt))) {
  
  x <- ibd_replaced_alt[, j]
  
  zero_idx <- which(x == 0)
  positive_idx <- which(x > 0)
  
  if (length(zero_idx) > 0) {
    
    delta <- min(x[positive_idx]) / 4
    
    total_zero_replacement <- length(zero_idx) * delta
    positive_total <- sum(x[positive_idx])
    
    x[zero_idx] <- delta
    
    x[positive_idx] <- x[positive_idx] *
      (positive_total - total_zero_replacement) /
      positive_total
  }
  
  ibd_replaced_alt[, j] <- x
}

ibd_clr_alt <- log(ibd_replaced_alt) -
  matrix(
    colMeans(log(ibd_replaced_alt)),
    nrow = nrow(ibd_replaced_alt),
    ncol = ncol(ibd_replaced_alt),
    byrow = TRUE
  )

cat("Remaining zeros:", sum(ibd_replaced_alt == 0), "\n")
cat("Missing CLR values:", sum(is.na(ibd_clr_alt)), "\n")
cat("Infinite CLR values:", sum(is.infinite(ibd_clr_alt)), "\n")

cat("\nCLR column-sum summary:\n")
print(summary(colSums(ibd_clr_alt)))




# ==========================================
# IBD: FIX ALTERNATIVE CLR MATRIX
# ==========================================

ibd_replaced_alt <- as.matrix(ibd_replaced_alt)
storage.mode(ibd_replaced_alt) <- "numeric"

ibd_clr_alt <- log(ibd_replaced_alt) -
  matrix(
    colMeans(log(ibd_replaced_alt)),
    nrow = nrow(ibd_replaced_alt),
    ncol = ncol(ibd_replaced_alt),
    byrow = TRUE
  )

cat("Class:", class(ibd_clr_alt), "\n")
cat("Dimensions:\n")
print(dim(ibd_clr_alt))

cat("Remaining zeros:", sum(ibd_replaced_alt == 0), "\n")
cat("Missing CLR values:", sum(is.na(ibd_clr_alt)), "\n")
cat("Infinite CLR values:", sum(is.infinite(ibd_clr_alt)), "\n")

cat("\nCLR column-sum summary:\n")
print(summary(colSums(ibd_clr_alt)))





# ==========================================
# IBD: ALTERNATIVE UNADJUSTED EFFECT SIZES
# ==========================================

ibd_results_alt <- data.frame(
  Taxon = rownames(ibd_clr_alt),
  Hedges_g_alt = NA_real_,
  P_value_alt = NA_real_
)

for (i in seq_len(nrow(ibd_clr_alt))) {
  
  x <- ibd_clr_alt[i, ibd_group == "IBD"]
  y <- ibd_clr_alt[i, ibd_group == "control"]
  
  n1 <- length(x)
  n0 <- length(y)
  
  pooled_sd <- sqrt(
    ((n1 - 1) * var(x) + (n0 - 1) * var(y)) /
      (n1 + n0 - 2)
  )
  
  d <- (mean(x) - mean(y)) / pooled_sd
  
  J <- 1 - (3 / (4 * (n1 + n0 - 2) - 1))
  
  ibd_results_alt$Hedges_g_alt[i] <- J * d
  
  ibd_results_alt$P_value_alt[i] <- t.test(x, y)$p.value
}

ibd_results_alt$FDR_alt <- p.adjust(
  ibd_results_alt$P_value_alt,
  method = "BH"
)

cat("Taxa tested:", nrow(ibd_results_alt), "\n")
cat("FDR < 0.05:",
    sum(ibd_results_alt$FDR_alt < 0.05), "\n")





# ==========================================
# IBD: ZERO-REPLACEMENT SENSITIVITY
# ==========================================

ibd_sensitivity <- merge(
  ibd_results[, c("Taxon", "Hedges_g", "FDR")],
  ibd_results_alt[, c(
    "Taxon", "Hedges_g_alt", "FDR_alt"
  )],
  by = "Taxon"
)

cat("Effect-size correlation:\n")
print(cor(
  ibd_sensitivity$Hedges_g,
  ibd_sensitivity$Hedges_g_alt
))

cat("\nSame direction:\n")
print(sum(
  sign(ibd_sensitivity$Hedges_g) ==
    sign(ibd_sensitivity$Hedges_g_alt)
), "out of", nrow(ibd_sensitivity))

cat("\nSignificant in primary:",
    sum(ibd_sensitivity$FDR < 0.05), "\n")

cat("Significant in alternative:",
    sum(ibd_sensitivity$FDR_alt < 0.05), "\n")

cat("Significant in both:",
    sum(
      ibd_sensitivity$FDR < 0.05 &
        ibd_sensitivity$FDR_alt < 0.05
    ), "\n")

cat("Primary only:",
    sum(
      ibd_sensitivity$FDR < 0.05 &
        ibd_sensitivity$FDR_alt >= 0.05
    ), "\n")

cat("Alternative only:",
    sum(
      ibd_sensitivity$FDR >= 0.05 &
        ibd_sensitivity$FDR_alt < 0.05
    ), "\n")



cat(
  "Same direction:",
  sum(
    sign(ibd_sensitivity$Hedges_g) ==
      sign(ibd_sensitivity$Hedges_g_alt)
  ),
  "out of", nrow(ibd_sensitivity), "\n"
)

cat("Significant in primary:",
    sum(ibd_sensitivity$FDR < 0.05), "\n")

cat("Significant in alternative:",
    sum(ibd_sensitivity$FDR_alt < 0.05), "\n")

cat("Significant in both:",
    sum(
      ibd_sensitivity$FDR < 0.05 &
        ibd_sensitivity$FDR_alt < 0.05
    ), "\n")

cat("Primary only:",
    sum(
      ibd_sensitivity$FDR < 0.05 &
        ibd_sensitivity$FDR_alt >= 0.05
    ), "\n")

cat("Alternative only:",
    sum(
      ibd_sensitivity$FDR >= 0.05 &
        ibd_sensitivity$FDR_alt < 0.05
    ), "\n")




cat("Significant in both:",
    sum(
      ibd_sensitivity$FDR < 0.05 &
        ibd_sensitivity$FDR_alt < 0.05
    ), "\n")

cat("Primary only:",
    sum(
      ibd_sensitivity$FDR < 0.05 &
        ibd_sensitivity$FDR_alt >= 0.05
    ), "\n")

cat("Alternative only:",
    sum(
      ibd_sensitivity$FDR >= 0.05 &
        ibd_sensitivity$FDR_alt < 0.05
    ), "\n")


# ==========================================
# IBD: ALTERNATIVE ADJUSTED ANALYSIS
# ==========================================

ibd_clr_alt_complete <- ibd_clr_alt[
  ,
  ibd_metadata_complete$sample_id,
  drop = FALSE
]

ibd_adjusted_results_alt <- data.frame(
  Taxon = rownames(ibd_clr_alt_complete),
  Adjusted_Coefficient_alt = NA_real_,
  SE_alt = NA_real_,
  P_value_alt = NA_real_
)

for (i in seq_len(nrow(ibd_clr_alt_complete))) {
  
  model_data <- data.frame(
    CLR = as.numeric(ibd_clr_alt_complete[i, ]),
    study_condition = factor(
      ibd_metadata_complete$study_condition,
      levels = c("control", "IBD")
    ),
    age = ibd_metadata_complete$age,
    gender = factor(ibd_metadata_complete$gender)
  )
  
  fit <- lm(CLR ~ study_condition + age + gender,
            data = model_data)
  
  coef_summary <- summary(fit)$coefficients
  
  ibd_adjusted_results_alt$Adjusted_Coefficient_alt[i] <-
    coef_summary["study_conditionIBD", "Estimate"]
  
  ibd_adjusted_results_alt$SE_alt[i] <-
    coef_summary["study_conditionIBD", "Std. Error"]
  
  ibd_adjusted_results_alt$P_value_alt[i] <-
    coef_summary["study_conditionIBD", "Pr(>|t|)"]
}

ibd_adjusted_results_alt$FDR_alt <- p.adjust(
  ibd_adjusted_results_alt$P_value_alt,
  method = "BH"
)

cat("Taxa tested:",
    nrow(ibd_adjusted_results_alt), "\n")

cat("FDR < 0.05:",
    sum(ibd_adjusted_results_alt$FDR_alt < 0.05), "\n")






# ==========================================
# IBD: ADJUSTED ZERO-REPLACEMENT SENSITIVITY
# ==========================================

ibd_adjusted_sensitivity <- merge(
  ibd_adjusted_results[, c(
    "Taxon", "Adjusted_Coefficient", "FDR"
  )],
  ibd_adjusted_results_alt[, c(
    "Taxon", "Adjusted_Coefficient_alt", "FDR_alt"
  )],
  by = "Taxon"
)

cat("Adjusted coefficient correlation:\n")
print(cor(
  ibd_adjusted_sensitivity$Adjusted_Coefficient,
  ibd_adjusted_sensitivity$Adjusted_Coefficient_alt
))

cat("\nSame direction:\n")
cat(
  sum(
    sign(ibd_adjusted_sensitivity$Adjusted_Coefficient) ==
      sign(ibd_adjusted_sensitivity$Adjusted_Coefficient_alt)
  ),
  "out of", nrow(ibd_adjusted_sensitivity), "\n"
)

cat("\nSignificant in primary:",
    sum(ibd_adjusted_sensitivity$FDR < 0.05), "\n")

cat("Significant in alternative:",
    sum(ibd_adjusted_sensitivity$FDR_alt < 0.05), "\n")






# ==========================================
# IBD: UNADJUSTED EFFECTS ON COMPLETE CASES
# ==========================================

ibd_results_complete <- data.frame(
  Taxon = rownames(ibd_clr_complete),
  Hedges_g = NA_real_,
  P_value = NA_real_
)

ibd_group_complete <- ibd_metadata_complete$study_condition

for (i in seq_len(nrow(ibd_clr_complete))) {
  
  x <- ibd_clr_complete[i, ibd_group_complete == "IBD"]
  y <- ibd_clr_complete[i, ibd_group_complete == "control"]
  
  n1 <- length(x)
  n0 <- length(y)
  
  pooled_sd <- sqrt(
    ((n1 - 1) * var(x) + (n0 - 1) * var(y)) /
      (n1 + n0 - 2)
  )
  
  d <- (mean(x) - mean(y)) / pooled_sd
  
  J <- 1 - (3 / (4 * (n1 + n0 - 2) - 1))
  
  ibd_results_complete$Hedges_g[i] <- J * d
  ibd_results_complete$P_value[i] <- t.test(x, y)$p.value
}

ibd_results_complete$FDR <- p.adjust(
  ibd_results_complete$P_value,
  method = "BH"
)

cat("Samples: IBD",
    sum(ibd_group_complete == "IBD"),
    "| Controls",
    sum(ibd_group_complete == "control"), "\n")

cat("Taxa tested:", nrow(ibd_results_complete), "\n")
cat("Unadjusted significant on complete cases:",
    sum(ibd_results_complete$FDR < 0.05), "\n")




# ==========================================
# IBD: COMPLETE-CASE ADJUSTED COMPARISON
# ==========================================

ibd_complete_comparison <- merge(
  ibd_results_complete[, c("Taxon", "Hedges_g", "FDR")],
  ibd_adjusted_results[, c(
    "Taxon", "Adjusted_Coefficient", "FDR"
  )],
  by = "Taxon"
)

cat("Unadjusted significant:",
    sum(ibd_complete_comparison$FDR.x < 0.05), "\n")

cat("Adjusted significant:",
    sum(ibd_complete_comparison$FDR.y < 0.05), "\n")

cat("Same direction:",
    sum(
      sign(ibd_complete_comparison$Hedges_g) ==
        sign(ibd_complete_comparison$Adjusted_Coefficient)
    ),
    "out of", nrow(ibd_complete_comparison), "\n")

cat("Correlation between effect estimates:\n")
print(cor(
  ibd_complete_comparison$Hedges_g,
  ibd_complete_comparison$Adjusted_Coefficient
))





# ==========================================
# IBD: SAVE FINAL ANALYSIS TABLES
# ==========================================

write.csv(
  ibd_results,
  "D:/IBD_inspection/IBD_Adult_Unadjusted_Results.csv",
  row.names = FALSE
)

write.csv(
  ibd_adjusted_results,
  "D:/IBD_inspection/IBD_Adult_Adjusted_Results_Age_Gender.csv",
  row.names = FALSE
)

write.csv(
  ibd_results_alt,
  "D:/IBD_inspection/IBD_Adult_Unadjusted_Alternative_Replacement.csv",
  row.names = FALSE
)

write.csv(
  ibd_adjusted_results_alt,
  "D:/IBD_inspection/IBD_Adult_Adjusted_Alternative_Replacement.csv",
  row.names = FALSE
)

write.csv(
  ibd_sensitivity,
  "D:/IBD_inspection/IBD_Adult_Unadjusted_Zero_Replacement_Sensitivity.csv",
  row.names = FALSE
)

write.csv(
  ibd_adjusted_sensitivity,
  "D:/IBD_inspection/IBD_Adult_Adjusted_Zero_Replacement_Sensitivity.csv",
  row.names = FALSE
)

write.csv(
  ibd_results_complete,
  "D:/IBD_inspection/IBD_Adult_Unadjusted_Complete_Cases.csv",
  row.names = FALSE
)

write.csv(
  ibd_complete_comparison,
  "D:/IBD_inspection/IBD_Adult_Adjusted_vs_Unadjusted_Complete_Cases.csv",
  row.names = FALSE
)

cat("All eight IBD result tables saved.\n")


# ==========================================
# IBD: ADULT SUBTYPE COUNTS
# ==========================================

cat("Adult IBD subtype counts:\n")

print(table(
  ibd_metadata_adult$disease_subtype,
  useNA = "ifany"
))

cat("\nSubtype by study condition:\n")

print(table(
  ibd_metadata_adult$study_condition,
  ibd_metadata_adult$disease_subtype,
  useNA = "ifany"
))



# ==========================================
# IBD: FINAL SUMMARY
# ==========================================

ibd_final_summary <- data.frame(
  Metric = c(
    "Dataset",
    "Original samples",
    "Adult samples",
    "Adult IBD cases",
    "Adult controls",
    "Crohn's disease cases",
    "Ulcerative colitis cases",
    "Unique subjects",
    "Taxa after removing absent taxa",
    "Unadjusted taxa tested",
    "Unadjusted significant (all 71)",
    "Unadjusted significant (65 complete cases)",
    "Adjusted significant",
    "Unadjusted alternative significant",
    "Adjusted alternative significant",
    "Unadjusted zero-replacement effect correlation",
    "Unadjusted same direction",
    "Adjusted coefficient correlation",
    "Adjusted same direction"
  ),
  Result = c(
    "HMP_2019_ibdmdb",
    130,
    71,
    57,
    14,
    34,
    23,
    71,
    321,
    321,
    149,
    140,
    0,
    149,
    0,
    0.999034,
    "315/321",
    0.9988488,
    "317/321"
  )
)

print(ibd_final_summary)

write.csv(
  ibd_final_summary,
  "D:/IBD_inspection/IBD_Adult_Final_Summary.csv",
  row.names = FALSE
)

cat("\nFinal summary saved.\n")






# ==========================================
# IBD: FINAL ANALYSIS REPORT
# ==========================================

ibd_report <- c(
  "IBD ADULT COHORT ANALYSIS",
  "Dataset: HMP_2019_ibdmdb",
  "",
  "1. COHORT",
  "Original dataset contained 130 stool samples:",
  "103 IBD and 27 healthy controls.",
  "All 130 samples represented unique subjects.",
  "All samples used IlluminaHiSeq sequencing.",
  "",
  "Adult-only subset contained 71 subjects:",
  "57 IBD cases and 14 healthy controls.",
  "IBD cases included 34 Crohn's disease and 23 ulcerative colitis participants.",
  "The two IBD subtypes were combined for the primary case-control analysis.",
  "",
  "2. DATA PROCESSING",
  "Taxa absent from all adult samples were removed.",
  "This resulted in 321 taxa.",
  "Zeros were replaced using multiplicative replacement:",
  "half the minimum positive abundance within each sample.",
  "Abundances were then CLR transformed.",
  "",
  "3. UNADJUSTED ANALYSIS",
  "Hedges' g was calculated for each taxon.",
  "Welch's t-test p-values were adjusted using Benjamini-Hochberg FDR.",
  "149 of 321 taxa were significant at FDR < 0.05.",
  "",
  "4. COVARIATE-ADJUSTED ANALYSIS",
  "Linear models included disease status, age and gender.",
  "Six IBD participants had missing age.",
  "The adjusted complete-case analysis included 65 subjects:",
  "51 IBD cases and 14 controls.",
  "No taxa remained significant at FDR < 0.05.",
  "On the same 65 samples, the unadjusted analysis identified 140 significant taxa.",
  "Unadjusted and adjusted effect estimates had a correlation of 0.7958578.",
  "Their directions agreed for 294 of 321 taxa.",
  "",
  "5. ZERO-REPLACEMENT SENSITIVITY",
  "Alternative replacement used one-quarter of the minimum positive abundance.",
  "Unadjusted effect-size correlation between methods: 0.999034.",
  "Unadjusted directions agreed for 315 of 321 taxa.",
  "148 taxa were significant under both replacement methods.",
  "One taxon was significant only under each respective method.",
  "Adjusted coefficient correlation: 0.9988488.",
  "Adjusted directions agreed for 317 of 321 taxa.",
  "No adjusted taxa were significant under either replacement method.",
  "",
  "6. INTERPRETATION AND LIMITATIONS",
  "Unadjusted associations were stable across zero-replacement methods.",
  "However, none remained significant after age and gender adjustment.",
  "The small control group (14 subjects) limits statistical power.",
  "The adjusted analysis also excluded six IBD cases with missing age.",
  "The results should not be interpreted as proof that all unadjusted associations are confounded.",
  "Crohn's disease and ulcerative colitis were combined, so subtype-specific effects were not assessed.",
  "This is a single-cohort analysis, not a pooled IBD meta-analysis."
)

writeLines(
  ibd_report,
  "D:/IBD_inspection/IBD_Adult_Analysis_Report.txt"
)

cat("IBD analysis report saved.\n")



# ==========================================
# CIRRHOSIS: LOCATE DATA FILES
# ==========================================

list.files(
  "D:/FYP_clean_data",
  pattern = "Cirrhosis|QinN",
  full.names = TRUE,
  ignore.case = TRUE
)





# ==========================================
# CIRRHOSIS: LOAD DATA
# ==========================================

cirrhosis_all <- readRDS(
  "D:/FYP_clean_data/Cirrhosis_abundance.rds"
)

cirrhosis_metadata <- read.csv(
  "D:/FYP_clean_data/Cirrhosis_metadata.csv",
  check.names = FALSE
)

cat("Abundance dimensions:\n")
print(dim(cirrhosis_all))

cat("\nMetadata dimensions:\n")
print(dim(cirrhosis_metadata))

cat("\nAbundance class:\n")
print(class(cirrhosis_all))

cat("\nMetadata columns:\n")
print(colnames(cirrhosis_metadata))

cat("\nFirst metadata rows:\n")
print(head(cirrhosis_metadata))



# ==========================================
# CIRRHOSIS: COHORT VALIDATION
# ==========================================

cat("Study names:\n")
print(table(cirrhosis_metadata$study_name))

cat("\nStudy condition:\n")
print(table(cirrhosis_metadata$study_condition, useNA = "ifany"))

cat("\nDisease labels:\n")
print(table(cirrhosis_metadata$disease, useNA = "ifany"))

cat("\nBody site:\n")
print(table(cirrhosis_metadata$body_site, useNA = "ifany"))

cat("\nAge category:\n")
print(table(cirrhosis_metadata$age_category, useNA = "ifany"))

cat("\nSequencing platform:\n")
print(table(cirrhosis_metadata$sequencing_platform, useNA = "ifany"))

cat("\nUnique subjects:\n")
print(length(unique(cirrhosis_metadata$subject_id)))

cat("\nRepeated subjects:\n")
print(sum(duplicated(cirrhosis_metadata$subject_id)))

cat("\nDuplicate metadata sample IDs:\n")
print(sum(duplicated(cirrhosis_metadata$sample_id)))

cat("\nAbundance sample IDs:\n")
print(length(colnames(cirrhosis_all)))

cat("\nMetadata sample IDs:\n")
print(length(cirrhosis_metadata$sample_id))

cat("\nSamples missing from metadata:\n")
print(sum(!colnames(cirrhosis_all) %in% cirrhosis_metadata$sample_id))

cat("\nSamples missing from abundance:\n")
print(sum(!cirrhosis_metadata$sample_id %in% colnames(cirrhosis_all)))



# ==========================================
# CIRRHOSIS: ADULT COHORT AND DEMOGRAPHICS
# ==========================================

cirrhosis_metadata_adult <- subset(
  cirrhosis_metadata,
  age_category %in% c("adult", "senior")
)

cirrhosis_all_adult <- cirrhosis_all[
  ,
  cirrhosis_metadata_adult$sample_id,
  drop = FALSE
]

cat("Adult abundance dimensions:\n")
print(dim(cirrhosis_all_adult))

cat("\nCase/control counts:\n")
print(table(cirrhosis_metadata_adult$study_condition))

cat("\nAge category by condition:\n")
print(table(
  cirrhosis_metadata_adult$age_category,
  cirrhosis_metadata_adult$study_condition
))

cat("\nAge summary by condition:\n")
print(
  aggregate(
    age ~ study_condition,
    data = cirrhosis_metadata_adult,
    FUN = function(x) c(
      n = sum(!is.na(x)),
      mean = mean(x, na.rm = TRUE),
      sd = sd(x, na.rm = TRUE),
      median = median(x, na.rm = TRUE),
      min = min(x, na.rm = TRUE),
      max = max(x, na.rm = TRUE)
    )
  )
)

cat("\nGender by condition:\n")
print(table(
  cirrhosis_metadata_adult$gender,
  cirrhosis_metadata_adult$study_condition,
  useNA = "ifany"
))

cat("\nAntibiotic use by condition:\n")
print(table(
  cirrhosis_metadata_adult$antibiotics_current_use,
  cirrhosis_metadata_adult$study_condition,
  useNA = "ifany"
))

cat("\nMissing age by condition:\n")
print(table(
  cirrhosis_metadata_adult$study_condition,
  is.na(cirrhosis_metadata_adult$age)
))



# ==========================================
# CIRRHOSIS: ABUNDANCE QUALITY CONTROL
# ==========================================

cat("Original adult dimensions:\n")
print(dim(cirrhosis_all_adult))

cat("\nDuplicate taxa IDs:\n")
print(sum(duplicated(rownames(cirrhosis_all_adult))))

cat("\nDuplicate sample IDs:\n")
print(sum(duplicated(colnames(cirrhosis_all_adult))))

cat("\nMissing values:\n")
print(sum(is.na(cirrhosis_all_adult)))

cat("\nNegative values:\n")
print(sum(cirrhosis_all_adult < 0, na.rm = TRUE))

cat("\nZero values:\n")
print(sum(cirrhosis_all_adult == 0, na.rm = TRUE))

# Sample totals
cirrhosis_sample_totals <- colSums(cirrhosis_all_adult)

cat("\nSample total summary:\n")
print(summary(cirrhosis_sample_totals))

cat("\nSamples below 95%:\n")
print(sum(cirrhosis_sample_totals < 95))

cat("\nSamples above 105%:\n")
print(sum(cirrhosis_sample_totals > 105))

# Taxon prevalence
cirrhosis_prevalence <- rowSums(cirrhosis_all_adult > 0)

cirrhosis_prevalence_summary <- data.frame(
  Prevalence_Category = c(
    "Absent",
    "1-5 samples",
    "6-25 samples",
    "26-50 samples",
    "More than 50 samples"
  ),
  Taxa_Count = c(
    sum(cirrhosis_prevalence == 0),
    sum(cirrhosis_prevalence >= 1 & cirrhosis_prevalence <= 5),
    sum(cirrhosis_prevalence >= 6 & cirrhosis_prevalence <= 25),
    sum(cirrhosis_prevalence >= 26 & cirrhosis_prevalence <= 50),
    sum(cirrhosis_prevalence > 50)
  )
)

cat("\nPrevalence summary:\n")
print(cirrhosis_prevalence_summary)

# Remove entirely absent taxa only
cirrhosis_all_adult_filtered <- cirrhosis_all_adult[
  cirrhosis_prevalence > 0,
  ,
  drop = FALSE
]

cat("\nFiltered dimensions:\n")
print(dim(cirrhosis_all_adult_filtered))




# ==========================================
# CIRRHOSIS: CONVERT AND REPEAT QC
# ==========================================

cirrhosis_all_adult <- as.matrix(cirrhosis_all_adult)
storage.mode(cirrhosis_all_adult) <- "numeric"

cat("Object class:\n")
print(class(cirrhosis_all_adult))

cat("\nDimensions:\n")
print(dim(cirrhosis_all_adult))

cat("\nNegative values:\n")
print(sum(cirrhosis_all_adult < 0, na.rm = TRUE))

cat("\nZero values:\n")
print(sum(cirrhosis_all_adult == 0, na.rm = TRUE))

# Sample totals
cirrhosis_sample_totals <- colSums(cirrhosis_all_adult)

cat("\nSample total summary:\n")
print(summary(cirrhosis_sample_totals))

cat("\nSamples below 95%:\n")
print(sum(cirrhosis_sample_totals < 95))

cat("\nSamples above 105%:\n")
print(sum(cirrhosis_sample_totals > 105))

# Taxon prevalence
cirrhosis_prevalence <- rowSums(cirrhosis_all_adult > 0)

cirrhosis_prevalence_summary <- data.frame(
  Prevalence_Category = c(
    "Absent",
    "1-5 samples",
    "6-25 samples",
    "26-50 samples",
    "More than 50 samples"
  ),
  Taxa_Count = c(
    sum(cirrhosis_prevalence == 0),
    sum(cirrhosis_prevalence >= 1 & cirrhosis_prevalence <= 5),
    sum(cirrhosis_prevalence >= 6 & cirrhosis_prevalence <= 25),
    sum(cirrhosis_prevalence >= 26 & cirrhosis_prevalence <= 50),
    sum(cirrhosis_prevalence > 50)
  )
)

cat("\nPrevalence summary:\n")
print(cirrhosis_prevalence_summary)

# Remove entirely absent taxa only
cirrhosis_all_adult_filtered <- cirrhosis_all_adult[
  cirrhosis_prevalence > 0,
  ,
  drop = FALSE
]

cat("\nFiltered dimensions:\n")
print(dim(cirrhosis_all_adult_filtered))




# ==========================================
# CIRRHOSIS: IDENTIFY S4 OBJECT STRUCTURE
# ==========================================

cat("Class:\n")
print(class(cirrhosis_all_adult))

cat("\nAvailable slots:\n")
print(slotNames(cirrhosis_all_adult))

cat("\nObject structure:\n")
str(cirrhosis_all_adult, max.level = 2)

cat("\nAvailable dimensions:\n")
print(dim(cirrhosis_all_adult))



# ==========================================
# CIRRHOSIS: EXTRACT ABUNDANCE ASSAY
# ==========================================

cirrhosis_all_adult <- as.matrix(
  SummarizedExperiment::assay(cirrhosis_all_adult, 1)
)

cat("Class:\n")
print(class(cirrhosis_all_adult))

cat("\nDimensions:\n")
print(dim(cirrhosis_all_adult))

cat("\nNegative values:\n")
print(sum(cirrhosis_all_adult < 0, na.rm = TRUE))

cat("\nZero values:\n")
print(sum(cirrhosis_all_adult == 0, na.rm = TRUE))

# Sample totals
cirrhosis_sample_totals <- colSums(cirrhosis_all_adult)

cat("\nSample total summary:\n")
print(summary(cirrhosis_sample_totals))

cat("\nSamples below 95%:\n")
print(sum(cirrhosis_sample_totals < 95))

cat("\nSamples above 105%:\n")
print(sum(cirrhosis_sample_totals > 105))

# Taxon prevalence
cirrhosis_prevalence <- rowSums(cirrhosis_all_adult > 0)

cirrhosis_prevalence_summary <- data.frame(
  Prevalence_Category = c(
    "Absent",
    "1-5 samples",
    "6-25 samples",
    "26-50 samples",
    "More than 50 samples"
  ),
  Taxa_Count = c(
    sum(cirrhosis_prevalence == 0),
    sum(cirrhosis_prevalence >= 1 & cirrhosis_prevalence <= 5),
    sum(cirrhosis_prevalence >= 6 & cirrhosis_prevalence <= 25),
    sum(cirrhosis_prevalence >= 26 & cirrhosis_prevalence <= 50),
    sum(cirrhosis_prevalence > 50)
  )
)

cat("\nPrevalence summary:\n")
print(cirrhosis_prevalence_summary)

# Remove entirely absent taxa only
cirrhosis_all_adult_filtered <- cirrhosis_all_adult[
  cirrhosis_prevalence > 0,
  ,
  drop = FALSE
]

cat("\nFiltered dimensions:\n")
print(dim(cirrhosis_all_adult_filtered))






# ==========================================
# CIRRHOSIS: ZERO REPLACEMENT AND CLR
# ==========================================

# Primary replacement: half the smallest positive value
cirrhosis_replaced <- cirrhosis_all_adult_filtered

for (j in seq_len(ncol(cirrhosis_replaced))) {
  
  x <- cirrhosis_all_adult_filtered[, j]
  zero_idx <- x == 0
  positive_idx <- x > 0
  
  delta <- min(x[positive_idx]) / 2
  original_total <- sum(x)
  
  cirrhosis_replaced[zero_idx, j] <- delta
  
  adjusted_positive_total <- original_total -
    sum(zero_idx) * delta
  
  cirrhosis_replaced[positive_idx, j] <-
    x[positive_idx] *
    adjusted_positive_total / sum(x[positive_idx])
}

# Alternative replacement: quarter the smallest positive value
cirrhosis_replaced_alt <- cirrhosis_all_adult_filtered

for (j in seq_len(ncol(cirrhosis_replaced_alt))) {
  
  x <- cirrhosis_all_adult_filtered[, j]
  zero_idx <- x == 0
  positive_idx <- x > 0
  
  delta <- min(x[positive_idx]) / 4
  original_total <- sum(x)
  
  cirrhosis_replaced_alt[zero_idx, j] <- delta
  
  adjusted_positive_total <- original_total -
    sum(zero_idx) * delta
  
  cirrhosis_replaced_alt[positive_idx, j] <-
    x[positive_idx] *
    adjusted_positive_total / sum(x[positive_idx])
}

# CLR transformation
cirrhosis_clr <- log(cirrhosis_replaced) -
  matrix(
    colMeans(log(cirrhosis_replaced)),
    nrow = nrow(cirrhosis_replaced),
    ncol = ncol(cirrhosis_replaced),
    byrow = TRUE
  )

cirrhosis_clr_alt <- log(cirrhosis_replaced_alt) -
  matrix(
    colMeans(log(cirrhosis_replaced_alt)),
    nrow = nrow(cirrhosis_replaced_alt),
    ncol = ncol(cirrhosis_replaced_alt),
    byrow = TRUE
  )

cat("Primary CLR dimensions:\n")
print(dim(cirrhosis_clr))

cat("\nAlternative CLR dimensions:\n")
print(dim(cirrhosis_clr_alt))

cat("\nPrimary replacement: remaining zeros:\n")
print(sum(cirrhosis_replaced == 0))

cat("\nPrimary replacement: remaining non-finite values:\n")
print(sum(!is.finite(cirrhosis_clr)))

cat("\nAlternative replacement: remaining non-finite values:\n")
print(sum(!is.finite(cirrhosis_clr_alt)))

cat("\nMaximum absolute CLR column sum:\n")
print(max(abs(colSums(cirrhosis_clr))))

cat("\nPrimary replacement sample totals:\n")
print(summary(colSums(cirrhosis_replaced)))

cat("\nAlternative replacement sample totals:\n")
print(summary(colSums(cirrhosis_replaced_alt)))







# ==========================================
# CIRRHOSIS: UNADJUSTED CASE-CONTROL ANALYSIS
# ==========================================

# Align metadata with abundance matrix
cirrhosis_metadata_adult <- cirrhosis_metadata_adult[
  match(colnames(cirrhosis_clr),
        cirrhosis_metadata_adult$sample_id),
]

stopifnot(
  all(cirrhosis_metadata_adult$sample_id ==
        colnames(cirrhosis_clr))
)

cirrhosis_cases <- which(
  cirrhosis_metadata_adult$study_condition == "cirrhosis"
)

cirrhosis_controls <- which(
  cirrhosis_metadata_adult$study_condition == "control"
)

n_cases <- length(cirrhosis_cases)
n_controls <- length(cirrhosis_controls)

cirrhosis_results <- data.frame(
  Taxon = rownames(cirrhosis_clr),
  Mean_Cirrhosis = NA_real_,
  Mean_Control = NA_real_,
  Hedges_g = NA_real_,
  SE = NA_real_,
  CI_Lower = NA_real_,
  CI_Upper = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(cirrhosis_clr))) {
  
  x <- cirrhosis_clr[i, cirrhosis_cases]
  y <- cirrhosis_clr[i, cirrhosis_controls]
  
  mean_x <- mean(x)
  mean_y <- mean(y)
  
  sd_x <- sd(x)
  sd_y <- sd(y)
  
  df <- n_cases + n_controls - 2
  
  pooled_sd <- sqrt(
    ((n_cases - 1) * sd_x^2 +
       (n_controls - 1) * sd_y^2) / df
  )
  
  d <- (mean_x - mean_y) / pooled_sd
  
  J <- 1 - (3 / (4 * df - 1))
  g <- J * d
  
  se_g <- sqrt(
    (n_cases + n_controls) /
      (n_cases * n_controls) +
      (g^2 / (2 * df))
  )
  
  test <- t.test(x, y, var.equal = FALSE)
  
  cirrhosis_results$Mean_Cirrhosis[i] <- mean_x
  cirrhosis_results$Mean_Control[i] <- mean_y
  cirrhosis_results$Hedges_g[i] <- g
  cirrhosis_results$SE[i] <- se_g
  cirrhosis_results$CI_Lower[i] <- g - 1.96 * se_g
  cirrhosis_results$CI_Upper[i] <- g + 1.96 * se_g
  cirrhosis_results$P_value[i] <- test$p.value
}

cirrhosis_results$FDR <- p.adjust(
  cirrhosis_results$P_value,
  method = "BH"
)

cat("Cases:", n_cases, "\n")
cat("Controls:", n_controls, "\n")
cat("Taxa tested:", nrow(cirrhosis_results), "\n")

cat("\nFDR < 0.05:\n")
print(sum(cirrhosis_results$FDR < 0.05))

cat("\nPositive effects:\n")
print(sum(cirrhosis_results$Hedges_g > 0))

cat("\nNegative effects:\n")
print(sum(cirrhosis_results$Hedges_g < 0))

cat("\nTop 15 taxa by FDR:\n")
print(
  head(
    cirrhosis_results[
      order(cirrhosis_results$FDR),
    ],
    15
  )
)






# ==========================================
# CIRRHOSIS: AGE- AND GENDER-ADJUSTED ANALYSIS
# ==========================================

# Prepare metadata in exact abundance-matrix order
cirrhosis_model_data <- cirrhosis_metadata_adult[
  match(colnames(cirrhosis_clr),
        cirrhosis_metadata_adult$sample_id),
]

cirrhosis_model_data$study_condition <- factor(
  cirrhosis_model_data$study_condition,
  levels = c("control", "cirrhosis")
)

cirrhosis_model_data$gender <- factor(
  cirrhosis_model_data$gender
)

# Confirm complete cases
cirrhosis_complete <- complete.cases(
  cirrhosis_model_data[, c(
    "study_condition", "age", "gender"
  )]
)

cat("Complete cases:\n")
print(sum(cirrhosis_complete))

cat("\nComplete-case group counts:\n")
print(table(
  cirrhosis_model_data$study_condition[cirrhosis_complete]
))

cat("\nGender levels:\n")
print(levels(cirrhosis_model_data$gender))

# Fit adjusted model for each taxon
cirrhosis_adjusted_results <- data.frame(
  Taxon = rownames(cirrhosis_clr),
  Adjusted_Coefficient = NA_real_,
  SE = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(cirrhosis_clr))) {
  
  model_data <- data.frame(
    CLR = as.numeric(cirrhosis_clr[i, ]),
    cirrhosis_model_data
  )
  
  model_data <- model_data[cirrhosis_complete, ]
  
  fit <- lm(
    CLR ~ study_condition + age + gender,
    data = model_data
  )
  
  coef_table <- summary(fit)$coefficients
  term <- "study_conditioncirrhosis"
  
  cirrhosis_adjusted_results$Adjusted_Coefficient[i] <-
    coef_table[term, "Estimate"]
  
  cirrhosis_adjusted_results$SE[i] <-
    coef_table[term, "Std. Error"]
  
  cirrhosis_adjusted_results$P_value[i] <-
    coef_table[term, "Pr(>|t|)"]
}

cirrhosis_adjusted_results$FDR <- p.adjust(
  cirrhosis_adjusted_results$P_value,
  method = "BH"
)

cat("\nTaxa tested:\n")
print(nrow(cirrhosis_adjusted_results))

cat("\nAdjusted FDR < 0.05:\n")
print(sum(cirrhosis_adjusted_results$FDR < 0.05))

cat("\nPositive adjusted effects:\n")
print(sum(
  cirrhosis_adjusted_results$Adjusted_Coefficient > 0
))

cat("\nNegative adjusted effects:\n")
print(sum(
  cirrhosis_adjusted_results$Adjusted_Coefficient < 0
))

cat("\nTop 15 adjusted associations:\n")
print(
  head(
    cirrhosis_adjusted_results[
      order(cirrhosis_adjusted_results$FDR),
    ],
    15
  )
)



# ==========================================
# CIRRHOSIS: UNADJUSTED VS ADJUSTED
# ==========================================

cirrhosis_comparison <- merge(
  cirrhosis_results[, c(
    "Taxon", "Hedges_g", "FDR"
  )],
  cirrhosis_adjusted_results[, c(
    "Taxon", "Adjusted_Coefficient", "FDR"
  )],
  by = "Taxon",
  suffixes = c("_unadjusted", "_adjusted")
)

# Significance comparison
unadj_sig <- cirrhosis_comparison$FDR_unadjusted < 0.05
adj_sig <- cirrhosis_comparison$FDR_adjusted < 0.05

cat("Taxa tested in both:\n")
print(nrow(cirrhosis_comparison))

cat("\nUnadjusted significant:\n")
print(sum(unadj_sig))

cat("\nAdjusted significant:\n")
print(sum(adj_sig))

cat("\nSignificant in both:\n")
print(sum(unadj_sig & adj_sig))

cat("\nOnly unadjusted significant:\n")
print(sum(unadj_sig & !adj_sig))

cat("\nOnly adjusted significant:\n")
print(sum(!unadj_sig & adj_sig))

# Direction comparison
same_direction <- sign(
  cirrhosis_comparison$Hedges_g
) == sign(
  cirrhosis_comparison$Adjusted_Coefficient
)

cat("\nSame effect direction:\n")
print(sum(same_direction, na.rm = TRUE))

cat("\nDirection agreement percentage:\n")
print(mean(same_direction, na.rm = TRUE) * 100)

cat("\nCorrelation between effect estimates:\n")
print(cor(
  cirrhosis_comparison$Hedges_g,
  cirrhosis_comparison$Adjusted_Coefficient,
  method = "spearman",
  use = "complete.obs"
))

# Save comparison
write.csv(
  cirrhosis_comparison,
  "D:/FYP_clean_data/Cirrhosis_Unadjusted_vs_Adjusted.csv",
  row.names = FALSE
)






# ==========================================
# CIRRHOSIS: ALTERNATIVE ZERO REPLACEMENT
# ==========================================

cirrhosis_results_alt <- data.frame(
  Taxon = rownames(cirrhosis_clr_alt),
  Hedges_g = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(cirrhosis_clr_alt))) {
  
  case_values <- as.numeric(
    cirrhosis_clr_alt[
      i,
      cirrhosis_model_data$study_condition == "cirrhosis"
    ]
  )
  
  control_values <- as.numeric(
    cirrhosis_clr_alt[
      i,
      cirrhosis_model_data$study_condition == "control"
    ]
  )
  
  n1 <- length(case_values)
  n0 <- length(control_values)
  
  pooled_sd <- sqrt(
    ((n1 - 1) * var(case_values) +
       (n0 - 1) * var(control_values)) /
      (n1 + n0 - 2)
  )
  
  d <- (mean(case_values) - mean(control_values)) /
    pooled_sd
  
  J <- 1 - (3 / (4 * (n1 + n0) - 9))
  
  cirrhosis_results_alt$Hedges_g[i] <- J * d
  
  cirrhosis_results_alt$P_value[i] <- t.test(
    case_values,
    control_values
  )$p.value
}

cirrhosis_results_alt$FDR <- p.adjust(
  cirrhosis_results_alt$P_value,
  method = "BH"
)

# Compare primary and alternative replacement
cirrhosis_sensitivity <- merge(
  cirrhosis_results[, c("Taxon", "Hedges_g", "FDR")],
  cirrhosis_results_alt[, c("Taxon", "Hedges_g", "FDR")],
  by = "Taxon",
  suffixes = c("_primary", "_alt")
)

same_direction_alt <- sign(
  cirrhosis_sensitivity$Hedges_g_primary
) == sign(
  cirrhosis_sensitivity$Hedges_g_alt
)

primary_sig <- cirrhosis_sensitivity$FDR_primary < 0.05
alt_sig <- cirrhosis_sensitivity$FDR_alt < 0.05

cat("Taxa tested:\n")
print(nrow(cirrhosis_sensitivity))

cat("\nPrimary significant:\n")
print(sum(primary_sig))

cat("\nAlternative significant:\n")
print(sum(alt_sig))

cat("\nSignificant in both:\n")
print(sum(primary_sig & alt_sig))

cat("\nPrimary only:\n")
print(sum(primary_sig & !alt_sig))

cat("\nAlternative only:\n")
print(sum(!primary_sig & alt_sig))

cat("\nSame effect direction:\n")
print(sum(same_direction_alt, na.rm = TRUE))

cat("\nDirection agreement percentage:\n")
print(mean(same_direction_alt, na.rm = TRUE) * 100)

cat("\nHedges' g correlation:\n")
print(cor(
  cirrhosis_sensitivity$Hedges_g_primary,
  cirrhosis_sensitivity$Hedges_g_alt,
  method = "spearman",
  use = "complete.obs"
))




# ==========================================
# CIRRHOSIS: ADJUSTED ZERO-REPLACEMENT SENSITIVITY
# ==========================================

cirrhosis_adjusted_alt <- data.frame(
  Taxon = rownames(cirrhosis_clr_alt),
  Adjusted_Coefficient_alt = NA_real_,
  P_value_alt = NA_real_
)

for (i in seq_len(nrow(cirrhosis_clr_alt))) {
  
  model_data <- data.frame(
    CLR = as.numeric(cirrhosis_clr_alt[i, ]),
    cirrhosis_model_data
  )
  
  model_data <- model_data[cirrhosis_complete, ]
  
  fit <- lm(
    CLR ~ study_condition + age + gender,
    data = model_data
  )
  
  coef_table <- summary(fit)$coefficients
  
  cirrhosis_adjusted_alt$Adjusted_Coefficient_alt[i] <-
    coef_table["study_conditioncirrhosis", "Estimate"]
  
  cirrhosis_adjusted_alt$P_value_alt[i] <-
    coef_table["study_conditioncirrhosis", "Pr(>|t|)"]
}

cirrhosis_adjusted_alt$FDR_alt <- p.adjust(
  cirrhosis_adjusted_alt$P_value_alt,
  method = "BH"
)

# Compare primary and alternative adjusted results
cirrhosis_adjusted_sensitivity <- merge(
  cirrhosis_adjusted_results[, c(
    "Taxon", "Adjusted_Coefficient", "FDR"
  )],
  cirrhosis_adjusted_alt,
  by = "Taxon"
)

primary_sig <- cirrhosis_adjusted_sensitivity$FDR < 0.05
alt_sig <- cirrhosis_adjusted_sensitivity$FDR_alt < 0.05

same_direction <- sign(
  cirrhosis_adjusted_sensitivity$Adjusted_Coefficient
) == sign(
  cirrhosis_adjusted_sensitivity$Adjusted_Coefficient_alt
)

cat("Taxa tested:\n")
print(nrow(cirrhosis_adjusted_sensitivity))

cat("\nPrimary adjusted significant:\n")
print(sum(primary_sig))

cat("\nAlternative adjusted significant:\n")
print(sum(alt_sig))

cat("\nSignificant in both:\n")
print(sum(primary_sig & alt_sig))

cat("\nPrimary only:\n")
print(sum(primary_sig & !alt_sig))

cat("\nAlternative only:\n")
print(sum(!primary_sig & alt_sig))

cat("\nSame effect direction:\n")
print(sum(same_direction, na.rm = TRUE))

cat("\nDirection agreement percentage:\n")
print(mean(same_direction, na.rm = TRUE) * 100)

cat("\nSpearman correlation:\n")
print(cor(
  cirrhosis_adjusted_sensitivity$Adjusted_Coefficient,
  cirrhosis_adjusted_sensitivity$Adjusted_Coefficient_alt,
  method = "spearman",
  use = "complete.obs"
))



# ==========================================
# CIRRHOSIS: SAVE FINAL ANALYSIS OUTPUTS
# ==========================================

dir.create(
  "D:/Cirrhosis_inspection",
  showWarnings = FALSE
)

# Save primary unadjusted results
write.csv(
  cirrhosis_results,
  "D:/Cirrhosis_inspection/Cirrhosis_Unadjusted_Results.csv",
  row.names = FALSE
)

# Save adjusted results
write.csv(
  cirrhosis_adjusted_results,
  "D:/Cirrhosis_inspection/Cirrhosis_Adjusted_Results.csv",
  row.names = FALSE
)

# Save unadjusted sensitivity results
write.csv(
  cirrhosis_sensitivity,
  "D:/Cirrhosis_inspection/Cirrhosis_Unadjusted_Zero_Replacement_Sensitivity.csv",
  row.names = FALSE
)

# Save adjusted sensitivity results
write.csv(
  cirrhosis_adjusted_sensitivity,
  "D:/Cirrhosis_inspection/Cirrhosis_Adjusted_Zero_Replacement_Sensitivity.csv",
  row.names = FALSE
)

# Save adjusted vs unadjusted comparison
write.csv(
  cirrhosis_comparison,
  "D:/Cirrhosis_inspection/Cirrhosis_Unadjusted_vs_Adjusted.csv",
  row.names = FALSE
)

cat("Saved files:\n")
print(
  list.files(
    "D:/Cirrhosis_inspection",
    full.names = TRUE
  )
)



# ==========================================
# CIRRHOSIS: FINAL SUMMARY AND REPORT
# ==========================================

cirrhosis_summary <- data.frame(
  Study = "QinN_2014",
  Disease = "Cirrhosis",
  Original_Samples = 237,
  Adult_Senior_Samples = 236,
  Cirrhosis_Cases = 122,
  Controls = 114,
  Unique_Subjects = 236,
  Stool_Samples = 236,
  Sequencing_Platform = "IlluminaHiSeq",
  Taxa_Tested = 645,
  Unadjusted_Significant = sum(
    cirrhosis_results$FDR < 0.05
  ),
  Adjusted_Significant = sum(
    cirrhosis_adjusted_results$FDR < 0.05
  ),
  Unadjusted_And_Adjusted_Shared = sum(
    cirrhosis_comparison$FDR_unadjusted < 0.05 &
      cirrhosis_comparison$FDR_adjusted < 0.05
  ),
  Unadjusted_Alternative_Significant = sum(
    cirrhosis_sensitivity$FDR_alt < 0.05
  ),
  Adjusted_Alternative_Significant = sum(
    cirrhosis_adjusted_sensitivity$FDR_alt < 0.05
  ),
  Unadjusted_Replacement_Direction_Agreement =
    641 / 645 * 100,
  Adjusted_Replacement_Direction_Agreement =
    639 / 645 * 100,
  Unadjusted_Replacement_Spearman = 0.9994682,
  Adjusted_Replacement_Spearman = 0.9996368,
  Unadjusted_Adjusted_Direction_Agreement =
    608 / 645 * 100,
  Unadjusted_Adjusted_Spearman = 0.9482613
)

write.csv(
  cirrhosis_summary,
  "D:/Cirrhosis_inspection/Cirrhosis_Final_Summary.csv",
  row.names = FALSE
)

report_lines <- c(
  "CIRRHOSIS COHORT ANALYSIS REPORT",
  "================================",
  "",
  "Dataset: QinN_2014",
  "Disease: Cirrhosis",
  "",
  "COHORT",
  "------",
  "Original samples: 237",
  "Adult/senior samples retained: 236",
  "Cirrhosis cases: 122",
  "Controls: 114",
  "Unique subjects: 236",
  "Sample type: Stool",
  "Sequencing platform: IlluminaHiSeq",
  "",
  "PREPROCESSING AND QC",
  "--------------------",
  "645 taxa retained; no entirely absent taxa.",
  "No duplicate taxa or sample IDs.",
  "No missing or negative abundance values.",
  "All sample totals within 95-105.",
  "Custom multiplicative zero replacement used.",
  "CLR transformation applied.",
  "",
  "PRIMARY RESULTS",
  "---------------",
  paste("Taxa tested:", nrow(cirrhosis_results)),
  paste("Unadjusted FDR < 0.05:",
        sum(cirrhosis_results$FDR < 0.05)),
  paste("Age/gender-adjusted FDR < 0.05:",
        sum(cirrhosis_adjusted_results$FDR < 0.05)),
  paste("Significant in both:",
        sum(unadj_sig & adj_sig)),
  "",
  "ADJUSTMENT COMPARISON",
  "---------------------",
  "Same direction: 608/645 (94.26%).",
  "Spearman correlation: 0.9483.",
  "",
  "ZERO-REPLACEMENT SENSITIVITY",
  "----------------------------",
  "Unadjusted:",
  "Primary significant: 267",
  "Alternative significant: 271",
  "Significant in both: 265",
  "Same direction: 641/645 (99.38%).",
  "Spearman correlation: 0.99947.",
  "",
  "Adjusted:",
  "Primary significant: 267",
  "Alternative significant: 265",
  "Significant in both: 261",
  "Same direction: 639/645 (99.07%).",
  "Spearman correlation: 0.99964.",
  "",
  "LIMITATIONS",
  "-----------",
  "Single cirrhosis cohort; no independent cirrhosis replication.",
  "Cases include participants with recorded comorbid disease labels.",
  "Associations are adjusted for age and gender, but residual",
  "confounding and cohort-specific effects may remain.",
  "Results do not establish disease specificity or causality.",
  "No pooled meta-analysis or specificity score calculated yet."
)

writeLines(
  report_lines,
  "D:/Cirrhosis_inspection/Cirrhosis_Analysis_Report.txt"
)

cat("Final summary and report saved.\n")
print(
  list.files(
    "D:/Cirrhosis_inspection",
    full.names = TRUE
  )
)




# ==========================================
# NEXT COHORT: FATTY LIVER (LOOMBA R 2017)
# ==========================================

list.files(
  "D:/FYP_clean_data",
  pattern = "Loomba",
  full.names = TRUE,
  ignore.case = TRUE
)





# ==========================================
# FATTY LIVER: LOAD AND INSPECT DATA
# ==========================================

loomba_all <- readRDS(
  "D:/FYP_clean_data/LoombaR_2017_relative_abundance.rds"
)

cat("Object class:\n")
print(class(loomba_all))

cat("\nDimensions:\n")
print(dim(loomba_all))

cat("\nObject structure:\n")
str(loomba_all, max.level = 2)




# ==========================================
# FATTY LIVER: INSPECT EMBEDDED METADATA
# ==========================================

loomba_metadata <- as.data.frame(
  SummarizedExperiment::colData(loomba_all)
)

cat("Metadata dimensions:\n")
print(dim(loomba_metadata))

cat("\nMetadata columns:\n")
print(colnames(loomba_metadata))

cat("\nFirst six metadata rows:\n")
print(head(loomba_metadata))

cat("\nStudy condition:\n")
print(table(
  loomba_metadata$study_condition,
  useNA = "ifany"
))

cat("\nDisease labels:\n")
print(table(
  loomba_metadata$disease,
  useNA = "ifany"
))







# ==========================================
# FATTY LIVER: VALIDATE ELIGIBLE SAMPLES
# ==========================================

cat("Age categories:\n")
print(table(loomba_metadata$age_category, useNA = "ifany"))

cat("\nBody sites:\n")
print(table(loomba_metadata$body_site, useNA = "ifany"))

cat("\nSequencing platforms:\n")
print(table(loomba_metadata$sequencing_platform, useNA = "ifany"))

cat("\nUnique subjects:\n")
print(length(unique(loomba_metadata$subject_id)))

cat("\nRepeated subjects:\n")
print(sum(duplicated(loomba_metadata$subject_id)))

cat("\nMissing subject IDs:\n")
print(sum(is.na(loomba_metadata$subject_id)))

cat("\nSample ID alignment:\n")
print(identical(
  colnames(SummarizedExperiment::assay(loomba_all, 1)),
  rownames(loomba_metadata)
))

cat("\nFatty liver/control age categories:\n")
print(table(
  loomba_metadata$study_condition[
    loomba_metadata$study_condition %in% c("fatty_liver", "control")
  ],
  loomba_metadata$age_category[
    loomba_metadata$study_condition %in% c("fatty_liver", "control")
  ],
  useNA = "ifany"
))







# ==========================================
# FATTY LIVER: ADULT COHORT + ABUNDANCE QC
# ==========================================

eligible_ids <- rownames(loomba_metadata)[
  loomba_metadata$age_category == "adult" &
    loomba_metadata$study_condition %in% c("fatty_liver", "control")
]

loomba_adult_metadata <- loomba_metadata[eligible_ids, ]

loomba_adult <- SummarizedExperiment::assay(
  loomba_all, 1
)[, eligible_ids, drop = FALSE]

cat("Eligible dimensions:\n")
print(dim(loomba_adult))

cat("\nGroup counts:\n")
print(table(loomba_adult_metadata$study_condition))

cat("\nUnique taxa:\n")
print(length(unique(rownames(loomba_adult))))

cat("\nDuplicate taxa IDs:\n")
print(sum(duplicated(rownames(loomba_adult))))

cat("\nDuplicate sample IDs:\n")
print(sum(duplicated(colnames(loomba_adult))))

cat("\nMissing values:\n")
print(sum(is.na(loomba_adult)))

cat("\nNegative values:\n")
print(sum(loomba_adult < 0, na.rm = TRUE))

cat("\nZero values:\n")
print(sum(loomba_adult == 0, na.rm = TRUE))

cat("\nSample total summary:\n")
print(summary(colSums(loomba_adult, na.rm = TRUE)))

cat("\nSamples outside 95-105 total:\n")
print(sum(
  colSums(loomba_adult, na.rm = TRUE) < 95 |
    colSums(loomba_adult, na.rm = TRUE) > 105
))



# ==========================================
# FATTY LIVER: TAXON PREVALENCE
# ==========================================

loomba_prevalence <- rowSums(loomba_adult > 0)

cat("Prevalence categories:\n")
print(table(cut(
  loomba_prevalence,
  breaks = c(-1, 0, 5, 25, 50, 72),
  labels = c("Absent", "1-5", "6-25", "26-50", ">50")
)))

cat("\nCompletely absent taxa:\n")
print(sum(loomba_prevalence == 0))

cat("\nTaxa present in at least one sample:\n")
print(sum(loomba_prevalence > 0))

cat("\nPrevalence summary:\n")
print(summary(loomba_prevalence))

# Remove only completely absent taxa
loomba_adult_filtered <- loomba_adult[
  loomba_prevalence > 0,
  ,
  drop = FALSE
]

cat("\nFiltered dimensions:\n")
print(dim(loomba_adult_filtered))




# ==========================================
# FATTY LIVER: ZERO REPLACEMENT + CLR
# ==========================================

replace_zeros <- function(mat, fraction) {
  result <- mat
  
  for (j in seq_len(ncol(mat))) {
    x <- mat[, j]
    zero_idx <- which(x == 0)
    positive_idx <- which(x > 0)
    
    if (length(zero_idx) > 0) {
      delta <- min(x[positive_idx]) * fraction
      original_total <- sum(x)
      
      result[zero_idx, j] <- delta
      
      positive_total <- sum(result[positive_idx, j])
      result[positive_idx, j] <-
        result[positive_idx, j] *
        (original_total - length(zero_idx) * delta) /
        positive_total
    }
  }
  
  result
}

# Primary replacement: half minimum positive
loomba_replaced <- replace_zeros(
  loomba_adult_filtered, 0.5
)

# Alternative replacement: quarter minimum positive
loomba_replaced_alt <- replace_zeros(
  loomba_adult_filtered, 0.25
)

# CLR transformation
clr_transform <- function(mat) {
  log_mat <- log(mat)
  sweep(log_mat, 2, colMeans(log_mat), FUN = "-")
}

loomba_clr <- clr_transform(loomba_replaced)
loomba_clr_alt <- clr_transform(loomba_replaced_alt)

cat("Primary CLR dimensions:\n")
print(dim(loomba_clr))

cat("\nAlternative CLR dimensions:\n")
print(dim(loomba_clr_alt))

cat("\nPrimary non-finite values:\n")
print(sum(!is.finite(loomba_clr)))

cat("\nAlternative non-finite values:\n")
print(sum(!is.finite(loomba_clr_alt)))

cat("\nPrimary CLR column-sum range:\n")
print(range(colSums(loomba_clr)))

cat("\nAlternative CLR column-sum range:\n")
print(range(colSums(loomba_clr_alt)))

cat("\nMaximum sample-total difference after replacement:\n")
print(max(abs(
  colSums(loomba_replaced) -
    colSums(loomba_adult_filtered)
)))




# ==========================================
# FATTY LIVER: UNADJUSTED ASSOCIATIONS
# ==========================================

case_ids <- loomba_adult_metadata$study_condition == "fatty_liver"
control_ids <- loomba_adult_metadata$study_condition == "control"

calculate_effects <- function(clr_mat, metadata) {
  
  case_idx <- metadata$study_condition == "fatty_liver"
  control_idx <- metadata$study_condition == "control"
  
  results <- lapply(seq_len(nrow(clr_mat)), function(i) {
    
    x <- as.numeric(clr_mat[i, case_idx])
    y <- as.numeric(clr_mat[i, control_idx])
    
    n1 <- length(x)
    n0 <- length(y)
    
    pooled_sd <- sqrt(
      ((n1 - 1) * var(x) + (n0 - 1) * var(y)) /
        (n1 + n0 - 2)
    )
    
    d <- (mean(x) - mean(y)) / pooled_sd
    
    # Hedges correction
    J <- 1 - 3 / (4 * (n1 + n0) - 9)
    g <- J * d
    
    se_g <- sqrt(
      (n1 + n0) / (n1 * n0) +
        (g^2 / (2 * (n1 + n0 - 2)))
    )
    
    test <- t.test(x, y)
    
    data.frame(
      Taxon = rownames(clr_mat)[i],
      Case_Mean = mean(x),
      Control_Mean = mean(y),
      Hedges_g = g,
      SE = se_g,
      CI_Lower = g - 1.96 * se_g,
      CI_Upper = g + 1.96 * se_g,
      P_value = test$p.value
    )
  })
  
  results <- do.call(rbind, results)
  results$FDR <- p.adjust(results$P_value, method = "BH")
  results <- results[order(results$FDR), ]
  
  rownames(results) <- NULL
  results
}

loomba_results <- calculate_effects(
  loomba_clr,
  loomba_adult_metadata
)

cat("Taxa tested:\n")
print(nrow(loomba_results))

cat("\nFDR significant (less than 0.05):\n")
print(sum(loomba_results$FDR < 0.05))

cat("\nPositive effects:\n")
print(sum(loomba_results$Hedges_g > 0))

cat("\nNegative effects:\n")
print(sum(loomba_results$Hedges_g < 0))

cat("\nTop 15 associations:\n")
print(head(loomba_results, 15))



# ==========================================
# FATTY LIVER: ZERO-REPLACEMENT SENSITIVITY
# ==========================================

loomba_results_alt <- calculate_effects(
  loomba_clr_alt,
  loomba_adult_metadata
)

# Compare primary and alternative results
loomba_sensitivity <- merge(
  loomba_results[, c("Taxon", "Hedges_g", "FDR")],
  loomba_results_alt[, c("Taxon", "Hedges_g", "FDR")],
  by = "Taxon",
  suffixes = c("_primary", "_alt")
)

cat("Primary significant taxa:\n")
print(sum(loomba_sensitivity$FDR_primary < 0.05))

cat("\nAlternative significant taxa:\n")
print(sum(loomba_sensitivity$FDR_alt < 0.05))

cat("\nSignificant in both:\n")
print(sum(
  loomba_sensitivity$FDR_primary < 0.05 &
    loomba_sensitivity$FDR_alt < 0.05
))

cat("\nPrimary only:\n")
print(sum(
  loomba_sensitivity$FDR_primary < 0.05 &
    loomba_sensitivity$FDR_alt >= 0.05
))

cat("\nAlternative only:\n")
print(sum(
  loomba_sensitivity$FDR_primary >= 0.05 &
    loomba_sensitivity$FDR_alt < 0.05
))

cat("\nHedges' g correlation:\n")
print(cor(
  loomba_sensitivity$Hedges_g_primary,
  loomba_sensitivity$Hedges_g_alt,
  method = "pearson"
))

cat("\nSame direction:\n")
print(sum(
  sign(loomba_sensitivity$Hedges_g_primary) ==
    sign(loomba_sensitivity$Hedges_g_alt)
))

cat("\nTop 10 alternative associations:\n")
print(head(loomba_results_alt, 10))




# ==========================================
# FATTY LIVER: SAVE FINAL OUTPUTS
# ==========================================

output_dir <- "D:/Loomba_inspection"

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# Save primary and sensitivity results
write.csv(
  loomba_results,
  file.path(output_dir, "FattyLiver_Unadjusted_Results.csv"),
  row.names = FALSE
)

write.csv(
  loomba_results_alt,
  file.path(output_dir, "FattyLiver_Unadjusted_Alternative_Replacement.csv"),
  row.names = FALSE
)

write.csv(
  loomba_sensitivity,
  file.path(output_dir, "FattyLiver_Zero_Replacement_Sensitivity.csv"),
  row.names = FALSE
)

# Cohort summary
loomba_summary <- data.frame(
  Study = "LoombaR_2017",
  Disease = "Fatty liver disease (NAFLD)",
  Original_samples = ncol(loomba_all),
  Adult_eligible_samples = ncol(loomba_adult),
  Cases = sum(loomba_adult_metadata$study_condition == "fatty_liver"),
  Controls = sum(loomba_adult_metadata$study_condition == "control"),
  Unique_subjects = length(unique(loomba_adult_metadata$subject_id)),
  Original_taxa = nrow(loomba_adult),
  Absent_taxa_removed = sum(loomba_prevalence == 0),
  Retained_taxa = nrow(loomba_adult_filtered),
  Unadjusted_taxa_tested = nrow(loomba_results),
  Primary_FDR_significant = sum(loomba_results$FDR < 0.05),
  Alternative_FDR_significant = sum(loomba_results_alt$FDR < 0.05),
  Effect_correlation = cor(
    loomba_sensitivity$Hedges_g_primary,
    loomba_sensitivity$Hedges_g_alt
  ),
  Same_direction_taxa = sum(
    sign(loomba_sensitivity$Hedges_g_primary) ==
      sign(loomba_sensitivity$Hedges_g_alt)
  ),
  Adjusted_analysis = "Unavailable: age in years and gender not present"
)

write.csv(
  loomba_summary,
  file.path(output_dir, "FattyLiver_Final_Summary.csv"),
  row.names = FALSE
)

# Text report
report_lines <- c(
  "FATTY LIVER DISEASE: LOOMBA R 2017",
  "===================================",
  "",
  "Eligibility:",
  "36 adult fatty-liver cases and 36 adult controls.",
  "Five senior fatty-liver cases excluded because no senior controls were available.",
  "Nine cirrhosis samples excluded from this comparison.",
  "All eligible samples were stool and Illumina HiSeq.",
  "All 72 participants were unique.",
  "",
  "Quality control:",
  "431 original taxa; 18 completely absent taxa removed.",
  "413 taxa retained for analysis.",
  "No missing or negative abundance values.",
  "No samples outside the 95-105 total range.",
  "",
  "Analysis:",
  "Per-sample multiplicative zero replacement followed by CLR transformation.",
  "Unadjusted Hedges' g, Welch tests and BH FDR correction.",
  "No taxa reached FDR < 0.05.",
  "",
  "Sensitivity:",
  "Alternative zero replacement used one-quarter rather than one-half of the minimum positive value.",
  "No taxa reached FDR < 0.05 in the alternative analysis.",
  paste("Pearson effect correlation:", round(
    cor(loomba_sensitivity$Hedges_g_primary,
        loomba_sensitivity$Hedges_g_alt), 6
  )),
  paste("Same direction:", sum(
    sign(loomba_sensitivity$Hedges_g_primary) ==
      sign(loomba_sensitivity$Hedges_g_alt)
  ), "of 413 taxa"),
  "",
  "Adjustment limitation:",
  "Age in years and gender were not available in the embedded metadata.",
  "No age/gender-adjusted model was fitted.",
  "",
  "Interpretation:",
  "No statistically significant fatty-liver associations were detected after FDR correction.",
  "This does not establish absence of biological associations; power is limited by cohort size.",
  "This is one cohort and does not support disease-level meta-analysis."
)

writeLines(
  report_lines,
  file.path(output_dir, "FattyLiver_Analysis_Report.txt")
)

cat("Saved files:\n")
print(list.files(output_dir, full.names = TRUE))

cat("\nFinal cohort summary:\n")
print(loomba_summary)


# ==========================================
# ADENOMA: LOCATE DATASET
# ==========================================

list.files(
  "D:/FYP_clean_data",
  pattern = "Zeller",
  full.names = TRUE,
  ignore.case = TRUE
)





# ==========================================
# ADENOMA: LOAD DATASET
# ==========================================

zeller_all <- readRDS(
  "D:/FYP_clean_data/ZellerG_2014_relative_abundance.rds"
)

class(zeller_all)
dim(zeller_all)





# ==========================================
# ADENOMA: METADATA INSPECTION
# ==========================================

zeller_metadata <- as.data.frame(
  SummarizedExperiment::colData(zeller_all)
)

dim(zeller_metadata)
colnames(zeller_metadata)

cat("\nStudy conditions:\n")
print(table(zeller_metadata$study_condition, useNA = "ifany"))

cat("\nDisease labels:\n")
print(table(zeller_metadata$disease, useNA = "ifany"))

cat("\nAge categories:\n")
print(table(zeller_metadata$age_category, useNA = "ifany"))

cat("\nBody sites:\n")
print(table(zeller_metadata$body_site, useNA = "ifany"))

cat("\nSequencing platforms:\n")
print(table(zeller_metadata$sequencing_platform, useNA = "ifany"))

cat("\nSubject IDs:\n")
cat("Total:", nrow(zeller_metadata), "\n")
cat("Unique:", length(unique(zeller_metadata$subject_id)), "\n")
cat("Missing:", sum(is.na(zeller_metadata$subject_id)), "\n")





# ==========================================
# ADENOMA: ELIGIBILITY BY GROUP
# ==========================================

cat("Age category by condition:\n")
print(table(
  zeller_metadata$study_condition,
  zeller_metadata$age_category,
  useNA = "ifany"
))

cat("\nAge summary by condition:\n")
print(
  aggregate(
    age ~ study_condition,
    data = zeller_metadata,
    FUN = function(x) c(
      n = sum(!is.na(x)),
      missing = sum(is.na(x)),
      min = min(x, na.rm = TRUE),
      median = median(x, na.rm = TRUE),
      mean = mean(x, na.rm = TRUE),
      max = max(x, na.rm = TRUE)
    )
  )
)

cat("\nGender by condition:\n")
print(table(
  zeller_metadata$study_condition,
  zeller_metadata$gender,
  useNA = "ifany"
))

cat("\nMissing metadata:\n")
print(colSums(is.na(zeller_metadata)))




# ==========================================
# ADENOMA: SELECT CASES AND CONTROLS
# ==========================================

eligible_ids <- rownames(zeller_metadata)[
  zeller_metadata$study_condition %in% c("adenoma", "control")
]

adenoma_metadata <- zeller_metadata[eligible_ids, , drop = FALSE]

adenoma_matrix <- SummarizedExperiment::assay(
  zeller_all, 1
)[, eligible_ids, drop = FALSE]

cat("Metadata dimensions:\n")
print(dim(adenoma_metadata))

cat("\nAbundance dimensions:\n")
print(dim(adenoma_matrix))

cat("\nGroup counts:\n")
print(table(adenoma_metadata$study_condition))

cat("\nSample alignment:\n")
print(identical(
  colnames(adenoma_matrix),
  rownames(adenoma_metadata)
))

cat("\nUnique subjects:\n")
print(length(unique(adenoma_metadata$subject_id)))

cat("\nAge and gender by group:\n")
print(aggregate(
  age ~ study_condition,
  data = adenoma_metadata,
  FUN = function(x) c(
    mean = mean(x),
    sd = sd(x),
    median = median(x),
    min = min(x),
    max = max(x)
  )
))

print(table(
  adenoma_metadata$study_condition,
  adenoma_metadata$gender
))






# ==========================================
# ADENOMA: INITIAL ABUNDANCE QC
# ==========================================

cat("Matrix dimensions:\n")
print(dim(adenoma_matrix))

cat("\nDuplicate taxa:\n")
print(anyDuplicated(rownames(adenoma_matrix)))

cat("\nDuplicate sample IDs:\n")
print(anyDuplicated(colnames(adenoma_matrix)))

cat("\nMissing values:\n")
print(sum(is.na(adenoma_matrix)))

cat("\nNegative values:\n")
print(sum(adenoma_matrix < 0, na.rm = TRUE))

cat("\nZero values:\n")
print(sum(adenoma_matrix == 0, na.rm = TRUE))

sample_totals <- colSums(adenoma_matrix, na.rm = TRUE)

cat("\nSample total summary:\n")
print(summary(sample_totals))

cat("\nSamples below 95:\n")
print(sum(sample_totals < 95))

cat("\nSamples above 105:\n")
print(sum(sample_totals > 105))

cat("\nSample totals by group:\n")
print(tapply(
  sample_totals,
  adenoma_metadata$study_condition,
  summary
))






# ==========================================
# ADENOMA: TAXON PREVALENCE
# ==========================================

taxon_prevalence <- rowSums(adenoma_matrix > 0)

cat("Prevalence categories:\n")
print(table(
  cut(
    taxon_prevalence,
    breaks = c(-1, 0, 5, 25, 50, Inf),
    labels = c(
      "Absent",
      "1-5 samples",
      "6-25 samples",
      "26-50 samples",
      "More than 50"
    )
  )
))

cat("\nCompletely absent taxa:\n")
print(sum(taxon_prevalence == 0))

cat("\nLowest non-zero prevalence:\n")
print(min(taxon_prevalence[taxon_prevalence > 0]))

cat("\nHighest prevalence:\n")
print(max(taxon_prevalence))






# ==========================================
# ADENOMA: REMOVE ALL-ZERO TAXA
# ==========================================

adenoma_matrix_filtered <- adenoma_matrix[
  taxon_prevalence > 0,
  ,
  drop = FALSE
]

cat("Filtered dimensions:\n")
print(dim(adenoma_matrix_filtered))

cat("\nRemaining all-zero taxa:\n")
print(sum(rowSums(adenoma_matrix_filtered > 0) == 0))

cat("\nMissing values:\n")
print(sum(is.na(adenoma_matrix_filtered)))

cat("\nNegative values:\n")
print(sum(adenoma_matrix_filtered < 0))

cat("\nSample totals after filtering:\n")
print(summary(colSums(adenoma_matrix_filtered)))






# ==========================================
# ADENOMA: ZERO REPLACEMENT + CLR
# PRIMARY: HALF MINIMUM POSITIVE
# ==========================================

adenoma_replaced <- adenoma_matrix_filtered

for (j in seq_len(ncol(adenoma_replaced))) {
  
  x <- adenoma_replaced[, j]
  zero_idx <- which(x == 0)
  positive_idx <- which(x > 0)
  
  if (length(zero_idx) > 0) {
    
    delta <- min(x[positive_idx]) / 2
    
    original_total <- sum(x)
    
    x[zero_idx] <- delta
    
    x[positive_idx] <- x[positive_idx] *
      (original_total - length(zero_idx) * delta) /
      sum(x[positive_idx])
  }
  
  adenoma_replaced[, j] <- x
}

# CLR transformation
adenoma_clr <- log(adenoma_replaced) -
  colMeans(log(adenoma_replaced))

cat("Replaced matrix dimensions:\n")
print(dim(adenoma_replaced))

cat("\nCLR matrix dimensions:\n")
print(dim(adenoma_clr))

cat("\nRemaining zeros:\n")
print(sum(adenoma_replaced == 0))

cat("\nNon-finite CLR values:\n")
print(sum(!is.finite(adenoma_clr)))

cat("\nCLR column-sum range:\n")
print(range(colSums(adenoma_clr)))

cat("\nDifference in sample totals after replacement:\n")
print(max(abs(
  colSums(adenoma_replaced) -
    colSums(adenoma_matrix_filtered)
)))


# ==========================================
# ADENOMA: CORRECT CLR TRANSFORMATION
# ==========================================

adenoma_log <- log(adenoma_replaced)

adenoma_clr <- sweep(
  adenoma_log,
  MARGIN = 2,
  STATS = colMeans(adenoma_log),
  FUN = "-"
)

cat("CLR dimensions:\n")
print(dim(adenoma_clr))

cat("\nNon-finite values:\n")
print(sum(!is.finite(adenoma_clr)))

cat("\nCLR column-sum range (should be near zero):\n")
print(range(colSums(adenoma_clr)))

cat("\nMaximum absolute CLR column sum:\n")
print(max(abs(colSums(adenoma_clr))))






# ==========================================
# ADENOMA: UNADJUSTED DIFFERENTIAL ABUNDANCE
# ==========================================

adenoma_samples <- adenoma_metadata$study_condition == "adenoma"
control_samples <- adenoma_metadata$study_condition == "control"

n1 <- sum(adenoma_samples)
n0 <- sum(control_samples)

adenoma_results <- data.frame(
  Taxon = rownames(adenoma_clr),
  Mean_Adenoma = NA_real_,
  Mean_Control = NA_real_,
  Hedges_g = NA_real_,
  SE = NA_real_,
  CI_Lower = NA_real_,
  CI_Upper = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(adenoma_clr))) {
  
  x <- adenoma_clr[i, adenoma_samples]
  y <- adenoma_clr[i, control_samples]
  
  m1 <- mean(x)
  m0 <- mean(y)
  
  s1 <- sd(x)
  s0 <- sd(y)
  
  df <- n1 + n0 - 2
  
  pooled_sd <- sqrt(
    ((n1 - 1) * s1^2 + (n0 - 1) * s0^2) / df
  )
  
  d <- (m1 - m0) / pooled_sd
  
  J <- 1 - (3 / (4 * df - 1))
  
  g <- J * d
  
  se_g <- sqrt(
    (n1 + n0) / (n1 * n0) +
      g^2 / (2 * df)
  )
  
  test <- t.test(x, y, var.equal = FALSE)
  
  adenoma_results$Mean_Adenoma[i] <- m1
  adenoma_results$Mean_Control[i] <- m0
  adenoma_results$Hedges_g[i] <- g
  adenoma_results$SE[i] <- se_g
  adenoma_results$CI_Lower[i] <- g - 1.96 * se_g
  adenoma_results$CI_Upper[i] <- g + 1.96 * se_g
  adenoma_results$P_value[i] <- test$p.value
}

adenoma_results$FDR <- p.adjust(
  adenoma_results$P_value,
  method = "BH"
)

adenoma_results <- adenoma_results[
  order(adenoma_results$FDR),
]

cat("Samples:\n")
cat("Adenoma:", n1, "\n")
cat("Controls:", n0, "\n")

cat("\nTaxa tested:\n")
print(nrow(adenoma_results))

cat("\nFDR significant taxa (FDR < 0.05):\n")
print(sum(adenoma_results$FDR < 0.05))

cat("\nPositive effects:\n")
print(sum(adenoma_results$Hedges_g > 0))

cat("\nNegative effects:\n")
print(sum(adenoma_results$Hedges_g < 0))

cat("\nTop 15 taxa:\n")
print(head(adenoma_results, 15))



# ==========================================
# ADENOMA: AGE + GENDER ADJUSTED ANALYSIS
# ==========================================

adenoma_adjusted_results <- data.frame(
  Taxon = rownames(adenoma_clr),
  Adjusted_Coefficient = NA_real_,
  SE = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(adenoma_clr))) {
  
  model_data <- data.frame(
    CLR = as.numeric(adenoma_clr[i, ]),
    study_condition = factor(
      adenoma_metadata$study_condition,
      levels = c("control", "adenoma")
    ),
    age = adenoma_metadata$age,
    gender = factor(adenoma_metadata$gender)
  )
  
  fit <- lm(
    CLR ~ study_condition + age + gender,
    data = model_data
  )
  
  coefs <- summary(fit)$coefficients
  
  adenoma_adjusted_results$Adjusted_Coefficient[i] <-
    coefs["study_conditionadenoma", "Estimate"]
  
  adenoma_adjusted_results$SE[i] <-
    coefs["study_conditionadenoma", "Std. Error"]
  
  adenoma_adjusted_results$P_value[i] <-
    coefs["study_conditionadenoma", "Pr(>|t|)"]
}

adenoma_adjusted_results$FDR <- p.adjust(
  adenoma_adjusted_results$P_value,
  method = "BH"
)

adenoma_adjusted_results <- adenoma_adjusted_results[
  order(adenoma_adjusted_results$FDR),
]

cat("Samples used:\n")
print(nrow(adenoma_metadata))

cat("\nTaxa tested:\n")
print(nrow(adenoma_adjusted_results))

cat("\nFDR significant taxa (FDR < 0.05):\n")
print(sum(adenoma_adjusted_results$FDR < 0.05))

cat("\nPositive adjusted effects:\n")
print(sum(adenoma_adjusted_results$Adjusted_Coefficient > 0))

cat("\nNegative adjusted effects:\n")
print(sum(adenoma_adjusted_results$Adjusted_Coefficient < 0))

cat("\nTop 15 adjusted taxa:\n")
print(head(adenoma_adjusted_results, 15))




# ==========================================
# ADENOMA: UNADJUSTED VS ADJUSTED
# ==========================================

adenoma_comparison <- merge(
  adenoma_results[, c("Taxon", "Hedges_g", "FDR")],
  adenoma_adjusted_results[, c(
    "Taxon", "Adjusted_Coefficient", "FDR"
  )],
  by = "Taxon",
  suffixes = c("_Unadjusted", "_Adjusted")
)

adenoma_comparison$Same_Direction <- with(
  adenoma_comparison,
  sign(Hedges_g) == sign(Adjusted_Coefficient)
)

cat("Taxa compared:\n")
print(nrow(adenoma_comparison))

cat("\nUnadjusted significant:\n")
print(sum(adenoma_comparison$FDR_Unadjusted < 0.05))

cat("\nAdjusted significant:\n")
print(sum(adenoma_comparison$FDR_Adjusted < 0.05))

cat("\nSame effect direction:\n")
print(sum(adenoma_comparison$Same_Direction))

cat("\nDirection agreement (%):\n")
print(mean(adenoma_comparison$Same_Direction) * 100)

cat("\nSpearman correlation between effect estimates:\n")
print(cor(
  adenoma_comparison$Hedges_g,
  adenoma_comparison$Adjusted_Coefficient,
  method = "spearman"
))

cat("\nTop 10 by unadjusted FDR:\n")
print(head(
  adenoma_comparison[
    order(adenoma_comparison$FDR_Unadjusted),
  ],
  10
))



# ==========================================
# ADENOMA: ALTERNATIVE ZERO REPLACEMENT
# QUARTER MINIMUM POSITIVE
# ==========================================

adenoma_replaced_alt <- adenoma_matrix_filtered

for (j in seq_len(ncol(adenoma_replaced_alt))) {
  
  x <- adenoma_replaced_alt[, j]
  zero_idx <- which(x == 0)
  positive_idx <- which(x > 0)
  
  if (length(zero_idx) > 0) {
    
    delta <- min(x[positive_idx]) / 4
    original_total <- sum(x)
    
    x[zero_idx] <- delta
    
    x[positive_idx] <- x[positive_idx] *
      (original_total - length(zero_idx) * delta) /
      sum(x[positive_idx])
  }
  
  adenoma_replaced_alt[, j] <- x
}

adenoma_log_alt <- log(adenoma_replaced_alt)

adenoma_clr_alt <- sweep(
  adenoma_log_alt,
  2,
  colMeans(adenoma_log_alt),
  "-"
)

cat("Alternative CLR dimensions:\n")
print(dim(adenoma_clr_alt))

cat("\nNon-finite values:\n")
print(sum(!is.finite(adenoma_clr_alt)))

cat("\nCLR column-sum range:\n")
print(range(colSums(adenoma_clr_alt)))

cat("\nSample-total preservation difference:\n")
print(max(abs(
  colSums(adenoma_replaced_alt) -
    colSums(adenoma_matrix_filtered)
)))




# ==========================================
# ADENOMA: ALTERNATIVE UNADJUSTED ANALYSIS
# ==========================================

adenoma_alt_results <- data.frame(
  Taxon = rownames(adenoma_clr_alt),
  Hedges_g = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(adenoma_clr_alt))) {
  
  cases <- adenoma_clr_alt[i, adenoma_metadata$study_condition == "adenoma"]
  controls <- adenoma_clr_alt[i, adenoma_metadata$study_condition == "control"]
  
  n1 <- length(cases)
  n0 <- length(controls)
  
  pooled_sd <- sqrt(
    ((n1 - 1) * var(cases) + (n0 - 1) * var(controls)) /
      (n1 + n0 - 2)
  )
  
  d <- (mean(cases) - mean(controls)) / pooled_sd
  
  correction <- 1 - (3 / (4 * (n1 + n0) - 9))
  
  adenoma_alt_results$Hedges_g[i] <- correction * d
  
  adenoma_alt_results$P_value[i] <- t.test(
    cases, controls,
    var.equal = FALSE
  )$p.value
}

adenoma_alt_results$FDR <- p.adjust(
  adenoma_alt_results$P_value,
  method = "BH"
)

cat("Taxa tested:\n")
print(nrow(adenoma_alt_results))

cat("\nFDR significant:\n")
print(sum(adenoma_alt_results$FDR < 0.05))

cat("\nPositive effects:\n")
print(sum(adenoma_alt_results$Hedges_g > 0))

cat("\nNegative effects:\n")
print(sum(adenoma_alt_results$Hedges_g < 0))

cat("\nTop 10 taxa:\n")
print(head(
  adenoma_alt_results[
    order(adenoma_alt_results$FDR),
  ],
  10
))






# ==========================================
# ADENOMA: UNADJUSTED ZERO-REPLACEMENT
# SENSITIVITY COMPARISON
# ==========================================

adenoma_unadjusted_sensitivity <- merge(
  adenoma_results[, c("Taxon", "Hedges_g", "FDR")],
  adenoma_alt_results[, c("Taxon", "Hedges_g", "FDR")],
  by = "Taxon",
  suffixes = c("_Primary", "_Alternative")
)

adenoma_unadjusted_sensitivity$Same_Direction <-
  sign(adenoma_unadjusted_sensitivity$Hedges_g_Primary) ==
  sign(adenoma_unadjusted_sensitivity$Hedges_g_Alternative)

cat("Taxa compared:\n")
print(nrow(adenoma_unadjusted_sensitivity))

cat("\nPrimary significant:\n")
print(sum(adenoma_unadjusted_sensitivity$FDR_Primary < 0.05))

cat("\nAlternative significant:\n")
print(sum(adenoma_unadjusted_sensitivity$FDR_Alternative < 0.05))

cat("\nSame direction:\n")
print(sum(adenoma_unadjusted_sensitivity$Same_Direction))

cat("\nDirection agreement (%):\n")
print(mean(adenoma_unadjusted_sensitivity$Same_Direction) * 100)

cat("\nPearson correlation between Hedges' g:\n")
print(cor(
  adenoma_unadjusted_sensitivity$Hedges_g_Primary,
  adenoma_unadjusted_sensitivity$Hedges_g_Alternative,
  method = "pearson"
))

cat("\nSignificant in both:\n")
print(sum(
  adenoma_unadjusted_sensitivity$FDR_Primary < 0.05 &
    adenoma_unadjusted_sensitivity$FDR_Alternative < 0.05
))


# ==========================================
# ADENOMA: ALTERNATIVE ADJUSTED ANALYSIS
# ==========================================

adenoma_adjusted_alt_results <- data.frame(
  Taxon = rownames(adenoma_clr_alt),
  Adjusted_Coefficient = NA_real_,
  SE = NA_real_,
  P_value = NA_real_
)

model_data <- adenoma_metadata
model_data$study_condition <- factor(
  model_data$study_condition,
  levels = c("control", "adenoma")
)

for (i in seq_len(nrow(adenoma_clr_alt))) {
  
  model_data$CLR <- as.numeric(adenoma_clr_alt[i, ])
  
  fit <- lm(
    CLR ~ study_condition + age + gender,
    data = model_data
  )
  
  coef_table <- summary(fit)$coefficients
  
  adenoma_adjusted_alt_results$Adjusted_Coefficient[i] <-
    coef_table["study_conditionadenoma", "Estimate"]
  
  adenoma_adjusted_alt_results$SE[i] <-
    coef_table["study_conditionadenoma", "Std. Error"]
  
  adenoma_adjusted_alt_results$P_value[i] <-
    coef_table["study_conditionadenoma", "Pr(>|t|)"]
}

adenoma_adjusted_alt_results$FDR <- p.adjust(
  adenoma_adjusted_alt_results$P_value,
  method = "BH"
)

cat("Taxa tested:\n")
print(nrow(adenoma_adjusted_alt_results))

cat("\nFDR significant:\n")
print(sum(adenoma_adjusted_alt_results$FDR < 0.05))

cat("\nPositive coefficients:\n")
print(sum(adenoma_adjusted_alt_results$Adjusted_Coefficient > 0))

cat("\nNegative coefficients:\n")
print(sum(adenoma_adjusted_alt_results$Adjusted_Coefficient < 0))

cat("\nTop 10 taxa:\n")
print(head(
  adenoma_adjusted_alt_results[
    order(adenoma_adjusted_alt_results$FDR),
  ],
  10
))



# ==========================================
# ADENOMA: ADJUSTED ZERO-REPLACEMENT
# SENSITIVITY COMPARISON
# ==========================================

adenoma_adjusted_sensitivity <- merge(
  adenoma_adjusted_results[, c(
    "Taxon", "Adjusted_Coefficient", "FDR"
  )],
  adenoma_adjusted_alt_results[, c(
    "Taxon", "Adjusted_Coefficient", "FDR"
  )],
  by = "Taxon",
  suffixes = c("_Primary", "_Alternative")
)

adenoma_adjusted_sensitivity$Same_Direction <-
  sign(adenoma_adjusted_sensitivity$Adjusted_Coefficient_Primary) ==
  sign(adenoma_adjusted_sensitivity$Adjusted_Coefficient_Alternative)

cat("Taxa compared:\n")
print(nrow(adenoma_adjusted_sensitivity))

cat("\nPrimary significant:\n")
print(sum(adenoma_adjusted_sensitivity$FDR_Primary < 0.05))

cat("\nAlternative significant:\n")
print(sum(adenoma_adjusted_sensitivity$FDR_Alternative < 0.05))

cat("\nSame direction:\n")
print(sum(adenoma_adjusted_sensitivity$Same_Direction))

cat("\nDirection agreement (%):\n")
print(mean(adenoma_adjusted_sensitivity$Same_Direction) * 100)

cat("\nPearson correlation between adjusted coefficients:\n")
print(cor(
  adenoma_adjusted_sensitivity$Adjusted_Coefficient_Primary,
  adenoma_adjusted_sensitivity$Adjusted_Coefficient_Alternative,
  method = "pearson"
))




# ==========================================
# ADENOMA: SAVE FINAL ANALYSIS OUTPUTS
# ==========================================

output_dir <- "D:/Adenoma_inspection"

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# Save primary and alternative results
write.csv(
  adenoma_results,
  file.path(output_dir, "Adenoma_Unadjusted_Results.csv"),
  row.names = FALSE
)

write.csv(
  adenoma_adjusted_results,
  file.path(output_dir, "Adenoma_Adjusted_Results.csv"),
  row.names = FALSE
)

write.csv(
  adenoma_alt_results,
  file.path(output_dir, "Adenoma_Unadjusted_Alternative_Replacement.csv"),
  row.names = FALSE
)

write.csv(
  adenoma_adjusted_alt_results,
  file.path(output_dir, "Adenoma_Adjusted_Alternative_Replacement.csv"),
  row.names = FALSE
)

# Save comparisons
write.csv(
  adenoma_comparison,
  file.path(output_dir, "Adenoma_Unadjusted_vs_Adjusted.csv"),
  row.names = FALSE
)

write.csv(
  adenoma_unadjusted_sensitivity,
  file.path(output_dir, "Adenoma_Unadjusted_Zero_Replacement_Sensitivity.csv"),
  row.names = FALSE
)

write.csv(
  adenoma_adjusted_sensitivity,
  file.path(output_dir, "Adenoma_Adjusted_Zero_Replacement_Sensitivity.csv"),
  row.names = FALSE
)

# Final cohort summary
adenoma_final_summary <- data.frame(
  Study = "ZellerG_2014",
  Disease = "Colorectal adenoma",
  Original_samples = 156,
  Adenoma_cases = 42,
  Healthy_controls = 61,
  CRC_samples_excluded = 53,
  Analyzed_samples = 103,
  Unique_subjects = 103,
  Original_taxa = 652,
  All_zero_taxa_removed = 89,
  Retained_taxa = 563,
  Tested_taxa = 563,
  Unadjusted_FDR_significant = 0,
  Adjusted_FDR_significant = 0,
  Alternative_unadjusted_FDR_significant = 0,
  Alternative_adjusted_FDR_significant = 0,
  Unadjusted_direction_agreement_percent = 97.15808,
  Unadjusted_effect_correlation = 0.9988498,
  Adjusted_direction_agreement_percent = 97.86856,
  Adjusted_coefficient_correlation = 0.9986306
)

write.csv(
  adenoma_final_summary,
  file.path(output_dir, "Adenoma_Final_Summary.csv"),
  row.names = FALSE
)

# Analysis report
report_lines <- c(
  "ADENOMA COHORT ANALYSIS",
  "Study: ZellerG_2014",
  "",
  "ELIGIBILITY",
  "Original cohort: 156 samples",
  "Adenoma cases: 42",
  "Healthy controls: 61",
  "CRC samples excluded: 53",
  "Analyzed samples: 103",
  "All analyzed participants were adults based on recorded numeric age.",
  "All samples were stool samples sequenced using Illumina HiSeq.",
  "All 103 subjects were unique.",
  "",
  "QUALITY CONTROL",
  "Original taxa: 652",
  "All-zero taxa removed: 89",
  "Retained taxa: 563",
  "Duplicate taxa: 0",
  "Duplicate sample IDs: 0",
  "Missing abundance values: 0",
  "Negative abundance values: 0",
  "Primary and alternative CLR matrices contained no non-finite values.",
  "Sample totals were preserved during zero replacement.",
  "",
  "METHODS",
  "Zero replacement: half the smallest positive abundance per sample.",
  "Sensitivity replacement: one-quarter the smallest positive abundance.",
  "Transformation: centered log-ratio (CLR).",
  "Unadjusted effect: Hedges' g.",
  "Unadjusted significance: Welch t-test with Benjamini-Hochberg FDR.",
  "Adjusted model: CLR ~ study_condition + age + gender.",
  "",
  "PRIMARY RESULTS",
  "Unadjusted FDR-significant taxa: 0 of 563.",
  "Adjusted FDR-significant taxa: 0 of 563.",
  "Unadjusted effects: 267 positive and 296 negative.",
  "Adjusted coefficients: 302 positive and 261 negative.",
  "Unadjusted vs adjusted direction agreement: 492 of 563 (87.39%).",
  "Spearman correlation between unadjusted and adjusted estimates: 0.923144.",
  "",
  "ZERO-REPLACEMENT SENSITIVITY",
  "Alternative unadjusted FDR-significant taxa: 0.",
  "Alternative adjusted FDR-significant taxa: 0.",
  "Unadjusted direction agreement: 547 of 563 (97.16%).",
  "Unadjusted Hedges' g Pearson correlation: 0.9988498.",
  "Adjusted direction agreement: 551 of 563 (97.87%).",
  "Adjusted coefficient Pearson correlation: 0.9986306.",
  "",
  "INTERPRETATION",
  "No taxa survived FDR correction in either the unadjusted or adjusted",
  "adenoma analysis. Effect estimates were highly consistent across the",
  "two zero-replacement settings. This supports robustness to the tested",
  "replacement choice but does not establish absence of adenoma-associated",
  "microbiome changes.",
  "",
  "LIMITATIONS",
  "The analysis used one cohort with 42 adenoma cases and 61 controls.",
  "The absence of FDR-significant findings may reflect limited statistical",
  "power. Results are cohort-level associations and do not establish",
  "causality or disease specificity.",
  "No meta-analysis was possible from this single cohort."
)

writeLines(
  report_lines,
  file.path(output_dir, "Adenoma_Analysis_Report.txt")
)

cat("Files saved successfully in:\n")
print(output_dir)

cat("\nSaved files:\n")
print(list.files(output_dir))




list.files(
  "D:/FYP_clean_data",
  pattern = "AsnicarF_2021_BMI",
  full.names = TRUE,
  ignore.case = TRUE
)




# ==========================================
# OBESITY: LOAD DATASET
# AsnicarF_2021_BMI
# ==========================================

obesity_all <- readRDS(
  "D:/FYP_clean_data/AsnicarF_2021_BMI_abundance.rds"
)

obesity_metadata <- read.csv(
  "D:/FYP_clean_data/AsnicarF_2021_BMI_metadata.csv",
  check.names = FALSE
)

cat("Abundance object class:\n")
print(class(obesity_all))

cat("\nAbundance dimensions:\n")
print(dim(obesity_all))

cat("\nMetadata dimensions:\n")
print(dim(obesity_metadata))

cat("\nMetadata columns:\n")
print(colnames(obesity_metadata))

cat("\nStudy conditions:\n")
print(table(obesity_metadata$study_condition, useNA = "ifany"))


# ==========================================
# OBESITY: INVESTIGATE BMI GROUPING
# ==========================================

cat("Study names:\n")
print(table(obesity_metadata$study_name, useNA = "ifany"))

cat("\nBMI groups:\n")
print(table(obesity_metadata$BMI_group, useNA = "ifany"))

cat("\nBMI summary:\n")
print(summary(obesity_metadata$BMI))

cat("\nBMI missing values:\n")
print(sum(is.na(obesity_metadata$BMI)))

cat("\nDisease labels:\n")
print(table(obesity_metadata$disease, useNA = "ifany"))

cat("\nAge categories:\n")
print(table(obesity_metadata$age_category, useNA = "ifany"))

cat("\nBody sites:\n")
print(table(obesity_metadata$body_site, useNA = "ifany"))






# ==========================================
# OBESITY: VALIDATE ELIGIBLE PARTICIPANTS
# ==========================================

cat("Gender:\n")
print(table(obesity_metadata$gender, useNA = "ifany"))

cat("\nAge summary:\n")
print(summary(obesity_metadata$age))

cat("\nMissing age:\n")
print(sum(is.na(obesity_metadata$age)))

cat("\nMissing gender:\n")
print(sum(is.na(obesity_metadata$gender)))

cat("\nUnique subjects:\n")
print(length(unique(obesity_metadata$subject_id)))

cat("\nMissing subject IDs:\n")
print(sum(is.na(obesity_metadata$subject_id)))

cat("\nSequencing platforms:\n")
print(table(obesity_metadata$sequencing_platform, useNA = "ifany"))

cat("\nAntibiotic use:\n")
print(table(obesity_metadata$antibiotics_current_use, useNA = "ifany"))

cat("\nBMI groups by age category:\n")
print(table(
  obesity_metadata$BMI_group,
  obesity_metadata$age_category,
  useNA = "ifany"
))

cat("\nBMI groups by gender:\n")
print(table(
  obesity_metadata$BMI_group,
  obesity_metadata$gender,
  useNA = "ifany"
))




# ==========================================
# OBESITY: EXTRACT ADULT BMI GROUPS + QC
# ==========================================

eligible_metadata <- obesity_metadata[
  obesity_metadata$age_category == "adult" &
    obesity_metadata$BMI_group %in% c(
      "BMI_30_plus",
      "BMI_under_25"
    ),
  ,
  drop = FALSE
]

cat("Eligible group counts:\n")
print(table(eligible_metadata$BMI_group))

# Extract abundance matrix
obesity_assay <- SummarizedExperiment::assay(
  obesity_all, 1
)

# Verify sample matching
cat("\nMetadata sample IDs duplicated:\n")
print(anyDuplicated(eligible_metadata$sample_id))

cat("\nAbundance sample IDs duplicated:\n")
print(anyDuplicated(colnames(obesity_assay)))

cat("\nEligible IDs missing from abundance matrix:\n")
print(sum(!eligible_metadata$sample_id %in% colnames(obesity_assay)))

stopifnot(
  all(eligible_metadata$sample_id %in% colnames(obesity_assay))
)

# Align metadata and abundance
eligible_metadata <- eligible_metadata[
  match(colnames(obesity_assay)[
    colnames(obesity_assay) %in% eligible_metadata$sample_id
  ], eligible_metadata$sample_id),
  ,
  drop = FALSE
]

obesity_matrix <- obesity_assay[
  ,
  eligible_metadata$sample_id,
  drop = FALSE
]

cat("\nFinal abundance dimensions:\n")
print(dim(obesity_matrix))

cat("\nSample alignment:\n")
print(identical(
  colnames(obesity_matrix),
  eligible_metadata$sample_id
))

# Basic abundance QC
cat("\nDuplicate taxa:\n")
print(anyDuplicated(rownames(obesity_matrix)))

cat("\nMissing values:\n")
print(sum(is.na(obesity_matrix)))

cat("\nNegative values:\n")
print(sum(obesity_matrix < 0, na.rm = TRUE))

cat("\nZero values:\n")
print(sum(obesity_matrix == 0, na.rm = TRUE))

sample_totals <- colSums(obesity_matrix, na.rm = TRUE)

cat("\nSample total summary:\n")
print(summary(sample_totals))

cat("\nSamples below 95:\n")
print(sum(sample_totals < 95))

cat("\nSamples above 105:\n")
print(sum(sample_totals > 105))

cat("\nTaxon prevalence:\n")
taxon_prevalence <- rowSums(obesity_matrix > 0)
print(table(cut(
  taxon_prevalence,
  breaks = c(-1, 0, 5, 25, 50, Inf),
  labels = c("Absent", "1-5", "6-25", "26-50", ">50")
)))




# ==========================================
# OBESITY: INSPECT LOW-TOTAL SAMPLE + FILTER
# ==========================================

low_sample_id <- names(which.min(sample_totals))

cat("Low-total sample ID:\n")
print(low_sample_id)

cat("\nLow-total sample metadata:\n")
print(
  eligible_metadata[
    eligible_metadata$sample_id == low_sample_id,
    c(
      "sample_id", "subject_id", "BMI_group",
      "BMI", "age", "gender"
    ),
    drop = FALSE
  ]
)

cat("\nLow-total sample abundance:\n")
print(min(sample_totals))

# Remove only taxa absent from every eligible sample
keep_taxa <- taxon_prevalence > 0

obesity_filtered <- obesity_matrix[
  keep_taxa,
  ,
  drop = FALSE
]

cat("\nOriginal dimensions:\n")
print(dim(obesity_matrix))

cat("\nFiltered dimensions:\n")
print(dim(obesity_filtered))

cat("\nTaxa removed:\n")
print(sum(!keep_taxa))

cat("\nRemaining entirely absent taxa:\n")
print(sum(rowSums(obesity_filtered > 0) == 0))

cat("\nFiltered sample-total summary:\n")
print(summary(colSums(obesity_filtered)))

cat("\nGroup counts:\n")
print(table(eligible_metadata$BMI_group))





# ==========================================
# OBESITY: ZERO REPLACEMENT + CLR
# ==========================================

# Primary replacement: half minimum positive value
obesity_replaced <- obesity_filtered

for (j in seq_len(ncol(obesity_filtered))) {
  
  x <- obesity_filtered[, j]
  zero_idx <- which(x == 0)
  positive_idx <- which(x > 0)
  
  if (length(zero_idx) > 0) {
    
    delta <- min(x[positive_idx]) / 2
    zero_total <- length(zero_idx) * delta
    
    obesity_replaced[zero_idx, j] <- delta
    
    obesity_replaced[positive_idx, j] <-
      x[positive_idx] *
      (sum(x[positive_idx]) - zero_total) /
      sum(x[positive_idx])
  }
}

# CLR transformation
obesity_log <- log(obesity_replaced)

obesity_clr <- sweep(
  obesity_log,
  2,
  colMeans(obesity_log),
  "-"
)

cat("Primary CLR dimensions:\n")
print(dim(obesity_clr))

cat("\nNon-finite values:\n")
print(sum(!is.finite(obesity_clr)))

cat("\nCLR column-sum range:\n")
print(range(colSums(obesity_clr)))

cat("\nSample-total preservation:\n")
print(max(abs(
  colSums(obesity_replaced) -
    colSums(obesity_filtered)
)))

# Alternative replacement: quarter minimum positive value
obesity_replaced_alt <- obesity_filtered

for (j in seq_len(ncol(obesity_filtered))) {
  
  x <- obesity_filtered[, j]
  zero_idx <- which(x == 0)
  positive_idx <- which(x > 0)
  
  if (length(zero_idx) > 0) {
    
    delta <- min(x[positive_idx]) / 4
    zero_total <- length(zero_idx) * delta
    
    obesity_replaced_alt[zero_idx, j] <- delta
    
    obesity_replaced_alt[positive_idx, j] <-
      x[positive_idx] *
      (sum(x[positive_idx]) - zero_total) /
      sum(x[positive_idx])
  }
}

obesity_log_alt <- log(obesity_replaced_alt)

obesity_clr_alt <- sweep(
  obesity_log_alt,
  2,
  colMeans(obesity_log_alt),
  "-"
)

cat("\nAlternative CLR dimensions:\n")
print(dim(obesity_clr_alt))

cat("\nAlternative non-finite values:\n")
print(sum(!is.finite(obesity_clr_alt)))

cat("\nAlternative CLR column-sum range:\n")
print(range(colSums(obesity_clr_alt)))

cat("\nAlternative sample-total preservation:\n")
print(max(abs(
  colSums(obesity_replaced_alt) -
    colSums(obesity_filtered)
)))


# ==========================================
# OBESITY: UNADJUSTED DIFFERENTIAL ABUNDANCE
# ==========================================

group <- factor(
  eligible_metadata$BMI_group,
  levels = c("BMI_under_25", "BMI_30_plus")
)

obesity_results <- data.frame(
  Taxon = rownames(obesity_clr),
  Mean_Normal_BMI = NA_real_,
  Mean_Obesity = NA_real_,
  Hedges_g = NA_real_,
  SE = NA_real_,
  CI_lower = NA_real_,
  CI_upper = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(obesity_clr))) {
  
  normal <- obesity_clr[i, group == "BMI_under_25"]
  obese <- obesity_clr[i, group == "BMI_30_plus"]
  
  n1 <- length(normal)
  n2 <- length(obese)
  
  m1 <- mean(normal)
  m2 <- mean(obese)
  
  s1 <- sd(normal)
  s2 <- sd(obese)
  
  pooled_sd <- sqrt(
    ((n1 - 1) * s1^2 + (n2 - 1) * s2^2) /
      (n1 + n2 - 2)
  )
  
  d <- (m2 - m1) / pooled_sd
  
  correction <- 1 - (3 / (4 * (n1 + n2) - 9))
  g <- correction * d
  
  se_g <- sqrt(
    (n1 + n2) / (n1 * n2) +
      (g^2 / (2 * (n1 + n2 - 2)))
  )
  
  test <- t.test(obese, normal)
  
  obesity_results$Mean_Normal_BMI[i] <- m1
  obesity_results$Mean_Obesity[i] <- m2
  obesity_results$Hedges_g[i] <- g
  obesity_results$SE[i] <- se_g
  obesity_results$CI_lower[i] <- g - 1.96 * se_g
  obesity_results$CI_upper[i] <- g + 1.96 * se_g
  obesity_results$P_value[i] <- test$p.value
}

obesity_results$FDR <- p.adjust(
  obesity_results$P_value,
  method = "BH"
)

obesity_results <- obesity_results[
  order(obesity_results$FDR),
]

cat("Taxa tested:\n")
print(nrow(obesity_results))

cat("\nFDR significant taxa:\n")
print(sum(obesity_results$FDR < 0.05))

cat("\nPositive effects:\n")
print(sum(obesity_results$Hedges_g > 0))

cat("\nNegative effects:\n")
print(sum(obesity_results$Hedges_g < 0))

cat("\nTop 15 results:\n")
print(head(obesity_results, 15))







# ==========================================
# OBESITY: AGE + GENDER ADJUSTED ANALYSIS
# ==========================================

eligible_metadata$BMI_group <- factor(
  eligible_metadata$BMI_group,
  levels = c("BMI_under_25", "BMI_30_plus")
)

eligible_metadata$gender <- factor(eligible_metadata$gender)

obesity_adjusted_results <- data.frame(
  Taxon = rownames(obesity_clr),
  Adjusted_Coefficient = NA_real_,
  SE = NA_real_,
  CI_lower = NA_real_,
  CI_upper = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(obesity_clr))) {
  
  model_data <- data.frame(
    CLR = as.numeric(obesity_clr[i, ]),
    BMI_group = eligible_metadata$BMI_group,
    age = eligible_metadata$age,
    gender = eligible_metadata$gender
  )
  
  fit <- lm(
    CLR ~ BMI_group + age + gender,
    data = model_data
  )
  
  coef_table <- summary(fit)$coefficients
  term <- "BMI_groupBMI_30_plus"
  
  obesity_adjusted_results$Adjusted_Coefficient[i] <-
    coef_table[term, "Estimate"]
  
  obesity_adjusted_results$SE[i] <-
    coef_table[term, "Std. Error"]
  
  obesity_adjusted_results$CI_lower[i] <-
    coef_table[term, "Estimate"] -
    1.96 * coef_table[term, "Std. Error"]
  
  obesity_adjusted_results$CI_upper[i] <-
    coef_table[term, "Estimate"] +
    1.96 * coef_table[term, "Std. Error"]
  
  obesity_adjusted_results$P_value[i] <-
    coef_table[term, "Pr(>|t|)"]
}

obesity_adjusted_results$FDR <- p.adjust(
  obesity_adjusted_results$P_value,
  method = "BH"
)

obesity_adjusted_results <- obesity_adjusted_results[
  order(obesity_adjusted_results$FDR),
]

cat("Taxa tested:\n")
print(nrow(obesity_adjusted_results))

cat("\nFDR significant after adjustment:\n")
print(sum(obesity_adjusted_results$FDR < 0.05))

cat("\nPositive adjusted coefficients:\n")
print(sum(obesity_adjusted_results$Adjusted_Coefficient > 0))

cat("\nNegative adjusted coefficients:\n")
print(sum(obesity_adjusted_results$Adjusted_Coefficient < 0))

cat("\nTop 15 adjusted results:\n")
print(head(obesity_adjusted_results, 15))







# ==========================================
# OBESITY: UNADJUSTED VS ADJUSTED COMPARISON
# ==========================================

obesity_comparison <- merge(
  obesity_results[, c("Taxon", "Hedges_g", "FDR")],
  obesity_adjusted_results[, c(
    "Taxon", "Adjusted_Coefficient", "FDR"
  )],
  by = "Taxon",
  suffixes = c("_Unadjusted", "_Adjusted")
)

obesity_comparison$Significant_Unadjusted <-
  obesity_comparison$FDR_Unadjusted < 0.05

obesity_comparison$Significant_Adjusted <-
  obesity_comparison$FDR_Adjusted < 0.05

obesity_comparison$Same_Direction <-
  sign(obesity_comparison$Hedges_g) ==
  sign(obesity_comparison$Adjusted_Coefficient)

cat("Taxa compared:\n")
print(nrow(obesity_comparison))

cat("\nUnadjusted significant:\n")
print(sum(obesity_comparison$Significant_Unadjusted))

cat("\nAdjusted significant:\n")
print(sum(obesity_comparison$Significant_Adjusted))

cat("\nSignificant in both:\n")
print(sum(
  obesity_comparison$Significant_Unadjusted &
    obesity_comparison$Significant_Adjusted
))

cat("\nOnly unadjusted significant:\n")
print(sum(
  obesity_comparison$Significant_Unadjusted &
    !obesity_comparison$Significant_Adjusted
))

cat("\nOnly adjusted significant:\n")
print(sum(
  !obesity_comparison$Significant_Unadjusted &
    obesity_comparison$Significant_Adjusted
))

cat("\nSame effect direction:\n")
print(sum(obesity_comparison$Same_Direction))

cat("\nDirection agreement percentage:\n")
print(mean(obesity_comparison$Same_Direction) * 100)

cat("\nSpearman correlation between effect estimates:\n")
print(cor(
  obesity_comparison$Hedges_g,
  obesity_comparison$Adjusted_Coefficient,
  method = "spearman"
))

cat("\nPearson correlation between effect estimates:\n")
print(cor(
  obesity_comparison$Hedges_g,
  obesity_comparison$Adjusted_Coefficient,
  method = "pearson"
))






# ==========================================
# OBESITY: ZERO-REPLACEMENT SENSITIVITY
# ==========================================

# Unadjusted alternative analysis
obesity_alt_unadjusted <- data.frame(
  Taxon = rownames(obesity_clr_alt),
  Hedges_g = NA_real_,
  P_value = NA_real_
)

group <- eligible_metadata$BMI_group

for (i in seq_len(nrow(obesity_clr_alt))) {
  
  normal <- obesity_clr_alt[i, group == "BMI_under_25"]
  obese <- obesity_clr_alt[i, group == "BMI_30_plus"]
  
  n1 <- length(normal)
  n2 <- length(obese)
  
  pooled_sd <- sqrt(
    ((n1 - 1) * var(normal) + (n2 - 1) * var(obese)) /
      (n1 + n2 - 2)
  )
  
  d <- (mean(obese) - mean(normal)) / pooled_sd
  correction <- 1 - 3 / (4 * (n1 + n2) - 9)
  
  obesity_alt_unadjusted$Hedges_g[i] <- correction * d
  obesity_alt_unadjusted$P_value[i] <-
    t.test(obese, normal)$p.value
}

obesity_alt_unadjusted$FDR <- p.adjust(
  obesity_alt_unadjusted$P_value,
  method = "BH"
)

# Adjusted alternative analysis
obesity_alt_adjusted <- data.frame(
  Taxon = rownames(obesity_clr_alt),
  Adjusted_Coefficient = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(obesity_clr_alt))) {
  
  model_data <- data.frame(
    CLR = as.numeric(obesity_clr_alt[i, ]),
    BMI_group = eligible_metadata$BMI_group,
    age = eligible_metadata$age,
    gender = factor(eligible_metadata$gender)
  )
  
  fit <- lm(CLR ~ BMI_group + age + gender, data = model_data)
  
  coef_table <- summary(fit)$coefficients
  term <- "BMI_groupBMI_30_plus"
  
  obesity_alt_adjusted$Adjusted_Coefficient[i] <-
    coef_table[term, "Estimate"]
  
  obesity_alt_adjusted$P_value[i] <-
    coef_table[term, "Pr(>|t|)"]
}

obesity_alt_adjusted$FDR <- p.adjust(
  obesity_alt_adjusted$P_value,
  method = "BH"
)

# Compare primary and alternative results
unadj_sensitivity <- merge(
  obesity_results[, c("Taxon", "Hedges_g", "FDR")],
  obesity_alt_unadjusted,
  by = "Taxon",
  suffixes = c("_Primary", "_Alternative")
)

adj_sensitivity <- merge(
  obesity_adjusted_results[, c(
    "Taxon", "Adjusted_Coefficient", "FDR"
  )],
  obesity_alt_adjusted,
  by = "Taxon",
  suffixes = c("_Primary", "_Alternative")
)

cat("UNADJUSTED SENSITIVITY\n")
cat("Primary significant:\n")
print(sum(unadj_sensitivity$FDR_Primary < 0.05))
cat("Alternative significant:\n")
print(sum(unadj_sensitivity$FDR_Alternative < 0.05))
cat("Significant in both:\n")
print(sum(
  unadj_sensitivity$FDR_Primary < 0.05 &
    unadj_sensitivity$FDR_Alternative < 0.05
))
cat("Same direction:\n")
print(sum(
  sign(unadj_sensitivity$Hedges_g_Primary) ==
    sign(unadj_sensitivity$Hedges_g_Alternative)
))
cat("Effect correlation:\n")
print(cor(
  unadj_sensitivity$Hedges_g_Primary,
  unadj_sensitivity$Hedges_g_Alternative
))

cat("\nADJUSTED SENSITIVITY\n")
cat("Primary significant:\n")
print(sum(adj_sensitivity$FDR_Primary < 0.05))
cat("Alternative significant:\n")
print(sum(adj_sensitivity$FDR_Alternative < 0.05))
cat("Significant in both:\n")
print(sum(
  adj_sensitivity$FDR_Primary < 0.05 &
    adj_sensitivity$FDR_Alternative < 0.05
))
cat("Same direction:\n")
print(sum(
  sign(adj_sensitivity$Adjusted_Coefficient_Primary) ==
    sign(adj_sensitivity$Adjusted_Coefficient_Alternative)
))
cat("Coefficient correlation:\n")
print(cor(
  adj_sensitivity$Adjusted_Coefficient_Primary,
  adj_sensitivity$Adjusted_Coefficient_Alternative
))





# ==========================================
# OBESITY: FINAL SENSITIVITY COUNTS + SAVE
# ==========================================

# Unadjusted
unadj_primary_sig <- unadj_sensitivity$FDR_Primary < 0.05
unadj_alt_sig <- unadj_sensitivity$FDR_Alternative < 0.05

cat("UNADJUSTED SIGNIFICANCE OVERLAP\n")
cat("Shared:\n")
print(sum(unadj_primary_sig & unadj_alt_sig))

cat("Primary only:\n")
print(sum(unadj_primary_sig & !unadj_alt_sig))

cat("Alternative only:\n")
print(sum(!unadj_primary_sig & unadj_alt_sig))

# Adjusted
adj_primary_sig <- adj_sensitivity$FDR_Primary < 0.05
adj_alt_sig <- adj_sensitivity$FDR_Alternative < 0.05

cat("\nADJUSTED SIGNIFICANCE OVERLAP\n")
cat("Shared:\n")
print(sum(adj_primary_sig & adj_alt_sig))

cat("Primary only:\n")
print(sum(adj_primary_sig & !adj_alt_sig))

cat("Alternative only:\n")
print(sum(!adj_primary_sig & adj_alt_sig))

# Save outputs
dir.create(
  "D:/Obesity_inspection",
  showWarnings = FALSE
)

write.csv(
  obesity_results,
  "D:/Obesity_inspection/Obesity_Unadjusted_Results.csv",
  row.names = FALSE
)

write.csv(
  obesity_adjusted_results,
  "D:/Obesity_inspection/Obesity_Adjusted_Results.csv",
  row.names = FALSE
)

write.csv(
  obesity_alt_unadjusted,
  "D:/Obesity_inspection/Obesity_Unadjusted_Alternative_Replacement.csv",
  row.names = FALSE
)

write.csv(
  obesity_alt_adjusted,
  "D:/Obesity_inspection/Obesity_Adjusted_Alternative_Replacement.csv",
  row.names = FALSE
)

write.csv(
  unadj_sensitivity,
  "D:/Obesity_inspection/Obesity_Unadjusted_Zero_Replacement_Sensitivity.csv",
  row.names = FALSE
)

write.csv(
  adj_sensitivity,
  "D:/Obesity_inspection/Obesity_Adjusted_Zero_Replacement_Sensitivity.csv",
  row.names = FALSE
)

write.csv(
  obesity_comparison,
  "D:/Obesity_inspection/Obesity_Unadjusted_vs_Adjusted.csv",
  row.names = FALSE
)

cat("\nSaved files:\n")
print(list.files("D:/Obesity_inspection"))



list.files(
  "D:/FYP_clean_data",
  pattern = "Rubel|STH",
  full.names = TRUE,
  ignore.case = TRUE
)




# ==========================================
# STH: LOAD DATA AND INSPECT METADATA
# ==========================================

sth_all <- readRDS(
  "D:/FYP_clean_data/RubelMA_2020_relative_abundance.rds"
)

cat("Object class:\n")
print(class(sth_all))

cat("\nAbundance dimensions:\n")
print(dim(sth_all))

sth_metadata <- as.data.frame(
  SummarizedExperiment::colData(sth_all)
)

cat("\nMetadata dimensions:\n")
print(dim(sth_metadata))

cat("\nMetadata columns:\n")
print(colnames(sth_metadata))

cat("\nStudy condition:\n")
print(table(sth_metadata$study_condition, useNA = "ifany"))

cat("\nDisease:\n")
print(table(sth_metadata$disease, useNA = "ifany"))

cat("\nBody site:\n")
print(table(sth_metadata$body_site, useNA = "ifany"))



# ==========================================
# STH: VALIDATE PARTICIPANT ELIGIBILITY
# ==========================================

cat("Study names:\n")
print(table(sth_metadata$study_name, useNA = "ifany"))

cat("\nAge categories:\n")
print(table(sth_metadata$age_category, useNA = "ifany"))

cat("\nAge summary:\n")
print(summary(sth_metadata$age))

cat("\nMissing age:\n")
print(sum(is.na(sth_metadata$age)))

cat("\nGender:\n")
print(table(sth_metadata$gender, useNA = "ifany"))

cat("\nMissing gender:\n")
print(sum(is.na(sth_metadata$gender)))

cat("\nAntibiotic use:\n")
print(table(sth_metadata$antibiotics_current_use, useNA = "ifany"))

cat("\nSequencing platform:\n")
print(table(sth_metadata$sequencing_platform, useNA = "ifany"))

cat("\nUnique subjects:\n")
print(length(unique(sth_metadata$subject_id)))

cat("\nMissing subject IDs:\n")
print(sum(is.na(sth_metadata$subject_id)))

cat("\nRepeated subject IDs:\n")
print(sum(duplicated(sth_metadata$subject_id)))

cat("\nCountry:\n")
print(table(sth_metadata$country, useNA = "ifany"))

cat("\nDisease subtype:\n")
print(table(sth_metadata$disease_subtype, useNA = "ifany"))








# ==========================================
# STH: AGE AND DISEASE GROUP VALIDATION
# ==========================================

cat("Age category by study condition:\n")
print(table(
  sth_metadata$age_category,
  sth_metadata$study_condition,
  useNA = "ifany"
))

cat("\nAge summary by group:\n")
print(aggregate(
  age ~ study_condition,
  data = sth_metadata,
  FUN = function(x) c(
    n = length(x),
    min = min(x),
    median = median(x),
    mean = mean(x),
    max = max(x)
  )
))

cat("\nSTH subtype distribution:\n")
print(sort(
  table(
    sth_metadata$disease_subtype[
      sth_metadata$study_condition == "STH"
    ],
    useNA = "ifany"
  ),
  decreasing = TRUE
))






# ==========================================
# STH: CREATE ELIGIBLE ADULT COHORT
# ==========================================

eligible_ids <- rownames(sth_metadata)[
  sth_metadata$age_category %in% c("adult", "senior") &
    sth_metadata$study_condition %in% c("STH", "control")
]

sth_adult_metadata <- sth_metadata[
  eligible_ids,
  ,
  drop = FALSE
]

cat("Eligible metadata dimensions:\n")
print(dim(sth_adult_metadata))

cat("\nEligible groups:\n")
print(table(sth_adult_metadata$study_condition))

cat("\nAge categories:\n")
print(table(sth_adult_metadata$age_category))

cat("\nAge summary by group:\n")
print(aggregate(
  age ~ study_condition,
  data = sth_adult_metadata,
  summary
))

# Extract abundance matrix
sth_assay <- SummarizedExperiment::assay(sth_all, 1)

sth_matrix <- sth_assay[
  ,
  eligible_ids,
  drop = FALSE
]

cat("\nAbundance dimensions:\n")
print(dim(sth_matrix))

cat("\nSample alignment:\n")
print(all(colnames(sth_matrix) == rownames(sth_adult_metadata)))

cat("\nUnique subjects:\n")
print(length(unique(sth_adult_metadata$subject_id)))







# ==========================================
# STH: ABUNDANCE QUALITY CONTROL
# ==========================================

cat("Matrix dimensions:\n")
print(dim(sth_matrix))

cat("\nDuplicate taxa:\n")
print(sum(duplicated(rownames(sth_matrix))))

cat("\nDuplicate sample IDs:\n")
print(sum(duplicated(colnames(sth_matrix))))

cat("\nMissing abundance values:\n")
print(sum(is.na(sth_matrix)))

cat("\nNegative abundance values:\n")
print(sum(sth_matrix < 0, na.rm = TRUE))

cat("\nZero abundance values:\n")
print(sum(sth_matrix == 0, na.rm = TRUE))

# Sample abundance totals
sth_sample_totals <- colSums(sth_matrix, na.rm = TRUE)

cat("\nSample total summary:\n")
print(summary(sth_sample_totals))

cat("\nSamples below 95:\n")
print(sum(sth_sample_totals < 95))

cat("\nSamples above 105:\n")
print(sum(sth_sample_totals > 105))

cat("\nLowest 10 sample totals:\n")
print(sort(sth_sample_totals)[1:10])

cat("\nSample totals by group:\n")
print(tapply(
  sth_sample_totals,
  sth_adult_metadata$study_condition,
  summary
))







# ==========================================
# STH: TAXON PREVALENCE
# ==========================================

sth_prevalence <- rowSums(sth_matrix > 0)

cat("Completely absent taxa:\n")
print(sum(sth_prevalence == 0))

cat("\nPrevalence categories:\n")
print(table(cut(
  sth_prevalence,
  breaks = c(-1, 0, 5, 25, 50, Inf),
  labels = c(
    "Absent",
    "1-5 samples",
    "6-25 samples",
    "26-50 samples",
    "More than 50"
  )
)))

cat("\nLowest prevalence taxa:\n")
print(head(sort(sth_prevalence), 20))

# Remove only entirely absent taxa
sth_filtered <- sth_matrix[
  sth_prevalence > 0,
  ,
  drop = FALSE
]

cat("\nFiltered matrix dimensions:\n")
print(dim(sth_filtered))

cat("\nRemaining absent taxa:\n")
print(sum(rowSums(sth_filtered > 0) == 0))

cat("\nGroup counts retained:\n")
print(table(sth_adult_metadata$study_condition))

cat("\nSample totals after filtering:\n")
print(summary(colSums(sth_filtered)))


# ==========================================
# STH: ZERO REPLACEMENT AND CLR
# ==========================================

# Primary: half minimum positive abundance
sth_replaced <- sth_filtered

for (j in seq_len(ncol(sth_replaced))) {
  
  x <- sth_replaced[, j]
  zero_idx <- which(x == 0)
  positive_idx <- which(x > 0)
  
  if (length(zero_idx) > 0) {
    
    delta <- min(x[positive_idx]) / 2
    
    x[zero_idx] <- delta
    
    x[positive_idx] <- x[positive_idx] *
      (sum(sth_filtered[, j]) -
         length(zero_idx) * delta) /
      sum(sth_filtered[positive_idx, j])
  }
  
  sth_replaced[, j] <- x
}

# CLR transformation
sth_log <- log(sth_replaced)

sth_clr <- sweep(
  sth_log,
  2,
  colMeans(sth_log),
  "-"
)

cat("Primary CLR dimensions:\n")
print(dim(sth_clr))

cat("\nNon-finite values:\n")
print(sum(!is.finite(sth_clr)))

cat("\nCLR column-sum range:\n")
print(range(colSums(sth_clr)))

cat("\nSample total preservation:\n")
print(max(abs(
  colSums(sth_replaced) - colSums(sth_filtered)
)))

# Alternative: quarter minimum positive abundance
sth_replaced_alt <- sth_filtered

for (j in seq_len(ncol(sth_replaced_alt))) {
  
  x <- sth_replaced_alt[, j]
  zero_idx <- which(x == 0)
  positive_idx <- which(x > 0)
  
  if (length(zero_idx) > 0) {
    
    delta <- min(x[positive_idx]) / 4
    
    x[zero_idx] <- delta
    
    x[positive_idx] <- x[positive_idx] *
      (sum(sth_filtered[, j]) -
         length(zero_idx) * delta) /
      sum(sth_filtered[positive_idx, j])
  }
  
  sth_replaced_alt[, j] <- x
}

sth_log_alt <- log(sth_replaced_alt)

sth_clr_alt <- sweep(
  sth_log_alt,
  2,
  colMeans(sth_log_alt),
  "-"
)

cat("\nAlternative CLR dimensions:\n")
print(dim(sth_clr_alt))

cat("\nAlternative non-finite values:\n")
print(sum(!is.finite(sth_clr_alt)))

cat("\nAlternative CLR column-sum range:\n")
print(range(colSums(sth_clr_alt)))


# ==========================================
# STH: UNADJUSTED DIFFERENTIAL ABUNDANCE
# ==========================================

sth_cases <- which(
  sth_adult_metadata$study_condition == "STH"
)

sth_controls <- which(
  sth_adult_metadata$study_condition == "control"
)

sth_unadj_results <- data.frame(
  Taxon = rownames(sth_clr),
  Mean_STH = NA_real_,
  Mean_Control = NA_real_,
  Hedges_g = NA_real_,
  SE = NA_real_,
  CI_Lower = NA_real_,
  CI_Upper = NA_real_,
  P_value = NA_real_
)

n1 <- length(sth_cases)
n0 <- length(sth_controls)

for (i in seq_len(nrow(sth_clr))) {
  
  x <- sth_clr[i, sth_cases]
  y <- sth_clr[i, sth_controls]
  
  m1 <- mean(x)
  m0 <- mean(y)
  
  s1 <- sd(x)
  s0 <- sd(y)
  
  pooled_sd <- sqrt(
    ((n1 - 1) * s1^2 + (n0 - 1) * s0^2) /
      (n1 + n0 - 2)
  )
  
  d <- (m1 - m0) / pooled_sd
  
  J <- 1 - (3 / (4 * (n1 + n0) - 9))
  
  g <- J * d
  
  se_g <- sqrt(
    (n1 + n0) / (n1 * n0) +
      g^2 / (2 * (n1 + n0 - 2))
  )
  
  test <- t.test(x, y)
  
  sth_unadj_results$Mean_STH[i] <- m1
  sth_unadj_results$Mean_Control[i] <- m0
  sth_unadj_results$Hedges_g[i] <- g
  sth_unadj_results$SE[i] <- se_g
  sth_unadj_results$CI_Lower[i] <- g - 1.96 * se_g
  sth_unadj_results$CI_Upper[i] <- g + 1.96 * se_g
  sth_unadj_results$P_value[i] <- test$p.value
}

sth_unadj_results$FDR <- p.adjust(
  sth_unadj_results$P_value,
  method = "BH"
)

sth_unadj_results <- sth_unadj_results[
  order(sth_unadj_results$FDR),
]

cat("Taxa tested:\n")
print(nrow(sth_unadj_results))

cat("\nFDR significant ( < 0.05 ):\n")
print(sum(sth_unadj_results$FDR < 0.05))

cat("\nPositive effects:\n")
print(sum(sth_unadj_results$Hedges_g > 0))

cat("\nNegative effects:\n")
print(sum(sth_unadj_results$Hedges_g < 0))

cat("\nTop 15 taxa:\n")
print(head(sth_unadj_results, 15))








# ==========================================
# STH: AGE- AND GENDER-ADJUSTED ANALYSIS
# ==========================================

sth_model_metadata <- sth_adult_metadata

sth_model_metadata$study_condition <- relevel(
  factor(sth_model_metadata$study_condition),
  ref = "control"
)

sth_model_metadata$gender <- factor(
  sth_model_metadata$gender
)

cat("Group levels:\n")
print(levels(sth_model_metadata$study_condition))

cat("\nGender levels:\n")
print(levels(sth_model_metadata$gender))

cat("\nMissing age or gender:\n")
print(sum(
  !complete.cases(
    sth_model_metadata[, c("age", "gender", "study_condition")]
  )
))

sth_adjusted_results <- data.frame(
  Taxon = rownames(sth_clr),
  Adjusted_Coefficient = NA_real_,
  SE = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(sth_clr))) {
  
  model_data <- data.frame(
    CLR = as.numeric(sth_clr[i, ]),
    study_condition = sth_model_metadata$study_condition,
    age = sth_model_metadata$age,
    gender = sth_model_metadata$gender
  )
  
  fit <- lm(
    CLR ~ study_condition + age + gender,
    data = model_data
  )
  
  coef_table <- summary(fit)$coefficients
  
  sth_adjusted_results$Adjusted_Coefficient[i] <-
    coef_table["study_conditionSTH", "Estimate"]
  
  sth_adjusted_results$SE[i] <-
    coef_table["study_conditionSTH", "Std. Error"]
  
  sth_adjusted_results$P_value[i] <-
    coef_table["study_conditionSTH", "Pr(>|t|)"]
}

sth_adjusted_results$FDR <- p.adjust(
  sth_adjusted_results$P_value,
  method = "BH"
)

sth_adjusted_results <- sth_adjusted_results[
  order(sth_adjusted_results$FDR),
]

cat("\nTaxa tested:\n")
print(nrow(sth_adjusted_results))

cat("\nFDR significant ( < 0.05 ):\n")
print(sum(sth_adjusted_results$FDR < 0.05))

cat("\nPositive adjusted effects:\n")
print(sum(sth_adjusted_results$Adjusted_Coefficient > 0))

cat("\nNegative adjusted effects:\n")
print(sum(sth_adjusted_results$Adjusted_Coefficient < 0))

cat("\nTop 15 adjusted taxa:\n")
print(head(sth_adjusted_results, 15))






# ==========================================
# STH: UNADJUSTED VS ADJUSTED COMPARISON
# ==========================================

sth_comparison <- merge(
  sth_unadj_results[, c("Taxon", "Hedges_g", "FDR")],
  sth_adjusted_results[, c("Taxon", "Adjusted_Coefficient", "FDR")],
  by = "Taxon",
  suffixes = c("_Unadjusted", "_Adjusted")
)

cat("Taxa compared:\n")
print(nrow(sth_comparison))

cat("\nUnadjusted significant:\n")
print(sum(sth_comparison$FDR_Unadjusted < 0.05))

cat("\nAdjusted significant:\n")
print(sum(sth_comparison$FDR_Adjusted < 0.05))

cat("\nSignificant in both:\n")
print(sum(
  sth_comparison$FDR_Unadjusted < 0.05 &
    sth_comparison$FDR_Adjusted < 0.05
))

cat("\nOnly unadjusted significant:\n")
print(sum(
  sth_comparison$FDR_Unadjusted < 0.05 &
    sth_comparison$FDR_Adjusted >= 0.05
))

cat("\nOnly adjusted significant:\n")
print(sum(
  sth_comparison$FDR_Unadjusted >= 0.05 &
    sth_comparison$FDR_Adjusted < 0.05
))

cat("\nSame direction:\n")
print(sum(
  sign(sth_comparison$Hedges_g) ==
    sign(sth_comparison$Adjusted_Coefficient)
))

cat("\nSpearman correlation:\n")
print(cor(
  sth_comparison$Hedges_g,
  sth_comparison$Adjusted_Coefficient,
  method = "spearman"
))

cat("\nPearson correlation:\n")
print(cor(
  sth_comparison$Hedges_g,
  sth_comparison$Adjusted_Coefficient,
  method = "pearson"
))



# ==========================================
# STH: ZERO-REPLACEMENT SENSITIVITY
# ==========================================

# Unadjusted alternative analysis
sth_unadj_alt <- data.frame(
  Taxon = rownames(sth_clr_alt),
  Hedges_g = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(sth_clr_alt))) {
  
  x <- sth_clr_alt[i, sth_cases]
  y <- sth_clr_alt[i, sth_controls]
  
  n1 <- length(x)
  n0 <- length(y)
  
  pooled_sd <- sqrt(
    ((n1 - 1) * var(x) + (n0 - 1) * var(y)) /
      (n1 + n0 - 2)
  )
  
  d <- (mean(x) - mean(y)) / pooled_sd
  J <- 1 - (3 / (4 * (n1 + n0) - 9))
  
  sth_unadj_alt$Hedges_g[i] <- J * d
  sth_unadj_alt$P_value[i] <- t.test(x, y)$p.value
}

sth_unadj_alt$FDR <- p.adjust(
  sth_unadj_alt$P_value,
  method = "BH"
)

# Adjusted alternative analysis
sth_adjusted_alt <- data.frame(
  Taxon = rownames(sth_clr_alt),
  Adjusted_Coefficient = NA_real_,
  P_value = NA_real_
)

for (i in seq_len(nrow(sth_clr_alt))) {
  
  model_data <- data.frame(
    CLR = as.numeric(sth_clr_alt[i, ]),
    study_condition = sth_model_metadata$study_condition,
    age = sth_model_metadata$age,
    gender = sth_model_metadata$gender
  )
  
  fit <- lm(
    CLR ~ study_condition + age + gender,
    data = model_data
  )
  
  coef_table <- summary(fit)$coefficients
  
  sth_adjusted_alt$Adjusted_Coefficient[i] <-
    coef_table["study_conditionSTH", "Estimate"]
  
  sth_adjusted_alt$P_value[i] <-
    coef_table["study_conditionSTH", "Pr(>|t|)"]
}

sth_adjusted_alt$FDR <- p.adjust(
  sth_adjusted_alt$P_value,
  method = "BH"
)

# Compare primary and alternative results
cat("Unadjusted primary significant:\n")
print(sum(sth_unadj_results$FDR < 0.05))

cat("\nUnadjusted alternative significant:\n")
print(sum(sth_unadj_alt$FDR < 0.05))

cat("\nUnadjusted effect correlation:\n")
print(cor(
  sth_unadj_results$Hedges_g,
  sth_unadj_alt$Hedges_g,
  method = "pearson"
))

cat("\nUnadjusted same direction:\n")
print(sum(
  sign(sth_unadj_results$Hedges_g) ==
    sign(sth_unadj_alt$Hedges_g)
))

cat("\nAdjusted primary significant:\n")
print(sum(sth_adjusted_results$FDR < 0.05))

cat("\nAdjusted alternative significant:\n")
print(sum(sth_adjusted_alt$FDR < 0.05))

cat("\nAdjusted coefficient correlation:\n")
print(cor(
  sth_adjusted_results$Adjusted_Coefficient,
  sth_adjusted_alt$Adjusted_Coefficient,
  method = "pearson"
))

cat("\nAdjusted same direction:\n")
print(sum(
  sign(sth_adjusted_results$Adjusted_Coefficient) ==
    sign(sth_adjusted_alt$Adjusted_Coefficient)
))






# ==========================================
# STH: CORRECTED ZERO-REPLACEMENT COMPARISON
# ==========================================

# Unadjusted: match by taxon name
sth_unadj_sensitivity <- merge(
  sth_unadj_results[, c("Taxon", "Hedges_g", "FDR")],
  sth_unadj_alt[, c("Taxon", "Hedges_g", "FDR")],
  by = "Taxon",
  suffixes = c("_Primary", "_Alternative")
)

cat("Unadjusted taxa matched:\n")
print(nrow(sth_unadj_sensitivity))

cat("\nUnadjusted effect correlation:\n")
print(cor(
  sth_unadj_sensitivity$Hedges_g_Primary,
  sth_unadj_sensitivity$Hedges_g_Alternative,
  method = "pearson"
))

cat("\nUnadjusted same direction:\n")
print(sum(
  sign(sth_unadj_sensitivity$Hedges_g_Primary) ==
    sign(sth_unadj_sensitivity$Hedges_g_Alternative)
))

cat("\nUnadjusted significant in both:\n")
print(sum(
  sth_unadj_sensitivity$FDR_Primary < 0.05 &
    sth_unadj_sensitivity$FDR_Alternative < 0.05
))

# Adjusted: match by taxon name
sth_adjusted_sensitivity <- merge(
  sth_adjusted_results[, c("Taxon", "Adjusted_Coefficient", "FDR")],
  sth_adjusted_alt[, c("Taxon", "Adjusted_Coefficient", "FDR")],
  by = "Taxon",
  suffixes = c("_Primary", "_Alternative")
)

cat("\nAdjusted taxa matched:\n")
print(nrow(sth_adjusted_sensitivity))

cat("\nAdjusted coefficient correlation:\n")
print(cor(
  sth_adjusted_sensitivity$Adjusted_Coefficient_Primary,
  sth_adjusted_sensitivity$Adjusted_Coefficient_Alternative,
  method = "pearson"
))

cat("\nAdjusted same direction:\n")
print(sum(
  sign(sth_adjusted_sensitivity$Adjusted_Coefficient_Primary) ==
    sign(sth_adjusted_sensitivity$Adjusted_Coefficient_Alternative)
))

cat("\nAdjusted significant in both:\n")
print(sum(
  sth_adjusted_sensitivity$FDR_Primary < 0.05 &
    sth_adjusted_sensitivity$FDR_Alternative < 0.05
))


# ==========================================
# STH: SAVE FINAL RESULTS AND REPORT
# ==========================================

out_dir <- "D:/STH_inspection"

dir.create(
  out_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# Save analysis tables
write.csv(
  sth_unadj_results,
  file.path(out_dir, "STH_Unadjusted_Results.csv"),
  row.names = FALSE
)

write.csv(
  sth_adjusted_results,
  file.path(out_dir, "STH_Adjusted_Results.csv"),
  row.names = FALSE
)

write.csv(
  sth_unadj_alt,
  file.path(out_dir, "STH_Unadjusted_Alternative_Replacement.csv"),
  row.names = FALSE
)

write.csv(
  sth_adjusted_alt,
  file.path(out_dir, "STH_Adjusted_Alternative_Replacement.csv"),
  row.names = FALSE
)

write.csv(
  sth_comparison,
  file.path(out_dir, "STH_Unadjusted_vs_Adjusted.csv"),
  row.names = FALSE
)

write.csv(
  sth_unadj_sensitivity,
  file.path(out_dir, "STH_Unadjusted_Zero_Replacement_Sensitivity.csv"),
  row.names = FALSE
)

write.csv(
  sth_adjusted_sensitivity,
  file.path(out_dir, "STH_Adjusted_Zero_Replacement_Sensitivity.csv"),
  row.names = FALSE
)

# Final summary
sth_final_summary <- data.frame(
  Dataset = "RubelMA_2020",
  Disease = "Soil-transmitted helminth (STH)",
  Original_Samples = ncol(sth_all),
  Eligible_Samples = ncol(sth_filtered),
  STH_Cases = sum(sth_adult_metadata$study_condition == "STH"),
  Controls = sum(sth_adult_metadata$study_condition == "control"),
  Unique_Subjects = length(unique(sth_adult_metadata$subject_id)),
  Original_Taxa = nrow(sth_matrix),
  Retained_Taxa = nrow(sth_filtered),
  Removed_Absent_Taxa = sum(sth_prevalence == 0),
  Unadjusted_Significant = sum(sth_unadj_results$FDR < 0.05),
  Adjusted_Significant = sum(sth_adjusted_results$FDR < 0.05),
  Alternative_Unadjusted_Significant = sum(sth_unadj_alt$FDR < 0.05),
  Alternative_Adjusted_Significant = sum(sth_adjusted_alt$FDR < 0.05),
  Unadjusted_Sensitivity_Correlation =
    cor(sth_unadj_sensitivity$Hedges_g_Primary,
        sth_unadj_sensitivity$Hedges_g_Alternative),
  Adjusted_Sensitivity_Correlation =
    cor(sth_adjusted_sensitivity$Adjusted_Coefficient_Primary,
        sth_adjusted_sensitivity$Adjusted_Coefficient_Alternative)
)

write.csv(
  sth_final_summary,
  file.path(out_dir, "STH_Final_Summary.csv"),
  row.names = FALSE
)

# Report
sth_report <- c(
  "STH COHORT ANALYSIS REPORT",
  "Dataset: RubelMA_2020",
  "",
  "ELIGIBILITY",
  paste("Original samples:", ncol(sth_all)),
  paste("Eligible adult/senior samples:", ncol(sth_filtered)),
  paste("STH cases:", sum(sth_adult_metadata$study_condition == "STH")),
  paste("Controls:", sum(sth_adult_metadata$study_condition == "control")),
  paste("Unique subjects:", length(unique(sth_adult_metadata$subject_id))),
  "All eligible samples were stool samples.",
  "All participants were from Cameroon and sequenced using Illumina HiSeq.",
  "Adult eligibility was based on adult or senior age categories.",
  "",
  "QUALITY CONTROL AND PREPROCESSING",
  paste("Original taxa:", nrow(sth_matrix)),
  paste("Entirely absent taxa removed:", sum(sth_prevalence == 0)),
  paste("Retained taxa:", nrow(sth_filtered)),
  "No duplicate taxa, duplicate sample IDs, missing values or negative abundances were detected.",
  "Two control samples had totals below 95 and were retained and flagged.",
  "Primary zero replacement: half the minimum positive abundance per sample.",
  "Sensitivity replacement: quarter the minimum positive abundance per sample.",
  "Sample totals were preserved during zero replacement.",
  "CLR matrices contained no non-finite values.",
  "",
  "UNADJUSTED ANALYSIS",
  paste("Taxa tested:", nrow(sth_unadj_results)),
  paste("FDR significant:", sum(sth_unadj_results$FDR < 0.05)),
  "",
  "AGE- AND GENDER-ADJUSTED ANALYSIS",
  "Model: CLR abundance ~ study condition + age + gender.",
  paste("Taxa tested:", nrow(sth_adjusted_results)),
  paste("FDR significant:", sum(sth_adjusted_results$FDR < 0.05)),
  "",
  "UNADJUSTED VS ADJUSTED",
  paste("Significant in both:", sum(
    sth_comparison$FDR_Unadjusted < 0.05 &
      sth_comparison$FDR_Adjusted < 0.05
  )),
  paste("Unadjusted only:", sum(
    sth_comparison$FDR_Unadjusted < 0.05 &
      sth_comparison$FDR_Adjusted >= 0.05
  )),
  paste("Adjusted only:", sum(
    sth_comparison$FDR_Unadjusted >= 0.05 &
      sth_comparison$FDR_Adjusted < 0.05
  )),
  paste("Same effect direction:",
        sum(sign(sth_comparison$Hedges_g) ==
              sign(sth_comparison$Adjusted_Coefficient)),
        "of", nrow(sth_comparison)),
  paste("Spearman correlation:",
        cor(sth_comparison$Hedges_g,
            sth_comparison$Adjusted_Coefficient,
            method = "spearman")),
  "",
  "ZERO-REPLACEMENT SENSITIVITY",
  paste("Unadjusted primary significant:",
        sum(sth_unadj_results$FDR < 0.05)),
  paste("Unadjusted alternative significant:",
        sum(sth_unadj_alt$FDR < 0.05)),
  paste("Unadjusted effect correlation:",
        cor(sth_unadj_sensitivity$Hedges_g_Primary,
            sth_unadj_sensitivity$Hedges_g_Alternative)),
  paste("Adjusted primary significant:",
        sum(sth_adjusted_results$FDR < 0.05)),
  paste("Adjusted alternative significant:",
        sum(sth_adjusted_alt$FDR < 0.05)),
  paste("Adjusted coefficient correlation:",
        cor(sth_adjusted_sensitivity$Adjusted_Coefficient_Primary,
            sth_adjusted_sensitivity$Adjusted_Coefficient_Alternative)),
  "",
  "LIMITATIONS",
  "The STH group contains heterogeneous parasite infections and recorded co-infections.",
  "The results therefore represent associations with the study's STH case group,",
  "not necessarily isolated helminth infection effects.",
  "This is a single cohort; cross-study replication and disease-specificity scoring",
  "have not yet been performed.",
  "Associations do not establish causality."
)

writeLines(
  sth_report,
  file.path(out_dir, "STH_Analysis_Report.txt")
)

cat("Saved files:\n")
print(list.files(out_dir))

cat("\nFinal summary:\n")
print(sth_final_summary)



david_all <- readRDS(
  "D:/FYP_clean_data/DavidLA_2015_relative_abundance.rds"
)

david_metadata <- as.data.frame(
  SummarizedExperiment::colData(david_all)
)

cat("Class:\n")
print(class(david_all))

cat("\nAbundance dimensions:\n")
print(dim(david_all))

cat("\nMetadata dimensions:\n")
print(dim(david_metadata))

cat("\nMetadata columns:\n")
print(colnames(david_metadata))






cat("Study:\n")
print(table(david_metadata$study_name, useNA = "ifany"))

cat("\nStudy conditions:\n")
print(table(david_metadata$study_condition, useNA = "ifany"))

cat("\nDisease labels:\n")
print(table(david_metadata$disease, useNA = "ifany"))

cat("\nBody sites:\n")
print(table(david_metadata$body_site, useNA = "ifany"))

cat("\nAge categories:\n")
print(table(david_metadata$age_category, useNA = "ifany"))

cat("\nSequencing platforms:\n")
print(table(david_metadata$sequencing_platform, useNA = "ifany"))

cat("\nUnique subjects:\n")
print(length(unique(david_metadata$subject_id)))

cat("\nMissing subject IDs:\n")
print(sum(is.na(david_metadata$subject_id)))

cat("\nDisease subtypes:\n")
print(table(david_metadata$disease_subtype, useNA = "ifany"))




cat("Samples per subject:\n")
print(sort(table(david_metadata$subject_id), decreasing = TRUE))

cat("\nCondition by age category:\n")
print(table(
  david_metadata$study_condition,
  david_metadata$age_category,
  useNA = "ifany"
))

cat("\nCondition by subject:\n")
print(table(
  david_metadata$subject_id,
  david_metadata$study_condition
))

cat("\nCollection days:\n")
print(summary(david_metadata$days_from_first_collection))

cat("\nBody subsites:\n")
print(table(david_metadata$body_subsite, useNA = "ifany"))




david_check <- data.frame(
  sample_id = rownames(david_metadata),
  subject_id = david_metadata$subject_id,
  condition = david_metadata$study_condition,
  age_category = david_metadata$age_category,
  body_subsite = david_metadata$body_subsite,
  collection_day = david_metadata$days_from_first_collection
)

cat("Sample type by condition:\n")
print(table(david_check$condition, david_check$body_subsite))

cat("\nSample type by age category:\n")
print(table(david_check$age_category, david_check$body_subsite))

cat("\nAll sample-level records:\n")
print(david_check[order(david_check$subject_id,
                        david_check$collection_day), ],
      row.names = FALSE)






# ==========================================
# DAVID: RESTRICT TO STOOL SAMPLES
# ==========================================

david_stool_metadata <- david_metadata[
  david_metadata$body_subsite == "stool",
  ,
  drop = FALSE
]

david_stool <- SummarizedExperiment::assay(
  david_all, 1
)[, rownames(david_stool_metadata), drop = FALSE]

cat("Stool abundance dimensions:\n")
print(dim(david_stool))

cat("\nCondition counts:\n")
print(table(david_stool_metadata$study_condition))

cat("\nAge category by condition:\n")
print(table(
  david_stool_metadata$study_condition,
  david_stool_metadata$age_category
))

cat("\nUnique subjects by condition:\n")
print(tapply(
  david_stool_metadata$subject_id,
  david_stool_metadata$study_condition,
  function(x) length(unique(x))
))

cat("\nRepeated stool samples per subject:\n")
print(sort(
  table(david_stool_metadata$subject_id),
  decreasing = TRUE
))

cat("\nCollection days:\n")
print(table(david_stool_metadata$days_from_first_collection))









# ==========================================
# DAVID: STOOL-ONLY QUALITY CONTROL
# ==========================================

cat("Duplicate taxa:\n")
print(anyDuplicated(rownames(david_stool)))

cat("\nDuplicate sample IDs:\n")
print(anyDuplicated(colnames(david_stool)))

cat("\nMissing values:\n")
print(sum(is.na(david_stool)))

cat("\nNegative values:\n")
print(sum(david_stool < 0, na.rm = TRUE))

cat("\nZero values:\n")
print(sum(david_stool == 0, na.rm = TRUE))

cat("\nSample abundance totals:\n")
david_sample_totals <- colSums(david_stool)
print(summary(david_sample_totals))

cat("\nSamples below 95:\n")
print(david_sample_totals[david_sample_totals < 95])

cat("\nSamples above 105:\n")
print(david_sample_totals[david_sample_totals > 105])

cat("\nTaxa prevalence:\n")
david_prevalence <- rowSums(david_stool > 0)
print(table(cut(
  david_prevalence,
  breaks = c(-1, 0, 5, 25, 50, 24),
  labels = c("Absent", "1-5", "6-24", "25-50", ">50"),
  include.lowest = TRUE
)))



# ==========================================
# DAVID: REMOVE ABSENT TAXA
# ==========================================

david_keep_taxa <- david_prevalence > 0

david_stool_filtered <- david_stool[
  david_keep_taxa,
  ,
  drop = FALSE
]

cat("Original dimensions:\n")
print(dim(david_stool))

cat("\nFiltered dimensions:\n")
print(dim(david_stool_filtered))

cat("\nRemoved taxa:\n")
print(sum(!david_keep_taxa))

cat("\nRemaining absent taxa:\n")
print(sum(rowSums(david_stool_filtered > 0) == 0))

cat("\nGroup sample counts:\n")
print(table(david_stool_metadata$study_condition))




# ==========================================
# DAVID: ZERO REPLACEMENT AND CLR
# ==========================================

david_replaced <- david_stool_filtered

for (j in seq_len(ncol(david_replaced))) {
  
  x <- david_stool_filtered[, j]
  zero_idx <- x == 0
  positive_idx <- x > 0
  
  delta <- min(x[positive_idx]) / 2
  
  david_replaced[zero_idx, j] <- delta
  
  david_replaced[positive_idx, j] <-
    x[positive_idx] *
    (sum(x) - sum(zero_idx) * delta) /
    sum(x[positive_idx])
}

# CLR transformation
david_clr <- apply(
  david_replaced,
  2,
  function(x) {
    log(x) - mean(log(x))
  }
)

cat("Replaced matrix dimensions:\n")
print(dim(david_replaced))

cat("\nCLR matrix dimensions:\n")
print(dim(david_clr))

cat("\nNon-finite CLR values:\n")
print(sum(!is.finite(david_clr)))

cat("\nCLR column sums:\n")
print(summary(colSums(david_clr)))

cat("\nOriginal versus replaced sample totals:\n")
print(max(abs(
  colSums(david_stool_filtered) -
    colSums(david_replaced)
)))







# ==========================================
# DAVID: DEBUG ZERO REPLACEMENT
# ==========================================

cat("Positive taxa per sample:\n")
print(colSums(david_stool_filtered > 0))

cat("\nZero taxa per sample:\n")
print(colSums(david_stool_filtered == 0))

cat("\nSample totals after filtering:\n")
print(colSums(david_stool_filtered))

cat("\nNon-finite values in replaced matrix:\n")
print(colSums(!is.finite(david_replaced)))

cat("\nSamples containing non-finite values:\n")
print(colnames(david_replaced)[
  colSums(!is.finite(david_replaced)) > 0
])

cat("\nMinimum and maximum replaced values:\n")
print(range(david_replaced, na.rm = TRUE))







# ==========================================
# DAVID: CORRECTED ZERO REPLACEMENT + CLR
# ==========================================

david_replaced <- david_stool_filtered

for (j in seq_len(ncol(david_replaced))) {
  
  x <- david_stool_filtered[, j]
  zero_idx <- x == 0
  positive_idx <- x > 0
  
  n_zero <- sum(zero_idx)
  
  if (n_zero > 0) {
    
    delta <- min(
      min(x[positive_idx]) / 2,
      sum(x) / (2 * n_zero)
    )
    
    david_replaced[zero_idx, j] <- delta
    
    david_replaced[positive_idx, j] <-
      x[positive_idx] *
      (sum(x) - n_zero * delta) /
      sum(x[positive_idx])
  }
}

# CLR transformation
david_clr <- apply(
  david_replaced,
  2,
  function(x) log(x) - mean(log(x))
)

cat("Replaced abundance range:\n")
print(range(david_replaced))

cat("\nNegative replaced values:\n")
print(sum(david_replaced < 0))

cat("\nNon-finite replaced values:\n")
print(sum(!is.finite(david_replaced)))

cat("\nCLR dimensions:\n")
print(dim(david_clr))

cat("\nNon-finite CLR values:\n")
print(sum(!is.finite(david_clr)))

cat("\nCLR column sums:\n")
print(summary(colSums(david_clr)))

cat("\nMaximum sample-total difference:\n")
print(max(abs(
  colSums(david_stool_filtered) -
    colSums(david_replaced)
)))





# ==========================================
# DAVID: EXPLORATORY UNADJUSTED ANALYSIS
# ==========================================

case_ids <- rownames(david_stool_metadata)[
  david_stool_metadata$study_condition == "acute_diarrhoea"
]

control_ids <- rownames(david_stool_metadata)[
  david_stool_metadata$study_condition == "control"
]

david_results <- data.frame(
  Taxon = rownames(david_clr),
  Mean_Case = NA_real_,
  Mean_Control = NA_real_,
  Hedges_g = NA_real_,
  SE = NA_real_,
  CI_Lower = NA_real_,
  CI_Upper = NA_real_,
  P_value = NA_real_
)

n_case <- length(case_ids)
n_control <- length(control_ids)
df <- n_case + n_control - 2
J <- 1 - (3 / (4 * df - 1))

for (i in seq_len(nrow(david_clr))) {
  
  x <- david_clr[i, case_ids]
  y <- david_clr[i, control_ids]
  
  mean_diff <- mean(x) - mean(y)
  
  pooled_sd <- sqrt(
    ((n_case - 1) * var(x) +
       (n_control - 1) * var(y)) / df
  )
  
  g <- J * mean_diff / pooled_sd
  
  test <- t.test(x, y, var.equal = FALSE)
  
  david_results$Mean_Case[i] <- mean(x)
  david_results$Mean_Control[i] <- mean(y)
  david_results$Hedges_g[i] <- g
  david_results$SE[i] <- sqrt(
    (n_case + n_control) / (n_case * n_control) +
      g^2 / (2 * df)
  )
  david_results$CI_Lower[i] <-
    g - 1.96 * david_results$SE[i]
  david_results$CI_Upper[i] <-
    g + 1.96 * david_results$SE[i]
  david_results$P_value[i] <- test$p.value
}

david_results$FDR <- p.adjust(
  david_results$P_value,
  method = "BH"
)

david_results <- david_results[
  order(david_results$FDR),
]

cat("Cases:", n_case, "\n")
cat("Controls:", n_control, "\n")
cat("Taxa tested:", nrow(david_results), "\n")

cat("\nFDR significant ( < 0.05 ):\n")
print(sum(david_results$FDR < 0.05))

cat("\nTop 15 taxa:\n")
print(head(david_results, 15))




# ==========================================
# DAVID: ALTERNATIVE ZERO REPLACEMENT
# ==========================================

david_replaced_alt <- david_stool_filtered

for (j in seq_len(ncol(david_replaced_alt))) {
  
  x <- david_stool_filtered[, j]
  zero_idx <- x == 0
  positive_idx <- x > 0
  n_zero <- sum(zero_idx)
  
  if (n_zero > 0) {
    
    delta <- min(
      min(x[positive_idx]) / 4,
      sum(x) / (2 * n_zero)
    )
    
    david_replaced_alt[zero_idx, j] <- delta
    
    david_replaced_alt[positive_idx, j] <-
      x[positive_idx] *
      (sum(x) - n_zero * delta) /
      sum(x[positive_idx])
  }
}

david_clr_alt <- apply(
  david_replaced_alt,
  2,
  function(x) log(x) - mean(log(x))
)

# Calculate alternative effect estimates
david_alt_results <- data.frame(
  Taxon = rownames(david_clr_alt),
  Hedges_g_alt = NA_real_,
  P_value_alt = NA_real_
)

for (i in seq_len(nrow(david_clr_alt))) {
  
  x <- david_clr_alt[i, case_ids]
  y <- david_clr_alt[i, control_ids]
  
  pooled_sd <- sqrt(
    ((n_case - 1) * var(x) +
       (n_control - 1) * var(y)) / df
  )
  
  david_alt_results$Hedges_g_alt[i] <-
    J * (mean(x) - mean(y)) / pooled_sd
  
  david_alt_results$P_value_alt[i] <-
    t.test(x, y, var.equal = FALSE)$p.value
}

david_alt_results$FDR_alt <- p.adjust(
  david_alt_results$P_value_alt,
  method = "BH"
)

# Match by taxon name
david_sensitivity <- merge(
  david_results[, c("Taxon", "Hedges_g", "FDR")],
  david_alt_results,
  by = "Taxon"
)

cat("Alternative CLR non-finite values:\n")
print(sum(!is.finite(david_clr_alt)))

cat("\nAlternative significant taxa:\n")
print(sum(david_alt_results$FDR_alt < 0.05))

cat("\nPrimary significant taxa:\n")
print(sum(david_sensitivity$FDR < 0.05))

cat("\nSignificant in both:\n")
print(sum(
  david_sensitivity$FDR < 0.05 &
    david_sensitivity$FDR_alt < 0.05
))

cat("\nEffect-size correlation:\n")
print(cor(
  david_sensitivity$Hedges_g,
  david_sensitivity$Hedges_g_alt,
  use = "complete.obs"
))

cat("\nSame effect direction:\n")
print(sum(
  sign(david_sensitivity$Hedges_g) ==
    sign(david_sensitivity$Hedges_g_alt)
))


cat("Significant in both analyses:\n")
print(sum(
  david_sensitivity$FDR < 0.05 &
    david_sensitivity$FDR_alt < 0.05
))

cat("\nPrimary only:\n")
print(sum(
  david_sensitivity$FDR < 0.05 &
    david_sensitivity$FDR_alt >= 0.05
))

cat("\nAlternative only:\n")
print(sum(
  david_sensitivity$FDR >= 0.05 &
    david_sensitivity$FDR_alt < 0.05
))



cat("Significant in both:\n")
print(sum((david_sensitivity$FDR < 0.05) &
            (david_sensitivity$FDR_alt < 0.05)))

cat("Primary only:\n")
print(sum((david_sensitivity$FDR < 0.05) &
            (david_sensitivity$FDR_alt >= 0.05)))

cat("Alternative only:\n")
print(sum((david_sensitivity$FDR >= 0.05) &
            (david_sensitivity$FDR_alt < 0.05)))




# ==========================================
# DAVID: SAVE FINAL ANALYSIS FILES
# ==========================================

out_dir <- "D:/David_inspection"

dir.create(
  out_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

write.csv(
  david_results,
  file.path(out_dir, "David_Unadjusted_Results.csv"),
  row.names = FALSE
)

write.csv(
  david_alt_results,
  file.path(out_dir, "David_Unadjusted_Alternative_Replacement.csv"),
  row.names = FALSE
)

write.csv(
  david_sensitivity,
  file.path(out_dir, "David_Zero_Replacement_Sensitivity.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(david_clr),
  file.path(out_dir, "David_CLR_Matrix.csv")
)

write.csv(
  as.data.frame(david_clr_alt),
  file.path(out_dir, "David_CLR_Alternative_Matrix.csv")
)

write.csv(
  david_stool_metadata,
  file.path(out_dir, "David_Eligible_Metadata.csv")
)

write.csv(
  as.data.frame(david_stool_filtered),
  file.path(out_dir, "David_Filtered_Abundance.csv")
)

cat("Saved files:\n")
print(list.files(out_dir))








# ==========================================
# HEITZ-BUSCHART: INITIAL DATASET INSPECTION
# ==========================================

file_path <- "D:/FYP_clean_data/Heitz-BuschartA_2016_relative_abundance.rds"

if (!file.exists(file_path)) {
  cat("File not found. Matching files:\n")
  print(list.files(
    "D:/FYP_clean_data",
    pattern = "Heitz|Buschart",
    ignore.case = TRUE
  ))
} else {
  
  t1d_all <- readRDS(file_path)
  
  t1d_metadata <- as.data.frame(
    SummarizedExperiment::colData(t1d_all)
  )
  
  cat("Dataset class:\n")
  print(class(t1d_all))
  
  cat("\nAbundance dimensions:\n")
  print(dim(t1d_all))
  
  cat("\nMetadata dimensions:\n")
  print(dim(t1d_metadata))
  
  cat("\nMetadata columns:\n")
  print(colnames(t1d_metadata))
  
  cat("\nStudy:\n")
  print(table(t1d_metadata$study_name, useNA = "ifany"))
  
  cat("\nConditions:\n")
  print(table(t1d_metadata$study_condition, useNA = "ifany"))
  
  cat("\nDisease labels:\n")
  print(table(t1d_metadata$disease, useNA = "ifany"))
  
  cat("\nBody sites:\n")
  print(table(t1d_metadata$body_site, useNA = "ifany"))
}





# ==========================================
# HEITZ-BUSCHART: ELIGIBILITY VALIDATION
# ==========================================

cat("Age categories:\n")
print(table(t1d_metadata$age_category,
            t1d_metadata$study_condition,
            useNA = "ifany"))

cat("\nAge summary by condition:\n")
print(aggregate(
  age ~ study_condition,
  data = t1d_metadata,
  FUN = function(x) c(
    n = sum(!is.na(x)),
    missing = sum(is.na(x)),
    min = min(x, na.rm = TRUE),
    median = median(x, na.rm = TRUE),
    mean = mean(x, na.rm = TRUE),
    max = max(x, na.rm = TRUE)
  )
))

cat("\nGender by condition:\n")
print(table(t1d_metadata$gender,
            t1d_metadata$study_condition,
            useNA = "ifany"))

cat("\nAntibiotics by condition:\n")
print(table(t1d_metadata$antibiotics_current_use,
            t1d_metadata$study_condition,
            useNA = "ifany"))

cat("\nSequencing platform:\n")
print(table(t1d_metadata$sequencing_platform,
            useNA = "ifany"))

cat("\nDNA extraction kit:\n")
print(table(t1d_metadata$DNA_extraction_kit,
            useNA = "ifany"))

cat("\nUnique subjects:\n")
print(length(unique(t1d_metadata$subject_id)))

cat("\nMissing subject IDs:\n")
print(sum(is.na(t1d_metadata$subject_id)))

cat("\nRepeated subjects:\n")
print(sort(
  table(t1d_metadata$subject_id),
  decreasing = TRUE
))

cat("\nBMI missingness:\n")
print(table(
  is.na(t1d_metadata$BMI),
  t1d_metadata$study_condition
))

cat("\nDisease labels by condition:\n")
print(table(
  t1d_metadata$disease,
  t1d_metadata$study_condition,
  useNA = "ifany"
))





# ==========================================
# HEITZ-BUSCHART: SUBJECT-LEVEL VALIDATION
# ==========================================

t1d_subject_check <- data.frame(
  sample_id = rownames(t1d_metadata),
  subject_id = t1d_metadata$subject_id,
  condition = t1d_metadata$study_condition,
  disease = t1d_metadata$disease,
  age = t1d_metadata$age,
  age_category = t1d_metadata$age_category,
  antibiotics = t1d_metadata$antibiotics_current_use,
  collection_day = t1d_metadata$days_from_first_collection
)

cat("Samples per subject:\n")
print(t1d_subject_check[
  order(t1d_subject_check$subject_id),
])

cat("\nUnique subjects per condition:\n")
print(tapply(
  t1d_subject_check$subject_id,
  t1d_subject_check$condition,
  function(x) length(unique(x))
))

cat("\nSubject-condition combinations:\n")
print(table(
  unique(t1d_subject_check[, c("subject_id", "condition")])$condition
))

cat("\nSubjects appearing in multiple conditions:\n")
subject_groups <- aggregate(
  condition ~ subject_id,
  data = t1d_subject_check,
  FUN = function(x) length(unique(x))
)
print(subject_groups[subject_groups$condition > 1, ])

cat("\nCollection days:\n")
print(table(
  t1d_subject_check$collection_day,
  t1d_subject_check$condition,
  useNA = "ifany"
))

cat("\nAntibiotics by disease label:\n")
print(table(
  t1d_subject_check$antibiotics,
  t1d_subject_check$disease,
  useNA = "ifany"
))







# ==========================================
# HEITZ-BUSCHART: BASELINE SAMPLE SELECTION
# ==========================================

baseline_metadata <- t1d_metadata[
  t1d_metadata$days_from_first_collection == 0,
  ,
  drop = FALSE
]

cat("Baseline dimensions:\n")
print(dim(baseline_metadata))

cat("\nBaseline participants:\n")
print(length(unique(baseline_metadata$subject_id)))

cat("\nBaseline condition counts:\n")
print(table(baseline_metadata$study_condition))

cat("\nBaseline disease labels:\n")
print(table(
  baseline_metadata$disease,
  baseline_metadata$study_condition
))

cat("\nBaseline age categories:\n")
print(table(
  baseline_metadata$age_category,
  baseline_metadata$study_condition
))

cat("\nBaseline age summary:\n")
print(aggregate(
  age ~ study_condition,
  data = baseline_metadata,
  FUN = function(x) c(
    min = min(x),
    median = median(x),
    mean = mean(x),
    max = max(x)
  )
))

cat("\nBaseline antibiotics:\n")
print(table(
  baseline_metadata$antibiotics_current_use,
  baseline_metadata$study_condition
))

cat("\nBaseline gender:\n")
print(table(
  baseline_metadata$gender,
  baseline_metadata$study_condition
))






# ==========================================
# HEITZ-BUSCHART: FINAL ELIGIBILITY RECORD
# ==========================================

dir.create("D:/HeitzBuschart_inspection", showWarnings = FALSE)

t1d_eligibility <- data.frame(
  dataset = "Heitz-BuschartA_2016",
  disease = "Type 1 diabetes",
  original_samples = 53,
  original_cases = 27,
  original_controls = 26,
  unique_subjects = 20,
  baseline_samples = 20,
  baseline_cases = 10,
  baseline_controls = 10,
  repeated_sampling = "Yes; baseline only selected",
  antibiotic_confounding = "All T1D cases exposed; only 2/10 controls exposed",
  mixed_diagnoses = "Present in cases and controls",
  age_range = "5-62 years",
  primary_analysis_eligible = "No",
  decision = "Excluded from primary specificity scoring",
  reason = paste(
    "Small independent sample size, strong confounding between",
    "T1D status and antibiotic exposure, mixed diagnoses,",
    "and broad age range."
  )
)

write.csv(
  t1d_eligibility,
  "D:/HeitzBuschart_inspection/T1D_Eligibility_Summary.csv",
  row.names = FALSE
)

write.csv(
  baseline_metadata,
  "D:/HeitzBuschart_inspection/T1D_Baseline_Metadata.csv",
  row.names = FALSE
)

cat("T1D eligibility documentation saved.\n")
print(list.files("D:/HeitzBuschart_inspection"))



# ==========================================
# KIESER: INITIAL DATASET INSPECTION
# ==========================================

file_path <- "D:/FYP_clean_data/KieserS_2018_relative_abundance.rds"

kieser <- readRDS(file_path)

cat("Dataset class:\n")
print(class(kieser))

cat("\nAbundance dimensions:\n")
print(dim(kieser))

kieser_metadata <- as.data.frame(
  SummarizedExperiment::colData(kieser)
)

cat("\nMetadata dimensions:\n")
print(dim(kieser_metadata))

cat("\nMetadata columns:\n")
print(colnames(kieser_metadata))

cat("\nStudy conditions:\n")
print(table(kieser_metadata$study_condition, useNA = "ifany"))

cat("\nDisease labels:\n")
print(table(kieser_metadata$disease, useNA = "ifany"))





# ==========================================
# SEARCH FOR KIESER DATASET
# ==========================================

cat("Files in FYP_clean_data:\n")

print(
  list.files(
    "D:/FYP_clean_data",
    pattern = "Kieser|kieser",
    recursive = TRUE,
    full.names = TRUE
  )
)

cat("\nAll RDS files with similar names:\n")

print(
  list.files(
    "D:/",
    pattern = "Kieser|kieser",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )
)




# ==========================================
# CHECK REMAINING CANDIDATE DATASETS
# ==========================================

candidate_patterns <- c(
  "Loman",
  "Kieser",
  "LiSS",
  "STEC",
  "diarrhoea"
)

for (pattern in candidate_patterns) {
  cat("\n", pattern, ":\n", sep = "")
  print(
    list.files(
      "D:/FYP_clean_data",
      pattern = pattern,
      recursive = TRUE,
      full.names = TRUE,
      ignore.case = TRUE
    )
  )
}






# ==========================================
# SEARCH ENTIRE D DRIVE FOR DATASET FILES
# ==========================================

cat("Scanning D: drive. This may take a little time...\n")

all_d_files <- list.files(
  "D:/",
  recursive = TRUE,
  full.names = TRUE,
  all.files = TRUE,
  include.dirs = FALSE
)

search_terms <- paste(
  c(
    "loman", "kieser", "liss", "stec",
    "shiga", "toxin", "diarr", "diarrhoea",
    "diarrhea", "escherichia", "ecoli",
    "e.coli", "acute", "infection",
    "gastro", "pathogen", "microbiome",
    "metagenome", "abundance", "relative",
    "kegg", "curated"
  ),
  collapse = "|"
)

matching_files <- all_d_files[
  grepl(
    search_terms,
    basename(all_d_files),
    ignore.case = TRUE
  )
]

cat("\nTotal files scanned:", length(all_d_files), "\n")
cat("Matching filenames:", length(matching_files), "\n\n")

print(matching_files)






# ==========================================
# VINCENT: CHECK EXISTING WORK
# ==========================================

cat("Dataset file:\n")
print(file.info(
  "D:/FYP_clean_data/VincentC_2016_relative_abundance.rds"
))

cat("\nExisting inspection files:\n")
print(
  list.files(
    "D:/VincentC_2016_inspection",
    full.names = TRUE
  )
)

cat("\nExisting analysis files:\n")
print(
  list.files(
    "D:/",
    pattern = "Vincent|CDI",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )
)



# ==========================================
# VINCENT: DATASET AND SUBJECT VALIDATION
# ==========================================

vincent <- readRDS(
  "D:/FYP_clean_data/VincentC_2016_relative_abundance.rds"
)

vincent_metadata <- as.data.frame(
  SummarizedExperiment::colData(vincent)
)

cat("Dataset class:\n")
print(class(vincent))

cat("\nAbundance dimensions:\n")
print(dim(vincent))

cat("\nMetadata dimensions:\n")
print(dim(vincent_metadata))

cat("\nMetadata columns:\n")
print(colnames(vincent_metadata))

cat("\nStudy conditions:\n")
print(table(vincent_metadata$study_condition, useNA = "ifany"))

cat("\nDisease labels:\n")
print(table(vincent_metadata$disease, useNA = "ifany"))

cat("\nBody sites:\n")
print(table(vincent_metadata$body_site, useNA = "ifany"))

cat("\nUnique subjects by condition:\n")
print(tapply(
  vincent_metadata$subject_id,
  vincent_metadata$study_condition,
  function(x) length(unique(x))
))

cat("\nSamples per subject:\n")
print(sort(
  table(vincent_metadata$subject_id),
  decreasing = TRUE
))





# ==========================================
# VINCENT: STRICT CDI AND HEALTHY CONTROLS
# ==========================================

vincent_strict <- vincent_metadata[
  vincent_metadata$disease %in% c("CDI", "healthy"),
  ,
  drop = FALSE
]

cat("Strict disease-label counts:\n")
print(table(vincent_strict$disease))

cat("\nUnique participants per group:\n")
print(tapply(
  vincent_strict$subject_id,
  vincent_strict$disease,
  function(x) length(unique(x))
))

cat("\nCollection days by disease:\n")
print(table(
  vincent_strict$days_from_first_collection,
  vincent_strict$disease,
  useNA = "ifany"
))

cat("\nTreatment by disease:\n")
print(table(
  vincent_strict$treatment,
  vincent_strict$disease,
  useNA = "ifany"
))

cat("\nAntibiotics by disease:\n")
print(table(
  vincent_strict$antibiotics_current_use,
  vincent_strict$disease,
  useNA = "ifany"
))

cat("\nAge categories by disease:\n")
print(table(
  vincent_strict$age_category,
  vincent_strict$disease,
  useNA = "ifany"
))

cat("\nGender by disease:\n")
print(table(
  vincent_strict$gender,
  vincent_strict$disease,
  useNA = "ifany"
))

cat("\nBaseline strict-group counts:\n")
vincent_baseline <- vincent_strict[
  vincent_strict$days_from_first_collection == 0,
  ,
  drop = FALSE
]

print(table(vincent_baseline$disease))

cat("\nBaseline unique participants:\n")
print(tapply(
  vincent_baseline$subject_id,
  vincent_baseline$disease,
  function(x) length(unique(x))
))





# ==========================================
# VINCENT: FINAL ELIGIBILITY RECORD
# ==========================================

dir.create("D:/VincentC_2016_inspection",
           showWarnings = FALSE)

vincent_eligibility <- data.frame(
  dataset = "VincentC_2016",
  disease = "Clostridioides difficile infection",
  original_samples = 229,
  original_CDI_samples = 33,
  original_control_samples = 196,
  strict_CDI_samples = 14,
  strict_healthy_samples = 182,
  unique_CDI_participants = 6,
  unique_healthy_participants = 83,
  baseline_CDI_participants = 6,
  baseline_healthy_participants = 83,
  antibiotic_exposure_CDI = "6/6 exposed",
  antibiotic_exposure_controls = "148/182 exposed",
  age_distribution = "All CDI participants senior; controls include adults and seniors",
  primary_analysis_eligible = "No",
  decision = "Excluded from primary specificity scoring",
  reason = paste(
    "Very small independent CDI group, repeated sampling,",
    "complete antibiotic exposure among CDI participants,",
    "and age-category imbalance."
  )
)

write.csv(
  vincent_eligibility,
  "D:/VincentC_2016_inspection/Vincent_Eligibility_Summary.csv",
  row.names = FALSE
)

write.csv(
  vincent_baseline,
  "D:/VincentC_2016_inspection/Vincent_Strict_Baseline_Metadata.csv",
  row.names = FALSE
)

cat("Vincent eligibility documentation saved.\n")
print(list.files("D:/VincentC_2016_inspection"))





# ==========================================
# LiSS 2016: REVIEW EXISTING INSPECTION
# ==========================================

liss_file <- "D:/FYP_clean_data/LiSS_2016_relative_abundance.rds"
liss_dir  <- "D:/LiSS_2016_MetabolicSyndrome_inspection"

cat("RDS exists:", file.exists(liss_file), "\n")
cat("\nExisting inspection files:\n")
print(list.files(liss_dir, full.names = TRUE))

liss_data <- readRDS(liss_file)

cat("\nObject class:\n")
print(class(liss_data))

cat("\nOriginal dimensions:\n")
print(dim(liss_data))

cat("\nAssay names:\n")
print(assayNames(liss_data))

cat("\nMetadata dimensions:\n")
print(dim(as.data.frame(colData(liss_data))))

cat("\nMetadata columns:\n")
print(names(as.data.frame(colData(liss_data))))








# ==========================================
# LiSS 2016: INSPECT EXISTING RESULTS + METADATA
# ==========================================

liss_metadata <- as.data.frame(colData(liss_data))

cat("Study condition counts:\n")
print(table(liss_metadata$study_condition, useNA = "ifany"))

cat("\nDisease labels:\n")
print(table(liss_metadata$disease, useNA = "ifany"))

cat("\nBody sites:\n")
print(table(liss_metadata$body_site, useNA = "ifany"))

cat("\nUnique participants:\n")
print(length(unique(liss_metadata$subject_id)))

cat("\nSamples per participant:\n")
print(sort(table(liss_metadata$subject_id), decreasing = TRUE))

cat("\nCollection time points:\n")
print(table(liss_metadata$days_from_first_collection, useNA = "ifany"))

cat("\nAge categories:\n")
print(table(liss_metadata$age_category, useNA = "ifany"))

cat("\nGender:\n")
print(table(liss_metadata$gender, useNA = "ifany"))

cat("\nAntibiotic exposure:\n")
print(table(liss_metadata$antibiotics_current_use, useNA = "ifany"))

cat("\nSequencing platform:\n")
print(table(liss_metadata$sequencing_platform, useNA = "ifany"))

# Review existing CSV outputs without changing them
liss_files <- list.files(liss_dir, pattern = "\\.csv$", full.names = TRUE)

for (f in liss_files) {
  cat("\n\n====================================\n")
  cat(basename(f), "\n")
  cat("====================================\n")
  
  x <- read.csv(f, check.names = FALSE)
  
  cat("Dimensions:", dim(x), "\n")
  cat("Columns:\n")
  print(names(x))
  
  if (nrow(x) <= 15) {
    print(x)
  } else {
    print(head(x, 5))
  }
}




# ==========================================
# LiSS 2016: FINAL ELIGIBILITY + ABUNDANCE QC
# ==========================================

liss_abundance <- assay(liss_data, "relative_abundance")

cat("Metadata aligned with abundance columns:\n")
print(identical(colnames(liss_abundance), rownames(liss_metadata)))

cat("\nStudy condition by collection time:\n")
print(table(
  liss_metadata$study_condition,
  liss_metadata$days_from_first_collection,
  useNA = "ifany"
))

cat("\nStudy condition by disease label:\n")
print(table(liss_metadata$study_condition, liss_metadata$disease))

cat("\nParticipants per study condition:\n")
print(tapply(
  liss_metadata$subject_id,
  liss_metadata$study_condition,
  function(x) length(unique(x))
))

cat("\nParticipant IDs by group:\n")
for (grp in unique(liss_metadata$study_condition)) {
  cat("\n", grp, ":\n")
  print(unique(liss_metadata$subject_id[
    liss_metadata$study_condition == grp
  ]))
}

# Abundance quality checks
cat("\nAbundance dimensions:\n")
print(dim(liss_abundance))

cat("\nDuplicate taxon IDs:\n")
print(anyDuplicated(rownames(liss_abundance)))

cat("\nDuplicate sample IDs:\n")
print(anyDuplicated(colnames(liss_abundance)))

cat("\nMissing values:\n")
print(sum(is.na(liss_abundance)))

cat("\nNegative values:\n")
print(sum(liss_abundance < 0, na.rm = TRUE))

cat("\nZero values:\n")
print(sum(liss_abundance == 0, na.rm = TRUE))

cat("\nNon-finite values:\n")
print(sum(!is.finite(liss_abundance)))

cat("\nSample abundance totals:\n")
print(summary(colSums(liss_abundance, na.rm = TRUE)))

cat("\nSamples below 95% total:\n")
print(colSums(liss_abundance)[colSums(liss_abundance) < 95])

cat("\nSamples above 105% total:\n")
print(colSums(liss_abundance)[colSums(liss_abundance) > 105])

cat("\nTaxon prevalence categories:\n")
liss_prevalence <- rowSums(liss_abundance > 0)
print(table(cut(
  liss_prevalence,
  breaks = c(-1, 0, 5, 25, 50, Inf),
  labels = c("Absent", "1-5", "6-25", "26-50", ">50")
)))

cat("\nCompletely absent taxa:\n")
print(sum(rowSums(liss_abundance) == 0))










list.files(
  "D:/FYP_clean_data",
  pattern = "HallAB|Hall",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)



# ==========================================
# SEARCH ENTIRE D DRIVE FOR HALLAB / IBD DATA
# ==========================================

all_files <- list.files(
  "D:/",
  recursive = TRUE,
  full.names = TRUE,
  all.files = FALSE,
  include.dirs = TRUE
)

keywords <- "hall|ibd|crohn|colitis|ulcerative|inflammatory|gut|microbiome|metagenom"

matches <- all_files[
  grepl(keywords, basename(all_files), ignore.case = TRUE) |
    grepl(keywords, dirname(all_files), ignore.case = TRUE)
]

cat("Matching files/folders:", length(matches), "\n")
print(matches)




nielsen_matches <- all_files[
  grepl(
    "nielsen|nielsenhb|bifidobacterium|microbiome",
    basename(all_files),
    ignore.case = TRUE
  ) |
    grepl(
      "nielsen|nielsenhb",
      dirname(all_files),
      ignore.case = TRUE
    )
]

cat("Nielsen-related matches:", length(nielsen_matches), "\n")
print(nielsen_matches)
