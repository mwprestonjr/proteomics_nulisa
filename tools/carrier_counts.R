# Count the number of samples from donors with each genetic risk variant; include
# summary statistics (detailed below). Info comes from GP2 R12 variant report.
# 
# Usage: Rscript tools/carrier_counts.R [results_dir] [cohorts]
#   results_dir  default PROJECT_DIR in config.R
#   cohorts      comma-separated, e.g. p118,p136,p149,p_ppmi (default: every cohort
#                with da_carrier/01_carrier_status.R outputs)
# Run from the repo root.
#
# Results include donors that have been genotyped and are PD or Control phenotype.
# Results include one row per variant, for every gene in the report. Additional 
# results included: 
#   n_carriers           donors carrying the variant (het or hom)
#   n_hom                of those, homozygous
#   n_PD, n_Control      carriers by phenotype
#   n_Female, n_Male     carriers by sex
#   <cohort>             carriers per cohort
#
# Results are printed and written to <results_dir>/da_carrier/carrier_counts_by_variant.csv.

suppressPackageStartupMessages({ library(tidyverse); library(SummarizedExperiment) })
options(width = 250)

invisible(capture.output(source("config.R")))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1 && nzchar(args[1])) PROJECT_DIR <- args[1]
carrier_dir <- file.path(PROJECT_DIR, "da_carrier")

# Donors: PD and Control, genotyped, from each cohort's carrier SE
se_files <- Sys.glob(file.path(carrier_dir, "*", "carrier_status", "se_*_with_carriers.rds"))
names(se_files) <- basename(dirname(dirname(se_files)))
if (length(args) >= 2 && nzchar(args[2]))
  se_files <- se_files[names(se_files) %in% strsplit(args[2], ",")[[1]]]
if (length(se_files) == 0) stop("No carrier status outputs under ", carrier_dir)
cohorts <- names(se_files)
cohorts <- c(sort(cohorts[!grepl("ppmi", cohorts)]), sort(cohorts[grepl("ppmi", cohorts)]))  # PPMI last

donors <- map_dfr(cohorts, function(co)
  as.data.frame(colData(readRDS(se_files[[co]]))) %>%
    filter(phenotype_clean %in% c("PD", "Control"), !is.na(genotype_platform)) %>%
    transmute(cohort = co, GP2ID, phenotype = phenotype_clean, sex = sex_clean)) %>%
  distinct(GP2ID, .keep_all = TRUE)   # a donor in two cohorts counts once (first cohort)

# Carriers per variant (one row per donor and variant)
carriers <- read.csv(file.path(DATA_DIR, VARIANT_REPORT_FILE), stringsAsFactors = FALSE) %>%
  mutate(hom = tolower(trimws(Zygosity)) %in% c("hom", "homozygous")) %>%
  group_by(GP2ID, Gene, Variant_Name) %>%
  summarise(Pathogenicity = dplyr::first(Pathogenicity), hom = any(hom), .groups = "drop") %>%
  inner_join(donors, by = "GP2ID")

counts <- carriers %>%
  group_by(Gene, Variant_Name, Pathogenicity) %>%
  summarise(n_carriers = n(), n_hom = sum(hom),
            n_PD = sum(phenotype == "PD"), n_Control = sum(phenotype == "Control"),
            n_Female = sum(sex %in% "Female"), n_Male = sum(sex %in% "Male"),
            .groups = "drop") %>%
  left_join(carriers %>% dplyr::count(Variant_Name, cohort) %>%
              pivot_wider(names_from = cohort, values_from = n, values_fill = 0),
            by = "Variant_Name") %>%
  select(Gene, Variant_Name, n_carriers, n_hom, n_PD, n_Control, n_Female, n_Male,
         any_of(cohorts), Pathogenicity) %>%
  arrange(desc(n_carriers), Gene, Variant_Name)

out <- file.path(carrier_dir, "carrier_counts_by_variant.csv")
write.csv(counts, out, row.names = FALSE)

n_by <- table(donors$cohort)
cat("Genotyped PD + Control donors:", nrow(donors), "|",
    paste(cohorts, n_by[cohorts], collapse = ", "), "\n")
cat("Variants with at least one carrier:", nrow(counts), "in", n_distinct(counts$Gene), "genes\n\n")
print(as.data.frame(counts %>% select(-Pathogenicity)), row.names = FALSE, right = FALSE)
cat("\nWrote:", out, "\n")
