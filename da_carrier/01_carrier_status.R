# da_carrier 01: carrier status for the carrier differential-abundance analysis
# Description: Adds, for each comparison in CARRIER_GROUPS (da_carrier/carrier_config.R),
#              a carrier status and allele count to preprocessing's merged SE. A donor is only called
#              a non-carrier if they were genotyped; everyone else is NA and is left
#              out of that comparison. Also writes a variant inventory, so the group
#              definitions can be checked against what is actually in the cohort.
#              PPMI only: adds SITE, enroll_year and ppmi_subgroup from the PPMI
#              curated data cut, and excludes donors whose PPMI genetic subgroup
#              conflicts with our call (see da_carrier/carrier_config.R).
#
# Output (CARRIER_STATUS_DIR):
#   se_<cohort>_Neuro220_with_carriers.rds  merged SE plus, per group, colData columns
#                                           alleles_<group> (0, 1, 2, ...; NA = excluded)
#                                           carrier_<group> (Non-carrier / Carrier / NA)
#   carrier_variant_inventory_<cohort>.csv  every variant in the CARRIER_GROUPS genes
#                                           carried by a donor in this cohort
#   carrier_summary_<cohort>.csv            per group: counts, exclusions, checks
#   carrier_status_<cohort>.csv             per sample: status and reason for exclusion



# 0. Setup
library(SummarizedExperiment)
library(tidyverse)

source("config.R")
source("da_carrier/carrier_config.R")

dir.create(CARRIER_STATUS_DIR, showWarnings = FALSE, recursive = TRUE)

se   <- readRDS(SE_MERGED)
meta <- as.data.frame(colData(se))
stopifnot(identical(rownames(meta), colnames(se)))
in_scope <- meta$phenotype_clean %in% c("PD", "Control")     # the DA analysis set
cat("Samples:", nrow(meta), "| PD or Control:", sum(in_scope),
    "| with a GP2ID:", sum(!is.na(meta$GP2ID)), "\n")



# 1. Who was genotyped
# GP2 flags each donor's genotyping in the master key (nba, wgs). A donor without
# a GP2ID (manifest-only metadata, not yet in the release) was not genotyped.
mk <- read.csv(file.path(DATA_DIR, MASTER_KEY_FILE), stringsAsFactors = FALSE)
if (!"wgs" %in% names(mk)) {
  cat("NOTE: master key has no `wgs` column; using a non-empty wgs_label instead\n")
  mk$wgs <- as.integer(!is.na(mk$wgs_label) & trimws(mk$wgs_label) != "")
}
platform <- mk %>%
  filter(GP2ID %in% meta$GP2ID) %>%
  group_by(GP2ID) %>%
  summarise(nba = any(nba %in% 1), wgs = any(wgs %in% 1), .groups = "drop")

variants_all <- read.csv(file.path(DATA_DIR, VARIANT_REPORT_FILE), stringsAsFactors = FALSE)
need <- c("GP2ID", "Gene", "Variant_Name", "Pathogenicity", "Zygosity")
if (!all(need %in% names(variants_all)))
  stop("Variant report lacks column(s): ", paste(setdiff(need, names(variants_all)), collapse = ", "))

meta <- meta %>%
  select(-any_of(c("nba", "wgs"))) %>%                # merged SE carries nba; use the summarized flags
  left_join(platform, by = "GP2ID") %>%
  mutate(in_report = !is.na(GP2ID) & GP2ID %in% variants_all$GP2ID,
         genotype_platform = case_when(
           is.na(GP2ID)  ~ NA_character_,
           wgs %in% TRUE ~ "WGS",
           nba %in% TRUE ~ "NBA",
           in_report     ~ "unknown",                 # in the variant report but not flagged
           TRUE          ~ NA_character_))
stopifnot(identical(meta$SampleName, colnames(se)))

n_unflagged <- sum(meta$genotype_platform %in% "unknown")
if (n_unflagged > 0)
  cat("WARNING:", n_unflagged, "donor(s) appear in the variant report but have neither",
      "nba nor wgs set in the master key; treated as genotyped (platform unknown)\n")

cat("Genotyped (PD or Control):\n")
print(table(platform = meta$genotype_platform[in_scope], useNA = "ifany"))



# 1b. PPMI: site, enrollment year and PPMI's genetic subgroup (da_carrier/carrier_config.R)
meta$ppmi_genes <- NA_character_
if (COHORT == "p_ppmi") {
  if (!file.exists(PPMI_CURATED_FILE)) stop("PPMI curated data cut not found:\n  ", PPMI_CURATED_FILE)
  # the file may be .xlsx content under an .xls name; read by content
  fmt <- readxl::format_from_signature(PPMI_CURATED_FILE)
  read_fn <- if (identical(fmt, "xls")) readxl::read_xls else readxl::read_xlsx
  cur <- read_fn(PPMI_CURATED_FILE, sheet = 1, guess_max = 1e5) %>%
    filter(EVENT_ID == "BL") %>%
    transmute(DONOR_ID = as.character(PATNO), SITE = as.character(SITE),
              enroll_year = as.integer(str_extract(as.character(visit_date), "\\d{4}")),
              ppmi_subgroup = subgroup)
  if (anyDuplicated(cur$DONOR_ID)) stop("PPMI curated data: more than one baseline row per PATNO")

  ix <- match(as.character(meta$DONOR_ID), cur$DONOR_ID)
  meta$enroll_year   <- cur$enroll_year[ix]
  meta$ppmi_subgroup <- cur$ppmi_subgroup[ix]

  # site as a covariate: sites with few PD + Control donors pooled into "other"
  site <- cur$SITE[ix]
  n_site <- table(site[in_scope])
  meta$SITE <- ifelse(is.na(site), NA_character_,
                      ifelse(site %in% names(n_site)[n_site >= SITE_MIN_DONORS], site, "other"))

  # genes named in PPMI's subgroup, e.g. "LRRK2 + GBA + Normosmic" -> "LRRK2; GBA1"
  tokens <- names(PPMI_SUBGROUP_GENES)
  meta$ppmi_genes <- vapply(meta$ppmi_subgroup, function(s) {
    if (is.na(s)) return(NA_character_)
    hit <- vapply(tokens, function(t) grepl(paste0("(^|[ +])", t, "($|[ +])"), s), logical(1))
    if (any(hit)) paste(PPMI_SUBGROUP_GENES[hit], collapse = "; ") else NA_character_
  }, character(1), USE.NAMES = FALSE)

  cat("\nPPMI curated data: baseline row for", sum(!is.na(ix) & in_scope), "of", sum(in_scope),
      "PD/Control samples |", n_distinct(meta$SITE[in_scope], na.rm = TRUE), "site levels",
      "(", sum(n_site < SITE_MIN_DONORS), "small sites pooled into 'other')\n")
  if (mean(!is.na(ix[in_scope])) < 0.95)
    cat("WARNING: fewer than 95% of PD/Control samples matched a PPMI baseline row\n")
  cat("PPMI subgroup (PD or Control):\n")
  print(table(meta$ppmi_subgroup[in_scope], meta$phenotype_clean[in_scope], useNA = "ifany"))
}



# 2. Variants carried in this cohort, for the genes in CARRIER_GROUPS
genes <- unique(vapply(CARRIER_GROUPS, `[[`, "", "gene"))

variants <- variants_all %>%
  filter(Gene %in% genes, GP2ID %in% meta$GP2ID[!is.na(meta$genotype_platform)]) %>%
  mutate(Zygosity = tolower(trimws(Zygosity)),
         alleles  = case_when(Zygosity %in% c("het", "heterozygous") ~ 1L,
                              Zygosity %in% c("hom", "homozygous")   ~ 2L)) %>%
  distinct(GP2ID, Variant_Name, .keep_all = TRUE)

bad_zyg <- unique(variants$Zygosity[is.na(variants$alleles)])
if (length(bad_zyg) > 0)
  stop("Unrecognised Zygosity value(s) in the variant report: ", paste(bad_zyg, collapse = ", "),
       "\n  Add them to the allele mapping in section 2.")

inventory <- variants %>%
  left_join(meta %>% select(GP2ID, phenotype_clean, genotype_platform), by = "GP2ID") %>%
  group_by(Gene, Variant_Name, Pathogenicity, Zygosity) %>%
  summarise(n_donors  = n(),
            n_PD      = sum(phenotype_clean %in% "PD"),
            n_Control = sum(phenotype_clean %in% "Control"),
            n_other_phenotype = sum(!phenotype_clean %in% c("PD", "Control")),
            n_WGS     = sum(genotype_platform %in% "WGS"),
            n_NBA     = sum(genotype_platform %in% "NBA"),
            .groups = "drop") %>%
  # which CARRIER_GROUPS count this variant as carrier-defining
  mutate(in_groups = map2_chr(Gene, Variant_Name, function(gn, v) {
    hit <- vapply(CARRIER_GROUPS, function(d)
      d$gene == gn && !v %in% d$ignore &&
        (if (is.null(d$variants)) !v %in% d$except else v %in% d$variants),
      logical(1))
    paste(names(CARRIER_GROUPS)[hit], collapse = "; ")
  })) %>%
  arrange(Gene, desc(n_donors))

write.csv(inventory, file.path(CARRIER_STATUS_DIR, paste0("carrier_variant_inventory_", COHORT, ".csv")),
          row.names = FALSE)
cat("\nVariant inventory (", paste(genes, collapse = ", "), "):\n", sep = "")
print(as.data.frame(inventory %>% select(-Pathogenicity)), row.names = FALSE)



# Carriers of the other genes, per gene: donors with a variant that defines a
# carrier-coded group of that gene (common dosage-only variants such as rs3115534
# are left out). Excluded from the other genes' comparisons if
# EXCLUDE_OTHER_GENE_CARRIERS, so e.g. GBA1 carriers (low GBA) do not sit among the
# LRRK2 non-carriers.
carrier_ids_by_gene <- lapply(setNames(genes, genes), function(gn) {
  defs <- Filter(function(d) d$gene == gn && identical(d$coding, "carrier"), CARRIER_GROUPS)
  hit  <- variants$Gene == gn & Reduce(`|`, lapply(defs, function(d)
    !variants$Variant_Name %in% d$ignore &
      (if (is.null(d$variants)) !variants$Variant_Name %in% d$except
       else variants$Variant_Name %in% d$variants)), FALSE)
  unique(variants$GP2ID[hit])
})



# 3. Carrier status per group
status_cols <- list()
summaries   <- list()

for (g in names(CARRIER_GROUPS)) {
  def <- CARRIER_GROUPS[[g]]
  requires_wgs <- isTRUE(def$requires_wgs)

  gene_vars <- variants %>% filter(Gene == def$gene, !Variant_Name %in% def$ignore)
  is_group  <- if (is.null(def$variants)) !gene_vars$Variant_Name %in% def$except
               else gene_vars$Variant_Name %in% def$variants

  allele_n  <- gene_vars[is_group, ] %>% group_by(GP2ID) %>%
    summarise(alleles = sum(alleles), .groups = "drop")
  other_ids <- setdiff(gene_vars$GP2ID[!is_group], allele_n$GP2ID)
  other_gene_ids <- if (EXCLUDE_OTHER_GENE_CARRIERS)
    unique(unlist(carrier_ids_by_gene[names(carrier_ids_by_gene) != def$gene])) else character(0)

  reason <- case_when(
    is.na(meta$genotype_platform)                         ~ "not genotyped",
    requires_wgs & meta$genotype_platform != "WGS"        ~ "not WGS",
    meta$GP2ID %in% other_ids                             ~ paste("other", def$gene, "variant only"),
    meta$GP2ID %in% other_gene_ids                        ~ "carrier of another gene",
    TRUE                                                  ~ NA_character_)

  alleles <- allele_n$alleles[match(meta$GP2ID, allele_n$GP2ID)]
  alleles[is.na(alleles)] <- 0L

  # PPMI's own genetic subgroup disagrees with our call (PPMI only; NA elsewhere)
  ppmi_g <- strsplit(meta$ppmi_genes, "; ")
  ppmi_other <- vapply(ppmi_g, function(x) any(!is.na(x) & x != def$gene), logical(1))
  ppmi_same  <- vapply(ppmi_g, function(x) any(x %in% def$gene), logical(1))
  reason <- case_when(
    !is.na(reason)              ~ reason,
    ppmi_other                  ~ "PPMI subgroup: another gene",
    ppmi_same & alleles == 0    ~ paste("PPMI subgroup:", def$gene, "but no variant called"),
    TRUE                        ~ NA_character_)
  alleles[!is.na(reason)] <- NA

  carrier <- factor(ifelse(alleles > 0, "Carrier", "Non-carrier"),
                    levels = c("Non-carrier", "Carrier"))

  meta[[paste0("alleles_", g)]] <- alleles
  meta[[paste0("carrier_", g)]] <- carrier
  status_cols[[g]] <- tibble(!!paste0("alleles_", g) := alleles,
                             !!paste0("excluded_", g) := reason)

  # checks and counts, within PD + Control
  s   <- in_scope
  car <- s & carrier %in% "Carrier"
  ok  <- s & !is.na(carrier)
  rate <- function(p) {
    k <- ok & meta$genotype_platform %in% p
    if (sum(k) == 0) NA_real_ else round(100 * mean(carrier[k] == "Carrier"), 1)
  }
  rate_wgs <- rate("WGS"); rate_nba <- rate("NBA")
  n_nba    <- sum(ok & meta$genotype_platform %in% "NBA")

  unmatched <- setdiff(c(def$variants, def$except), variants_all$Variant_Name)
  if (length(unmatched) > 0)
    cat("WARNING [", g, "]: not in the variant report under these names: ",
        paste(unmatched, collapse = ", "), "\n", sep = "")
  # flag when WGS rates predict at least 5 NBA-only carriers but none were seen
  if (!requires_wgs && !is.na(rate_wgs) && rate_wgs / 100 * n_nba >= 5 && rate_nba %in% 0)
    cat("WARNING [", g, "]: ", rate_wgs, "% of WGS donors are carriers but none of ", n_nba,
        " NBA-only donors - possibly not called on NBA; consider requires_wgs = TRUE\n", sep = "")

  anc <- table(meta$ancestry[car])
  summaries[[g]] <- tibble(
    cohort              = COHORT,
    group               = g,
    gene                = def$gene,
    coding              = def$coding,
    cis_target          = def$cis_target,
    n_pd_control        = sum(s),
    n_not_genotyped     = sum(s & reason %in% "not genotyped"),
    n_not_wgs           = sum(s & reason %in% "not WGS"),
    n_other_variant     = sum(s & grepl("^other", reason)),
    n_other_gene_carrier = sum(s & reason %in% "carrier of another gene"),
    n_ppmi_subgroup_conflict = sum(s & grepl("^PPMI subgroup", reason)),
    n_analysable        = sum(ok),
    n_noncarrier        = sum(ok & carrier == "Non-carrier"),
    n_carrier           = sum(car),
    n_carrier_PD        = sum(car & meta$phenotype_clean == "PD"),
    n_carrier_Control   = sum(car & meta$phenotype_clean == "Control"),
    n_two_or_more_alleles = sum(s & alleles %in% 2:9),
    n_carrier_outside_pd_control = sum(!s & carrier %in% "Carrier"),   # e.g. prodromal
    pct_carrier_WGS     = rate_wgs,
    pct_carrier_NBA     = rate_nba,
    n_plates_with_carriers = n_distinct(meta$PlateID[car]),
    n_plates            = n_distinct(meta$PlateID[s]),
    carrier_ancestry    = paste(names(anc), anc, collapse = "; "),
    enough_carriers     = sum(car) >= MIN_CARRIERS,
    variants_not_in_report = paste(unmatched, collapse = "; ")
  )
}

summary_df <- bind_rows(summaries)
write.csv(summary_df, file.path(CARRIER_STATUS_DIR, paste0("carrier_summary_", COHORT, ".csv")),
          row.names = FALSE)

cat("\nCarrier summary (PD + Control):\n")
print(as.data.frame(summary_df %>%
  select(group, n_analysable, n_carrier, n_carrier_PD, n_carrier_Control,
         n_not_genotyped, n_other_variant, n_other_gene_carrier, n_ppmi_subgroup_conflict,
         n_two_or_more_alleles,
         pct_carrier_WGS, pct_carrier_NBA, enough_carriers)), row.names = FALSE)



# 4. Per-sample table and SE
per_sample <- bind_cols(
  meta %>% select(SampleName, GP2ID, phenotype_clean, diagnosis, PlateID,
                  ancestry, genotype_platform, any_of(c("SITE", "enroll_year", "ppmi_subgroup"))),
  bind_cols(status_cols))
write.csv(per_sample, file.path(CARRIER_STATUS_DIR, paste0("carrier_status_", COHORT, ".csv")),
          row.names = FALSE)

stopifnot(identical(meta$SampleName, colnames(se)))
rownames(meta) <- meta$SampleName
colData(se) <- DataFrame(meta)
saveRDS(se, SE_CARRIER)
cat("\nSaved:", SE_CARRIER, "\n")
