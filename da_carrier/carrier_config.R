# Config for the da_carrier module (01 carrier status, 02 DA, 03 meta-analysis)
# Source after config.R. Kept separate so that changing the carrier comparisons
# does not mark preprocessing or da_case as out of date.

# --- Results folders ---------------------------------------------------------
#   da_carrier/<cohort>/carrier_status    (not plate-model specific)
#   da_carrier/<cohort>/da_<plate>/<comparison>
#   da_carrier/meta                       (across cohorts)
CARRIER_STATUS_DIR <- file.path(module_dir("da_carrier"), "carrier_status")
SE_CARRIER         <- file.path(CARRIER_STATUS_DIR, paste0("se_", COHORT, "_Neuro220_with_carriers.rds"))
# carrier DA for any cohort and plate suffix (03 reads every cohort)
carrier_da_dir <- function(plate_suffix = PLATE_SUFFIX, cohort = COHORT)
  file.path(module_dir("da_carrier", cohort), paste0("da", plate_suffix))
CARRIER_DA_DIR     <- carrier_da_dir()
CARRIER_META_DIR   <- file.path(PROJECT_DIR, "da_carrier", "meta")


# --- Carrier comparisons -----------------------------------------------------
# One entry per carrier-vs-non-carrier comparison. Fields:
#   gene        Gene as named in the variant report.
#   variants    Variant_Name values that make a donor a carrier. NULL = every
#               variant of the gene not listed in `ignore` or `except`.
#   except      Only with variants = NULL: variants that do not make a donor a
#               carrier. A donor carrying only these is excluded, not a non-carrier.
#   ignore      Variants treated as absent (the donor still counts as a non-carrier).
#   coding      "carrier" (any vs none) or "dosage" (0/1/2 alleles, for common variants).
#   cis_target  The gene's own protein on the panel (primary hypothesis).
#   requires_wgs  TRUE if the variant is not reliably called on NBA; NBA-only donors
#               are then excluded instead of counted as non-carriers. Check the
#               platform carrier rates in 01's summary before relying on NBA.
# Donors carrying a variant of the same gene that is not carrier-defining and not in
# `ignore` are excluded from that comparison (they are neither clean carriers nor
# clean non-carriers). 01 warns about any `variants` name not found in the report.
# Variant names follow the report's format (e.g. LRRK2_Gly2385Arg); confirm against
# 01's variant inventory and refine (e.g. GBA1 severity classes) from it.
CARRIER_GROUPS <- list(
  LRRK2_risk = list(gene = "LRRK2", coding = "carrier", cis_target = "LRRK2",
                    variants = c("LRRK2_Gly2385Arg", "LRRK2_Arg1628Pro")),   # East Asian risk
  LRRK2_path = list(gene = "LRRK2", coding = "carrier", cis_target = "LRRK2",
                    variants = c("LRRK2_Gly2019Ser", "LRRK2_Arg1441Gly", "LRRK2_Arg1441Cys",
                                 "LRRK2_Arg1441His", "LRRK2_Tyr1699Cys", "LRRK2_Ile2020Thr",
                                 "LRRK2_Asn1437His")),
  # LRRK2 risk and pathogenic variants together (reported alongside the two classes)
  LRRK2_any  = list(gene = "LRRK2", coding = "carrier", cis_target = "LRRK2",
                    variants = c("LRRK2_Gly2385Arg", "LRRK2_Arg1628Pro",
                                 "LRRK2_Gly2019Ser", "LRRK2_Arg1441Gly", "LRRK2_Arg1441Cys",
                                 "LRRK2_Arg1441His", "LRRK2_Tyr1699Cys", "LRRK2_Ile2020Thr",
                                 "LRRK2_Asn1437His")),
  # GBA1: rs3115534 is ignored (its carriers count as non-carriers) in every
  # comparison except its own. The three subgroups split GBA1_any; each sits mostly
  # in a different cohort (risk: p149, PPMI; N409S: PPMI; severe: p118).
  GBA1_any    = list(gene = "GBA1", coding = "carrier", cis_target = "GBA",
                     variants = NULL, ignore = "GBA1_c.1225-34C>A"),
  GBA1_risk   = list(gene = "GBA1", coding = "carrier", cis_target = "GBA",
                     variants = c("GBA1_Glu365Lys", "GBA1_Thr408Met"),        # E326K, T369M
                     ignore = "GBA1_c.1225-34C>A"),
  GBA1_N409S  = list(gene = "GBA1", coding = "carrier", cis_target = "GBA",    # N370S, mild
                     variants = "GBA1_Asn409Ser", ignore = "GBA1_c.1225-34C>A"),
  GBA1_severe = list(gene = "GBA1", coding = "carrier", cis_target = "GBA",    # all other pathogenic
                     variants = NULL, ignore = "GBA1_c.1225-34C>A",
                     except = c("GBA1_Glu365Lys", "GBA1_Thr408Met", "GBA1_Asn409Ser")),
  GBA1_rs3115534 = list(gene = "GBA1", coding = "dosage", cis_target = "GBA",
                        variants = "GBA1_c.1225-34C>A")                        # African risk, intronic rs3115534
)

# Exclude carriers of the other gene(s) from each comparison (as carriers and as
# non-carriers). Without this, PPMI's many GBA1 carriers (low GBA) sit among the
# LRRK2 non-carriers and LRRK2 carriers appear to have raised GBA. "Carrier" here
# means a variant that defines a carrier-coded group; dosage-only variants
# (rs3115534) do not count.
EXCLUDE_OTHER_GENE_CARRIERS <- TRUE

# PPMI curated data cut (one row per participant visit; PATNO = our DONOR_ID).
# 01 joins, from the baseline visit, the blinded site (`SITE`, a carrier-model
# covariate below), the enrollment year (reported, not modeled) and PPMI's own
# genetic subgroup, used to cross-check our carrier calls:
#   - a donor whose PPMI subgroup names a gene other than the comparison's gene is
#     excluded (as for EXCLUDE_OTHER_GENE_CARRIERS, but for genes we do not call);
#   - a donor we call a non-carrier whose PPMI subgroup names the comparison's
#     gene is excluded (likely a variant missing from the GP2 report).
# Names are PPMI's subgroup tokens; values are the gene as in CARRIER_GROUPS.
PPMI_CURATED_FILE <- file.path(BUCKET_DIR, "PPMI/clinical_metadata/PPMI_Curated_Data_Cut_Public_20260511.xlsx")
PPMI_SUBGROUP_GENES <- c("GBA" = "GBA1", "LRRK2" = "LRRK2", "SNCA" = "SNCA", "PRKN" = "PRKN",
                         "PINK1" = "PINK1", "VPS35" = "VPS35", "PARK7" = "PARK7",
                         "Other GV" = "other genetic variant")
# Sites with fewer PD + Control donors than this are pooled into "other"
SITE_MIN_DONORS <- 5

# Fewest carriers (within PD + Control) for a comparison to be modeled in 02
MIN_CARRIERS <- 5

# Hypothesis-driven targets per gene, tested as a small set with their own FDR
# (the full panel is reported alongside as exploratory). The phospho targets are
# rare-case on Neuro220 (detectable in <10% of plasma samples): modeled, but
# flagged not reportable.
HYPOTHESIS_TARGETS <- list(
  LRRK2 = c("LRRK2", "pLRRK2-S1292", "RAB10", "RAB12", "RAB29",
            "pRAB10-T73", "pRAB12-S106", "pRAB29-T71"),
  GBA1  = c("GBA", "GPNMB")
)

# Extra covariates per cohort for the carrier models (added to phenotype + age + sex).
# p118 pools two sites (UMKLM, KUL) and plate does not absorb site (plate 4 holds
# both). Without `study` the LRRK2_risk comparison shows lambda 2.9 and 25 FDR hits
# that vanish within each site; with it, lambda 0.9, matching a site-stratified
# meta-analysis. (It does not change PD-vs-Control inflation in da_case, so that is left as is.)
# p_ppmi: `study` is the PPMI-G / PPMI-N sub-study; `SITE` comes from the curated data
# cut (above). Recruitment arm cannot be adjusted for: nearly all carrier controls
# come from the genetically enriched arm (enrolled 2014-19) and most non-carrier
# controls from the healthy-control arm (2010-13 or 2021-25), so arm and enrollment
# period are almost collinear with carrier status among controls. Without SITE,
# GBA1_any showed 26 FDR hits, mostly intracellular proteins (cell-leakage pattern)
# seen only in controls; with SITE, 1 (GBA). Residual inflation remains (lambda ~2.3),
# so prefer the within-PD (*_inPD) estimates for PPMI.
CARRIER_EXTRA_COVARIATES <- list(p118 = "study", p_ppmi = c("study", "SITE"))


# --- Meta-analysis (03) ------------------------------------------------------
# Discovery cohorts are pooled per comparison (random effects, REML, with the fixed
# effect alongside); replication cohorts are reported next to the pooled estimate,
# not pooled. Each cohort is read at its plate rule (plate covariate for
# PLATE_ADJ_COHORTS, none otherwise), as in da_case. NTUH (p121) is left out:
# its carriers are confounded with plate.
CARRIER_DISCOVERY_COHORTS   <- c("p118", "p136", "p149")
CARRIER_REPLICATION_COHORTS <- c("p_ppmi")

# Reporting tiers, per comparison:
#   primary      the cis target (CARRIER_GROUPS$cis_target): one test, nominal p
#   secondary    the other HYPOTHESIS_TARGETS of the gene: BH within that set
#   exploratory  the rest of the panel: BH across the panel
# Order of comparisons in the forest plots and tables (separate classes, then combined)
CARRIER_REPORT_ORDER <- c("LRRK2_risk", "LRRK2_path", "LRRK2_any",
                          "GBA1_severe", "GBA1_N409S", "GBA1_risk", "GBA1_rs3115534", "GBA1_any")
