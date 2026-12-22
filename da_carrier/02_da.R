# da_carrier 02: Differential abundance - variant carriers vs non-carriers
# Description: For each comparison in CARRIER_GROUPS (da_carrier/carrier_config.R) with
#              enough carriers in this cohort, fits per target
#                NPQ ~ carrier + phenotype + age + sex (+ plate) (+ CARRIER_EXTRA_COVARIATES)
#              using the same functions, sensitivity re-fits and QC annotation as
#              da_case/01_da.R (R/da_functions.R). Phenotype is always adjusted for: these are
#              PD variants, so carriers are enriched among cases.
#              Dosage comparisons (e.g. rs3115534) use allele count instead of
#              carrier status.
#
# Secondary estimates, as extra columns in the same table:
#   *_inPD, *_inControl   carriers vs non-carriers within one phenotype
#   *_interaction         carrier x phenotype (does the carrier effect differ in PD?)
#   *_WGSonly             re-fit without NBA-only donors (variant calling check)
# Each needs MIN_CARRIERS carriers (and non-carriers) in the samples it uses.
#
# Output: CARRIER_DA_DIR/<comparison>/ with the same files as da_case/01_da.R, plus
#   DA_hypothesis_<panel>.csv   the gene's own protein and pathway targets
#                               (HYPOTHESIS_TARGETS), BH-adjusted as a set
# and CARRIER_DA_DIR/carrier_DA_summary.csv (one row per comparison, run or skipped).



#  0. Setup

library(SummarizedExperiment)
library(tidyverse)
library(limma)
library(ggrepel)

source("config.R")
source("da_carrier/carrier_config.R")
source("R/da_functions.R")

dir.create(CARRIER_DA_DIR, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(SC_DRIFT_FILE))
  stop("SC drift file not found - run preprocessing/03_sc_drift.R first:\n  ", SC_DRIFT_FILE)
if (!file.exists(SE_CARRIER))
  stop("Carrier SE not found - run da_carrier/01_carrier_status.R first:\n  ", SE_CARRIER)

stopifnot(length(PANELS) == 1)
panel <- PANELS[[1]]

meta6_unique <- unique(read.csv(META6_FILE, stringsAsFactors = FALSE)$Meta6_Genes)

# Same cohort as da_case: PD and Control, QC exclusions, complete covariates
se_base <- build_cohort(readRDS(SE_CARRIER))
cat("Base cohort:", ncol(se_base), "samples |", nrow(se_base), "targets\n")

# Cohort-specific extra covariates (e.g. site); samples missing them are dropped
extra_cov <- CARRIER_EXTRA_COVARIATES[[COHORT]]
covariates <- c(DA_COVARIATES, extra_cov)
if (length(extra_cov) > 0) {
  miss <- !complete.cases(as.data.frame(colData(se_base))[, extra_cov, drop = FALSE])
  cat("Extra covariate(s):", paste(extra_cov, collapse = ", "), "| samples missing them, dropped:", sum(miss), "\n")
  se_base <- se_base[, !miss]
}



#  1. Helpers

# Samples with a carrier status for group g, with `carrier` and `dosage` columns
carrier_subset <- function(se, g) {
  status <- colData(se)[[paste0("carrier_", g)]]
  se <- se[, !is.na(status)]
  colData(se)$carrier <- factor(as.character(colData(se)[[paste0("carrier_", g)]]),
                                levels = c("Non-carrier", "Carrier"))
  colData(se)$dosage  <- as.numeric(colData(se)[[paste0("alleles_", g)]])
  colData(se)$PlateID <- droplevels(colData(se)$PlateID)
  se
}

enough <- function(se) {
  car <- colData(se)$carrier == "Carrier"
  sum(car) >= MIN_CARRIERS && sum(!car) >= MIN_CARRIERS
}

# A secondary fit that is skipped (NULL) rather than stopping the script when
# the subset cannot support it, e.g. carriers confounded with plate
fit_secondary <- function(label, se, ...) {
  if (!enough(se)) {
    cat("  ", label, ": skipped (fewer than ", MIN_CARRIERS, " carriers or non-carriers)\n", sep = "")
    return(NULL)
  }
  colData(se)$PlateID <- droplevels(colData(se)$PlateID)
  res <- tryCatch(fit_da(se, ...), error = function(e) {
    cat("  ", label, ": skipped (", conditionMessage(e), ")\n", sep = ""); NULL })
  if (!is.null(res))
    cat("  ", label, ": ", ncol(se), " samples, ", sum(colData(se)$carrier == "Carrier"),
        " carriers\n", sep = "")
  res
}



#  2. One comparison

run_group <- function(g) {
  def    <- CARRIER_GROUPS[[g]]
  dosage <- identical(def$coding, "dosage")
  term   <- if (dosage) "dosage" else "carrier"
  level  <- if (dosage) "" else "Carrier"
  labels <- if (dosage) c(up = "Up per allele", down = "Down per allele")
            else        c(up = "Up in carriers", down = "Down in carriers")
  cov_main <- c("phenotype_clean", covariates)

  se   <- carrier_subset(se_base, g)
  meta <- as.data.frame(colData(se))
  is_car <- meta$carrier == "Carrier"
  counts <- tibble(group = g, gene = def$gene, coding = def$coding,
                   n_samples_group = ncol(se), n_carrier = sum(is_car),
                   n_carrier_PD = sum(is_car & meta$phenotype_clean == "PD"),
                   n_carrier_Control = sum(is_car & meta$phenotype_clean == "Control"))

  cat("\n=====", g, "=====\n")
  cat(ncol(se), "samples |", counts$n_carrier, "carriers (PD:", counts$n_carrier_PD,
      ", Control:", counts$n_carrier_Control, ")\n")
  if (counts$n_carrier < MIN_CARRIERS) {
    cat("Skipped: fewer than", MIN_CARRIERS, "carriers\n")
    return(counts %>% mutate(status = "skipped: too few carriers"))
  }
  stopifnot(!any(duplicated(meta$DONOR_ID)))

  out_dir <- file.path(CARRIER_DA_DIR, g)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  report_plate_balance(meta, "carrier", "carrier-status")

  outliers <- detect_outliers_pca(assay(se, "npq"), meta, panel, out_dir = out_dir)
  if (REMOVE_OUTLIERS && length(outliers) > 0)
    se <- se[, !colnames(se) %in% outliers]

  #  main model, then the same sensitivity re-fits as da_case
  results <- fit_da(se, term, level, cov_main)
  lam <- lambda_from_p(results$P.Value)
  cat(sprintf("lambda = %.3f\n", lam))
  sens <- sensitivity_fits(se, outliers, term = term, level = level, covariates = cov_main)

  nonzero <- nonzero_by_group(se, colData(se)$carrier == "Carrier",
                              c("pct_nonzero_carrier", "pct_nonzero_noncarrier"))
  results <- results %>% left_join(nonzero, by = "Target")
  results <- annotate_results(results, se, panel, sens, meta6_unique, labels)

  #  secondary estimates
  cat("Secondary fits:\n")
  pheno <- colData(se)$phenotype_clean
  geno  <- colData(se)$genotype_platform
  secondary <- list(
    inPD        = fit_secondary("within PD",      se[, pheno == "PD"],      term, level, covariates),
    inControl   = fit_secondary("within Control", se[, pheno == "Control"], term, level, covariates),
    interaction = if (counts$n_carrier_PD >= MIN_CARRIERS && counts$n_carrier_Control >= MIN_CARRIERS)
                    fit_secondary("carrier x phenotype", se, paste(term, "* phenotype_clean"), "",
                                  covariates, coef = paste0(term, level, ":phenotype_cleanPD"))
                  else { cat("  carrier x phenotype: skipped (needs", MIN_CARRIERS,
                             "carriers in both PD and Control)\n"); NULL },
    WGSonly     = if (any(geno != "WGS"))
                    fit_secondary("WGS only", se[, geno %in% "WGS"], term, level, cov_main)
                  else NULL)
  for (nm in names(secondary)) {
    s <- secondary[[nm]]
    if (is.null(s)) next
    s <- s %>% select(Target, logFC, SE, P.Value)
    names(s)[-1] <- paste0(c("logFC_", "SE_", "P_"), nm)
    results <- results %>% left_join(s, by = "Target")
  }

  #  hypothesis-driven targets: own FDR over the small set
  hyp <- intersect(HYPOTHESIS_TARGETS[[def$gene]], results$Target)
  results <- results %>%
    mutate(cis_target        = Target == def$cis_target,
           hypothesis_target = Target %in% hyp,
           adj.P.Val_hypothesis = NA_real_)
  results$adj.P.Val_hypothesis[results$hypothesis_target] <-
    p.adjust(results$P.Value[results$hypothesis_target], "BH")
  hyp_tab <- results %>% filter(hypothesis_target) %>%
    select(Target, cis_target, logFC, SE, P.Value, adj.P.Val_hypothesis, adj.P.Val,
           category, detectability, reportable, robust, any_of(c(
             "logFC_inPD", "P_inPD", "logFC_inControl", "P_inControl",
             "logFC_interaction", "P_interaction", "logFC_WGSonly", "P_WGSonly"))) %>%
    arrange(P.Value)
  cat("\nHypothesis targets (", paste(hyp, collapse = ", "), "):\n", sep = "")
  print(hyp_tab %>% select(Target, logFC, P.Value, adj.P.Val_hypothesis, reportable))

  cat("\nTop 10 (panel-wide):\n")
  print(results %>% select(Target, logFC, P.Value, adj.P.Val, direction, reportable, robust) %>% head(10))

  #  outputs
  write_da_tables(results, panel, out_dir)
  write.csv(hyp_tab, file.path(out_dir, paste0("DA_hypothesis_", panel, ".csv")), row.names = FALSE)

  attr(results, "lambda")    <- lam
  attr(results, "n_samples") <- ncol(se)
  make_volcano_plot(results, panel, out_dir, labels,
    title = paste0(panel, ": ", g, if (dosage) " allele dosage" else " carriers vs non-carriers",
                   " (", COHORT, ")"),
    xlab  = if (dosage) "log2 fold change per allele" else "log2 fold change (carriers vs non-carriers)")

  cis <- results %>% filter(cis_target)
  # significant targets (panel-wide FDR), strongest first; first 20 named
  sig <- results %>% filter(adj.P.Val < FDR_THRESHOLD) %>% arrange(P.Value)
  top_targets <- paste(sprintf("%s (%+.2f)", head(sig$Target, 20), head(sig$logFC, 20)), collapse = "; ")
  if (nrow(sig) > 20) top_targets <- paste0(top_targets, "; ... +", nrow(sig) - 20, " more")
  hyp_sig <- results %>% filter(adj.P.Val_hypothesis < FDR_THRESHOLD) %>% arrange(P.Value)
  counts %>%
    mutate(status = "run") %>%
    bind_cols(build_summary(results, panel, labels) %>% select(-panel)) %>%
    mutate(cis_target = def$cis_target,
           cis_logFC  = if (nrow(cis)) cis$logFC else NA_real_,
           cis_P      = if (nrow(cis)) cis$P.Value else NA_real_,
           n_hypothesis_sig = nrow(hyp_sig),
           top_targets      = top_targets,
           hypothesis_sig_targets = paste(sprintf("%s (%+.2f)", hyp_sig$Target, hyp_sig$logFC), collapse = "; "),
           secondary_fits   = paste(names(Filter(Negate(is.null), secondary)), collapse = "; "))
}



#  3. Run every comparison

summary_df <- bind_rows(lapply(names(CARRIER_GROUPS), run_group)) %>%
  mutate(cohort = COHORT, plate_correction = PLATE_CORRECTION,
         covariates = paste(c("phenotype_clean", covariates), collapse = " + "), .before = 1)

write.csv(summary_df, file.path(CARRIER_DA_DIR, "carrier_DA_summary.csv"), row.names = FALSE)

cat("\n")
print(as.data.frame(summary_df %>%
  select(group, status, n_carrier, n_carrier_PD, n_carrier_Control, any_of(c(
    "n_sig", "n_sig_reportable", "cis_logFC", "cis_P", "n_hypothesis_sig")))), row.names = FALSE)
cat("\nSignificant targets (panel-wide FDR):\n")
for (i in which(summary_df$status == "run"))
  cat(" ", summary_df$group[i], ": ",
      if (nzchar(summary_df$top_targets[i])) summary_df$top_targets[i] else "none", "\n", sep = "")
