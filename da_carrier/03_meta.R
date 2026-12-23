# da_carrier 03: carrier results across cohorts
# Description: For each comparison in CARRIER_REPORT_ORDER (da_carrier/carrier_config.R),
#              pools the per-cohort carrier estimates (02) over the discovery cohorts
#              (random effects, REML; fixed effect alongside) and sets the replication
#              cohort (PPMI) next to the pooled estimate. Results are split into
#              reporting tiers: primary (cis target), secondary (the gene's other
#              hypothesis targets) and exploratory (rest of the panel).
#              A comparison found in one discovery cohort only is reported as that
#              cohort's estimate (k = 1, method "single cohort").
#
# Output (CARRIER_META_DIR): tables/ and figures/
#   tables/
#   cohort_estimates.csv   per comparison x target x cohort: estimate, within-PD
#                          estimate, QC flags, carrier counts
#   meta_results.csv       per comparison x target: pooled discovery estimate, tier,
#                          FDR, replication estimate
#   report_table.csv       the rows to report: every primary and secondary target, and
#                          exploratory targets significant in discovery or replication
#   figures/
#   forest_<gene>.png      cis target across comparisons and cohorts
#   forest_sig_<comparison>.png  every significant target of one comparison (discovery
#                          or replication FDR < FDR_THRESHOLD), per cohort and pooled



# 0. Setup
library(tidyverse)
library(metafor)
options(width = 250)

source("config.R")
source("da_carrier/carrier_config.R")

TABLE_DIR  <- file.path(CARRIER_META_DIR, "tables")
FIGURE_DIR <- file.path(CARRIER_META_DIR, "figures")
for (d in c(TABLE_DIR, FIGURE_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

panel   <- "Neuro220"
cohorts <- c(CARRIER_DISCOVERY_COHORTS, CARRIER_REPLICATION_COHORTS)
groups  <- intersect(CARRIER_REPORT_ORDER, names(CARRIER_GROUPS))
plate_suffix <- function(co) if (co %in% PLATE_ADJ_COHORTS) "_plate_adj" else "_plate_none"

cat("Discovery:", paste(CARRIER_DISCOVERY_COHORTS, collapse = ", "),
    "| replication:", paste(CARRIER_REPLICATION_COHORTS, collapse = ", "), "\n")



# 1. Per-cohort estimates (comparisons that were run in 02)
read_cohort <- function(co) {
  dir <- carrier_da_dir(plate_suffix(co), co)
  summary_file <- file.path(dir, "carrier_DA_summary.csv")
  if (!file.exists(summary_file)) stop("No carrier DA for ", co, " - run 02 first:\n  ", summary_file)
  run <- read.csv(summary_file, stringsAsFactors = FALSE) %>%
    filter(status == "run", group %in% groups) %>%
    select(group, n_samples_group, n_carrier, n_carrier_PD, n_carrier_Control)

  map_dfr(run$group, function(g)
    read.csv(file.path(dir, g, paste0("DA_results_all_", panel, ".csv")), stringsAsFactors = FALSE) %>%
      select(Target, logFC, SE, P.Value, adj.P.Val, any_of(c("logFC_inPD", "SE_inPD", "P_inPD")),
             category, detectability, reportable, robust) %>%
      mutate(group = g)) %>%
    left_join(run, by = "group") %>%
    mutate(cohort = co, plate_model = sub("^_", "", plate_suffix(co)),
           role = if (co %in% CARRIER_DISCOVERY_COHORTS) "discovery" else "replication")
}

est <- map_dfr(cohorts, read_cohort) %>%
  mutate(gene = map_chr(group, ~ CARRIER_GROUPS[[.x]]$gene),
         tier = case_when(
           Target == map_chr(group, ~ CARRIER_GROUPS[[.x]]$cis_target)        ~ "primary",
           map2_lgl(Target, gene, ~ .x %in% HYPOTHESIS_TARGETS[[.y]])          ~ "secondary",
           TRUE                                                                ~ "exploratory")) %>%
  relocate(group, gene, Target, tier, cohort, role, plate_model)

write.csv(est, file.path(TABLE_DIR, "cohort_estimates.csv"), row.names = FALSE)

cat("\nComparisons run, carriers (PD/Control):\n")
print(as.data.frame(est %>% distinct(group, cohort, n_carrier, n_carrier_PD, n_carrier_Control) %>%
  mutate(cell = sprintf("%d (%d/%d)", n_carrier, n_carrier_PD, n_carrier_Control),
         cohort = factor(cohort, cohorts), group = factor(group, groups)) %>%
  select(group, cohort, cell) %>% arrange(cohort) %>%
  pivot_wider(names_from = cohort, values_from = cell, values_fill = "-") %>% arrange(group)),
  row.names = FALSE)



# 2. Pool the discovery cohorts, per comparison and target
pool <- function(d) {
  if (nrow(d) == 1)
    return(tibble(k = 1L, cohorts = d$cohort, method = "single cohort",
                  logFC = d$logFC, SE = d$SE,
                  ci_lb = d$logFC - qnorm(0.975) * d$SE, ci_ub = d$logFC + qnorm(0.975) * d$SE,
                  P = d$P.Value, I2 = NA_real_, logFC_FE = NA_real_, P_FE = NA_real_))
  re <- rma(yi = d$logFC, sei = d$SE, method = "REML")
  fe <- rma(yi = d$logFC, sei = d$SE, method = "FE")
  tibble(k = nrow(d), cohorts = paste(d$cohort, collapse = "; "), method = "random effects",
         logFC = as.numeric(re$b), SE = re$se, ci_lb = re$ci.lb, ci_ub = re$ci.ub, P = re$pval,
         I2 = re$I2, logFC_FE = as.numeric(fe$b), P_FE = fe$pval)
}

pooled <- est %>%
  filter(role == "discovery", !is.na(logFC), !is.na(SE), SE > 0) %>%
  group_by(group, gene, Target, tier) %>%
  group_modify(~ pool(.x)) %>%
  ungroup() %>%
  # FDR: within the secondary set, and across the whole panel, per comparison
  group_by(group) %>%
  mutate(FDR_panel = p.adjust(P, "BH")) %>%
  group_by(group, tier) %>%
  mutate(FDR_tier = case_when(tier == "primary"     ~ P,
                              tier == "secondary"   ~ p.adjust(P, "BH"),
                              tier == "exploratory" ~ NA_real_)) %>%
  ungroup() %>%
  mutate(FDR_tier = ifelse(tier == "exploratory", FDR_panel, FDR_tier))

# QC flags: reportable / robust in every discovery cohort
qc <- est %>% filter(role == "discovery") %>%
  group_by(group, Target) %>%
  summarise(reportable_all = all(reportable %in% TRUE), robust_all = all(robust %in% TRUE),
            .groups = "drop")



# 3. Replication next to the pooled estimate
# Same tiers and FDR as discovery, so a comparison run only in the replication
# cohort (e.g. LRRK2_path, GBA1_N409S in PPMI) can be read on its own.
rep <- est %>% filter(role == "replication") %>%
  group_by(group, tier) %>%
  mutate(rep_FDR_tier = case_when(tier == "primary"     ~ P.Value,
                                  tier == "secondary"   ~ p.adjust(P.Value, "BH"),
                                  tier == "exploratory" ~ adj.P.Val)) %>%
  ungroup() %>%
  transmute(group, Target, rep_cohort = cohort, rep_n_carrier = n_carrier,
            rep_logFC = logFC, rep_SE = SE, rep_P = P.Value, rep_FDR_tier,
            rep_FDR_panel = adj.P.Val, rep_logFC_inPD = logFC_inPD, rep_P_inPD = P_inPD)
if (anyDuplicated(rep[c("group", "Target")])) stop("More than one replication cohort per comparison is not supported")

meta <- est %>% distinct(group, gene, Target, tier) %>%
  left_join(pooled, by = c("group", "gene", "Target", "tier")) %>%
  left_join(qc, by = c("group", "Target")) %>%
  left_join(rep, by = c("group", "Target")) %>%
  mutate(evidence        = case_when(!is.na(k) & !is.na(rep_logFC) ~ "discovery + replication",
                                     !is.na(k)                      ~ "discovery only",
                                     TRUE                           ~ "replication only"),
         sig_discovery   = FDR_tier < FDR_THRESHOLD,
         sig_replication = rep_FDR_tier < FDR_THRESHOLD,
         rep_same_sign   = sign(rep_logFC) == sign(logFC),
         # discovery significant, replication same direction at p < 0.05
         replicated      = ifelse(sig_discovery %in% TRUE & !is.na(rep_logFC),
                                  rep_same_sign & rep_P < 0.05, NA),
         group = factor(group, groups),
         tier  = factor(tier, c("primary", "secondary", "exploratory"))) %>%
  arrange(group, tier, P) %>%
  mutate(group = as.character(group), tier = as.character(tier))

write.csv(meta, file.path(TABLE_DIR, "meta_results.csv"), row.names = FALSE)

report <- meta %>%
  filter(tier != "exploratory" | sig_discovery %in% TRUE | sig_replication %in% TRUE) %>%
  select(group, gene, tier, Target, evidence, k, cohorts, logFC, ci_lb, ci_ub, P, FDR_tier, I2,
         rep_n_carrier, rep_logFC, rep_P, rep_FDR_tier, rep_logFC_inPD, rep_P_inPD,
         replicated, reportable_all, robust_all)
write.csv(report, file.path(TABLE_DIR, "report_table.csv"), row.names = FALSE)

cat("\nPrimary and secondary targets, and significant exploratory targets",
    "(discovery pooled; replication alongside):\n")
print(as.data.frame(report %>%
  transmute(group, tier, Target, k,
            discovery   = ifelse(is.na(logFC), "-", sprintf("%+.2f [%+.2f, %+.2f]", logFC, ci_lb, ci_ub)),
            P = signif(P, 2), FDR_tier = signif(FDR_tier, 2),
            replication = ifelse(is.na(rep_logFC), "-", sprintf("%+.2f (p %.2g)", rep_logFC, rep_P)),
            rep_FDR_tier = signif(rep_FDR_tier, 2),
            rep_inPD    = ifelse(is.na(rep_logFC_inPD), "-", sprintf("%+.2f (p %.2g)", rep_logFC_inPD, rep_P_inPD)),
            replicated)), row.names = FALSE)



# 4. Forest plots: cis target, every comparison and cohort, pooled estimate as a diamond
forest <- function(g_gene) {
  cis <- unique(map_chr(Filter(function(d) d$gene == g_gene, CARRIER_GROUPS), "cis_target"))
  rows_cohort <- est %>% filter(gene == g_gene, Target %in% cis) %>%
    transmute(group, label = cohort, role, logFC, lo = logFC - qnorm(0.975) * SE,
              hi = logFC + qnorm(0.975) * SE, n = n_carrier)
  # pooled n = carriers summed over the discovery cohorts in the pool
  n_pooled <- est %>% filter(gene == g_gene, Target %in% cis, role == "discovery") %>%
    group_by(group) %>% summarise(n = sum(n_carrier), .groups = "drop")
  rows_pool <- meta %>% filter(gene == g_gene, Target %in% cis, k > 1) %>%
    left_join(n_pooled, by = "group") %>%
    transmute(group, label = "pooled", role = "pooled", logFC, lo = ci_lb, hi = ci_ub, n)
  d <- bind_rows(rows_cohort, rows_pool)
  if (nrow(d) == 0) return(invisible(NULL))
  d <- d %>%
    mutate(order_g = match(group, groups),
           order_r = match(role, c("discovery", "pooled", "replication"))) %>%
    arrange(order_g, order_r, label) %>%
    mutate(row = paste0(group, "  ", label, ifelse(is.na(n), "", paste0(" (n=", n, ")"))),
           row = factor(row, rev(unique(row))))

  p <- ggplot(d, aes(x = logFC, y = row, color = role)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.25, orientation = "y") +
    geom_point(aes(shape = role), size = 2.5) +
    scale_shape_manual(values = c(discovery = 16, pooled = 18, replication = 17)) +
    scale_color_manual(values = c(discovery = "grey20", pooled = "#1f77b4", replication = "#d62728")) +
    labs(title = paste0(paste(cis, collapse = ", "), " in ", g_gene, " carriers"),
         subtitle = "log2 fold change, carriers vs non-carriers (per allele for dosage), 95% CI",
         x = "log2 fold change", y = NULL, color = NULL, shape = NULL) +
    theme_bw(base_size = 11) + theme(legend.position = "bottom")
  out <- file.path(FIGURE_DIR, paste0("forest_", g_gene, ".png"))
  ggsave(out, p, width = 8, height = 1.5 + 0.3 * nlevels(d$row), dpi = 150)
  cat("Saved:", out, "\n")
}

# 5. Forest plot per comparison: every significant target (any tier), grouped by tier.
#    Labels give the tier's FDR (primary: nominal p) for the estimate it was tested on:
#    the pooled estimate if k > 1, else the single discovery cohort; and replication.
forest_sig <- function(g) {
  sig <- meta %>% filter(group == g, sig_discovery %in% TRUE | sig_replication %in% TRUE)
  if (nrow(sig) == 0) return(invisible(NULL))
  rows_cohort <- est %>% filter(group == g, Target %in% sig$Target) %>%
    left_join(sig %>% select(Target, FDR_tier, rep_FDR_tier), by = "Target") %>%
    transmute(Target, tier, label = cohort, role, logFC,
              lo = logFC - qnorm(0.975) * SE, hi = logFC + qnorm(0.975) * SE,
              fdr = ifelse(role == "replication", rep_FDR_tier, ifelse(sig$k[match(Target, sig$Target)] == 1, FDR_tier, NA)),
              n = n_carrier)
  rows_pool <- sig %>% filter(k > 1) %>%
    transmute(Target, tier, label = "pooled", role = "pooled", logFC, lo = ci_lb, hi = ci_ub,
              fdr = FDR_tier, n = NA)
  d <- bind_rows(rows_cohort, rows_pool) %>%
    left_join(sig %>% transmute(Target, order_t = rank(coalesce(P, rep_P), ties.method = "first")), by = "Target") %>%
    mutate(tier = factor(tier, c("primary", "secondary", "exploratory")),
           order_r = match(role, c("discovery", "pooled", "replication"))) %>%
    arrange(tier, order_t, order_r, label) %>%
    # primary is a single test, so its value is labelled p; other tiers FDR
    mutate(row = paste0(Target, "  ", label,
                        ifelse(is.na(fdr), "", sprintf(" (%s %.2g)", ifelse(tier == "primary", "p", "FDR"), fdr))),
           row = factor(row, rev(unique(row))))
  n_txt <- est %>% filter(group == g) %>% distinct(cohort, n_carrier, n_carrier_PD, n_carrier_Control) %>%
    mutate(cohort = factor(cohort, cohorts)) %>% arrange(cohort) %>%
    with(paste0(cohort, ": ", n_carrier, " carriers (", n_carrier_PD, " PD, ",
                n_carrier_Control, " Control)", collapse = "\n"))

  p <- ggplot(d, aes(x = logFC, y = row, color = role)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.25, orientation = "y") +
    geom_point(aes(shape = role), size = 2.5) +
    facet_grid(tier ~ ., scales = "free_y", space = "free_y") +
    scale_shape_manual(values = c(discovery = 16, pooled = 18, replication = 17)) +
    scale_color_manual(values = c(discovery = "grey20", pooled = "#1f77b4", replication = "#d62728")) +
    labs(title = paste0("Significant targets: ", g),
         subtitle = paste0(n_txt, "\nlog2 fold change, carriers vs non-carriers",
                           if (identical(CARRIER_GROUPS[[g]]$coding, "dosage")) " (per allele)" else "",
                           ", 95% CI"),
         x = "log2 fold change", y = NULL, color = NULL, shape = NULL) +
    theme_bw(base_size = 11) + theme(legend.position = "bottom", strip.text.y = element_text(angle = 0))
  out <- file.path(FIGURE_DIR, paste0("forest_sig_", g, ".png"))
  ggsave(out, p, width = 8.5, height = 1.8 + 0.2 * n_distinct(d$label) + 0.3 * nlevels(d$row), dpi = 150)
  cat("Saved:", out, "\n")
}

cat("\n")
walk(unique(map_chr(CARRIER_GROUPS[groups], "gene")), forest)
walk(groups, forest_sig)
cat("Saved:", file.path(TABLE_DIR, c("cohort_estimates.csv", "meta_results.csv", "report_table.csv")),
    sep = "\n  ")
