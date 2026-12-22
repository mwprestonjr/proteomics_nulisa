# Differential-abundance functions
# 
# These functions are used by da_case/01_da.R (PD vs Control) and da_carrier/02_da.R
# (variant carriers vs non-carriers), and are generalized so other DA analyses can use them.
# This file should be sourced after config.R, as some defaults below read the config.
#
# Functions:
#    1. build_cohort          filter the 02a SummarizedExperiment to the analysis cohort
#    2. report_plate_balance  print plates that hold only one group
#    3. fit_da                fit the linear model per target; one results row per target
#    4. sensitivity_fits      re-fit without SampleQC-warned samples / PCA outliers
#    5. lambda_from_p         genomic inflation factor from p-values
#    6. detect_outliers_pca   flag PCA outliers; writes a plot and a CSV
#    7. nonzero_by_group      % non-zero values per target, in and out of a group
#    8. annotate_results      add QC, vendor and sample-control CV flags to the results
#    9. write_da_tables       write all, FDR-significant and META6 results tables
#   10. make_volcano_plot     volcano plot of the results
#   11. build_summary         one-row summary of a results table


#  1. Build the analysis cohort
# Takes the SummarizedExperiment from preprocessing/02_merge_metadata (all samples
# and targets) and returns a subset of it, ready for fit_da():
#   samples  PD and Control only; drops APOE sample swaps (IDENTITY_EXCLUDE), samples
#            below SAMPLE_DETECT_EXCLUDE % detectability and samples missing a covariate
#   targets  drops those with fewer than MIN_SAMPLES_PER_TARGET measured samples and
#            those in EXCLUDE_FROM_DA (e.g. APOE4)
#   colData  phenotype_clean (Control as reference), sex_clean and PlateID as factors
build_cohort <- function(se) {
  meta <- as.data.frame(colData(se))
  keep <- meta$phenotype_clean %in% c("PD", "Control")
  keep[is.na(keep)] <- FALSE
  se <- se[, keep]
  meta <- as.data.frame(colData(se))

  # exclude apoe sample swaps
  n_before <- ncol(se)
  se <- se[, !colnames(se) %in% IDENTITY_EXCLUDE]
  if (ncol(se) < n_before) {
    cat("Excluded", n_before - ncol(se), "APOE sample-swap failure(s)\n")
    meta <- as.data.frame(colData(se))
  }

  # exclude severe low-detectability samples
  if (!is.null(SAMPLE_DETECT_EXCLUDE)) {
    bad <- !is.na(meta$pct_above_lod) & meta$pct_above_lod < SAMPLE_DETECT_EXCLUDE
    if (any(bad)) {
      cat("Excluding", sum(bad), "sample(s) below", SAMPLE_DETECT_EXCLUDE,
          "% detectability:\n")
      print(meta[bad, c("SampleName", "PlateID", "pct_above_lod")])
      se <- se[, !bad]
      meta <- as.data.frame(colData(se))
    }
  }

  # complete covariates
  cc <- complete.cases(meta[, c("phenotype_clean", DA_COVARIATES), drop = FALSE])
  se <- se[, cc]

  # targets need enough measured samples to model
  n_measured <- rowSums(!is.na(assay(se, "npq")))
  cat("Targets with fewer than", MIN_SAMPLES_PER_TARGET,
      "measured samples:", sum(n_measured < MIN_SAMPLES_PER_TARGET), "\n")
  se <- se[n_measured >= MIN_SAMPLES_PER_TARGET, ]

  colData(se)$phenotype_clean <- factor(colData(se)$phenotype_clean,
                                        levels = c("Control", "PD"))
  colData(se)$sex_clean <- factor(colData(se)$sex_clean)
  colData(se)$PlateID   <- droplevels(factor(colData(se)$PlateID))

  # APOE4 is a binary carrier readout so it is not modelled
  if (length(EXCLUDE_FROM_DA) > 0) {
    drop <- rownames(se) %in% EXCLUDE_FROM_DA
    if (any(drop)) {
      cat("Excluded from DA per config:", paste(rownames(se)[drop], collapse = ", "), "\n")
      se <- se[!drop, ]
    }
  }

  se
}

#  2. Plate balance
# If plates hold only one group, plate-as-covariate removes real signal rather
# than batch.
report_plate_balance <- function(meta, group_col = "phenotype_clean", group_label = "phenotype") {
  plate_tab <- table(meta$PlateID, meta[[group_col]])
  n_single <- sum(rowSums(plate_tab > 0) < 2)
  cat("Plates:", nrow(plate_tab), paste0("| single-", group_label, " plates:"), n_single, "\n")
  if (n_single > 0) {
    cat(paste0("WARNING: some plates are single-", group_label, ";"),
        "review before trusting the plate covariate.\n")
    print(plate_tab[rowSums(plate_tab > 0) < 2, , drop = FALSE])
  }
  invisible(plate_tab)
}


#  3. Fit the linear model per target
# Fits  npq ~ term + covariates (+ plate)  for every target with limma::lmFit and
# returns one row per target: logFC, SE, t, P.Value, adj.P.Val (BH), df, n,
# sorted by P.Value. SEs are ordinary (no empirical-Bayes moderation), so the
# estimates can go straight into the meta-analysis.
#   se           output of build_cohort()
#   term, level  the coefficient reported is paste0(term, level), e.g.
#                phenotype_cleanPD = PD vs Control. For a numeric term use level = "".
#   covariates   adjusted for (default DA_COVARIATES: age and sex). They also form
#                the SVA null model, so SVA cannot remove their effects.
#   plate        "none", "covariate" (PlateID added to the model) or "sva"
#                (surrogate variables estimated and added); default PLATE_CORRECTION.
#   coef         coefficient to report, if not paste0(term, level), e.g. an
#                interaction such as "carrierCarrier:phenotype_cleanPD".
fit_da <- function(se, term = "phenotype_clean", level = "PD",
                   covariates = DA_COVARIATES, plate = PLATE_CORRECTION,
                   coef = paste0(term, level)) {
  meta <- as.data.frame(colData(se))
  expr <- assay(se, "npq")
  form <- paste("~", term, "+", paste(covariates, collapse = " + "))
  if (plate == "covariate") form <- paste(form, "+ PlateID")
  design <- model.matrix(as.formula(form), data = meta)
  if (plate == "sva") {
    if (!requireNamespace("sva", quietly = TRUE))
      stop("PLATE_CORRECTION is 'sva' but the sva package is not installed.")
    mod0 <- model.matrix(as.formula(paste("~", paste(covariates, collapse = " + "))),
                         data = meta)
    sv <- sva::sva(expr, design, mod0)
    if (sv$n.sv > 0) {
      design <- cbind(design, sv$sv)
      colnames(design)[(ncol(design) - sv$n.sv + 1):ncol(design)] <-
        paste0("SV", seq_len(sv$n.sv))
    }
    cat("  SVA estimated", sv$n.sv, "surrogate variable(s)\n")
  }
  stopifnot(nrow(design) == ncol(expr))   # a dropped row here means NA covariates

  coef_name <- coef
  if (!coef_name %in% colnames(design))
    stop("Coefficient '", coef_name, "' not in the design: ",
         paste(colnames(design), collapse = ", "))

  fit <- lmFit(expr, design)

  se_ord <- fit$sigma * fit$stdev.unscaled[, coef_name]
  t_ord  <- fit$coefficients[, coef_name] / se_ord
  p_ord  <- 2 * pt(-abs(t_ord), df = fit$df.residual)

  tibble(Target    = rownames(expr),
         logFC     = fit$coefficients[, coef_name],
         SE        = se_ord,
         t         = t_ord,
         P.Value   = p_ord,
         adj.P.Val = p.adjust(p_ord, "BH"),
         df        = fit$df.residual,
         n         = ncol(expr)) %>%
    arrange(P.Value)
}


#  4. Sensitivity re-fits: without SampleQC-warned samples, without PCA outliers
#   se        the SummarizedExperiment used for the main fit
#   outliers  sample names from detect_outliers_pca()
#   ...       passed to fit_da(), so the re-fits use the same model as the main fit
# Returns a list with $qc and/or $outlier (logFC and P per target, for
# annotate_results). A re-fit is skipped if there is nothing to drop, if it would
# leave 20 or fewer samples (QC), or if outliers are already removed (REMOVE_OUTLIERS).
sensitivity_fits <- function(se, outliers, ...) {
  out <- list()

  warned <- colnames(se)[colData(se)$sample_qc_flag %in% TRUE]
  if (length(warned) > 0 && length(warned) < ncol(se) - 20) {
    out$qc <- fit_da(se[, !colnames(se) %in% warned], ...) %>%
      select(Target, logFC_noQCwarn = logFC, P_noQCwarn = P.Value)
    cat("Sensitivity: re-fit without", length(warned), "SampleQC-warned samples\n")
  }

  if (!REMOVE_OUTLIERS && length(outliers) > 0) {
    out$outlier <- fit_da(se[, !colnames(se) %in% outliers], ...) %>%
      select(Target, logFC_noOutlier = logFC, P_noOutlier = P.Value)
    cat("Sensitivity: re-fit without", length(outliers), "PCA outliers\n")
  }

  out
}


#  5. Genomic inflation
lambda_from_p <- function(p) {
  p <- p[!is.na(p) & p > 0]
  median(qchisq(1 - p, 1)) / qchisq(0.5, 1)
}


#  6. PCA outlier detection (points colored by phenotype)
detect_outliers_pca <- function(expr_mat, meta_df, panel_name,
                                out_dir = DA_DIR,
                                sd_threshold = OUTLIER_SD_THRESHOLD) {
  pca <- prcomp(t(expr_mat), scale. = TRUE, center = TRUE)
  var_explained <- (pca$sdev^2 / sum(pca$sdev^2)) * 100

  # distance from centroid using first 5 PCs
  pc_scores <- pca$x[, 1:5]
  distances <- sqrt(rowSums(pc_scores^2))
  dist_threshold <- mean(distances) + sd_threshold * sd(distances)
  outlier_samples <- names(distances)[distances > dist_threshold]
  cat("Outliers found:", length(outlier_samples), "/", length(distances), "\n")
  # plot (outliers in black)
  pheno <- meta_df$phenotype_clean[match(names(distances), meta_df$SampleName)]
  point_colors <- ifelse(pheno == "PD", "steelblue", "tomato")
  point_colors[distances > dist_threshold] <- "black"
  png_file <- file.path(out_dir, paste0("pca_outliers_", panel_name, ".png"))
  png(png_file, width = 10, height = 8, units = "in", res = 300)
  plot(pca$x[, 1], pca$x[, 2],
       col = point_colors, pch = 16, cex = 1.2,
       xlab = paste0("PC1 (", round(var_explained[1], 1), "%)"),
       ylab = paste0("PC2 (", round(var_explained[2], 1), "%)"),
       main = paste0("PCA Outlier Detection - ", panel_name),
       sub = paste0("Outliers (black) = >", sd_threshold, " SD beyond the mean distance from centroid (PCs 1-5)"))
  legend("topright", legend = c("PD", "Control", "Outlier"),
         col = c("steelblue", "tomato", "black"), pch = 16)
  dev.off()

  if (length(outlier_samples) > 0) {
    outlier_df <- data.frame(
      SampleName = outlier_samples,
      distance   = round(distances[outlier_samples], 3),
      threshold  = round(dist_threshold, 3)
    )
    write.csv(outlier_df,
              file.path(out_dir, paste0("outliers_", panel_name, ".csv")),
              row.names = FALSE)
  } else {
    cat("No outliers detected for", panel_name, "\n")
  }
  return(outlier_samples)
}


#  7. Share of non-zero values per target, in and out of a group
#   in_group   logical, one per sample (e.g. phenotype == "PD")
#   col_names  names for the in-group and out-of-group columns
#              (e.g. c("pct_nonzero_pd", "pct_nonzero_ctrl"))
nonzero_by_group <- function(se, in_group, col_names) {
  expr <- assay(se, "npq")
  out <- tibble(
    Target = rownames(expr),
    a      = round(100 * rowMeans(expr[, in_group,  drop = FALSE] > 0), 1),
    b      = round(100 * rowMeans(expr[, !in_group, drop = FALSE] > 0), 1))
  names(out)[2:3] <- col_names
  out
}


#  8. QC annotation of a results table
#   results     output of fit_da()
#   panel_name  panel name (e.g. "Neuro220"), used to look up the vendor flags
#   sens        output of sensitivity_fits()
#   meta6       character vector of META6 GWAS genes
#   labels      direction labels for significant up / down estimates
# Also reads SC_DRIFT_FILE (from preprocessing 03) for the sample-control CVs.
annotate_results <- function(results, se, panel_name, sens, meta6,
                             labels = c(up = "Up in PD", down = "Down in PD")) {
  target_qc <- as.data.frame(rowData(se)) %>%
    select(Target, category, detectability, zero_prop, low_detect_flag)

  results <- results %>%
    mutate(
      panel      = panel_name,
      bonferroni = p.adjust(P.Value, method = "bonferroni"),
      in_meta6   = Target %in% meta6,
      direction  = case_when(
        adj.P.Val < FDR_THRESHOLD & logFC > 0 ~ labels[["up"]],
        adj.P.Val < FDR_THRESHOLD & logFC < 0 ~ labels[["down"]],
        TRUE ~ "Not significant")
    ) %>%
    left_join(target_qc, by = "Target")
  if (!is.null(sens$qc))      results <- results %>% left_join(sens$qc,      by = "Target")
  if (!is.null(sens$outlier)) results <- results %>% left_join(sens$outlier, by = "Target")

  # vendor flags come from Alamar Neuro220 data sheet
  results <- results %>%
    mutate(
      vendor_high_cv      = Target %in% VENDOR_HIGH_CV_PLASMA[[panel_name]],
      vendor_low_detect   = Target %in% VENDOR_LOW_DETECT[[panel_name]],
      cross_reactive      = Target %in% names(CROSS_REACTIVE_TARGETS[[panel_name]]),
      xr_partner_on_panel = Target %in% XR_PARTNER_ON_PANEL[[panel_name]],
      hemolysis_sensitive = Target %in% names(VENDOR_HEMOLYSIS_SENSITIVE[[panel_name]])
    )

  # Below 50% detectability: still modelled, but flagged not reportable
  results <- results %>%
    mutate(reportable = category == "high_abundance" |
                        (!is.na(detectability) & detectability >= REPORT_MIN_DETECT))
  cat("Targets below the", REPORT_MIN_DETECT * 100, "% reporting gate:", sum(!results$reportable), "\n")

  # annotate with preprocessing 03 inter- and intra-plate CV
  sc_cv <- read.csv(SC_DRIFT_FILE) %>%
    select(Target, sc_inter_cv = inter_cv, sc_max_drift = max_abs_drift)

  results <- results %>% left_join(sc_cv, by = "Target")

  cat("Targets with no SC CV (below LOD in pooled plasma):",
      sum(is.na(results$sc_inter_cv)), "\n")
  cat("Significant hits over Alamar's 15% SC CV benchmark:",
      sum(results$adj.P.Val < FDR_THRESHOLD & results$sc_inter_cv > 15,
      na.rm = TRUE), "\n")

  # Robust = significant in the main model and still nominally significant
  # in every sensitivity re-fit that ran.
  results$robust <- results$adj.P.Val < FDR_THRESHOLD
  if ("P_noQCwarn" %in% names(results))
    results$robust <- results$robust & results$P_noQCwarn < 0.05
  if ("P_noOutlier" %in% names(results))
    results$robust <- results$robust & results$P_noOutlier < 0.05

  cat("\nSignificant at FDR <", FDR_THRESHOLD, ":",
      sum(results$adj.P.Val < FDR_THRESHOLD),
      "| of those, reportable (detectability >=", REPORT_MIN_DETECT, "):",
      sum(results$adj.P.Val < FDR_THRESHOLD & results$reportable, na.rm = TRUE),
      "| robust to sensitivity re-fits:", sum(results$robust, na.rm = TRUE), "\n")

  results
}


#  9. Output tables: all targets, FDR-significant, META6 genes
write_da_tables <- function(results, panel_name, out_dir = DA_DIR) {
  write.csv(results,
            file.path(out_dir, paste0("DA_results_all_", panel_name, ".csv")),
            row.names = FALSE)

  write.csv(results %>% filter(adj.P.Val < FDR_THRESHOLD),
            file.path(out_dir, paste0("DA_significant_", panel_name, ".csv")),
            row.names = FALSE)

  write.csv(results %>% filter(in_meta6) %>% arrange(adj.P.Val),
            file.path(out_dir, paste0("DA_meta6_", panel_name, ".csv")),
            row.names = FALSE)
}


# 10. Volcano plot
make_volcano_plot <- function(results, panel_name, out_dir = DA_DIR,
                              labels = c(up = "Up in PD", down = "Down in PD"),
                              title  = paste0(panel_name, ": PD vs Control (", COHORT, ")"),
                              xlab   = "log2 Fold Change (PD vs Control)") {
  results <- results %>%
    mutate(direction_nominal = case_when(
      P.Value < 0.05 & logFC > 0 ~ labels[["up"]],
      P.Value < 0.05 & logFC < 0 ~ labels[["down"]],
      TRUE ~ "Not significant"))
  fdr_pvals <- results$P.Value[results$adj.P.Val < FDR_THRESHOLD]
  threshold_y_fdr <- if (length(fdr_pvals) > 0) -log10(max(fdr_pvals)) else NA
  top_targets <- results %>% filter(adj.P.Val < FDR_THRESHOLD) %>%
    arrange(P.Value) %>% head(15) %>% pull(Target)
  to_label <- results %>% filter(Target %in% top_targets | (in_meta6 & P.Value < 0.05))
  colors <- setNames(c("tomato", "steelblue", "gray80"),
                      c(labels[["up"]], labels[["down"]], "Not significant"))
  p <- ggplot(results, aes(logFC, -log10(P.Value), color = direction_nominal)) +
    geom_point(alpha = 0.6, size = 2.5) +
    # gray rings = <50% detectable
    geom_point(data = filter(results, low_detect_flag),
               shape = 1, size = 4, color = "grey30", stroke = 0.6) +
    geom_point(data = filter(results, in_meta6),
               shape = 21, fill = "orange", color = "black", size = 3.5) +
    geom_text_repel(data = to_label, aes(label = Target), color = "black",
                    size = 3, max.overlaps = 30, box.padding = 0.5,
                    show.legend = FALSE) +
    scale_color_manual(values = colors) +
    geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "gray40") +
    labs(title = title,
         subtitle = paste0("Orange = META6 | grey ring = <", DET_THRESH * 100,
                           "% detectable | dotted = p=0.05",
                           if (!is.na(threshold_y_fdr))
                             paste0(" | dashed = FDR<", FDR_THRESHOLD) else ""),
         x = xlab, y = "-log10(p-value)",
         color = "Direction (nominal p<0.05)") +
    theme_bw()
  if (!is.na(threshold_y_fdr))
    p <- p + geom_hline(yintercept = threshold_y_fdr, linetype = "dashed",
                        color = "gray20", linewidth = 0.7)
  ggsave(file.path(out_dir, paste0("volcano_", panel_name, ".png")),
         p, width = 10, height = 8, units = "in")
  p
}


# 11. One-row summary of a results table
build_summary <- function(results, panel_name,
                          labels = c(up = "Up in PD", down = "Down in PD")) {
  data.frame(
    panel           = panel_name,
    n_samples       = attr(results, "n_samples"),
    n_tested        = nrow(results),
    n_sig           = sum(results$adj.P.Val < FDR_THRESHOLD),
    n_up            = sum(results$direction == labels[["up"]]),
    n_down          = sum(results$direction == labels[["down"]]),
    n_sig_robust    = sum(results$robust, na.rm = TRUE),
    n_sig_lowdetect = sum(results$adj.P.Val < FDR_THRESHOLD &
                            results$low_detect_flag, na.rm = TRUE),
    n_meta6_total   = sum(results$in_meta6),
    n_meta6_sig     = sum(results$in_meta6 & results$adj.P.Val < FDR_THRESHOLD),
    n_bonf          = sum(results$bonferroni < 0.05),
    lambda          = round(attr(results, "lambda"), 3),
    n_sig_lowdetect_std  = sum(results$adj.P.Val < FDR_THRESHOLD &
                                 results$low_detect_flag &
                                 results$category == "standard", na.rm = TRUE),
    n_sig_lowdetect_rare = sum(results$adj.P.Val < FDR_THRESHOLD &
                                 results$low_detect_flag &
                                 results$category == "rare_case", na.rm = TRUE),
    n_sig_sc_cv_over15   = sum(results$adj.P.Val < FDR_THRESHOLD &
                                 results$sc_inter_cv > 15, na.rm = TRUE),
    n_sig_vendor_high_cv = sum(results$adj.P.Val < FDR_THRESHOLD &
                                 results$vendor_high_cv, na.rm = TRUE),
    n_sig_reportable = sum(results$adj.P.Val < FDR_THRESHOLD & results$reportable, na.rm = TRUE),
    plate_correction = PLATE_CORRECTION
  )
}
