# Check that the input files for one cohort exist before a run.
# 
# Run by make before each cohort's first step; COHORT etc. come from the environment.
# By hand: COHORT=p118 Rscript tools/check_inputs.R

source("config.R")   # run from the repo root
source("da_carrier/carrier_config.R")   # PPMI_CURATED_FILE

paths <- c(
  if (COHORT == "p_ppmi") PPMI_CURATED_FILE,
  file.path(NPQ_DIR, NPQ_FILE),
  file.path(DATA_DIR, MASTER_KEY_FILE),
  file.path(DATA_DIR, VARIANT_REPORT_FILE),
  META6_FILE,
  if (!is.null(MANIFEST_FILES)) file.path(MANIFEST_DIR, MANIFEST_FILES)
)
missing <- paths[!file.exists(paths)]

cat(sprintf("%-12s inputs: %d found, %d missing | sample-swap exclusions: %d%s\n",
            COHORT, length(paths) - length(missing), length(missing),
            length(IDENTITY_EXCLUDE),
            if (!file.exists(IDENTITY_EXCLUDE_FILE)) " (FILE NOT FOUND - none will be excluded)" else ""))
if (length(missing) > 0) {
  cat(paste0("  missing: ", missing, "\n"), sep = "")
  quit(status = 1)
}
