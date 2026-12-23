# GP2 NULISA proteomics pipeline

Quality control, differential abundance and meta-analysis for the GP2 NULISA pilot: plasma, Alamar NULISAseq Neuro220 panel (~220 protein targets).

Each cohort is analysed separately (Parkinson's disease cases vs controls). The per-target effect sizes and standard errors are then combined across cohorts by meta-analysis. PPMI (Project 312) runs through the same scripts as an independent replication dataset and is not pooled.

## Approach

Differential abundance runs first; quality control annotates the results afterwards. Every target that can be modelled gets an estimate, and QC flags travel with it. A poorly measured target is flagged, not silently dropped.

Removed before modelling: assay control wells, samples with no resolvable donor ID, donors with more than one sample, samples that are not PD or control or lack covariates, probable sample swaps (proteomic APOE4 readout disagrees with APOE genotype), and samples below 20% detectability (total assay failure).

## Layout

The pipeline is split into modules. Each has its own folder of numbered scripts, a README, and its make rules (`<module>/<module>.mk`). Shared code sits at the top level.

| Path | Contents |
|---|---|
| `config.R` | Shared settings: paths, cohort blocks, thresholds, target categories, cohort lists, results folders |
| `R/da_functions.R` | Shared differential-abundance functions |
| `preprocessing/` | Load, filter and annotate each cohort's NULISA data ([README](preprocessing/README.md)) |
| `da_case/` | PD vs Control differential abundance, QC and meta-analysis ([README](da_case/README.md)) |
| `da_carrier/` | LRRK2 / GBA1 variant carriers vs non-carriers ([README](da_carrier/README.md)) |
| `tools/` | Input checks and run-to-run comparison |
| `Makefile` | Shared make settings and entry points; includes each module's rules |

New analyses go in their own module folder, read preprocessing's outputs, and use the shared functions.

## Running

Run with `make` from the repo root. Results go to `PROJECT_DIR` in `config.R`; `make OUT=<dir>` overrides it for one run.

```
make                 # preprocessing, then case-control DA per cohort and meta-analysis
make preprocessing   # preprocessing only
make carrier         # carrier analysis for the genotyped cohorts (CARRIER_COHORTS)
make help            # settings, their defaults and the current results folder
```

Only steps whose script, config or upstream step changed are re-run, up to 12 at a time (`JOBS=`). Each cohort's input files are checked before it runs. Logs go to `<OUT>/logs`. `COHORTS` and `COHORTS_ADJ` (cohorts that also get a plate-covariate run) default to the cohort lists in `config.R` (`COHORT_LABELS`, `PLATE_ADJ_COHORTS`), which the da_case combine, meta and interaction steps also read, and can be overridden on the command line.

To run a script by hand instead, run it from the repo root with `COHORT` and `PLATE_CORRECTION` set (as environment variables, or the defaults in `config.R`), e.g. `COHORT=p118 PLATE_CORRECTION=covariate Rscript da_case/01_da.R`.

Results mirror the modules:

```
<OUT>/preprocessing/<cohort>/{load_filter, merge_metadata, sc_drift}
<OUT>/da_case/<cohort>/{da_<plate>, qc_<plate>}
<OUT>/da_case/meta/{DA_all_cohorts_combined_<model>.csv, meta_<model>, interaction}
<OUT>/da_carrier/<cohort>/{carrier_status, da_<plate>/<comparison>}
<OUT>/da_carrier/meta/{report_table.csv, meta_results.csv, cohort_estimates.csv, forest_<gene>.png}
<OUT>/.stamps, <OUT>/logs
```

## Input data

- **NPQ:** NULISA Protein Quantification values as delivered by Alamar (internal-control and inter-plate-control normalised, log2 scale). No further normalisation is applied.
- **GP2 release metadata:** phenotype, age, sex and ancestry, joined by donor ID. Donors not yet in the release take these fields from the cohort manifest; the source is recorded per sample.
- **Cohort manifests:** map site sample identifiers to GP2 donor IDs.

Input data are controlled-access and are not included in this repository. Results are written to `PROJECT_DIR` (set in the config).

## Model

```
NPQ ~ phenotype + age + sex (+ plate)
```

Fitted per target with `limma::lmFit` without empirical Bayes moderation, so ordinary standard errors are available for meta-analysis. Benjamini–Hochberg FDR < 0.05.

**Plate:** included as a covariate where both cases and controls are represented across plates. Left out where the within-plate comparison would rest on a small subset of cases. Every cohort is also run without plate (`plate_none`). 

Two sensitivity refits accompany each result: one without samples carrying an assay QC warning, one without PCA outliers (> 4 SD from the centroid of PCs 1–5).

## Meta-analysis

`da_case/03_combine.R` writes `DA_all_cohorts_combined_<model>.csv` for `plate_adj` (per-cohort plate rule) and `plate_none`. `da_case/04_meta.R` reads the one named by `META_INPUT` and the cohorts in `META_COHORTS`, and fits per target with `metafor::rma`:

- Random effects (REML), z-test: primary
- Fixed effect: alongside
- BH FDR; I² and τ for heterogeneity; leave-one-cohort-out direction check

## Quality annotations

- **Detectability:** share of samples above the target's limit of detection. Targets below 50% (Alamar's threshold) are marked not `reportable`; high-abundance targets, which have no LOD, are exempt.
- **CV:** intra- and inter-plate, from sample control wells, on unlogged NPQ.
- **Zero imbalance:** difference in exact-zero rate between cases and controls.
- **Vendor flags** (Alamar Neuro220 data sheet): cross-reactivity, low vendor detectability, high vendor CV. Hemolysis-sensitive targets are flagged from Alamar's Inflammation 250 validation data (assumed to carry over to Neuro220; not vendor-confirmed).

## Environment

R 4.5. See `environment.yml`. Key packages: SummarizedExperiment, limma, metafor, lme4, sva, tidyverse.

## Status

Under active development as more cohorts are processed. Results are preliminary.
