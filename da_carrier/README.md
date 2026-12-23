# da_carrier

LRRK2 and GBA1 variant carriers vs non-carriers, within each genotyped cohort. Uses the same model functions, sensitivity refits and QC annotation as `da_case` (`R/da_functions.R`).

```
make carrier                                                       # preprocessing (if needed), then this module
COHORT=p118 PLATE_CORRECTION=covariate Rscript da_carrier/02_da.R  # one script by hand, from the repo root
```

| Script | Runs | Purpose | Output (`<OUT>/da_carrier/<cohort>/` unless noted) |
|---|---|---|---|
| `01_carrier_status.R` | per cohort | Carrier status per donor and comparison from the GP2 R12 variant report; variant inventory | `carrier_status/` (`SE_CARRIER`) |
| `02_da.R` | per cohort and plate model | DA per comparison, with secondary fits and hypothesis targets | `da_<plate>/<comparison>/`, `da_<plate>/carrier_DA_summary.csv` |
| `03_meta.R` | once | Pool discovery cohorts per comparison, PPMI alongside as replication; reporting tiers; forest plots | `<OUT>/da_carrier/meta/{tables, figures}/` |

Carriers of every variant in the R12 report across the cohorts (one row per variant: total carriers, homozygous, PD / Control, sex, per cohort): `Rscript tools/carrier_counts.R [results_dir] [cohorts]`, e.g. `Rscript tools/carrier_counts.R "" p118,p136,p149,p_ppmi`. Writes `<OUT>/da_carrier/carrier_counts_by_variant.csv`.

Cohorts: `CARRIER_COHORTS` in `da_carrier.mk` (default p118, p136, p149 and PPMI as a replication cohort). ELPD and Nigeria-PD are not genotyped in R12; NTUH (p121) is left out because its carriers are confounded with plate (NTUH is modeled without a plate term). `<plate>` follows the da_case rule: `plate_none` for every cohort, plus `plate_adj` for cohorts in `PLATE_ADJ_COHORTS`.

## Model

```
NPQ ~ carrier + phenotype + age + sex (+ plate) (+ cohort extras: p118 study; PPMI study, site)
```

- **Carrier status:** from the GP2 R12 variant report. Only genotyped donors are called non-carriers. A donor is left out of a comparison if they carry a non-defining variant of the same gene, a defining variant of the other gene, or (PPMI) PPMI's genetic subgroup disagrees with the call.
- **Coding:** carrier vs non-carrier, or allele dosage for common variants (rs3115534). For rs3115534 the counted allele is the risk allele (G on the genomic + strand, C on the GBA1 transcript; the reference allele in hg38): in the cohorts it is found only in donors of African or African admixed ancestry, as expected for the risk allele, so positive effects are per risk allele.
- **Phenotype is always adjusted for:** these are PD variants, so carriers are enriched among cases.
- **Outputs per comparison:** the same tables as da_case, with extra columns for carriers vs non-carriers within PD, within controls, the carrier × phenotype interaction and WGS-only donors. `DA_hypothesis_<panel>.csv` tests the gene's own protein and pathway targets as a small set with its own FDR. `carrier_DA_summary.csv` has one row per comparison, including the significant targets.

## Reporting (03)

- **Comparisons:** each LRRK2 and GBA1 variant class separately (LRRK2_risk, LRRK2_path; GBA1_severe, GBA1_N409S, GBA1_risk, GBA1_rs3115534), and combined per gene (LRRK2_any, GBA1_any). Order set by `CARRIER_REPORT_ORDER`.
- **Cohorts:** discovery cohorts (`CARRIER_DISCOVERY_COHORTS`: p118, p136, p149) are pooled per comparison with random effects (REML; fixed effect alongside). With one discovery cohort, that cohort's estimate is reported (k = 1). PPMI (`CARRIER_REPLICATION_COHORTS`) is reported next to the pooled estimate, not pooled; comparisons that only PPMI can support (LRRK2_path, GBA1_N409S) are reported as replication-only.
- **Tiers:** primary = the gene's own protein (nominal p); secondary = its other pathway targets (`HYPOTHESIS_TARGETS`, BH within the set); exploratory = rest of the panel (BH across the panel). `replicated` = significant in discovery and same direction in PPMI at p < 0.05.
- **Outputs:** in `meta/tables/`: `report_table.csv` (every primary and secondary target, plus exploratory targets significant in discovery or PPMI), `meta_results.csv` (all targets), `cohort_estimates.csv` (per cohort, with within-PD estimates and carrier counts); in `meta/figures/`: `forest_<gene>.png` (cis target across comparisons and cohorts), `forest_sig_<comparison>.png` (every target significant in discovery or PPMI for that comparison, by tier).

## Inputs

- Preprocessing's `SE_MERGED` and `SC_DRIFT_FILE`.
- GP2 R12 master key and variant report: genotyping platform and LRRK2 / GBA1 variant calls.
- PPMI curated data cut (`PPMI_CURATED_FILE`): baseline site, enrollment year and PPMI genetic subgroup, used for PPMI's carrier models (site covariate, cross-check of carrier calls).

**Settings** (`da_carrier/carrier_config.R`, kept separate so editing it does not re-run the other modules): `CARRIER_GROUPS` (comparisons and their variants), `EXCLUDE_OTHER_GENE_CARRIERS`, `MIN_CARRIERS`, `HYPOTHESIS_TARGETS`, `CARRIER_EXTRA_COVARIATES`, PPMI settings, `CARRIER_DISCOVERY_COHORTS`, `CARRIER_REPLICATION_COHORTS`, `CARRIER_REPORT_ORDER`.

## Caveats

- **PPMI:** carrier controls come almost entirely from the genetically enriched arm, so recruitment arm and enrollment period cannot be separated from carrier status in controls. Prefer the within-PD estimates there.
- **NTUH (p121):** not run by default; carriers are confounded with plate. It can still be run with `make carrier CARRIER_COHORTS=p121`.
