# Pipeline driver. Run from the repo root; `make help` lists the commands.
#
#   make                 preprocessing, then case-control DA (per cohort) and meta-analysis
#   make preprocessing   preprocessing only
#   make carrier         carrier analysis (da_carrier) for the genotyped cohorts
#   make help            print commands and settings
#
# Results are saved to PROJECT_DIR in config.R; set OUT=<dir> to override.
#
# Each module's rules live in its folder (<module>/<module>.mk) and are included
# below; this file holds the shared settings and the entry points.
#
# Each step writes a stamp under $(OUT)/.stamps once its script finishes without
# error, and a log under $(OUT)/logs. A step re-runs when its script, the config
# or an upstream step is newer than its stamp. Before a cohort's first step runs,
# its input files are checked (tools/check_inputs.R).

SHELL       := /bin/bash
.SHELLFLAGS := -o pipefail -c

RSCRIPT ?= Rscript
CONFIG  := config.R

# Read settings from config.R by sourcing it (one R call), so make uses the
# values the scripts use. Printed as 4 words; cohort lists are comma-separated:
#   1 PROJECT_DIR  2 COHORT_LABELS (codes)  3 PLATE_ADJ_COHORTS  4 META_COHORTS (codes)
comma := ,
empty :=
space := $(empty) $(empty)
CONFIG_VALS := $(shell PROJECT_DIR= $(RSCRIPT) -e 'invisible(capture.output(source("$(CONFIG)"))); \
  codes <- function(x) paste(x, collapse = ","); \
  cat(PROJECT_DIR, codes(names(COHORT_LABELS)), codes(PLATE_ADJ_COHORTS), \
      codes(names(COHORT_LABELS)[COHORT_LABELS %in% META_COHORTS]))')
config_list = $(subst $(comma),$(space),$(word $(1),$(CONFIG_VALS)))
ifneq ($(words $(CONFIG_VALS)),4)
$(error Could not read settings from $(CONFIG); check that it runs: Rscript -e 'source("$(CONFIG)")')
endif

# Set results folder: PROJECT_DIR in the config, unless OUT=<dir> is given.
OUT ?= $(word 1,$(CONFIG_VALS))

# Steps run in parallel, up to JOBS at a time; JOBS=1 runs one step at a time.
# Limits: each R step uses about 1 core and about 1 GB of memory (da on PPMI, the
# largest cohort: 0.8 GB peak). With the default cohorts at most about 12 steps
# are ever ready at once, so more than 12 gains nothing. On a smaller machine,
# keep JOBS at or below the number of cores and (memory in GB) / 2.
JOBS ?= 12
MAKEFLAGS += -j$(JOBS)

# Limit one BLAS thread per R process. OpenBLAS otherwise starts a thread per core in
# every process, and parallel steps then compete for the same cores.
export OPENBLAS_NUM_THREADS ?= 1

# Cohort lists come from the config (COHORT_LABELS, PLATE_ADJ_COHORTS, META_COHORTS),
# the same lists the da_case combine, meta and interaction steps read.
# Cohorts run through preprocessing and per-cohort DA (default: every cohort combined).
COHORTS ?= $(call config_list,2)

# Cohorts also run with a plate covariate (every cohort is run without one).
COHORTS_ADJ ?= $(call config_list,3)

# Every cohort defined in the config. Rules exist for all of them; only the
# ones requested are run.
ALL_COHORTS := p111 p118 p121 p136 p143 p148 p149 p144 p146 p144_p146 p_ppmi p_ppmi_v10

# Define output paths for stamps and logs
STAMP := $(OUT)/.stamps
LOG   := $(OUT)/logs

plates = none $(if $(filter $(1),$(COHORTS_ADJ)),covariate)

# Define function for running R scripts
# run_r: $(1) cohort, $(2) plate correction, $(3) log name, $(4) script, $(5) extra env
run_r = mkdir -p $(STAMP) $(LOG) && echo ">> $(3)" && \
  PROJECT_DIR=$(OUT) COHORT=$(1) PLATE_CORRECTION=$(2) $(5) \
  $(RSCRIPT) $(4) > $(LOG)/$(3).log 2>&1 \
  || { echo "FAILED: $(3) - see $(LOG)/$(3).log"; exit 1; }

# Module rules
include preprocessing/preprocessing.mk
include da_case/da_case.mk
include da_carrier/da_carrier.mk

# Entry points
.DEFAULT_GOAL := all
.PHONY: all preprocessing carrier help

all: $(CASE_DONE)

preprocessing: $(PREPROCESSING_DONE)

carrier: $(CARRIER_DONE)

help:
	@echo 'Usage (from the repo root):'
	@echo '  make                 preprocessing, then case-control DA per cohort and meta-analysis'
	@echo '  make preprocessing   preprocessing only'
	@echo '  make carrier         carrier analysis (da_carrier) for the genotyped cohorts'
	@echo '  make help            this message'
	@echo ''
	@echo 'Settings (add to the command, e.g. make JOBS=2):'
	@echo '  OUT              results folder (now: $(OUT))'
	@echo '                   default is PROJECT_DIR in config.R'
	@echo '  JOBS             steps run at once (default $(JOBS))'
	@echo '  COHORTS          cohorts for preprocessing and per-cohort DA (default: $(COHORTS))'
	@echo '  COHORTS_ADJ      cohorts also run with a plate covariate (default: $(COHORTS_ADJ))'
	@echo '  CARRIER_COHORTS  cohorts for make carrier (default: $(CARRIER_COHORTS))'
	@echo ''
	@echo 'Only out-of-date steps run; stamps can be removed to re-run with `make`.'
	@echo '  Re-run everything:     rm -rf <OUT>/.stamps'
	@echo '  Re-run one step:       rm <OUT>/.stamps/<cohort>.<step>   (e.g. p118.da_covariate)'
	@echo ''
	@echo 'Results can be compared between two runs e.g. after refactoring'
	@echo '  Compare two runs:      Rscript tools/compare_results.R <old OUT> <new OUT>'
