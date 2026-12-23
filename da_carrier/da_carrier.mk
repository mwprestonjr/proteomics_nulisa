# da_carrier: LRRK2 / GBA1 variant carriers vs non-carriers, per cohort.
#   per cohort: 01 carrier_status;  per cohort and plate model: 02 da;  across cohorts: 03 meta
# Included by the root Makefile, which defines CONFIG, STAMP, run_r and plates.
# Uses the preprocessing stamps (merge_metadata, sc_drift) as inputs.

CARRIER := da_carrier
CARRIER_CONFIG := $(CARRIER)/carrier_config.R

# Cohorts for the carrier analysis (genotyped in the release; plate rule as COHORTS_ADJ).
# ELPD (p111) and Nigeria-PD (p143) are not genotyped in R12. NTUH (p121) is left
# out: it is modeled without plate, and its carriers are confounded with plate.
# PPMI is a replication cohort (not pooled with the others).
CARRIER_COHORTS ?= p118 p136 p149 p_ppmi

define CARRIER_STATUS_RULES
$(STAMP)/$(1).carrier_status: $(CARRIER)/01_carrier_status.R $(CONFIG) $(CARRIER_CONFIG) $(STAMP)/$(1).merge_metadata
	@$(call run_r,$(1),none,$(1).carrier_status,$(CARRIER)/01_carrier_status.R)
	@touch $$@
endef

define CARRIER_DA_RULES
$(STAMP)/$(1).carrier_da_$(2): $(CARRIER)/02_da.R R/da_functions.R $(CONFIG) $(CARRIER_CONFIG) $(STAMP)/$(1).carrier_status $(STAMP)/$(1).sc_drift
	@$(call run_r,$(1),$(2),$(1).carrier_da_$(2),$(CARRIER)/02_da.R)
	@touch $$@
endef

$(foreach c,$(ALL_COHORTS),$(eval $(call CARRIER_STATUS_RULES,$(c))))
$(foreach c,$(ALL_COHORTS),$(foreach p,none covariate,$(eval $(call CARRIER_DA_RULES,$(c),$(p)))))

# 03 reads each discovery and replication cohort at its plate rule. Keep this list in
# step with CARRIER_DISCOVERY_COHORTS and CARRIER_REPLICATION_COHORTS in carrier_config.R.
CARRIER_META_COHORTS := p118 p136 p149 p_ppmi
CARRIER_META_DEPS := $(foreach c,$(CARRIER_META_COHORTS),\
  $(STAMP)/$(c).carrier_da_$(if $(filter $(c),$(COHORTS_ADJ)),covariate,none))

$(STAMP)/carrier_meta: $(CARRIER)/03_meta.R $(CONFIG) $(CARRIER_CONFIG) $(CARRIER_META_DEPS)
	@$(call run_r,,,carrier_meta,$(CARRIER)/03_meta.R)
	@touch $@

CARRIER_DONE := $(foreach c,$(CARRIER_COHORTS),$(foreach p,$(call plates,$(c)),$(STAMP)/$(c).carrier_da_$(p))) \
                $(STAMP)/carrier_meta
