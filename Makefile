# MANUALLY WRITTEN
# Reproducible Scientific Pipeline for clustered_errors
# Enforces deterministic execution, integrity verification, and clean DAG targets.

.DELETE_ON_ERROR:
SHELL := /bin/bash
.SHELLFLAGS := -eu -o pipefail -c

export PYTHONHASHSEED := 0
export OMP_NUM_THREADS := 1
export OPENBLAS_NUM_THREADS := 1
export MKL_NUM_THREADS := 1
export SOURCE_DATE_EPOCH := 0

PYTHON := python3
RSCRIPT := Rscript
LATEXMK := latexmk

.PHONY: help verify-integrity verify-env verify-dag verify-lean freeze-stage clean-aux

help: ## Show available pipeline targets
	@grep -E '^[a-zA-Z0-9_./-]+:.*?## .*$$' $(MAKEFILE_LIST) | \
		awk 'BEGIN {FS = ":.*?## "}; {printf "  \033[36m%-22s\033[0m %s\n", $$1, $$2}'

verify-integrity: ## Verify SHA-256 checksums of all frozen inputs and gate deliverables
	@sha256sum -c status/sha256_manifest.txt

verify-env: ## Print active Python and R versions for comparison with status/environment.lock
	@"$(PYTHON)" --version
	@"$(RSCRIPT)" --version

verify-dag: ## Statically audit this Makefile DAG for cycles and phony prerequisite bugs
	@if [ -f /home/sandbox/skills/reproducible-pipeline/scripts/audit_dag.py ]; then \
		"$(PYTHON)" /home/sandbox/skills/reproducible-pipeline/scripts/audit_dag.py --dir "."; \
	else \
		echo "Skipping sandbox DAG auditor (not present in local environment)."; \
	fi

# ---------------------------------------------------------------------------
# Phase 1: Theory PDF compilation & Lean 4 formal verification
# ---------------------------------------------------------------------------
theory/results.pdf: theory/results.tex theory/assumptions.tex ## Compile A2 theory proofs to PDF
	@"$(LATEXMK)" -pdf -interaction=nonstopmode -halt-on-error -auxdir=/tmp/tex_aux_theory -outdir=theory theory/results.tex

verify-lean: ## Extract Lean 4 to /tmp/lean4 on demand, check all theory/lean/*.lean, enforce zero sorry and audit #print axioms
	@"$(PYTHON)" -u theory/lean/verify.py

# ---------------------------------------------------------------------------
# Phase 2: Package tests & simulation/data rules (extended by A3, A4, A6)
# ---------------------------------------------------------------------------
SIM_CORE_DEPS := sim/estimators.py sim/seeds.py
SIM_RESULTS := \
	sim/results/ledger_repro.csv \
	sim/results/validation_grid.csv \
	sim/results/validation_corr_if.csv \
	sim/results/power_map.csv \
	sim/results/conjoint_grid.csv \
	sim/results/stress_tests.csv \
	sim/results/benchmarks_ccv_boot.csv \
	sim/results/benchmarks_lme4.csv
SIM_FIGURES := \
	sim/assets/fig1_power_map.png \
	sim/assets/fig2_coverage_vs_q.png \
	sim/assets/fig3_conjoint_forced_choice_restricted.png \
	sim/assets/fig4_stress_carryover_round_fe.png \
	sim/assets/fig5_benchmark_lme4.png \
	sim/assets/fig6_se_if_diagnostics.png

REGISTRY_OPT := $(wildcard data/registry.csv)

.PHONY: test-pkg sim-all sim-figures verify-data
test-pkg: ## Run A6 unit test suite (once pkg/tests/ exists)
	@test -d pkg/tests || (echo "pkg/tests not created yet" && exit 1)
	@"$(PYTHON)" -m pytest -q pkg/tests

verify-data: ## Verify A4 Phase 2 replication corpus schemas, quotas, SHA-256 hashes, and PII rules
	@"$(PYTHON)" -u data/verify_corpus.py

sim-all: $(SIM_RESULTS) $(SIM_FIGURES) ## Run all A3 simulation grids, benchmarks, and figures

sim-figures: sim/make_figures.py $(SIM_RESULTS) $(REGISTRY_OPT) ## Regenerate all A3 simulation figures (auto-overlays data/registry.csv if present)
	@"$(PYTHON)" -u sim/make_figures.py

sim/results/ledger_repro.csv: sim/run_ledger_repro.py $(SIM_CORE_DEPS) ## Reproduce scoping ledger findings 1-6 (5,000 reps/cell)
	@"$(PYTHON)" -u sim/run_ledger_repro.py --reps 5000 --out $@

sim/results/validation_grid.csv: sim/run_validation_grid.py $(SIM_CORE_DEPS) ## Run main validation grid (3,120 cells x 5,000 reps)
	@"$(PYTHON)" -u sim/run_validation_grid.py --mode main --reps 5000 --out $@

sim/results/validation_corr_if.csv: sim/run_validation_grid.py $(SIM_CORE_DEPS) ## Run correlated (alpha_i, tau_i) IF validation (192 cells x 5,000 reps)
	@"$(PYTHON)" -u sim/run_validation_grid.py --mode corr_if --reps 5000 --out $@

sim/results/power_map.csv: sim/run_validation_grid.py $(SIM_CORE_DEPS) ## Run dense (N, J) power map (441 cells x 5,000 reps)
	@"$(PYTHON)" -u sim/run_validation_grid.py --mode power_map --reps 5000 --out $@

sim/results/conjoint_grid.csv: sim/run_conjoint.py $(SIM_CORE_DEPS) ## Run conjoint-like designs (multi-attribute, restricted, forced-choice K=2,3)
	@"$(PYTHON)" -u sim/run_conjoint.py --reps 5000 --out $@

sim/results/stress_tests.csv: sim/run_stress_tests.py $(SIM_CORE_DEPS) ## Run assumption stress tests (carryover, fatigue, unequal J_i, small N, FE, covariates, weights)
	@"$(PYTHON)" -u sim/run_stress_tests.py --reps 5000 --out $@

sim/results/benchmarks_ccv_boot.csv: sim/run_benchmarks.py $(SIM_CORE_DEPS) ## Run Abadie et al. (2022) CCV/TSCB and cluster bootstrap benchmarks (5,000 reps/cell)
	@"$(PYTHON)" -u sim/run_benchmarks.py --reps 5000 --out $@

sim/results/benchmarks_lme4.csv: sim/bench_lme4.R ## Run R lme4 random-slope REML + LRT benchmark (16 cells x 5,000 reps)
	@"$(RSCRIPT)" sim/bench_lme4.R --reps 5000 --out $@

sim/assets/fig1_power_map.png: sim/make_figures.py $(SIM_RESULTS) $(REGISTRY_OPT) ## Generate all 6 A3 PNG+SVG figure pairs
	@"$(PYTHON)" -u sim/make_figures.py

sim/assets/fig2_coverage_vs_q.png sim/assets/fig3_conjoint_forced_choice_restricted.png sim/assets/fig4_stress_carryover_round_fe.png sim/assets/fig5_benchmark_lme4.png sim/assets/fig6_se_if_diagnostics.png: sim/assets/fig1_power_map.png
	@test -f $@


# ---------------------------------------------------------------------------
# Phase 3: Empirical Audit (A5)
# ---------------------------------------------------------------------------
AUDIT_DATA := \
	audit/results.parquet \
	audit/results.csv \
	audit/study_summary.csv \
	audit/lme4_comparison.csv \
	audit/subgroup_comparison.csv \
	audit/sensitivity_summary.csv
AUDIT_FIGURES := \
	audit/assets/fig1_se_ratios_and_flips.png \
	audit/assets/fig2_c4_heterogeneity_landscape.png \
	audit/assets/fig3_lme4_and_moderators.png \
	audit/assets/fig4_sensitivity_and_loso.png
AUDIT_REPORTS := audit/summary.md audit/README.md

.PHONY: audit audit-figures audit-reports verify-audit
audit: $(AUDIT_DATA) $(AUDIT_FIGURES) $(AUDIT_REPORTS) ## Build all A5 Phase 3 empirical audit tables, figures, and reports

audit-figures: $(AUDIT_FIGURES) ## Regenerate all 4 A5 Phase 3 PNG+SVG audit figure pairs

audit-reports: $(AUDIT_REPORTS) ## Regenerate audit/summary.md and audit/README.md from verified tables

verify-audit: ## Verify A5 Phase 3 audit deliverables, schemas, invariants, and frozen plan hash
	@"$(PYTHON)" -u audit/scripts/verify_audit.py

audit/results.parquet: audit/scripts/run_audit_pkg.py audit/scripts/prepare_lme4_and_fix_track2.py audit/scripts/build_audit_outputs.py data/registry.csv ## Run pkg/clustered_errors audit, Track 2 Lin conditioning, and build master table + companion CSVs
	@"$(PYTHON)" -u audit/scripts/run_audit_pkg.py
	@"$(PYTHON)" -u audit/scripts/prepare_lme4_and_fix_track2.py --track2-only
	@"$(PYTHON)" -u audit/scripts/build_audit_outputs.py

audit/results.csv audit/study_summary.csv audit/lme4_comparison.csv audit/subgroup_comparison.csv audit/sensitivity_summary.csv: audit/results.parquet
	@test -f $@

audit/assets/fig1_se_ratios_and_flips.png: audit/scripts/make_audit_figures.py $(AUDIT_DATA) ## Generate all 4 A5 PNG+SVG audit figure pairs
	@"$(PYTHON)" -u audit/scripts/make_audit_figures.py

audit/assets/fig2_c4_heterogeneity_landscape.png audit/assets/fig3_lme4_and_moderators.png audit/assets/fig4_sensitivity_and_loso.png: audit/assets/fig1_se_ratios_and_flips.png
	@test -f $@

audit/summary.md: audit/scripts/generate_audit_reports.py $(AUDIT_DATA) $(AUDIT_FIGURES) ## Programmatically generate audit/summary.md and audit/README.md
	@"$(PYTHON)" -u audit/scripts/generate_audit_reports.py

audit/README.md: audit/summary.md
	@test -f $@

# ---------------------------------------------------------------------------
# Phase 4: Manuscript figures, diagnostics, and PDF compilation
# ---------------------------------------------------------------------------
.PHONY: paper-figures paper-diagnostics

paper-figures: paper/scripts/make_all_ggplot_figures.R $(SIM_RESULTS) $(AUDIT_DATA) data/registry.csv ## Regenerate all 5 manuscript ggplot2 figures (PNG + SVG)
	@"$(RSCRIPT)" paper/scripts/make_all_ggplot_figures.R

paper-diagnostics: paper/scripts/run_block1_diagnostics.py audit/results.parquet data/registry.csv ## Recompute post-audit diagnostics (RE summary, scale tests, cross-fitted R^2_het)
	@"$(PYTHON)" -u paper/scripts/run_block1_diagnostics.py

paper/manuscript.pdf: paper/manuscript.tex ## Compile A8 main manuscript to PDF
	@"$(LATEXMK)" -pdf -interaction=nonstopmode -halt-on-error -auxdir=/tmp/tex_aux_paper -outdir=paper paper/manuscript.tex

paper/supplement.pdf: paper/supplement.tex ## Compile A8 supplement to PDF
	@"$(LATEXMK)" -pdf -interaction=nonstopmode -halt-on-error -auxdir=/tmp/tex_aux_supp -outdir=paper paper/supplement.tex

clean-aux: ## Remove temporary LaTeX build caches in /tmp
	@rm -rf /tmp/tex_aux_theory /tmp/tex_aux_paper /tmp/tex_aux_supp
