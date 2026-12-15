# When Should We Cluster Standard Errors in Repeated-Measures Survey Experiments?

**Finite-Population Inference and Moderator-Free Treatment-Effect Heterogeneity**

**Author:** Thomas S. Robinson (Department of Methodology, London School of Economics; `t.robinson7@lse.ac.uk`)  
**Target Venue:** *Political Analysis*

This repository contains the manuscript, online supplement, Lean 4 formal proofs, Monte Carlo simulation suite, 33-study empirical audit pipeline, and standalone `clustered_errors` Python package accompanying the paper.

---

## Repository Structure

```text
.
├── paper/                      # Manuscript, online supplement, BibTeX, figures, and provenance ledger
│   ├── manuscript.tex          # Main manuscript LaTeX source
│   ├── manuscript.pdf          # Compiled main manuscript
│   ├── supplement.tex          # Online Supplement LaTeX source
│   ├── supplement.pdf          # Compiled Online Supplement
│   ├── assets/                 # Publication ggplot2 figures (fig1–fig5, PNG + SVG)
│   ├── scripts/                # Manuscript figure & post-audit diagnostic scripts
│   │   ├── make_all_ggplot_figures.R
│   │   ├── run_block1_diagnostics.py
│   │   └── block1_diagnostics.json
│   ├── references.bib          # Bibliography (64 entries)
│   ├── provenance.sty          # Provenance-binding LaTeX macro package
│   ├── provenance_metrics.json # Verified scalar metrics bound into manuscript & supplement
│   └── claims_ledger.csv       # Claim-level traceability ledger
├── pkg/                        # Standalone Python package (`clustered_errors`)
│   ├── clustered_errors/       # Core estimators, factorial/forced-choice extensions, validation
│   ├── tests/                  # Pytest suite (50 unit and parity tests)
│   ├── examples/               # Worked empirical examples (incl. Heinzel et al. 2025)
│   └── pyproject.toml
├── theory/                     # Mathematical derivations and Lean 4 formal verification
│   ├── assumptions.tex         # Formal assumption definitions
│   ├── results.tex / .pdf      # Complete propositions and proofs
│   └── lean/                   # Lean 4 proof modules (120 theorems, 0 sorry) + verify.py
├── sim/                        # Monte Carlo simulation scripts, CSV grids, and diagnostic figures
├── audit/                      # Pre-registered 33-study empirical audit scripts, tables, and figures
├── data/                       # Corpus screening logs, registry, verification script, and CC0 data
├── status/environment.lock     # Frozen Python/R environment specification
└── Makefile                    # Reproducible build targets
```

---

## Data Licensing & Reproducibility Note

The empirical audit spans **33 published repeated-measures survey experiments** across *APSR*, *AJPS*, *JOP*, *PA*, and *JEPS* (2018–2026; 61,475 respondents, 608,517 observations, 419 estimable contrasts). All studies passed zero-tolerance PII screening.

- **22 CC0 1.0 studies (`redistribution_permitted = true`):** Harmonized `harmonized.parquet` files are included directly under `data/<study_id>/`.
- **11 restricted-license studies (`redistribution_permitted = false`):** Harmonized microdata files (`harmonized.parquet`, `harmonized_preview.csv`) are excluded from version control via `.gitignore` to respect original repository terms of use (`animosity2020_ajps`, `barnett2025_jop`, `blair2025_ajps`, `bush2024_apsr`, `cordell2026_ajps`, `costa2021_ajps`, `debruin2025_apsr`, `gaudette2025_ajps`, `teele2018_apsr`, `thomas2024_ajps`, `toral2024_ajps`). Their metadata (`attributes.json`, `repro_check.md`) and original upstream DOIs (`data/registry.csv`) are included.
- **Direct reproduction without restricted microdata:** Precomputed study- and contrast-level audit tables (`audit/results.csv`, `audit/study_summary.csv`, `audit/lme4_comparison.csv`, `audit/subgroup_comparison.csv`, `audit/sensitivity_summary.csv`) and `paper/scripts/block1_diagnostics.json` are tracked in the repository, so all manuscript figures, tables, package tests, Lean 4 proofs, and LaTeX PDFs build directly from a fresh clone.

---

## Quick Start

All commands run from the repository root:

```bash
# 1. Run the standalone Python package test suite (50 tests)
make test-pkg

# 2. Verify all 120 Lean 4 theorems (0 sorry, standard axioms only)
make verify-lean

# 3. Regenerate the 5 publication ggplot2 figures in paper/assets/
make paper-figures

# 4. Compile the main manuscript and Online Supplement PDFs
make paper/manuscript.pdf
make paper/supplement.pdf

# 5. Re-run the full Monte Carlo simulation suite (optional; precomputed CSVs included)
make sim-all
```

If you have all 33 harmonized datasets locally (including the 11 gitignored restricted studies):

```bash
# Re-verify all 33 study schemas & hashes
make verify-data

# Re-run the full 33-study empirical audit and post-audit diagnostics
make audit
make verify-audit
make paper-diagnostics
```

For software versions, see `status/environment.lock`. Detailed manuscript build and provenance notes live in `paper/README.md`.
