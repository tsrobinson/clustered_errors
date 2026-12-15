# Phase 4 Manuscript & Online Supplement (`paper/`)

**Title:** *When Should We Cluster Standard Errors in Repeated-Measures Survey Experiments? Finite-Population Inference and Moderator-Free Treatment-Effect Heterogeneity*  
**Target Venue:** *Political Analysis* (Research Article; non-anonymized submission format)  
**Author:** Thomas S. Robinson, Department of Methodology, London School of Economics (`t.robinson7@lse.ac.uk`)  
**Status:** Pre-Submission Revision Pass Complete & Verified (hybrid active `"I"` / reader-inclusive `"we"` voice; plain-English method names without acronym pairs; referee-review theoretical, diagnostic, figure, and supplement revisions incorporated; both LaTeX-stripped and `pdftotext` word counts strictly under *Political Analysis* limits; ready for final Declarations review and Gate 4 freeze)

---

## 1. Deliverables Inventory

| File | Description | Verification Status |
|---|---|---|
| `paper/manuscript.tex` | Main Research Article LaTeX source (author–year `natbib`, `\pv`-bound provenance; Option A title; two-tier heterogeneity identification distinguishing latent random-context effects, fixed/redrawn SATE framing, lag-dependent persistence, specification-parity split, study-clustered DerSimonian–Laird RE dispersion, proportional-AMCE scale diagnostics, matched in-sample/cross-fitted moderator $R^2_{\mathrm{het}}$, and accurate CCV/TSCB mechanisms) | **319/319 `\pv` checks PASS** (0 mismatches) |
| `paper/manuscript.pdf` | Compiled main manuscript PDF (**17 pages**, 2.42 MB, letterpaper, 0 errors, 0 undefined refs/cites, 0 overfull hboxes) | Built cleanly via `make paper/manuscript.pdf` |
| `paper/supplement.tex` | Self-contained *Political Analysis* Online Supplement (Sections A–D, `\pv`-bound; complete proofs of Propositions 1–11 & two-tier identification Remark, $\hat{V}_{\mathrm{sharp}}$ null-coverage cell-family breakdown, screening/PII protocol, full 33-study Table S3, study-clustered RE & matched moderator diagnostics, and caveats) | **206/206 `\pv` checks PASS** (0 mismatches) |
| `paper/supplement.pdf` | Compiled Online Supplement PDF (**18 pages**, 2.58 MB, letterpaper, 0 errors, 0 undefined refs/cites, 0 overfull hboxes) | Built cleanly via `make paper/supplement.pdf` |
| `paper/assets/fig1_power_map` – `fig5_lme4_moderators` (`.png` / `.svg`) | All five manuscript-ready ggplot2 figures derived read-only from Phase 1–3 outputs via `paper/scripts/make_all_ggplot_figures.R` (clean `fig1` 80% contour + empirical IQR overlay; `fig2` separating TSCB undefined runs from CCV respondent half-split fallback rates; plain-English labels) | Visually verified |
| `paper/scripts/` | Publication figure script (`make_all_ggplot_figures.R`), post-audit diagnostic script (`run_block1_diagnostics.py`), and precomputed output (`block1_diagnostics.json`) | Portable relative paths |
| `paper/references.bib` | Verified author–year BibTeX bibliography (**64 entries**, 0 duplicates; Crossref-checked DOIs, incl. `FiebigEtAl2010`, `Senn2016`, `AronowGreenLee2014`, `Lin2013`, `LiuZhang2026`, and all 33 corpus studies) | 0 undefined citations |
| `paper/claims_ledger.csv` | Synchronized claim-level traceability ledger (**356 rows**: `12` proved, `71` simulated, `221` empirical, `52` cited) | Refreshed & synced |
| `paper/provenance_metrics.json` | Programmatically generated JSON binding all Lean 4, simulation, corpus, audit, and follow-up diagnostic scalars from Phase 1–3 files | Source for all `\pv` macros |
| `paper/provenance.sty` | Provenance macro package (`[final]` mode, optional `ulem` guard for TeX Live portability) | Clean compilation |

---

## 2. Exact Word-Count Verification (*Political Analysis* Limits)

*Political Analysis* Research Articles specify **Abstract ≤ 200 words** and **main text ≤ 6,000 words** (excluding references). Word counts were verified directly on the compiled PDF (`pdftotext` prior to the References heading) and via `detex`:

| Component | `detex` LaTeX Count | `pdftotext` PDF Count | *Political Analysis* Limit | Status |
|---|---:|---:|---:|---|
| **Abstract** | — | **169** | ≤ 200 | **PASS** |
| **Total Main Text (excl. References)** | **3,944** (prose excl. tables/math) | **5,233** (full pre-References incl. Title, Footnote, Abstract, Tables, Captions, Decl.) | **≤ 6,000** | **PASS** |

---

## 3. Reproducible Build & Verification Commands

Run all commands from the repository root:

```bash
# 1. Regenerate all 5 manuscript ggplot2 figures (PNG + SVG)
make paper-figures

# 2. Recompute post-audit diagnostics (requires all 33 harmonized datasets locally)
make paper-diagnostics

# 3. Compile main manuscript and online supplement PDFs
make paper/manuscript.pdf
make paper/supplement.pdf
```

---

## 4. Manual Editing Guide (Preserving Provenance)

When manually editing `paper/manuscript.tex` or `paper/supplement.tex`:
- **Prose can be freely rewritten, reordered, or tightened.**
- **Keep `\pv[alias]{value}{key}` wrappers intact** around empirical, simulation, and formal-verification numbers (e.g., `\pv[aud]{40.3}{c4_bh_pct_1}\%`). Moving a `\pv{...}` macro across sentences preserves automatic verification; if you change rounding or drop a number, re-running `provenance_verify.py --check --root . paper/manuscript.tex` flags any drift immediately.
- **Do not edit frozen Phase 1–3 files** (`lit/`, `theory/`, `sim/`, `data/`, `pkg/`, `audit/`, `redteam/`, `status/sha256_manifest.txt`). Any manuscript-only figure updates belong under `paper/assets/`.

---

## 5. Items Pending Final Author Sign-Off (Before Gate 4 Freeze)

- **Funding, Competing Interests & AI-Assistance Disclosure (`paper/manuscript.tex` Declarations):** Finalize author wording and GitHub repository URL prior to submission.
- **Gate 4 SHA-256 Freeze:** Held open until final author edits and declarations are signed off.
