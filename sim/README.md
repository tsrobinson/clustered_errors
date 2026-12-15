# A3 Simulation Suite (`sim/`)

Standalone Monte Carlo validation, conjoint-design verification, assumption stress tests, and competitor benchmarks for `theory/spec.md` (v1.2). Code in `sim/` is strictly isolated from `pkg/`.

## Quick Summary

- **Scale:** 4,198 unique parameter cells across 8 tidy CSV tables × **5,000 replications/cell** = **20,990,000** simulated datasets (including 80,000 R `lme4` random-slope fits).
- **Fixed Tolerances:** Coverage $\ge 0.95 - 3 \times \text{MCSE}$, null test size $\le 0.05 + 3 \times \text{MCSE}$, $R = 5{,}000$ reps/cell.
- **Full Results & Pass/Fail Audit:** See `sim/report.md`.

## Directory Layout

| Path | Description |
| :--- | :--- |
| `sim/seeds.py` | SHA-256 deterministic per-cell RNG seeding (worker-count invariant). |
| `sim/estimators.py` | Standalone vectorized & general implementations of `theory/spec.md` (v1.2) estimators plus cluster bootstrap and Abadie et al. (2022) CCV/TSCB. |
| `sim/run_ledger_repro.py` | Reproduces scoping ledger Findings 1–6 (`sim/results/ledger_repro.csv`, 63 cells). |
| `sim/run_validation_grid.py` | Runs `--mode main` (`validation_grid.csv`, 3,120 cells), `--mode corr_if` (`validation_corr_if.csv`, 192 cells), and `--mode power_map` (`power_map.csv`, 441 cells). |
| `sim/run_conjoint.py` | Multi-attribute rating, restricted IPW / prohibited-combination stratified, and forced-choice ($K \in \{2,3\}$) conjoint simulations (`conjoint_grid.csv`, 170 cells). |
| `sim/run_stress_tests.py` | Carryover (Prop. 11 & $T_{\text{carry}}$), round/fatigue (RFE & RT), within-respondent noise, unequal $J_i$ & attrition, small-$N$ CR2, respondent FE (Prop. 8 & Remark 7), covariates, and Hájek survey weights (`stress_tests.csv`, 128 cells). |
| `sim/run_benchmarks.py` | Abadie et al. (2022) CCV/TSCB and sufficient-statistic respondent-cluster pairs bootstrap (`benchmarks_ccv_boot.csv`, 68 cells). |
| `sim/bench_lme4.R` | R `lme4` random-slope REML variance + boundary-corrected LRT benchmark with chunked parallel moment reduction (`benchmarks_lme4.csv`, 16 cells × 5,000 reps). |
| `sim/make_figures.py` | Builds 6 publication PNG+SVG figure pairs in `sim/assets/` and overlays the empirical $(N, J)$ IQR and median from frozen `data/registry.csv` ($n = 33$ studies) onto `fig1_power_map`. |
| `sim/report.md` | Full proposition pass/fail audit, tables, figures, and escalations for Gate 2. |

## Reproducibility & Makefile Targets

All simulation CSVs and figure pairs are registered in the root `Makefile` (verified with `make verify-dag`):

- `make sim-all`: rebuilds all 8 CSV tables (5,000 reps/cell) and all 6 figure pairs.
- `make sim-figures`: regenerates all 6 PNG+SVG figure pairs from `sim/results/*.csv` and `data/registry.csv` (automatically rebuilding Figure 1 whenever `data/registry.csv` updates).
- Individual CSV targets: `sim/results/ledger_repro.csv`, `sim/results/validation_grid.csv`, `sim/results/validation_corr_if.csv`, `sim/results/power_map.csv`, `sim/results/conjoint_grid.csv`, `sim/results/stress_tests.csv`, `sim/results/benchmarks_ccv_boot.csv`, `sim/results/benchmarks_lme4.csv`.

Parallel execution across worker sandboxes is supported via `--parallel` and `--reduce-shards <dir>` (or `--reduce <dir>` for `run_conjoint.py` and `run_stress_tests.py`). Because seeds are keyed strictly on `(module, cell_parameters)` (and `chunk_id` in `bench_lme4.R`), parallel and serial runs produce identical results.

## Runtimes (Observed on 16-Worker Parallel Pool)

- `ledger_repro.csv` (63 cells): ~15s (single sandbox)
- `validation_grid.csv` (3,120 cells): ~90s (16 workers)
- `validation_corr_if.csv` (192 cells): ~28s (16 workers)
- `power_map.csv` (441 cells): ~65s (16 workers)
- `conjoint_grid.csv` (170 cells): ~4 min (14 workers)
- `stress_tests.csv` (128 cells): ~6 min (16 workers)
- `benchmarks_ccv_boot.csv` (68 cells): ~23 min (16 workers; dominated by $B=399$ pairs bootstrap and 4-split CCV at 5,000 reps)
- `benchmarks_lme4.csv` (16 cells × 5,000 reps = 80,000 fits): ~15 min wall-clock across 64 worker chunks (16 concurrent; ~4.1 CPU-hours total for `lme4` vs. 30s total for C4)

## Known Limits & Notes

1. **Empirical $(N, J)$ IQR overlay active:** `data/registry.csv` ($n = 33$ studies; $N$ median `1,485.0` IQR `[699.0, 2,179.0]`, $J$ median `10.0` IQR `[6.0, 12.0]`, $T$ median `5.0` IQR `[3.0, 6.0]`) is frozen and overlaid onto `sim/assets/fig1_power_map.{png,svg}` via `make sim-figures`.
2. **Symmetric Wald CI for $\hat{\sigma}_\tau^2$ under skewness / $p=0.2$:** $\text{SE}_{\text{IF}}$ is accurately calibrated (matching empirical SD and cluster bootstrap SE within ~1%), but symmetric Wald intervals under-cover in finite samples under strong skewness or $p=0.2$ due to right-skewness and high $\text{corr}(\hat{\sigma}_\tau^2, \text{SE}_{\text{IF}})$. Documented as Escalation 1 in `sim/report.md`.
3. **Abadie et al. (2022) TSCB applicability:** TSCB (Algorithm 1) requires every respondent to observe both treatment arms and is therefore undefined in 100% of $J \le 5$ and ~62% of $J = 10$ simulations at $N=500, p=0.5$ — a regime containing 66.7% (22/33) of archived studies by $J$ and 93.9% (31/33) by independent tasks $T$.
