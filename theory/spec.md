# Implementation Specification: Clustered--Robust Variance Gap Estimators, Intervals, and Tests

**Author:** A2 — Theory  
**Date:** December 7, 2026  
**Target Consumers:** A3 (Simulation), A5 (Audit), A6 (Software), A7 (Red Team independent implementation)  
**Companion Theory Document:** `theory/results.tex` / `theory/results.pdf` (this specification contains **no proofs** and is designed to be fully self-contained so A6 and A7 can implement independently and match to $\ge 10$ decimal places on shared data).

---

## 0. Conventions, Input Schema, and Numerical Rules

### 0.1 Required Long-Format Data Schema
All estimators take a long-format table with one row per observation:
- **Core repeated-measures design (Sections 1, 2.3--2.6, 3):**
  - `respondent` (hashable ID): identifies respondent $i \in \{1, \dots, N\}$.
  - `round` (ordered integer or hashable ID): identifies round $j \in \{1, \dots, J_i\}$ within respondent $i$. Must be unique within each `respondent`. (Ordered integer $1, \dots, J$ is required for Section 2.3 round-by-treatment estimators and Section 3 carryover diagnostics.)
  - `treatment` (`int` or `float` in `{0, 1}`): binary round-level treatment indicator $D_{ij}$.
  - `outcome` (`float64`): numeric outcome $Y_{ij}$.
- **Additional columns for extensions:**
  - `attributes` (Section 2.1): one or more categorical/binary attribute columns encoded via reference-level dummy matrix $\mathbf{X}_{ij} \in \{0, 1\}^{K_X}$ ($K_X = \sum_{\ell=1}^L (m_\ell - 1)$, omitting a specified baseline level per attribute) with full design matrix $\mathbf{W}_{ij} = (1, \mathbf{X}_{ij}^\top)^\top \in \mathbb{R}^{1 + K_X}$. For restricted conjoints (Section 2.1(4)), optionally supply observation-level `profile_ipw` weights $w_{ij}^{\mathrm{IPW}} = \pi^*(\mathbf{A}_{ij})/\pi(\mathbf{A}_{ij}) > 0$ or a `stratum` label $S_{ij}$ with target stratum weights $\omega_s$.
  - `task` and `profile` (Section 2.2, forced-choice $K$-profile conjoint): `task` identifies choice task $t \in \{1, \dots, T_i\}$ within respondent $i$; `profile` identifies profile $a \in \{1, \dots, K\}$ ($K \ge 2$ profiles per task; $K = 2$ for standard paired profiles) within `(respondent, task)` with $K$ rows per `(respondent, task)` and zero-sum outcomes $\sum_{a=1}^K Y_{i,t,a} = 1$ (e.g., binary choice $Y_{i,t,a} \in \{0, 1\}$ with exactly one chosen profile per task, or continuous constant-sum allocation).
  - `covariates` (Section 2.4): pre-treatment numeric matrix $\mathbf{Z}_{ij} \in \mathbb{R}^r$.
  - `weight` and optional `inclusion_prob` (Section 2.6): strictly positive respondent-level survey weight $w_i > 0$ (constant across all rounds $j$ of respondent $i$) and optional known inclusion probability $\pi_i \in (0, 1]$.

### 0.2 Floating-Point Precision & Input Validation
1. Cast `outcome`, `treatment`, `weight`, and design matrices to IEEE-754 64-bit floating point (`float64`) before computation.
2. Reject (raise `ValueError`) if:
   - Any required column contains `NaN` or `inf` (callers must filter missing rows explicitly prior to estimation).
   - `(respondent, round)` contains duplicate rows (or `(respondent, task, profile)` in forced-choice mode).
   - `treatment` takes values outside `{0, 1}` in binary two-arm mode.
   - `q` is outside `[0, 1]`.
   - `alpha` is outside `(0, 1)`.
3. **Non-degeneracy preconditions (return `NaN` with a structured warning flag, never divide by zero):**
   - Event $\mathcal{E}_1$: $N_1 \ge 1$ and $N_0 \ge 1$. If violated, $\hat{\tau}$, $\hat{V}_{\mathrm{HC0}}$, $\hat{V}_{\mathrm{CR0}}$, $C$, and all downstream quantities return `NaN`.
   - Event $\mathcal{E}_2$: $N_1 \ge 2$ and $N_0 \ge 2$. If violated, $\hat{V}_{\mathrm{HC2}}$, $\hat{V}(q)$, $\hat{V}_{\mathrm{sharp}}(q)$, and $\hat{V}_{\mathrm{lin}}(q)$ return `NaN`.
   - Heterogeneity estimation: requires $N \ge 2$ and $P_S = \sum_{i=1}^N J_i(J_i - 1) > 0$. If $P_S = 0$ (all $J_i = 1$), $\hat{\sigma}_\tau^2$, $T$, and $T_{\mathrm{IF}}$ return `NaN`.
   - Studentization: if $s_c = 0$ (resp. $s_\psi = 0$), return `T = NaN` (resp. `T_IF = NaN`) and `p_value = NaN` with a `"zero_se"` flag. *(Deliberate override: even when the numerator is nonzero, explicitly return `NaN` rather than IEEE-754 signed infinity `±inf`, so A6 and A7 implementations agree identically on degenerate zero-variance draws.)*
4. **Notation mapping:** All symbols match `research_schema.md` and `theory/assumptions.tex`. Let $\Phi(\cdot)$ be the standard normal CDF, $z_{\gamma} = \Phi^{-1}(\gamma)$, and $t_{\nu, \gamma}$ be the $\gamma$-quantile of Student's $t$ with $\nu$ degrees of freedom. Default significance level is $\alpha = 0.05$.

---

## 1. Core Two-Arm Repeated-Measures Estimators (Claims C1--C4)

Applies to both balanced ($J_i \equiv J \ge 2$) and unbalanced ($J_i \ge 1$ varying across respondents) designs.

### 1.1 Sufficient Counts, Point Estimate, Residuals, and Scores
Let respondents be indexed $i = 1, \dots, N$, with respondent $i$ having $J_i \ge 1$ rounds:

$$
n_S = \sum_{i=1}^N J_i, \qquad
P_S = \sum_{i=1}^N J_i(J_i - 1), \qquad
N_1 = \sum_{i=1}^N \sum_{j=1}^{J_i} D_{ij}, \qquad
N_0 = n_S - N_1.
$$

$$
\bar{D} = \frac{N_1}{n_S}, \qquad
S_{DD} = \sum_{i=1}^N \sum_{j=1}^{J_i} (D_{ij} - \bar{D})^2 = \frac{N_1 N_0}{n_S}.
$$

$$
\bar{Y}_1 = \frac{1}{N_1}\sum_{i=1}^N \sum_{j=1}^{J_i} D_{ij} Y_{ij}, \qquad
\bar{Y}_0 = \frac{1}{N_0}\sum_{i=1}^N \sum_{j=1}^{J_i} (1 - D_{ij}) Y_{ij}, \qquad
\hat{\tau} = \bar{Y}_1 - \bar{Y}_0.
$$

Arm-mean residuals and observation-level scores:

$$
\hat{e}_{ij} = Y_{ij} - \big(D_{ij}\bar{Y}_1 + (1 - D_{ij})\bar{Y}_0\big), \qquad
u_{ij} = (D_{ij} - \bar{D})\,\hat{e}_{ij}.
$$

Respondent-level cross-product score sum (equals $0$ when $J_i = 1$):

$$
c_i = \left(\sum_{j=1}^{J_i} u_{ij}\right)^2 - \sum_{j=1}^{J_i} u_{ij}^2.
$$

- **A3 Simulation Check:** A3 Task 1 (ledger findings 1--6 reproduction) and A3 Task 2 (full validation grid).

---

### 1.2 Variance Building Blocks and the Gap Statistic $C$ (Claim C1)
Require $\mathcal{E}_1$ for HC0/CR0/$C$ and $\mathcal{E}_2$ for HC2:

$$
\hat{V}_{\mathrm{HC0}} = \frac{1}{S_{DD}^2}\sum_{i=1}^N \sum_{j=1}^{J_i} u_{ij}^2, \qquad
\hat{V}_{\mathrm{CR0}} = \frac{1}{S_{DD}^2}\sum_{i=1}^N \left(\sum_{j=1}^{J_i} u_{ij}\right)^2, \qquad
C = \frac{1}{S_{DD}^2}\sum_{i=1}^N c_i = \hat{V}_{\mathrm{CR0}} - \hat{V}_{\mathrm{HC0}}.
$$

*(Implementation note for 10-digit reproducibility: compute $C$ directly as $(\sum_{i=1}^N c_i)/S_{DD}^2$; verify $|\hat{V}_{\mathrm{CR0}} - \hat{V}_{\mathrm{HC0}} - C| \le 10^{-12}\max(1, \hat{V}_{\mathrm{CR0}})$.)*

Leverage-adjusted heteroskedasticity-robust variance $\hat{V}_{\mathrm{HC2}}$ (with hat diagonal $h_{ij} = \frac{D_{ij}}{N_1} + \frac{1 - D_{ij}}{N_0}$):

$$
\hat{V}_{\mathrm{HC2}} = \frac{1}{S_{DD}^2}\sum_{i=1}^N \sum_{j=1}^{J_i} \frac{u_{ij}^2}{1 - h_{ij}}
= \frac{s_1^2}{N_1} + \frac{s_0^2}{N_0},
$$

where $s_d^2 = \frac{1}{N_d - 1}\sum_{i,j:\, D_{ij}=d} (Y_{ij} - \bar{Y}_d)^2$ for $d \in \{0, 1\}$. *(Both formulas are algebraically identical on $\mathcal{E}_2$; use $\frac{s_1^2}{N_1} + \frac{s_0^2}{N_0}$ in two-arm mode and $\mathbf{H}(\sum_{i,j} (1 - h_{ij})^{-1}\mathbf{u}_{ij}\mathbf{u}_{ij}^\top)\mathbf{H}$ in multi-attribute OLS.)*

- **A3 Simulation Check:** A3 Task 1 (ledger findings 1--4), A3 Task 2 (unbiasedness/bias of $C$ across $N, J, p, \sigma_\tau$ and $\tau_i$ distributions), and A3 Task 4 (unequal $J_i$ and small $N \in [50, 100]$ finite-sample remainder check).

---

### 1.3 Target-Population Variance Estimators $\hat{V}(q)$ and $\hat{V}_{\mathrm{sharp}}(q)$ (Claims C2 & C3)
Given user-supplied sampled respondent share $q = N/M \in [0, 1]$ (with $q = 1$ for SATE and $q = 0$ for PATE) on $\mathcal{E}_2$:

1. **C2 Variance Estimator ($\hat{V}(q)$):**

$$
\hat{V}(q) = \hat{V}_{\mathrm{HC2}} + (1 - q)\,C.
$$

   - Endpoint behavior: $\hat{V}(1) = \hat{V}_{\mathrm{HC2}}$ (Neyman SATE bound); $\hat{V}(0) = \hat{V}_{\mathrm{HC2}} + C$ (asymptotically equivalent to $\hat{V}_{\mathrm{CR0}}$ for PATE).
   - Deterministic non-negativity: $\hat{V}(q) \ge \hat{V}_{\mathrm{HC2}} - \hat{V}_{\mathrm{HC0}} \ge 0$ on every realization in $\mathcal{E}_2$.
   - **A3 Simulation Check:** A3 Task 1 (ledger finding 5), A3 Task 2 (coverage of $\hat{V}(q)$ across $q \in \{0, 0.05, 0.25, 0.5, 0.75, 1\}$, all $N, J, p, \sigma_\tau$, and $\tau_i$ distributions; tolerance: coverage $\ge (1 - \alpha) - 3\,\mathrm{MC\,SE}$ over $\ge 5{,}000$ reps), A3 Task 5 (comparison against Abadie et al. 2022 CCV where implementable, i.e., $J \ge 10$).

2. **C3 Sharper Variance Bound ($\hat{V}_{\mathrm{sharp}}(q)$, primary C3 estimator):**
   Define the **respondent-scaled sharpening term** (valid for arbitrary equal or unequal $J_i \ge 1$; equals $0$ if $P_S = 0$):

$$
C_{\mathrm{sharp}} = \frac{1}{S_{DD}^2}\sum_{i:\, J_i \ge 2} \frac{c_i}{J_i - 1}.
$$

   Then for any equal or unequal $J_i \ge 1$:

$$
\hat{V}_{\mathrm{sharp}}(q) = \hat{V}(q) - q\,\max(C_{\mathrm{sharp}}, 0)
= \hat{V}_{\mathrm{HC2}} + (1 - q)\,C - q\,\max(C_{\mathrm{sharp}}, 0).
$$

   - *Balanced specialization ($J_i \equiv J \ge 2$):* $C_{\mathrm{sharp}} = \frac{C}{J - 1}$ identically, so $\hat{V}_{\mathrm{sharp}}(q) = \hat{V}_{\mathrm{HC2}} + (1 - q)\,C - \frac{q}{J - 1}\,\max(C, 0)$.
   - *Why respondent-level $1/(J_i - 1)$ scaling (not global $n_S / P_S$):* Under unequal $J_i$, global scaling $\frac{q n_S}{P_S}\max(C, 0)$ over-subtracts and is anti-conservative when $J_i$ correlates positively with $\sigma_{\tau, i}^2$, whereas respondent-scaled $C_{\mathrm{sharp}}$ matches the exact $J_i$-weighted Neyman subtraction term and satisfies $\hat{V}_{\mathrm{sharp}}(q) \ge \hat{V}_{\mathrm{HC2}} - \hat{V}_{\mathrm{HC0}} \ge 0$ deterministically on every realization in $\mathcal{E}_2$ without requiring any artificial floor.
   - *Behavior when $C_{\mathrm{sharp}} < 0$:* $\max(C_{\mathrm{sharp}}, 0) = 0$, so $\hat{V}_{\mathrm{sharp}}(q) = \hat{V}(q)$.
   - **A3 Simulation Check:** A3 Task 1 (ledger finding 5), A3 Task 2 (coverage, RMSE, and interval width vs. $\hat{V}(q)$ and $\hat{V}_{\mathrm{HC2}}$ across $q \in \{0, 0.05, 0.25, 0.5, 0.75, 1\}$; explicit truncation-bias check at $\sigma_\tau = 0, q = 1$), A3 Task 4 (within-respondent effect noise $\bar{s}_\tau^2 > 0$, unequal $J_i$ correlated with $\sigma_{\tau, i}^2$ verifying respondent-scaled $C_{\mathrm{sharp}}$ stays conservative while global $n_S/P_S$ fails, and small $N \in [50, 100]$).

3. **C3 Untruncated Linear Variant ($\hat{V}_{\mathrm{lin}}(q)$, secondary / diagnostic):**
   - *General (equal or unequal $J_i \ge 1$):*

$$
\hat{V}_{\mathrm{lin}}(q) = \hat{V}_{\mathrm{HC2}} + (1 - q)\,C - q\,C_{\mathrm{sharp}}
= \hat{V}_{\mathrm{HC2}} + \frac{1}{S_{DD}^2}\sum_{i:\, J_i \ge 2}\!\left(1 - q - \frac{q}{J_i - 1}\right) c_i.
$$

   - *Balanced specialization ($J_i \equiv J \ge 2$):* reduces identically to $\hat{V}_{\mathrm{lin}}(q) = \hat{V}_{\mathrm{HC2}} + \frac{J - 1 - qJ}{J - 1}\,C$.
   - Eliminates the $O(N^{-3/2})$ downward truncation bias of $\hat{V}_{\mathrm{sharp}}(q)$ at $\sigma_\tau^2 = 0$, satisfies $\hat{V}_{\mathrm{lin}}(q) \ge \hat{V}_{\mathrm{HC2}} - \hat{V}_{\mathrm{HC0}} \ge 0$ deterministically for arbitrary $J_i \ge 1$ and $q \in [0, 1]$, and remains asymptotically conservative even if $\sigma_\tau^2 < 0$, at the cost of allowing $\hat{V}_{\mathrm{lin}}(1) > \hat{V}_{\mathrm{HC2}}$ on draws with $C_{\mathrm{sharp}} < 0$.
   - **A3 Simulation Check:** A3 Task 2 at $\sigma_\tau = 0$ and A3 Task 4 under within-respondent effect noise ($\sigma_\tau^2 < 0$ and $\sigma_\tau^2 = 0$ regimes) and unequal $J_i$ to quantify truncation bias vs. $\hat{V}_{\mathrm{sharp}}(q)$.

4. **Confidence Intervals for $\hat{\tau}$ (Level $1 - \alpha$):**
   For any variance estimator $\hat{V}_{\bullet} \in \{\hat{V}_{\mathrm{HC2}}, \hat{V}_{\mathrm{CR0}}, \hat{V}(q), \hat{V}_{\mathrm{sharp}}(q), \hat{V}_{\mathrm{lin}}(q)\}$:
   - *Asymptotic normal CI (default for $N > 100$):*

$$
\mathrm{CI}_{1-\alpha}^{\mathrm{norm}}(\tau) = \left[\hat{\tau} - z_{1 - \alpha/2}\sqrt{\hat{V}_{\bullet}},\ \hat{\tau} + z_{1 - \alpha/2}\sqrt{\hat{V}_{\bullet}}\right].
$$

   - *Small-sample $t$ CI (Extension 6e; recommended for $N \le 100$):*

$$
\mathrm{CI}_{1-\alpha}^{t}(\tau) = \left[\hat{\tau} - t_{N - 1,\, 1 - \alpha/2}\sqrt{\hat{V}_{\bullet}},\ \hat{\tau} + t_{N - 1,\, 1 - \alpha/2}\sqrt{\hat{V}_{\bullet}}\right].
$$

   - **A3 Simulation Check:** A3 Task 2 (normal CI coverage over $N \in \{200, 500, 1000, 2000\}$) and A3 Task 4 ($t_{N-1}$ vs. normal CI coverage at $N \in [50, 100]$).

---

### 1.4 Heterogeneity Estimator $\hat{\sigma}_\tau^2$, Confidence Intervals, and One-Sided Test (Claim C4)
Require $\mathcal{E}_1$, $N \ge 2$, and $P_S > 0$.

1. **Point Estimator ($\hat{\sigma}_\tau^2$ and $\hat{\sigma}_\tau$):**
   - *Balanced $J_i \equiv J \ge 2$:*

$$
\hat{\sigma}_\tau^2 = \frac{NJ}{J - 1}\,C = \frac{\bar{c}}{J(J - 1)\bar{D}^2(1 - \bar{D})^2},
\qquad \bar{c} = \frac{1}{N}\sum_{i=1}^N c_i.
$$

   - *Unequal $J_i$ ($P_S > 0$):*

$$
\hat{\sigma}_\tau^2 = \frac{n_S^2}{P_S}\,C = \frac{\sum_{i=1}^N c_i}{P_S\,\bar{D}^2(1 - \bar{D})^2}.
$$

   - *SD-scale reporting:* $\hat{\sigma}_\tau = \sqrt{\max(\hat{\sigma}_\tau^2, 0)}$. Always return both raw signed $\hat{\sigma}_\tau^2$ and $\hat{\sigma}_\tau$ (plus boolean `is_negative = (sigma_tau_sq_hat < 0)`).
   - **A3 Simulation Check:** A3 Task 1 (ledger finding 4), A3 Task 2 (bias, RMSE, and fraction negative across all $N, J, p, \sigma_\tau$, and normal/two-point/skewed $\tau_i$), A3 Task 4 (unequal $J_i$, attrition), A3 Task 5 (benchmark against mixed-model random-slope variance).

2. **Baseline Simple Heterogeneity Test ($T$, from `research_schema.md`):**

$$
s_c^2 = \frac{1}{N - 1}\sum_{i=1}^N (c_i - \bar{c})^2, \qquad
s_c = \sqrt{s_c^2}, \qquad
T = \frac{\sqrt{N}\,\bar{c}}{s_c}.
$$

   - One-sided upper-tail $p$-value (testing $H_0: \sigma_\tau^2 \le 0$ vs. $H_1: \sigma_\tau^2 > 0$):
     - Normal (default): $p_{\mathrm{val}} = 1 - \Phi(T)$; reject at level $\alpha$ iff $T > z_{1 - \alpha}$.
     - Small-sample $t$ (Extension 6e): $p_{\mathrm{val}}^t = 1 - F_{t_{N-1}}(T)$; reject iff $T > t_{N - 1,\, 1 - \alpha}$.
   - Naive SE of $\hat{\sigma}_\tau^2$ (valid under $H_0^{\mathrm{const}}$ and when $\Gamma_D = 0$; always asymptotically conservative under balanced $J_i \equiv J$ by the orthogonal-projection identity, but potentially anti-conservative under unequal $J_i$):

$$
\mathrm{SE}_{\mathrm{naive}}(\hat{\sigma}_\tau^2) = \frac{\sqrt{N}\,s_c}{P_S\,\bar{D}^2(1 - \bar{D})^2}
\quad \left(= \frac{s_c}{\sqrt{N}\,J(J - 1)\bar{D}^2(1 - \bar{D})^2} \text{ for balanced } J\right).
$$

   - **A3 Simulation Check:** A3 Task 1 (ledger finding 6), A3 Task 2 (size at $\sigma_\tau = 0$ across $N, J, p, q$ with $\ge 5{,}000$ reps; tolerance: size $\le \alpha + 3\,\mathrm{MC\,SE}$; power map across $\sigma_\tau \in \{0.1, 0.25, 0.5, 1\}$ and normal/two-point/skewed $\tau_i$).

3. **Influence-Function Standard Error, Confidence Interval, and Test ($\mathrm{SE}_{\mathrm{IF}}$, $T_{\mathrm{IF}}$ — Required for Accurate CIs When $\sigma_\tau^2 > 0$, $p \neq 0.5$, Unequal $J_i$, or Under Composite Nulls):**
   Compute respondent-level sufficient quantities $P_i = J_i(J_i - 1)$, $\bar{P} = P_S / N$, $K_i = \sum_{j=1}^{J_i} D_{ij}$, $\bar{D}_i = K_i / J_i$, and $U_i = \sum_{j=1}^{J_i} u_{ij}$:

$$
\hat{\kappa}_{\mathrm{un}} = \bar{P}\,\bar{D}^2(1 - \bar{D})^2,
$$

$$
\hat{\Gamma}_D = -\frac{2}{N}\sum_{i=1}^N \left[\left(\sum_{j=1}^{J_i} \hat{e}_{ij}\right) U_i - \sum_{j=1}^{J_i} \hat{e}_{ij} u_{ij}\right],
\qquad
\hat{\gamma}_D = \frac{\hat{\Gamma}_D}{\hat{\kappa}_{\mathrm{un}}} - \frac{2(1 - 2\bar{D})}{\bar{D}(1 - \bar{D})}\,\hat{\sigma}_\tau^2,
$$

$$
\hat{G}_1 = -\frac{2(1 - \bar{D})}{N}\sum_{i=1}^N K_i\,U_i,
\qquad
\hat{G}_0 = \frac{2\bar{D}}{N}\sum_{i=1}^N (J_i - K_i)\,U_i.
$$

   *(Algebraic equivalence check: because $\sum_{i,j} D_{ij} u_{ij} = (1 - \bar{D})\sum_{i,j} D_{ij}\hat{e}_{ij} = 0$ and $\sum_{i,j}(1 - D_{ij})u_{ij} = 0$ identically, $\hat{G}_1$ equals the exact score derivative $-\frac{2(1 - \bar{D})}{N}\sum_{i=1}^N [(\sum_j D_{ij})(\sum_j u_{ij}) - \sum_j D_{ij} u_{ij}]$, and $\hat{G}_0$ equals $\frac{2\bar{D}}{N}\sum_{i=1}^N [(\sum_j (1 - D_{ij}))(\sum_j u_{ij}) - \sum_j (1 - D_{ij})u_{ij}]$.)*

   Respondent-level empirical influence function (accounting for random $P_S/N$, $\bar{D}$, $\bar{Y}_1$, and $\bar{Y}_0$):

$$
\hat{\psi}_i
= \frac{c_i}{\hat{\kappa}_{\mathrm{un}}}
- \frac{P_i - \bar{P}}{\bar{P}}\,\hat{\sigma}_\tau^2
+ \hat{\gamma}_D\,\frac{J_i(\bar{D}_i - \bar{D})}{n_S / N}
+ \frac{\hat{G}_1}{\hat{\kappa}_{\mathrm{un}}}\,\frac{N}{N_1}\sum_{j=1}^{J_i} D_{ij}\hat{e}_{ij}
+ \frac{\hat{G}_0}{\hat{\kappa}_{\mathrm{un}}}\,\frac{N}{N_0}\sum_{j=1}^{J_i} (1 - D_{ij})\hat{e}_{ij}.
$$

   *(Checks: (i) $\bar{\hat{\psi}} = \frac{1}{N}\sum_{i=1}^N \hat{\psi}_i = \hat{\sigma}_\tau^2$ identically for arbitrary $J_i \ge 1$ because each adjustment term has exact sample mean zero; (ii) when $J_i \equiv J$, $P_i - \bar{P} \equiv 0$, $\frac{J_i(\bar{D}_i - \bar{D})}{n_S/N} = \bar{D}_i - \bar{D}$, and $\hat{G}_1, \hat{G}_0 = O_p(N^{-1/2})$ vanish asymptotically, matching the balanced formula up to $o_p(1)$; implement the full formula above uniformly for both balanced and unbalanced data so A6 and A7 match to $\ge 10$ decimal places.)*

   Then:

$$
s_\psi^2 = \frac{1}{N - 1}\sum_{i=1}^N (\hat{\psi}_i - \bar{\hat{\psi}})^2, \qquad
\mathrm{SE}_{\mathrm{IF}}(\hat{\sigma}_\tau^2) = \frac{s_\psi}{\sqrt{N}}, \qquad
T_{\mathrm{IF}} = \frac{\hat{\sigma}_\tau^2}{\mathrm{SE}_{\mathrm{IF}}(\hat{\sigma}_\tau^2)}.
$$

   - One-sided upper-tail $p$-value: $p_{\mathrm{val, IF}} = 1 - \Phi(T_{\mathrm{IF}})$ (or $1 - F_{t_{N-1}}(T_{\mathrm{IF}})$ for small $N$).
   - Two-sided $(1 - \alpha)$ CI for $\sigma_\tau^2$:

$$
[L, U] = \left[\hat{\sigma}_\tau^2 - z_{1 - \alpha/2}\,\mathrm{SE}_{\mathrm{IF}}(\hat{\sigma}_\tau^2),\ \hat{\sigma}_\tau^2 + z_{1 - \alpha/2}\,\mathrm{SE}_{\mathrm{IF}}(\hat{\sigma}_\tau^2)\right]
$$

     *(Conservative for $q > 0$, asymptotically exact at $q = 0$; use $t_{N - 1,\, 1 - \alpha/2}$ for small $N$.)*
   - Two-sided $(1 - \alpha)$ CI on the SD scale $\sigma_\tau = \sqrt{\max(\sigma_\tau^2, 0)}$:

$$
\mathrm{CI}_{1-\alpha}(\sigma_\tau) = \left[\sqrt{\max(L, 0)},\ \sqrt{\max(U, 0)}\right].
$$

   - **A3 Simulation Check:** A3 Task 2 (CI coverage for $\sigma_\tau^2$ comparing $\mathrm{SE}_{\mathrm{IF}}$ vs. $\mathrm{SE}_{\mathrm{naive}}$, especially at $p = 0.2$ and $\sigma_\tau \in \{0.5, 1.0\}$ with correlated $(\alpha_i, \tau_i)$; size and power of $T_{\mathrm{IF}}$ vs. $T$), A3 Task 4 (composite null $\sigma_\tau^2 = 0$ with within-respondent effect noise $\bar{s}_\tau^2 = J V_{\bar{\tau}} > 0$, and unequal $J_i$ correlated with $(\alpha_i, \tau_i)$ verifying full $\hat{\psi}_i$ with $\hat{G}_1, \hat{G}_0, P_i - \bar{P}$ is exact at $q = 0$), A3 Task 5 (benchmark against respondent-cluster bootstrap CI for $\sigma_\tau^2$).

---

## 2. Extensions (Priority Order 6a--6f)

### 2.1 Extension 6a: Multiple Multi-Level Attributes in One Regression (Factorial / Conjoint)
Let $\mathbf{W} \in \mathbb{R}^{n_S \times (1 + K_X)}$ have rows $\mathbf{W}_{ij}^\top = (1, \mathbf{X}_{ij}^\top)$, where $\mathbf{X}_{ij} \in \{0, 1\}^{K_X}$ ($K_X = \sum_{\ell=1}^L (m_\ell - 1)$) encodes reference-level dummies for $L$ independently randomized categorical attributes (omitting level $0$ of each attribute). Require $\mathbf{W}^\top\mathbf{W}$ invertible and $h_{ij} < 1$ for all $(i, j)$ where $h_{ij} = \mathbf{W}_{ij}^\top (\mathbf{W}^\top\mathbf{W})^{-1}\mathbf{W}_{ij}$.

1. **Joint OLS and scores:**

$$
\mathbf{H} = (\mathbf{W}^\top \mathbf{W})^{-1}, \qquad
\hat{\boldsymbol{\beta}} = \mathbf{H}\,\mathbf{W}^\top \mathbf{Y}, \qquad
\hat{e}_{ij} = Y_{ij} - \mathbf{W}_{ij}^\top \hat{\boldsymbol{\beta}}, \qquad
\mathbf{u}_{ij} = \mathbf{W}_{ij}\,\hat{e}_{ij}, \qquad
\mathbf{U}_i = \sum_{j=1}^{J_i} \mathbf{u}_{ij}.
$$

2. **Matrix-valued variance components and gap $\mathbf{C}$:**

$$
\widehat{\mathbf{V}}_{\mathrm{HC0}} = \mathbf{H}\!\left(\sum_{i=1}^N \sum_{j=1}^{J_i} \mathbf{u}_{ij}\mathbf{u}_{ij}^\top\right)\mathbf{H}, \qquad
\widehat{\mathbf{V}}_{\mathrm{HC2}} = \mathbf{H}\!\left(\sum_{i=1}^N \sum_{j=1}^{J_i} \frac{\mathbf{u}_{ij}\mathbf{u}_{ij}^\top}{1 - h_{ij}}\right)\mathbf{H},
$$

$$
\widehat{\mathbf{V}}_{\mathrm{CR0}} = \mathbf{H}\!\left(\sum_{i=1}^N \mathbf{U}_i \mathbf{U}_i^\top\right)\mathbf{H}, \qquad
\mathbf{C} = \widehat{\mathbf{V}}_{\mathrm{CR0}} - \widehat{\mathbf{V}}_{\mathrm{HC0}}
= \mathbf{H}\!\left[\sum_{i=1}^N \left(\mathbf{U}_i \mathbf{U}_i^\top - \sum_{j=1}^{J_i} \mathbf{u}_{ij}\mathbf{u}_{ij}^\top\right)\right]\mathbf{H}.
$$

3. **AMCE cross-round covariance matrix, coordinate variances, and heterogeneity test:**
   Let index $k \in \{1, \dots, K_X\}$ denote non-intercept coordinate $(\ell, r)$ (excluding index $0$ for the intercept). Write $\mathbf{C}_{[-0]}$ for the $K_X \times K_X$ non-intercept submatrix and $\tilde{u}_{ij, k} = (\mathbf{H}\mathbf{u}_{ij})_k$.
   - *Joint AMCE covariance matrix estimator:*

$$
\widehat{\boldsymbol{\Sigma}}_\tau = \frac{n_S^2}{P_S}\,\mathbf{C}_{[-0]}
\quad \left(= \frac{NJ}{J - 1}\,\mathbf{C}_{[-0]} \text{ for balanced } J\right).
$$

   - *Respondent-level transformed cross-product score and respondent-scaled sharpening:*

$$
c_{i, k}^{\mathrm{trans}} = \left(\sum_{j=1}^{J_i} \tilde{u}_{ij, k}\right)^2 - \sum_{j=1}^{J_i} \tilde{u}_{ij, k}^2,
\qquad
C_{kk} = \sum_{i=1}^N c_{i, k}^{\mathrm{trans}},
\qquad
C_{\mathrm{sharp}, k} = \sum_{i:\, J_i \ge 2} \frac{c_{i, k}^{\mathrm{trans}}}{J_i - 1}.
$$

   - *Coordinate-wise variance estimators at sampled share $q \in [0, 1]$ (equal or unequal $J_i \ge 1$):*

$$
\hat{V}_k(q) = (\widehat{\mathbf{V}}_{\mathrm{HC2}})_{kk} + (1 - q)\,C_{kk}, \qquad
\hat{V}_{\mathrm{sharp}, k}(q) = \hat{V}_k(q) - q\,\max(C_{\mathrm{sharp}, k}, 0).
$$

     *(When $J_i \equiv J \ge 2$, $C_{\mathrm{sharp}, k} = C_{kk}/(J - 1)$ identically; for arbitrary unequal $J_i \ge 1$, $\hat{V}_{\mathrm{sharp}, k}(q) \ge (\widehat{\mathbf{V}}_{\mathrm{HC2}})_{kk} - (\widehat{\mathbf{V}}_{\mathrm{HC0}})_{kk} \ge 0$ deterministically without flooring. Joint matrix C2 estimator: $\widehat{\mathbf{V}}(q) = \widehat{\mathbf{V}}_{\mathrm{HC2}} + (1 - q)\mathbf{C}$.)*
   - *Coordinate-wise heterogeneity estimate and one-sided test:*
     With $\hat{\sigma}_{\tau, k}^2 = \frac{n_S^2}{P_S} C_{kk}$, $\bar{c}_k^{\mathrm{trans}} = N^{-1}\sum_{i=1}^N c_{i, k}^{\mathrm{trans}}$, and sample SD $s_{c, k}^{\mathrm{trans}} = \sqrt{(N - 1)^{-1}\sum_{i=1}^N (c_{i, k}^{\mathrm{trans}} - \bar{c}_k^{\mathrm{trans}})^2}$,

$$
T_k = \frac{\sqrt{N}\,\bar{c}_k^{\mathrm{trans}}}{s_{c, k}^{\mathrm{trans}}}, \qquad
p_{\mathrm{val}, k} = 1 - \Phi(T_k), \qquad
\mathrm{SE}_{\mathrm{naive}}(\hat{\sigma}_{\tau, k}^2) = \frac{n_S^2}{P_S}\sqrt{N}\,s_{c, k}^{\mathrm{trans}}.
$$

4. **Handling restricted conjoints (non-independent attribute randomization):**
   Unweighted OLS above requires independent attribute randomization. When a conjoint imposes non-uniform joint attribute probabilities $\pi(\mathbf{A}_{ij})$ or prohibits specific attribute combinations, use one of the two exact specifications below (matching Hainmueller, Hopkins, and Yamamoto 2014):
   - *(a) Profile-level IPW WLS (non-uniform joint $\pi(\mathbf{A}_{ij}) > 0$ on the full support of target product distribution $\pi^*(\mathbf{A}_{ij}) = \prod_{\ell=1}^L \pi_\ell^*(A_{ij}^{(\ell)})$):*
     Set observation-level weights $w_{ij}^{\mathrm{IPW}} = \pi^*(\mathbf{A}_{ij}) / \pi(\mathbf{A}_{ij}) > 0$ and $\boldsymbol{\Omega}_w = \mathrm{diag}(w_{ij}^{\mathrm{IPW}})$. Compute weighted bread $\mathbf{H}_w = (\mathbf{W}^\top \boldsymbol{\Omega}_w \mathbf{W})^{-1}$, WLS estimate $\hat{\boldsymbol{\beta}}_w = \mathbf{H}_w \mathbf{W}^\top \boldsymbol{\Omega}_w \mathbf{Y}$, residuals $\hat{e}_{ij}^w = Y_{ij} - \mathbf{W}_{ij}^\top \hat{\boldsymbol{\beta}}_w$, WLS leverages $h_{ij}^w = w_{ij}^{\mathrm{IPW}} \mathbf{W}_{ij}^\top \mathbf{H}_w \mathbf{W}_{ij}$ (requiring $h_{ij}^w < 1$), and weighted scores $\mathbf{u}_{ij}^w = w_{ij}^{\mathrm{IPW}}\mathbf{W}_{ij}\hat{e}_{ij}^w$. Plug $(\mathbf{H}_w, \mathbf{u}_{ij}^w, h_{ij}^w)$ directly into Steps 2--3 above to obtain $\mathbf{C}_w$, $\widehat{\boldsymbol{\Sigma}}_\tau^* = \frac{n_S^2}{P_S}\mathbf{C}_{w, [-0]}$, $C_{\mathrm{sharp}, k}^w = \sum_{i:\, J_i \ge 2} c_{i,k}^{\mathrm{trans}, w}/(J_i - 1)$, $\hat{V}_k^w(q)$, $\hat{V}_{\mathrm{sharp}, k}^w(q)$, and $T_k^w$. *(Note: unlike Section 2.6 respondent-level survey weights, observation-level IPW weights are randomized independently across rounds and enter $\mathbf{H}_w$ identically in numerator and denominator, so $\frac{n_S^2}{P_S}\mathbf{C}_{w, [-0]}$ is scale-invariant and consistent for $\boldsymbol{\Sigma}_\tau^*$ without additional weight rescaling.)*
   - *(b) Stratum-conditional combined-score estimation (strictly prohibited combinations $\pi(\mathbf{a}) = 0$):*
     For a target attribute $\ell$ restricted by conditioning attribute(s) defining strata $s \in \mathcal{R}_0$ (the common-support strata where both level $r$ and baseline $0$ have strictly positive probability and attribute $\ell$ is randomized independently within stratum $s$), assign target stratum weights $\omega_s > 0$ ($\sum_{s \in \mathcal{R}_0} \omega_s = 1$). Within each stratum $s \in \mathcal{R}_0$, run OLS on the subset of rounds with $S_{ij} = s$ to obtain stratum estimate $\hat{\beta}_k^{(s)}$, transformed scores $\tilde{u}_{ij, k}^{(s)} = (\mathbf{H}^{(s)}\mathbf{u}_{ij}^{(s)})_k$, and leverages $h_{ij}^{(s)}$. Aggregate across strata via:

$$
\hat{\beta}_k^{\mathrm{strat}} = \sum_{s \in \mathcal{R}_0} \omega_s\,\hat{\beta}_k^{(s)}, \qquad
\tilde{u}_{ij, k}^{\mathrm{strat}} = \sum_{s \in \mathcal{R}_0} \omega_s\,\mathbb{I}(S_{ij} = s)\,\tilde{u}_{ij, k}^{(s)} \quad (\text{zero if } S_{ij} \notin \mathcal{R}_0).
$$

     Compute respondent-level cross-products $c_{i,k}^{\mathrm{strat}} = (\sum_{j=1}^{J_i} \tilde{u}_{ij,k}^{\mathrm{strat}})^2 - \sum_{j=1}^{J_i} (\tilde{u}_{ij,k}^{\mathrm{strat}})^2$ over all rounds $j = 1, \dots, J_i$, base variance $\hat{V}_{\mathrm{HC2}, k}^{\mathrm{strat}} = \sum_{s \in \mathcal{R}_0} \omega_s^2 (\widehat{\mathbf{V}}_{\mathrm{HC2}}^{(s)})_{kk}$, gap $C_k^{\mathrm{strat}} = \sum_{i=1}^N c_{i,k}^{\mathrm{strat}}$, respondent-scaled sharpening $C_{\mathrm{sharp}, k}^{\mathrm{strat}} = \sum_{i:\, J_i \ge 2} \frac{c_{i,k}^{\mathrm{strat}}}{J_i - 1}$, $\hat{\sigma}_{\tau, k}^{2,\mathrm{strat}} = \frac{n_S^2}{P_S} C_k^{\mathrm{strat}}$, $\hat{V}_k^{\mathrm{strat}}(q) = \hat{V}_{\mathrm{HC2}, k}^{\mathrm{strat}} + (1 - q) C_k^{\mathrm{strat}}$, and $\hat{V}_{\mathrm{sharp}, k}^{\mathrm{strat}}(q) = \hat{V}_k^{\mathrm{strat}}(q) - q\max(C_{\mathrm{sharp}, k}^{\mathrm{strat}}, 0)$. *(Stratum occurrence probabilities $p_s$ cancel identically in $\E[\tilde{u}_{ij,k}^{\mathrm{strat}}]$, preserving exact cross-stratum within-respondent covariance across rounds.)*

   - **A3 Simulation Check:** A3 Task 3 (multi-attribute conjoint with 5--8 attributes and 2--6 levels, verifying diagonal $\hat{\sigma}_{\tau, k}^2$, off-diagonal cross-attribute covariances, coordinate-wise $\hat{V}_k(q)$ and $\hat{V}_{\mathrm{sharp}, k}(q)$ coverage, $T_k$ size/power, and restricted-conjoint IPW WLS / stratum-conditional recovery).

---

### 2.2 Extension 6b: Forced-Choice $K$-Profile Tasks ($K \ge 2$, Cross-Task Products Only)
Applies whenever each respondent $i \in \{1, \dots, N\}$ completes $T_i \ge 1$ independent forced-choice tasks $t \in \{1, \dots, T_i\}$ (with $P_T = \sum_{i=1}^N T_i(T_i - 1) > 0$), each presenting $K \ge 2$ profiles $a \in \{1, \dots, K\}$ ($K = 2$ for standard paired profiles) with zero-sum outcomes $\sum_{a=1}^K Y_{i,t,a} = 1$ (total stacked profile rows $n_S = K\sum_{i=1}^N T_i = K n_T$, where $n_T = \sum_{i=1}^N T_i$; for balanced $T_i \equiv T$, $n_T = NT$ and $P_T = NT(T - 1)$). Works identically for both single binary treatment ($\mathbf{W}_{i,t,a} = (1, D_{i,t,a})^\top$) and multi-attribute factorial conjoints ($\mathbf{W}_{i,t,a} = (1, \mathbf{X}_{i,t,a}^\top)^\top$).

1. **Stack all $n_S = K n_T$ profile rows and run OLS** to obtain $\mathbf{H} = (\mathbf{W}^\top\mathbf{W})^{-1}$, $\hat{\boldsymbol{\beta}}$, residuals $\hat{e}_{i,t,a}$, and profile scores $\mathbf{u}_{i,t,a} = \mathbf{W}_{i,t,a}\hat{e}_{i,t,a}$.
2. **Aggregate scores across all $K$ profiles within each `(respondent, task)`:**

$$
\mathbf{U}_{i,t} = \sum_{a=1}^K \mathbf{u}_{i,t,a}, \qquad
\mathbf{U}_i = \sum_{t=1}^{T_i} \mathbf{U}_{i,t}.
$$

   *(In scalar two-arm mode, equivalently work with $u_{i,t,a} = (D_{i,t,a} - \bar{D})\hat{e}_{i,t,a}$, $U_{i,t} = \sum_{a=1}^K u_{i,t,a}$, and bread scalar $S_{DD}^{-1}$.)*
3. **Task-clustered base variance and cross-task gap $\mathbf{C}_{\mathrm{cross}}$:**

$$
\widehat{\mathbf{V}}_{\mathrm{CR0, task}} = \mathbf{H}\!\left(\sum_{i=1}^N \sum_{t=1}^{T_i} \mathbf{U}_{i,t}\mathbf{U}_{i,t}^\top\right)\mathbf{H}, \qquad
\widehat{\mathbf{V}}_{\mathrm{task}} = \frac{n_T}{n_T - 1}\,\widehat{\mathbf{V}}_{\mathrm{CR0, task}},
$$

$$
\widehat{\mathbf{V}}_{\mathrm{CR0, resp}} = \mathbf{H}\!\left(\sum_{i=1}^N \mathbf{U}_i \mathbf{U}_i^\top\right)\mathbf{H}, \qquad
\mathbf{C}_{\mathrm{cross}} = \widehat{\mathbf{V}}_{\mathrm{CR0, resp}} - \widehat{\mathbf{V}}_{\mathrm{CR0, task}}
= \mathbf{H}\!\left[\sum_{i=1}^N \left(\mathbf{U}_i \mathbf{U}_i^\top - \sum_{t=1}^{T_i} \mathbf{U}_{i,t}\mathbf{U}_{i,t}^\top\right)\right]\mathbf{H}.
$$

4. **Respondent-scaled cross-task sharpening and task-level variance estimators at sampled share $q \in [0, 1]$ (per non-intercept coordinate $k$, equal or unequal $T_i \ge 1$):**
   Let $\tilde{U}_{i,t,k} = (\mathbf{H}\mathbf{U}_{i,t})_k$, and define:

$$
c_{i,k}^{\mathrm{cross}} = \left(\sum_{t=1}^{T_i} \tilde{U}_{i,t,k}\right)^2 - \sum_{t=1}^{T_i} \tilde{U}_{i,t,k}^2,
\qquad
(\mathbf{C}_{\mathrm{cross}})_{kk} = \sum_{i=1}^N c_{i,k}^{\mathrm{cross}},
\qquad
C_{\mathrm{cross, sharp}, k} = \sum_{i:\, T_i \ge 2} \frac{c_{i,k}^{\mathrm{cross}}}{T_i - 1}.
$$

   Then:

$$
\hat{V}_{\mathrm{FC}, k}(q) = (\widehat{\mathbf{V}}_{\mathrm{task}})_{kk} + (1 - q)\,(\mathbf{C}_{\mathrm{cross}})_{kk},
$$

$$
\hat{V}_{\mathrm{FC, sharp}, k}(q) = \hat{V}_{\mathrm{FC}, k}(q) - q\,\max\!\big(C_{\mathrm{cross, sharp}, k}, 0\big).
$$

   *(Critical: for balanced $T_i \equiv T \ge 2$, $C_{\mathrm{cross, sharp}, k} = (\mathbf{C}_{\mathrm{cross}})_{kk}/(T - 1)$ — **number of tasks minus one**, NEVER $KT - 1$! For arbitrary unequal $T_i \ge 1$, respondent-level $1/(T_i - 1)$ scaling preserves exact asymptotic conservativeness and guarantees $\hat{V}_{\mathrm{FC, sharp}, k}(q) \ge (\widehat{\mathbf{V}}_{\mathrm{task}})_{kk} - (\widehat{\mathbf{V}}_{\mathrm{CR0, task}})_{kk} \ge 0$ deterministically without flooring. The base variance is always $\widehat{\mathbf{V}}_{\mathrm{task}}$, NEVER profile-level $\widehat{\mathbf{V}}_{\mathrm{HC2}}$.)*
5. **Cross-task heterogeneity estimator and test:**

$$
\widehat{\boldsymbol{\Sigma}}_{\tau, \mathrm{task}} = \frac{n_T^2}{P_T}\,(\mathbf{C}_{\mathrm{cross}})_{[-0]}
\quad \left(= \frac{NT}{T - 1}\,(\mathbf{C}_{\mathrm{cross}})_{[-0]} \text{ for balanced } T\right),
$$

$$
T_{\mathrm{cross}, k} = \frac{\sqrt{N}\,\bar{c}_k^{\mathrm{cross}}}{s_{c,k}^{\mathrm{cross}}}, \qquad
p_{\mathrm{val, cross}, k} = 1 - \Phi(T_{\mathrm{cross}, k}), \qquad
\mathrm{SE}_{\mathrm{naive}}(\hat{\sigma}_{\tau, \mathrm{task}, k}^2) = \frac{n_T^2}{P_T}\sqrt{N}\,s_{c,k}^{\mathrm{cross}}.
$$

   - *(Software guardrail: when `forced_choice=True`, NEVER compute naive profile-level $C$ as the primary estimator; optionally expose `C_naive` only in diagnostic mode for benchmarking.)*
   - **A3 Simulation Check:** A3 Task 3 (binary forced-choice $K \in \{2, 3\}$ profile conjoint with 5--8 attributes and 2--6 levels: verify naive profile-level $C$ is biased even under constant effects—negatively by $-\frac{K - 1}{KNT}\tau^2$ under binary forced choice and positively by $+\frac{\tau^2}{K(K - 1)NT}$ under continuous homoskedastic zero-sum tasks—while $C_{\mathrm{cross}}$, $\hat{\sigma}_{\tau,\mathrm{task}}^2$, $\hat{V}_{\mathrm{FC}}(q)$, $\hat{V}_{\mathrm{FC, sharp}}(q)$, and $T_{\mathrm{cross}}$ pass bias, coverage, and size tolerances for equal and unequal $T_i$).

---

### 2.3 Extension 6c: Round and Order Effects
Applies to balanced designs with common ordered rounds $j \in \{1, \dots, J\}$ ($J \ge 2$).

1. **Additive Round Fixed Effects (RFE):**
   For each round $j$, compute round means $\bar{D}_j = N^{-1}\sum_{i=1}^N D_{ij}$ and $\bar{Y}_{\cdot j} = N^{-1}\sum_{i=1}^N Y_{ij}$, and demean $\tilde{D}_{ij} = D_{ij} - \bar{D}_j$, $\tilde{Y}_{ij} = Y_{ij} - \bar{Y}_{\cdot j}$. Then:

$$
S_{DD}^{\mathrm{RFE}} = \sum_{i=1}^N \sum_{j=1}^J \tilde{D}_{ij}^2, \qquad
\hat{\tau}_{\mathrm{RFE}} = \frac{\sum_{i,j} \tilde{D}_{ij}\tilde{Y}_{ij}}{S_{DD}^{\mathrm{RFE}}}, \qquad
\hat{e}_{ij}^{\mathrm{RFE}} = \tilde{Y}_{ij} - \hat{\tau}_{\mathrm{RFE}}\tilde{D}_{ij}, \qquad
u_{ij}^{\mathrm{RFE}} = \tilde{D}_{ij}\hat{e}_{ij}^{\mathrm{RFE}}.
$$

   Compute $\hat{V}_{\mathrm{HC0}}^{\mathrm{RFE}}$, $\hat{V}_{\mathrm{CR0}}^{\mathrm{RFE}}$, $C^{\mathrm{RFE}}$, $\hat{V}_{\mathrm{HC2}}^{\mathrm{RFE}}$ (using hat diagonals $h_{ij}^{\mathrm{RFE}} = \frac{1}{N} + \frac{\tilde{D}_{ij}^2}{S_{DD}^{\mathrm{RFE}}}$), $\hat{V}^{\mathrm{RFE}}(q)$, $\hat{V}_{\mathrm{sharp}}^{\mathrm{RFE}}(q)$, $\hat{\sigma}_{\tau, \mathrm{RFE}}^2 = \frac{NJ}{J - 1}C^{\mathrm{RFE}}$, and $T_{\mathrm{RFE}}$ by substituting $(u_{ij}^{\mathrm{RFE}}, S_{DD}^{\mathrm{RFE}})$ into Sections 1.2--1.4.

2. **Round-by-Treatment Interactions (RT — removes common round-varying effects $\delta_j$):**
   Require $N_{1j} \ge 2$ and $N_{0j} \ge 2$ in every round $j \in \{1, \dots, J\}$. For each round $j$:

$$
\bar{Y}_{1j} = \frac{1}{N_{1j}}\sum_{i: D_{ij}=1} Y_{ij}, \qquad
\bar{Y}_{0j} = \frac{1}{N_{0j}}\sum_{i: D_{ij}=0} Y_{ij}, \qquad
\hat{\tau}_j = \bar{Y}_{1j} - \bar{Y}_{0j}, \qquad
\hat{\tau}_{\mathrm{RT}} = \frac{1}{J}\sum_{j=1}^J \hat{\tau}_j.
$$

   Define normalized round-specific scores:

$$
w_{ij}^{\mathrm{RT}} = \frac{1}{J}\!\left[\frac{D_{ij}}{N_{1j}}(Y_{ij} - \bar{Y}_{1j}) - \frac{1 - D_{ij}}{N_{0j}}(Y_{ij} - \bar{Y}_{0j})\right].
$$

   Then:

$$
\hat{V}_{\mathrm{HC0}}^{\mathrm{RT}} = \sum_{i=1}^N \sum_{j=1}^J (w_{ij}^{\mathrm{RT}})^2, \qquad
\hat{V}_{\mathrm{HC2}}^{\mathrm{RT}} = \frac{1}{J^2}\sum_{j=1}^J \left(\frac{s_{1j}^2}{N_{1j}} + \frac{s_{0j}^2}{N_{0j}}\right),
$$

$$
\hat{V}_{\mathrm{CR0}}^{\mathrm{RT}} = \sum_{i=1}^N \left(\sum_{j=1}^J w_{ij}^{\mathrm{RT}}\right)^2, \qquad
c_i^{\mathrm{RT}} = \left(\sum_{j=1}^J w_{ij}^{\mathrm{RT}}\right)^2 - \sum_{j=1}^J (w_{ij}^{\mathrm{RT}})^2, \qquad
C^{\mathrm{RT}} = \sum_{i=1}^N c_i^{\mathrm{RT}},
$$

   where $s_{dj}^2 = (N_{dj} - 1)^{-1}\sum_{i: D_{ij}=d} (Y_{ij} - \bar{Y}_{dj})^2$. Plug into $\hat{V}^{\mathrm{RT}}(q) = \hat{V}_{\mathrm{HC2}}^{\mathrm{RT}} + (1 - q)C^{\mathrm{RT}}$, $\hat{V}_{\mathrm{sharp}}^{\mathrm{RT}}(q) = \hat{V}^{\mathrm{RT}}(q) - \frac{q}{J - 1}\max(C^{\mathrm{RT}}, 0)$, $\hat{\sigma}_{\tau, \mathrm{dem}}^2 = \frac{NJ}{J - 1}C^{\mathrm{RT}}$, and $T_{\mathrm{RT}} = \sqrt{N}\,\bar{c}^{\mathrm{RT}}/s_{c^{\mathrm{RT}}}$.

   - **A3 Simulation Check:** A3 Task 4 (round and fatigue effects: additive $\lambda_j$ verifying invariance of pooled OLS and precision gain of RFE; round-varying $\delta_j$ verifying downward pull $-\frac{1}{J(J-1)}\sum_j \delta_j^2$ in pooled $\hat{\sigma}_\tau^2$ and exact removal by RT).

---

### 2.4 Extension 6d: Pre-Treatment Covariates and Respondent Fixed Effects

1. **Additive or Lin-Interacted Pre-Treatment Covariates:**
   - *Additive:* fit OLS with $\mathbf{W}_{ij} = (1, D_{ij}, \mathbf{Z}_{ij}^\top)^\top$ and extract coordinate $k = 1$ (treatment $D_{ij}$) using Section 2.1. Identifies $\sigma_\tau^2$ with smaller variance.
   - *Lin-interacted:* center respondent-level covariates $\tilde{\mathbf{Z}}_i = \mathbf{Z}_i - N^{-1}\sum_{i'=1}^N \mathbf{Z}_{i'}$, fit OLS with $\mathbf{W}_{ij} = (1, D_{ij}, \tilde{\mathbf{Z}}_i^\top, D_{ij}\tilde{\mathbf{Z}}_i^\top)^\top$, and extract coordinate $k = 1$ using Section 2.1. Identifies the *residual (unexplained)* cross-round effect covariance $\sigma_{\tau \mid Z}^2$.

2. **Respondent Fixed Effects (Within Estimator; Balanced $J \ge 2$):**
   For each respondent $i = 1, \dots, N$, let $K_i = \sum_{j=1}^J D_{ij}$, $\bar{D}_i = K_i / J$, $\bar{Y}_i = J^{-1}\sum_{j=1}^J Y_{ij}$, and $A_i = \sum_{j=1}^J (D_{ij} - \bar{D}_i)^2 = K_i(J - K_i)/J$.
   - *Boundary dropout diagnostic (always report):*

$$
N_{\mathrm{drop}} = \sum_{i=1}^N \mathbb{I}(A_i = 0), \qquad
\hat{\pi}_0 = \frac{N_{\mathrm{drop}}}{N}, \qquad
\pi_0(J, \bar{D}) = \bar{D}^J + (1 - \bar{D})^J.
$$

   - Require $\sum_{i=1}^N A_i > 0$. Within estimator, residuals, scores, and raw variances:

$$
\hat{\tau}_{\mathrm{FE}} = \frac{\sum_{i=1}^N \sum_{j=1}^J (D_{ij} - \bar{D}_i)(Y_{ij} - \bar{Y}_i)}{\sum_{i=1}^N A_i}, \qquad
\hat{e}_{ij}^{\mathrm{FE}} = (Y_{ij} - \bar{Y}_i) - \hat{\tau}_{\mathrm{FE}}(D_{ij} - \bar{D}_i), \qquad
u_{ij}^{\mathrm{FE}} = (D_{ij} - \bar{D}_i)\hat{e}_{ij}^{\mathrm{FE}},
$$

$$
\hat{V}_{\mathrm{HC0}}^{\mathrm{FE}} = \frac{\sum_{i=1}^N \sum_{j=1}^J (u_{ij}^{\mathrm{FE}})^2}{\big(\sum_{i=1}^N A_i\big)^2}, \qquad
\hat{V}_{\mathrm{CR0}}^{\mathrm{FE}} = \frac{\sum_{i=1}^N \big(\sum_{j=1}^J u_{ij}^{\mathrm{FE}}\big)^2}{\big(\sum_{i=1}^N A_i\big)^2}.
$$

   - *Degrees-of-freedom-adjusted FE gap (removes fixed-$J$ incidental-parameter bias):*

$$
c_i^{\mathrm{FE, adj}} = \left(\sum_{j=1}^J u_{ij}^{\mathrm{FE}}\right)^2 - \frac{J}{J - 1}\sum_{j=1}^J (u_{ij}^{\mathrm{FE}})^2, \qquad
C_{\mathrm{FE}}^{\mathrm{adj}} = \frac{\sum_{i=1}^N c_i^{\mathrm{FE, adj}}}{\big(\sum_{i=1}^N A_i\big)^2}
= \hat{V}_{\mathrm{CR0}}^{\mathrm{FE}} - \frac{J}{J - 1}\,\hat{V}_{\mathrm{HC0}}^{\mathrm{FE}}.
$$

   - *Scaling factor and non-identification at $J = 2$:*
     Let $v_p = p(1 - p)$ if design probability $p$ is supplied, else plug-in $\hat{v}_p = \bar{D}(1 - \bar{D})$.
     - **If $J = 2$:** $\phi_{\mathrm{FE}}(2, v_p) = 0$. Return `sigma_tau_sq_fe = NaN`, `T_fe = NaN`, `V_fe_sharp = NaN` with explicit status `"not_identified_at_J_equals_2"` (only $\hat{\tau}_{\mathrm{FE}}$ and $\hat{V}_{\mathrm{CR0}}^{\mathrm{FE}}$ are returned).
     - **If $J \ge 3$:**

$$
\phi_{\mathrm{FE}}(J, v_p) = \frac{(J - 2)\big(1 + (J - 3)(J + 2)v_p\big)}{J(J - 1)^2 v_p} > 0,
$$

$$
\hat{\sigma}_{\tau, \mathrm{FE}}^2 = \frac{N}{\phi_{\mathrm{FE}}(J, v_p)}\,C_{\mathrm{FE}}^{\mathrm{adj}}, \qquad
T_{\mathrm{FE}} = \frac{\sqrt{N}\,\bar{c}^{\mathrm{FE, adj}}}{s_{c^{\mathrm{FE, adj}}}}, \qquad
p_{\mathrm{val, FE}} = 1 - \Phi(T_{\mathrm{FE}}),
$$

$$
\hat{V}_{\mathrm{FE, sharp}}(q) = \max\!\left(\hat{V}_{\mathrm{CR0}}^{\mathrm{FE}} - \frac{q}{\phi_{\mathrm{FE}}(J, v_p)}\max\!\big(C_{\mathrm{FE}}^{\mathrm{adj}}, 0\big),\ 0\right).
$$

     *(Guardrails: (i) if $J_i$ is unequal across respondents, raise a warning that $\hat{\tau}_{\mathrm{FE}}$ targets the $(J_i - 1)$-weighted ATE and drops $J_i = 1$ respondents—use pooled OLS unless $J_i \equiv J \ge 3$; (ii) under within-respondent effect heterogeneity $\bar{s}_\tau^2 > 0$, $C_{\mathrm{FE}}^{\mathrm{adj}}$ can carry an additional positive term at small treatment probabilities—e.g., $p < 1/3$ at $J = 3$ or $p < (7 - \sqrt{31})/6 \approx 0.239$ at $J = 4$—and negative bias at larger $p$, so pooled OLS or round-FE is strictly preferred over respondent FE whenever $\bar{s}_\tau^2 > 0$ is plausible.)*
   - **A3 Simulation Check:** A3 Task 2 ($J \in \{2, 3, 5, 10\}$ and $p \in \{0.2, 0.5\}$ FE stress grid: verify empirical dropout matches $p^J + (1-p)^J$, unadjusted $C_{\mathrm{FE}}$ fails at $J = 2, 3, 5$, DF-adjusted $\hat{\sigma}_{\tau, \mathrm{FE}}^2$ and $T_{\mathrm{FE}}$ pass for $J \ge 3$, and $J = 2$ triggers the non-identification guard).

---

### 2.5 Extension 6e: Small-Sample CR2 Correction and Degrees-of-Freedom Adjustments
Applies to two-arm pooled OLS (equal or unequal $J_i$) when $N$ is small (e.g., $N \in [50, 100]$) or baseline error correlation $\rho_\varepsilon$ is high.

1. **Precondition $\mathcal{E}_{\mathrm{CR2}}$:** Check $K_i < N_1$ and $J_i - K_i < N_0$ for every respondent $i \in \{1, \dots, N\}$, where $K_i = \sum_{j=1}^{J_i} D_{ij}$. If violated for any respondent, return `NaN` with flag `"cr2_singular_cluster"` and fall back to $C$.
2. **Exact scalar CR2 cluster variance (no matrix square roots needed):**
   Using $w_{ij} = u_{ij} / S_{DD}$ (taking empty sums as $0$),

$$
\tilde{W}_i^{\mathrm{CR2}} = \frac{1}{\sqrt{1 - K_i / N_1}}\sum_{j:\, D_{ij}=1} w_{ij}
+ \frac{1}{\sqrt{1 - (J_i - K_i) / N_0}}\sum_{j:\, D_{ij}=0} w_{ij},
$$

$$
\hat{V}_{\mathrm{CR2}} = \sum_{i=1}^N \big(\tilde{W}_i^{\mathrm{CR2}}\big)^2, \qquad
C_{\mathrm{CR2}} = \hat{V}_{\mathrm{CR2}} - \hat{V}_{\mathrm{HC2}}.
$$

3. **CR2-adjusted estimators and small-$N$ inference:**
   - Respondent-level CR2 cross-product contribution (with $c_i^{\mathrm{CR2}} = 0$ for $J_i = 1$) and respondent-scaled CR2 sharpening statistic:

$$
c_i^{\mathrm{CR2}} = \big(\tilde{W}_i^{\mathrm{CR2}}\big)^2 - \sum_{j=1}^{J_i} \frac{w_{ij}^2}{1 - h_{ij}}, \qquad
C_{\mathrm{CR2, sharp}} = \sum_{i:\, J_i \ge 2} \frac{c_i^{\mathrm{CR2}}}{J_i - 1},
$$

     so that $C_{\mathrm{CR2}} = \sum_{i=1}^N c_i^{\mathrm{CR2}}$ and $C_{\mathrm{CR2, sharp}} = C_{\mathrm{CR2}} / (J - 1)$ when $J_i \equiv J \ge 2$.
   - Replace $C$ by $C_{\mathrm{CR2}}$ and $C_{\mathrm{sharp}}$ by $C_{\mathrm{CR2, sharp}}$:

$$
\hat{V}_{\mathrm{CR2}}(q) = \hat{V}_{\mathrm{HC2}} + (1 - q)C_{\mathrm{CR2}}, \qquad
\hat{V}_{\mathrm{sharp, CR2}}(q) = \max\!\Big(\hat{V}_{\mathrm{CR2}}(q) - q\max\!\big(C_{\mathrm{CR2, sharp}}, 0\big),\ 0\Big), \qquad
\hat{\sigma}_{\tau, \mathrm{CR2}}^2 = \frac{n_S^2}{P_S}\,C_{\mathrm{CR2}}.
$$

   - One-sided CR2 heterogeneity test with $t_{N-1}$ reference distribution:

$$
T_{\mathrm{CR2}} = \frac{\sqrt{N}\,\bar{c}^{\mathrm{CR2}}}{s_{c^{\mathrm{CR2}}}}, \qquad
p_{\mathrm{val, CR2}}^t = 1 - F_{t_{N-1}}(T_{\mathrm{CR2}}).
$$

   - For CIs on $\hat{\tau}$ at small $N$ ($N \le 100$), use critical value $t_{N - 1,\, 1 - \alpha/2}$ instead of $z_{1 - \alpha/2}$.
   - **A3 Simulation Check:** A3 Task 4 (small-$N$ regime $N \in [50, 100]$, high $\rho_\varepsilon \in \{0.5, 0.9\}$, equal and unequal $J_i$: verify $C_{\mathrm{CR2}}$ removes the negative $O(N^{-2})$ leverage bias of $C$, respondent-scaled $\hat{V}_{\mathrm{sharp, CR2}}(q)$ remains conservative under unequal $J_i$, and $t_{N-1}$ intervals maintain coverage $\ge (1 - \alpha) - 3\,\mathrm{MC\,SE}$ and test size $\le \alpha + 3\,\mathrm{MC\,SE}$).

---

### 2.6 Extension 6f: Survey Weights
Applies to balanced designs ($J_i \equiv J \ge 2$) with known strictly positive respondent-level design weights $w_i > 0$ (constant across rounds $j = 1, \dots, J$ of respondent $i$). If finite-population inclusion probabilities $\pi_i \in (0, 1]$ are known, supply $\boldsymbol{\pi} = (\pi_1, \dots, \pi_N)$ with $w_i = 1/\pi_i$; in the PATE limit ($\max_i \pi_i \to 0$, e.g., general-population surveys with weights scaled to sum to $N$), set $\pi_i = 0$ for all $i$.

1. **Weighted counts and Hájek / WLS estimator:**

$$
W_1 = \sum_{i=1}^N \sum_{j=1}^J w_i D_{ij}, \qquad
W_0 = \sum_{i=1}^N \sum_{j=1}^J w_i (1 - D_{ij}), \qquad
W_{\mathrm{tot}} = W_1 + W_0 = J\sum_{i=1}^N w_i,
$$

$$
\bar{D}_w = \frac{W_1}{W_{\mathrm{tot}}}, \qquad
S_{DD}^w = \frac{W_1 W_0}{W_{\mathrm{tot}}},
$$

$$
\bar{Y}_{1,w} = \frac{1}{W_1}\sum_{i,j} w_i D_{ij} Y_{ij}, \qquad
\bar{Y}_{0,w} = \frac{1}{W_0}\sum_{i,j} w_i (1 - D_{ij}) Y_{ij}, \qquad
\hat{\tau}_w = \bar{Y}_{1,w} - \bar{Y}_{0,w}.
$$

   Require $N_1 \ge 2$ and $N_0 \ge 2$ (and $w_i / W_1 < 1$, $w_i / W_0 < 1$ for all $i$, so $h_{ij}^w < 1$).

2. **Weighted residuals, scores, and cross-products:**

$$
\hat{e}_{ij}^w = Y_{ij} - \big(D_{ij}\bar{Y}_{1,w} + (1 - D_{ij})\bar{Y}_{0,w}\big), \qquad
u_{ij}^{\mathrm{raw}} = (D_{ij} - \bar{D}_w)\hat{e}_{ij}^w, \qquad
u_{ij}^w = w_i\,u_{ij}^{\mathrm{raw}},
$$

$$
c_i^{\mathrm{raw}} = \left(\sum_{j=1}^J u_{ij}^{\mathrm{raw}}\right)^2 - \sum_{j=1}^J (u_{ij}^{\mathrm{raw}})^2, \qquad
c_i^w = w_i^2\,c_i^{\mathrm{raw}}, \qquad
h_{ij}^w = \frac{w_i D_{ij}}{W_1} + \frac{w_i (1 - D_{ij})}{W_0}.
$$

3. **Linear-weighted Hájek heterogeneity estimator and test (CRITICAL: linear $w_i$, NOT $w_i^2$):**

$$
\hat{\sigma}_{\tau, w}^2 = \frac{\sum_{i=1}^N w_i\,c_i^{\mathrm{raw}}}{\left(\sum_{i=1}^N w_i\right)\,J(J - 1)\,\bar{D}_w^2(1 - \bar{D}_w)^2}.
$$

   *(Invariant to multiplying all $w_i$ by any positive constant $a > 0$; avoids the $w_i$-reweighting bias of naive $w_i^2$ weighting.)*
   For testing $H_0: \sigma_\tau^2 \le 0$ with weighted respondents, let $z_i^w = w_i c_i^{\mathrm{raw}}$ with mean $\bar{z}^w = N^{-1}\sum_{i=1}^N z_i^w$ and sample SD $s_{z^w} = \sqrt{(N - 1)^{-1}\sum_{i=1}^N (z_i^w - \bar{z}^w)^2}$; then $T_w = \sqrt{N}\,\bar{z}^w / s_{z^w}$ and $p_{\mathrm{val}, w} = 1 - \Phi(T_w)$.

4. **Weighted variance estimators ($\hat{V}_w(\boldsymbol{\pi})$ and $\hat{V}_{\mathrm{sharp}, w}(\boldsymbol{\pi})$):**

$$
\hat{V}_{\mathrm{HC2}, w} = \frac{1}{(S_{DD}^w)^2}\sum_{i=1}^N \sum_{j=1}^J \frac{(u_{ij}^w)^2}{1 - h_{ij}^w},
$$

$$
\hat{V}_w(\boldsymbol{\pi}) = \hat{V}_{\mathrm{HC2}, w} + \frac{\sum_{i=1}^N (1 - \pi_i)\,c_i^w}{(S_{DD}^w)^2},
$$

$$
\hat{V}_{\mathrm{sharp}, w}(\boldsymbol{\pi}) = \hat{V}_w(\boldsymbol{\pi}) - \frac{1}{J - 1}\,\max\!\left(\frac{\sum_{i=1}^N \pi_i\,c_i^w}{(S_{DD}^w)^2},\ 0\right).
$$

   *(Deterministically $\ge \hat{V}_{\mathrm{HC2}, w} - \hat{V}_{\mathrm{HC0}, w} \ge 0$ for all $\pi_i \in [0, 1]$; reduces identically to $\hat{V}(q)$ and $\hat{V}_{\mathrm{sharp}}(q)$ when $\pi_i \equiv q$ and $w_i$ is constant; reduces to $\hat{V}_{\mathrm{HC2}, w} + C_w$ when $\pi_i \equiv 0$.)*
   - **A3 Simulation Check:** A3 Task 4 / weighted extension check (unequal $\pi_i \in \{0.1, 0.5\}$ correlated with $\sigma_{\tau, i}^2$: verify linear-weighted $\hat{\sigma}_{\tau, w}^2$ is unbiased while naive $w_i^2$-weighted is biased, and $\hat{V}_w(\boldsymbol{\pi})$, $\hat{V}_{\mathrm{sharp}, w}(\boldsymbol{\pi})$ meet coverage tolerance).

---

## 3. Diagnostic for First-Order Interactive Carryover (Task 7)

Applies to balanced designs with ordered rounds $j = 1, \dots, J$ where $J \ge 4$ (dropping round 1 to remove the $D_{i,0} = 0$ boundary) or $J \ge 3$ (if evaluating all rounds without dropping round 1).

1. **Subset to post-round-1 observations** $j \in \{2, \dots, J\}$ (let $J' = J - 1 \ge 3$; or keep $J' = J \ge 3$ if `drop_round1=False`). Compute arm means $\bar{Y}_1', \bar{Y}_0'$, treated share $\bar{D}'$, residuals $\hat{e}_{ij}'$, and scores $u_{ij}' = (D_{ij} - \bar{D}')\hat{e}_{ij}'$ on the retained $N J'$ rows. Let $v' = (\bar{D}'(1 - \bar{D}'))^2$.
2. **Split each respondent's cross-products into adjacent ($|j - k| = 1$) vs. non-adjacent ($|j - k| \ge 2$) pairs:**
   - Number of ordered adjacent pairs per respondent: $P_{\mathrm{adj}} = 2(J' - 1)$.
   - Number of ordered non-adjacent pairs per respondent: $P_{\mathrm{nonadj}} = (J' - 1)(J' - 2)$.
   - For each respondent $i = 1, \dots, N$:

$$
c_{i, \mathrm{adj}} = 2 \sum_{j = j_{\min}}^{J - 1} u_{ij}' u_{i, j + 1}', \qquad
c_{i, \mathrm{nonadj}} = \left(\sum_{j = j_{\min}}^J u_{ij}'\right)^2 - \sum_{j = j_{\min}}^J (u_{ij}')^2 - c_{i, \mathrm{adj}},
$$

     where $j_{\min} = 2$ if `drop_round1=True` else $1$.
3. **Lag-stratified heterogeneity estimates and difference test:**

$$
\hat{\sigma}_{\tau, \mathrm{adj}}^2 = \frac{\frac{1}{N}\sum_{i=1}^N c_{i, \mathrm{adj}}}{P_{\mathrm{adj}}\,v'}, \qquad
\hat{\sigma}_{\tau, \mathrm{nonadj}}^2 = \frac{\frac{1}{N}\sum_{i=1}^N c_{i, \mathrm{nonadj}}}{P_{\mathrm{nonadj}}\,v'},
$$

$$
\Delta_i^{\mathrm{lag}} = \frac{c_{i, \mathrm{adj}}}{P_{\mathrm{adj}}\,v'} - \frac{c_{i, \mathrm{nonadj}}}{P_{\mathrm{nonadj}}\,v'}, \qquad
T_{\mathrm{carry}} = \frac{\sqrt{N}\,\bar{\Delta}^{\mathrm{lag}}}{s_{\Delta^{\mathrm{lag}}}}, \qquad
p_{\mathrm{val, carry}} = 2\big(1 - \Phi(|T_{\mathrm{carry}}|)\big).
$$

   - *Interpretation:* Under no carryover (or purely additive lagged carryover $\delta_i \equiv 0$), $\E[\Delta_i^{\mathrm{lag}}] = 0$ and $\hat{\sigma}_{\tau, \mathrm{nonadj}}^2 \xrightarrow{p} \sigma_\tau^2$. Significant divergence ($p_{\mathrm{val, carry}} < \alpha$) indicates first-order interactive carryover ($\delta_i \not\equiv 0$) or rapid within-respondent effect drift across adjacent rounds.
   - **A3 Simulation Check:** A3 Task 4 (carryover stress test: verify zero bias of $\hat{\sigma}_\tau^2$ under pure additive carryover $\gamma_i \neq 0, \delta_i = 0$; verify bias matches exact closed form under interactive carryover $\delta_i \neq 0$; verify $\hat{\sigma}_{\tau, \mathrm{nonadj}}^2$ removes adjacent covariance bias and $T_{\mathrm{carry}}$ detects heterogeneous $\delta_i$).

---

## 4. Master Traceability Matrix: Formula-to-A3 Simulation Check Mapping

Every formula in this specification maps directly to an A3 simulation check (`research_schema.md`, A3 Tasks 1--6) with pre-registered tolerances (coverage $\ge (1 - \alpha) - 3\,\mathrm{MC\,SE}$, size $\le \alpha + 3\,\mathrm{MC\,SE}$, $\ge 5{,}000$ replications for coverage and size):

| Spec Section | Formula / Estimator / Test | Theory Ref. (`theory/results.tex`) | Exact A3 Simulation Check (`research_schema.md`) | Pass Criterion |
| --- | --- | --- | --- | --- |
| 1.1--1.2 | $\hat{\tau}$, $\hat{V}_{\mathrm{HC0}}$, $\hat{V}_{\mathrm{CR0}}$, $\hat{V}_{\mathrm{HC2}}$, $C$ | Lemma 1, Prop. 1 | **A3 Task 1** (ledger findings 1--4), **A3 Task 2** (full grid), **A3 Task 4** (unequal $J_i$, $N \in [50, 100]$) | $\E[C]$ matches $\frac{P_S}{n_S^2}\sigma_\tau^2 + R_C$ within $3\,\mathrm{MC\,SE}$; ledger findings 1--4 reproduced |
| 1.3 (1) | $\hat{V}(q) = \hat{V}_{\mathrm{HC2}} + (1 - q)C$ | Prop. 2 (C2) | **A3 Task 1** (ledger finding 5), **A3 Task 2** ($q \in \{0, 0.05, 0.25, 0.5, 0.75, 1\}$), **A3 Task 5** (vs. Abadie et al. CCV) | Coverage $\ge 0.95 - 3\,\mathrm{MC\,SE}$ across all cells (normal, two-point, skewed $\tau_i$) |
| 1.3 (2) | $\hat{V}_{\mathrm{sharp}}(q) = \hat{V}(q) - q\max(C_{\mathrm{sharp}}, 0)$ (respondent-scaled $C_{\mathrm{sharp}}$ for equal/unequal $J_i$) | Prop. 3 (C3) | **A3 Task 1** (ledger finding 5), **A3 Task 2** (all $q$, tightness at $\bar{s}_\tau^2 = 0$, truncation at $\sigma_\tau = 0$), **A3 Task 4** (within-respondent noise, unequal $J_i$ correlated with $\tau_i$) | Coverage $\ge 0.95 - 3\,\mathrm{MC\,SE}$; strictly narrower than $\hat{V}_{\mathrm{HC2}}$ at $q = 1, \sigma_\tau > 0$; always $\ge 0$ without flooring |
| 1.3 (3) | $\hat{V}_{\mathrm{lin}}(q) = \hat{V}_{\mathrm{HC2}} + (1 - q)C - q C_{\mathrm{sharp}}$ (equal and unequal $J_i$) | Prop. 3(c)--(d) | **A3 Task 2** ($\sigma_\tau = 0$ truncation diagnostic) & **A3 Task 4** (within-respondent noise $\sigma_\tau^2 \le 0$, unequal $J_i$) | Zero $O(N^{-3/2})$ truncation bias at $\sigma_\tau = 0$; always $\ge 0$; coverage $\ge 0.95 - 3\,\mathrm{MC\,SE}$ |
| 1.3 (4) | Normal CI & small-$N$ $t_{N-1}$ CI for $\hat{\tau}$ | Props. 2--3, 9 | **A3 Task 2** ($N \ge 200$) & **A3 Task 4** ($N \in [50, 100]$) | Coverage $\ge 0.95 - 3\,\mathrm{MC\,SE}$ |
| 1.4 (1) | $\hat{\sigma}_\tau^2 = \frac{n_S^2}{P_S}C$ and $\hat{\sigma}_\tau = \sqrt{\max(\hat{\sigma}_\tau^2, 0)}$ | Prop. 4(a) (C4) | **A3 Task 1** (ledger finding 4), **A3 Task 2** (bias, RMSE, % negative), **A3 Task 4** (unequal $J_i$, attrition), **A3 Task 5** (vs. mixed-model random-slope variance) | Bias $\to 0$ as $N$ grows; matches mixed model under Gaussian linear DGP and stays unbiased under two-point/skewed $\tau_i$ |
| 1.4 (2) | Simple test $T = \sqrt{N}\bar{c}/s_c$ & $\mathrm{SE}_{\mathrm{naive}}$ | Prop. 4(c), Rems. 4--5 | **A3 Task 1** (ledger finding 6), **A3 Task 2** (size at $\sigma_\tau = 0$, power map with $\sqrt{\eta_4}$ / $\sqrt{1 + 2\rho_\varepsilon^2}$ scaling at $\sigma_\tau \in \{0.1, 0.25, 0.5, 1\}$) | Size $\le 0.05 + 3\,\mathrm{MC\,SE}$ at $\sigma_\tau = 0$; empirical power aligns with $\eta_4$-adjusted local-power formula |
| 1.4 (3) | Full influence-function $\mathrm{SE}_{\mathrm{IF}}$ ($\hat{\psi}_i$ with $\hat{G}_1, \hat{G}_0, P_i - \bar{P}$), CI for $\sigma_\tau^2$ / $\sigma_\tau$, and $T_{\mathrm{IF}}$ | Prop. 4(b)--(d), Rem. 5 | **A3 Task 2** (CI coverage at $p \in \{0.2, 0.5\}$, $\sigma_\tau \in \{0.5, 1\}$), **A3 Task 4** (composite null $\sigma_\tau^2 = 0$, unequal $J_i$ correlated with $\tau_i$), **A3 Task 5** (vs. cluster bootstrap) | CI coverage $\ge 0.95 - 3\,\mathrm{MC\,SE}$ (exact at $q = 0$ for equal and unequal $J_i$); size of $T_{\mathrm{IF}} \le 0.05 + 3\,\mathrm{MC\,SE}$ |
| 2.1 | Multi-level factorial $\mathbf{C}$, $\widehat{\boldsymbol{\Sigma}}_\tau$, $\hat{V}_k(q)$, respondent-scaled $\hat{V}_{\mathrm{sharp}, k}(q)$, $T_k$, plus restricted-conjoint IPW WLS & stratum-conditional combined score | Prop. 5, Rem. 6 (6a) | **A3 Task 3** ($K_X$ dummies across 5--8 attributes, 2--6 levels, random coefficients, unequal $J_i$, plus restricted conjoints) | Diagonal & off-diagonal $\widehat{\boldsymbol{\Sigma}}_\tau$ unbiased; coordinate coverage & size within tolerance; restricted IPW/stratum estimators unbiased |
| 2.2 | Forced-choice ($K \ge 2$ profiles/task, equal/unequal $T_i$) $\hat{V}_{\mathrm{task}}$, $\mathbf{C}_{\mathrm{cross}}$, $\hat{V}_{\mathrm{FC}}(q)$, respondent-scaled $\hat{V}_{\mathrm{FC, sharp}}(q)$, $\hat{\sigma}_{\tau,\mathrm{task}}^2$, $T_{\mathrm{cross}}$ | Prop. 6 (6b) | **A3 Task 3** ($K \ge 2$ forced-choice profiles: naive $C$ vs. cross-task $C_{\mathrm{cross}}$, unequal $T_i$) | Naive $C$ fails with bias $-\frac{K-1}{KNT}\tau^2$ (binary FC) or $+\frac{\tau^2}{K(K-1)NT}$ (continuous zero-sum); cross-task estimators pass bias, coverage, and size tolerances |
| 2.3 | Round-FE ($\hat{\tau}_{\mathrm{RFE}}, C^{\mathrm{RFE}}$) and Round-by-Treatment ($\hat{\tau}_{\mathrm{RT}}, C^{\mathrm{RT}}, \hat{\sigma}_{\tau,\mathrm{dem}}^2$) | Prop. 7 (6c) | **A3 Task 4** (round and fatigue effects) | Additive $\lambda_j$ leaves pooled $C$ unbiased and RFE reduces RMSE; RT removes round-varying $\delta_j$ bias |
| 2.4 | Covariates (additive / Lin) & Respondent FE ($C_{\mathrm{FE}}^{\mathrm{adj}}, \phi_{\mathrm{FE}}, \hat{\sigma}_{\tau,\mathrm{FE}}^2, \hat{V}_{\mathrm{FE, sharp}}(q)$ with $\max(\cdot, 0)$ floor, dropout $\hat{\pi}_0$, $\bar{s}_\tau^2 > 0$ guardrail) | Prop. 8, Rem. 7 (6d) | **A3 Task 2 / Task 4** (FE stress check at $J \in \{2, 3, 5, 10\}$, $p \in \{0.2, 0.5\}$, with/without $\bar{s}_\tau^2 > 0$) | Dropout matches $p^J + (1-p)^J$; unadjusted $C_{\mathrm{FE}}$ biased; DF-adjusted $\hat{\sigma}_{\tau,\mathrm{FE}}^2$ unbiased for $J \ge 3$ at $\bar{s}_\tau^2 = 0$; $J = 2$ returns `NaN` |
| 2.5 | Scalar $\hat{V}_{\mathrm{CR2}}$, $C_{\mathrm{CR2}}$, respondent-scaled $C_{\mathrm{CR2, sharp}}$, $\hat{V}_{\mathrm{sharp, CR2}}(q)$, $T_{\mathrm{CR2}}$, $t_{N-1}$ CIs | Prop. 9 (6e) | **A3 Task 4** (small samples $N \in [50, 100]$, high $\rho_\varepsilon$, equal/unequal $J_i$) | $C_{\mathrm{CR2}}$ eliminates leading $O(N^{-2})$ negative bias; respondent-scaled $\hat{V}_{\mathrm{sharp, CR2}}(q)$ conservative; $t_{N-1}$ coverage and size within tolerance |
| 2.6 | Weighted $\hat{\tau}_w$, linear-weighted $\hat{\sigma}_{\tau,w}^2$, $T_w$, $\hat{V}_w(\boldsymbol{\pi})$, $\hat{V}_{\mathrm{sharp},w}(\boldsymbol{\pi})$ | Prop. 10 (6f) | **A3 Task 4** (survey-weight extension with unequal $\pi_i$) | Linear-weighted $\hat{\sigma}_{\tau,w}^2$ unbiased (vs. biased $w_i^2$); weighted variance CIs pass coverage |
| 3 | Carryover diagnostic $\hat{\sigma}_{\tau,\mathrm{adj}}^2$, $\hat{\sigma}_{\tau,\mathrm{nonadj}}^2$, $T_{\mathrm{carry}}$ | Prop. 11 (Task 7) | **A3 Task 4** (carryover stress test: additive $\gamma_i$ vs. interactive $\delta_i$) | Additive carryover yields zero bias; interactive bias matches Prop. 11; non-adjacent estimator & $T_{\mathrm{carry}}$ isolate interactive bias |
