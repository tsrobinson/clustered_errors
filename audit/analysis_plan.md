# Pre-Registered Empirical Audit Analysis Plan (`clustered_errors`)

- **Role / Owner:** A5 — Empirical Audit
- **Phase:** Phase 2 Deliverable (Pre-Registration — Frozen Prior to Outcome Data Access)
- **Version:** `v1.0`
- **Date:** 7 December 2026
- **Status:** Drafted — Pending A0/PI Freeze and SHA-256 Hash-Lock in `status/gate_log.md` and `status/sha256_manifest.txt`
- **Authoritative Frozen Inputs (Verified from `status/gate_log.md`):**
  - `research_schema.md` (`6b1d81fb...`)
  - `status/pi_decisions.md` (`a04c88b7...`)
  - `theory/spec.md` v1.2 (`bcbe2c90...`)
  - `data/inclusion_protocol.md` v1.1 (`fcdfad30...`)
  - `roles/A5_audit.md`

> **STRICT PRE-REGISTRATION & BLINDING ATTESTATION:** This analysis plan was drafted solely from the frozen methodological specifications listed above. **Zero files under `data/<study>/` and zero rows of `data/registry.csv` were opened, listed, or inspected prior to freezing this document.** No Phase 3 audit code may execute until Gate 2 passes and the SHA-256 hash of `audit/analysis_plan.md` is recorded in `status/gate_log.md`.

---

## 1. Objectives, Framing, and Shared Notation

### 1.1 Empirical Audit Objectives
The empirical audit evaluates how much target-population variance adjustments (Claims **C2** and **C3**) and moderator-free persistence heterogeneity estimation and testing (Claim **C4**) matter across published repeated-measures survey experiments in political science (2018–2026, across *APSR*, *AJPS*, *JOP*, *PA*, and *JEPS*). Conjoint experiments serve as the leading application, while the audit explicitly spans non-conjoint repeated-measures designs (repeated vignettes, multi-round factorial experiments, and multi-round survey tasks/games) and both finite-population/elite and general-population samples (`status/pi_decisions.md`, Decisions #1–#4).

The audit supplies quantitative evidence for **Gate 3** (`research_schema.md`): determining whether the manuscript proceeds as a *Political Analysis* Letter ($\le 2{,}500$ words, default), expands to a full Research Article ($\le 6{,}000$ words, if published conclusions change materially or persistent heterogeneity is widespread), or redirects to a Short Report (if heterogeneity estimates are predominantly noise).

### 1.2 Shared Notation (Locked to `research_schema.md` and `theory/spec.md`)
All formulas, column names, and summaries strictly follow the project's shared notation:

| Symbol | Definition |
| :--- | :--- |
| $N$ | Number of sampled respondents $i \in \{1, \dots, N\}$ in the analytic sample |
| $M$ | Size of the finite target population of respondents (when documented) |
| $q = N/M \in [0, 1]$ | Sampled share of the target population, anchored at **SATE ($q = 1$)** and **PATE ($q \to 0$)** |
| $J, J_i$ | Nominal ($J$) or respondent-specific ($J_i$) number of profile-rounds $j \in \{1, \dots, J_i\}$ |
| $T, T_i$ | Nominal ($T$) or respondent-specific ($T_i$) number of independent tasks $t \in \{1, \dots, T_i\}$ ($T_i = J_i$ when $K = 1$) |
| $K$ | Profiles presented per task (`profiles_per_task`; $K = 1$ for single-profile/vignette; $K \ge 2$ for paired/multi-profile conjoints) |
| $n_S, P_S$ | Total profile-rounds $n_S = \sum_{i=1}^N J_i$ and ordered within-respondent round pairs $P_S = \sum_{i=1}^N J_i(J_i - 1)$ |
| $n_T, P_T$ | Total tasks $n_T = \sum_{i=1}^N T_i$ and ordered within-respondent task pairs $P_T = \sum_{i=1}^N T_i(T_i - 1)$ |
| $D_{ij}, \mathbf{X}_{ij}$ | Randomized binary treatment indicator or $K_X$-vector of reference-level attribute dummies |
| $Y_{ij}, \tau_{ij}$ | Observed outcome and respondent-round treatment effect $\tau_{ij} = Y_{ij}(1) - Y_{ij}(0)$ |
| $\hat\tau, \hat{\boldsymbol{\beta}}$ | Pooled OLS difference-in-means / AMCE point estimate (or WLS/stratum-combined counterpart) |
| $\hat e_{ij}, u_{ij}, c_i$ | Arm/OLS residual, score, and respondent cross-product sum $c_i = (\sum_j u_{ij})^2 - \sum_j u_{ij}^2$ |
| $C, \mathbf{C}, \mathbf{C}_{\mathrm{cross}}$ | Clustered-minus-robust variance gap (scalar, factorial matrix, and forced-choice cross-task gap) |
| $C_{\mathrm{sharp}}, C_{\mathrm{cross, sharp}}$ | Respondent-scaled sharpening statistics $\sum_{i: J_i \ge 2} c_i / (J_i - 1)$ and $\sum_{i: T_i \ge 2} c_i^{\mathrm{cross}} / (T_i - 1)$ |
| $\sigma_\tau^2, \hat\sigma_\tau^2, \hat\sigma_\tau$ | Cross-round effect covariance $\mathrm{Cov}(\tau_{ij}, \tau_{ik})$ ($j \neq k$), signed point estimate, and SD-scale $\sqrt{\max(\hat\sigma_\tau^2, 0)}$ |
| $\hat V(q), \hat V_{\mathrm{sharp}}(q), \hat V_{\mathrm{lin}}(q)$ | C2 variance estimator, C3 sharper variance bound, and untruncated C3 linear diagnostic |
| $T, T_{\mathrm{IF}}, T_k, T_{\mathrm{cross}, k}$ | One-sided upper-tail heterogeneity test statistics ($H_0: \sigma_\tau^2 \le 0$ vs. $H_1: \sigma_\tau^2 > 0$) |

### 1.3 Unit of Analysis
The primary observation unit of the audit table (`audit/results.parquet` and `audit/results.csv`) is one row per **estimable non-baseline attribute-level contrast** `(study_id, attribute, level)` across every study in the frozen `data/registry.csv`. Total audit rows equal $\sum_{s} \text{\texttt{n\_nonbaseline\_levels}}_s$. All corpus-level statistics are reported at both the **contrast level** (each attribute-level contrast weighted equally) and the **study level** (each unique `study_id` weighted equally) so multi-attribute conjoints with many levels cannot dominate low-dimensional repeated-vignette studies.

---

## 2. Input Preparation, Validation, and Estimator Dispatch via `pkg/`

All primary audit computations MUST be executed through A6's verified Python package (`pkg/`), which implements `theory/spec.md` v1.2 and is matched to $\le 10^{-10}$ against A7's independent implementation (`redteam/independent_impl.py`) before Gate 2 passes. A5 must never re-implement core C1–C4 formulas inline outside `pkg/`.

### 2.1 Pre-Estimation Data Loading and Integrity Checks
For each study row in the frozen `data/registry.csv`:
1. **Load frozen inputs:** Read `data/<study_id>/harmonized.parquet` (verifying its SHA-256 matches `harmonized_sha256` in `data/registry.csv`), `data/<study_id>/attributes.json`, and `data/<study_id>/repro_check.md`.
2. **Type and cleanliness validation (`theory/spec.md` §0.2):**
   - Cast `outcome`, `weight`, and dummy design matrices to IEEE-754 `float64`.
   - Assert zero `NaN`/`inf` in `respondent`, `round`, `task`, `profile`, `outcome`, `weight`, and every `attr_<name>` column listed in `attributes.json`. (Because A4 harmonizes the exact analytic headline sample, missingness should be zero; if an individual attribute column has partial missingness in a multi-attribute design, handle listwise only as matching `repro_check.md` and log an explicit deviation in `audit/summary.md`.)
   - Assert uniqueness of `(respondent, round)` for $K = 1$ and `(respondent, task, profile)` for $K \ge 2$.
3. **Reference-level dummy construction:**
   - Encode every `attr_<name>` strictly using the `baseline_level` and ordered non-baseline levels recorded in `attributes.json`, producing $\mathbf{X}_{ij} \in \{0, 1\}^{K_X}$ with $K_X = \sum_{\ell=1}^L (m_\ell - 1)$ and $\mathbf{W}_{ij} = (1, \mathbf{X}_{ij}^\top)^\top$.
   - If `sample_stratum` is present in `harmonized.parquet` and included as fixed effects in the authors' headline specification (`repro_check.md`), include reference-coded `sample_stratum` dummies as additive pre-treatment covariates (`theory/spec.md` §2.4(1)) so point estimates reproduce the published headline estimand.
4. **Headline point-estimate verification gate:**
   - Before recording any audit outputs for study $s$, verify that `pkg/` point estimates $\hat\tau$ match A4's reproduced headline estimates in `repro_check.md` to $|\hat\tau_{\mathrm{pkg}} - \hat\tau_{\mathrm{repro}}| \le 10^{-6}$ (or within documented rounding if only rounded values appear in `repro_check.md`). Any discrepancy $> 10^{-6}$ halts that study for forensic inspection and is logged in `audit/summary.md`.
5. **Non-degeneracy guardrails (`theory/spec.md` §0.2(3)):**
   - Enforce $\mathcal{E}_1$ ($N_1 \ge 1, N_0 \ge 1$), $\mathcal{E}_2$ ($N_1 \ge 2, N_0 \ge 2$), $N \ge 2$, $P_S > 0$ (or $P_T > 0$ for forced choice), full column rank of $\mathbf{W}^\top\mathbf{W}$, $h_{ij} < 1$ for all rows, and $s_c > 0$ (or $s_\psi > 0$) before studentization. Violating contrasts return `NaN` with a structured `est_status` flag (`degenerate_arm`, `rank_deficient`, `leverage_one`, `zero_se`, or `restricted_support_insufficient`) and are excluded from denominators with exact counts reported.

### 2.2 Deterministic Estimator Dispatch Rules (Mapping Registry Fields to `theory/spec.md` / `pkg/`)

Every study is routed deterministically via its frozen metadata in `data/registry.csv` and `data/<study_id>/attributes.json` according to the mutually exclusive decision table below:

| Route ID | Registry / `attributes.json` Trigger | `theory/spec.md` Section | Primary `pkg/` Estimator Specification |
| :--- | :--- | :--- | :--- |
| **R1: Core Two-Arm** | `profiles_per_task == 1` (or independent ratings with $K = 1$), `n_nonbaseline_levels == 1`, `has_weights == False`, no `profile_constraints`, no `sample_stratum` FE | §1.1–§1.4 | Two-arm OLS: $\hat\tau$, $\hat V_{\mathrm{HC0}}, \hat V_{\mathrm{HC2}}, \hat V_{\mathrm{CR0}}, C, C_{\mathrm{sharp}}$, $\hat V(q), \hat V_{\mathrm{sharp}}(q), \hat V_{\mathrm{lin}}(q)$, $\hat\sigma_\tau^2 = \frac{n_S^2}{P_S}C$, $\hat\sigma_\tau$, **primary CI & test via full influence function** ($\mathrm{SE}_{\mathrm{IF}}, T_{\mathrm{IF}}, p_{\mathrm{val, IF}}$); also record baseline $T, \mathrm{SE}_{\mathrm{naive}}$. |
| **R2: Unrestricted Factorial / Rating** | `design_subtype != "conjoint_forced_choice"` (`outcome_type != "binary_forced_choice"`), (`n_nonbaseline_levels >= 2` or `sample_stratum` FE present), `has_weights == False`, no `profile_constraints` | §2.1(1)–(3) (+ §2.4(1) if `sample_stratum` FE) | Joint multi-attribute OLS: $\mathbf{H} = (\mathbf{W}^\top\mathbf{W})^{-1}$, $\widehat{\mathbf{V}}_{\mathrm{HC0}}, \widehat{\mathbf{V}}_{\mathrm{HC2}}, \widehat{\mathbf{V}}_{\mathrm{CR0}}, \mathbf{C}$, $\widehat{\boldsymbol{\Sigma}}_\tau = \frac{n_S^2}{P_S}\mathbf{C}_{[-0]}$. Per coordinate $k$: $c_{i,k}^{\mathrm{trans}}$, $C_{\mathrm{sharp}, k} = \sum_{i: J_i \ge 2} c_{i,k}^{\mathrm{trans}} / (J_i - 1)$, $\hat V_k(q)$, $\hat V_{\mathrm{sharp}, k}(q)$, $\hat V_{\mathrm{lin}, k}(q)$, $\hat\sigma_{\tau, k}^2$, $\hat\sigma_{\tau, k}$, $T_k$, $p_{\mathrm{val}, k}$, $\mathrm{SE}_{\mathrm{naive}}(\hat\sigma_{\tau, k}^2)$. |
| **R3: Forced-Choice $K \ge 2$ (Unrestricted)** | `design_subtype == "conjoint_forced_choice"` (or `outcome_type == "binary_forced_choice"` with $\sum_{a=1}^K Y_{i,t,a} = 1$), `profiles_per_task >= 2`, `has_weights == False`, no `profile_constraints` | §2.2 (Extension 6b) | **Cross-task products ONLY** (see §2.3 below). Task-clustered base variance $\widehat{\mathbf{V}}_{\mathrm{task}}$, cross-task gap $\mathbf{C}_{\mathrm{cross}}$, task-scaled $C_{\mathrm{cross, sharp}, k}$ dividing by $T_i - 1$, $\hat V_{\mathrm{FC}, k}(q)$, $\hat V_{\mathrm{FC, sharp}, k}(q)$, $\hat\sigma_{\tau, \mathrm{task}, k}^2 = \frac{n_T^2}{P_T}(\mathbf{C}_{\mathrm{cross}})_{kk}$, $T_{\mathrm{cross}, k}$, $p_{\mathrm{val, cross}, k}$. |
| **R4a: Restricted Conjoint — Full-Support Non-Uniform Joint $\pi(\mathbf{A})$** | Non-independent joint attribute probabilities $\pi(\mathbf{A}_{ij}) > 0$ on the full support of target product distribution $\pi^*(\mathbf{A}_{ij})$ (no hard zeros) | §2.1(4a) (combined with §2.2 if $K \ge 2$ forced choice) | **Profile-level IPW WLS** with $w_{ij}^{\mathrm{IPW}} = \pi^*(\mathbf{A}_{ij}) / \pi(\mathbf{A}_{ij}) > 0$ (see §2.4 below). |
| **R4b: Restricted Conjoint — Prohibited Combinations ($\pi(\mathbf{a}) = 0$)** | `profile_constraints` present in `randomization_restrictions` with strictly prohibited attribute combinations | §2.1(4b) (combined with §2.2 if $K \ge 2$ forced choice) | **Stratum-conditional combined-score estimation** on common-support strata $s \in \mathcal{R}_0$ for restricted attributes; standard §2.1/§2.2 for attributes randomized independently of all restricted blocks (see §2.4 below). |
| **R5: Survey-Weighted Design** | `has_weights == True` (respondent-level survey weights $w_i > 0$ constant across rounds $j$ of respondent $i$) | §2.6 (Extension 6f; paired with §2.1/§2.2/§2.1(4) if multi-attribute / forced choice / restricted) | **Linear-weighted Hájek heterogeneity estimator** $\hat\sigma_{\tau, w}^2$ (linear $w_i$, NEVER $w_i^2$) and weighted variance estimators $\hat V_w(\boldsymbol{\pi}), \hat V_{\mathrm{sharp}, w}(\boldsymbol{\pi})$ (see §2.5 below). |

**Small-sample inference rule ($N \le 100$, `theory/spec.md` §1.3(4) & §2.5):**
- For studies with $N > 100$: use asymptotic standard normal quantiles $z_{1 - \alpha/2}$ for two-sided confidence intervals / significance decisions and $1 - \Phi(T)$ for upper-tail C4 $p$-values.
- For studies with $N \le 100$ (eligible down to $N \ge 30$): use Student-$t$ quantiles $t_{N-1, 1 - \alpha/2}$ for two-sided CIs / significance decisions and $1 - F_{t_{N-1}}(T)$ for upper-tail C4 $p$-values. Additionally compute small-sample CR2 estimators ($C_{\mathrm{CR2}}, C_{\mathrm{CR2, sharp}}, \hat V_{\mathrm{CR2}}(q), \hat V_{\mathrm{sharp, CR2}}(q), \hat\sigma_{\tau, \mathrm{CR2}}^2, T_{\mathrm{CR2}}, p_{\mathrm{val, CR2}}^t$) per `theory/spec.md` §2.5 as a pre-registered sensitivity check (see §8.7).

*(Package parity check: if any frozen study in Phase 3 requires a combination such as R4b + R5 or multi-attribute R5 that is not yet exposed as a direct `pkg/` entry point, A5 must escalate to A6/A0 to extend and unit-test `pkg/` rather than writing ad-hoc estimation code.)*

---

### 2.3 Exact Forced-Choice $K \ge 2$ Cross-Task Handling (`theory/spec.md` §2.2)

For every forced-choice study with $K \ge 2$ profiles per task ($T_i \ge 1$ tasks, $P_T = \sum_{i=1}^N T_i(T_i - 1) > 0$, $\sum_{a=1}^K Y_{i,t,a} = 1$, total stacked rows $n_S = K n_T$):
1. **Strict prohibition on naive profile-level primary estimation:** Naive profile-level $C$ is biased even under constant effects (by $-\frac{K-1}{KNT}\tau^2$ under binary forced choice, Proposition 6). Therefore, `forced_choice=True` MUST be passed to `pkg/` so that all primary variance, gap, sharpening, heterogeneity, and test quantities use **cross-task products only ($t \neq t'$)**.
2. **Score aggregation and base variance:**
   - Stack all $n_S = K n_T$ profile rows, fit OLS (or IPW-WLS under R4a) to obtain $\mathbf{H} = (\mathbf{W}^\top\mathbf{W})^{-1}$ and profile scores $\mathbf{u}_{i,t,a} = \mathbf{W}_{i,t,a}\hat e_{i,t,a}$.
   - Aggregate scores across all $K$ profiles within each `(respondent, task)`: $\mathbf{U}_{i,t} = \sum_{a=1}^K \mathbf{u}_{i,t,a}$ and $\mathbf{U}_i = \sum_{t=1}^{T_i}\mathbf{U}_{i,t}$.
   - Compute the **task-clustered base variance** (NEVER profile-level $\widehat{\mathbf{V}}_{\mathrm{HC2}}$):
     $$\widehat{\mathbf{V}}_{\mathrm{CR0, task}} = \mathbf{H}\!\left(\sum_{i=1}^N \sum_{t=1}^{T_i} \mathbf{U}_{i,t}\mathbf{U}_{i,t}^\top\right)\mathbf{H}, \qquad \widehat{\mathbf{V}}_{\mathrm{task}} = \frac{n_T}{n_T - 1}\widehat{\mathbf{V}}_{\mathrm{CR0, task}}.$$
3. **Cross-task gap, respondent-scaled sharpening, and variance estimators:**
   - Cross-task gap: $\mathbf{C}_{\mathrm{cross}} = \widehat{\mathbf{V}}_{\mathrm{CR0, resp}} - \widehat{\mathbf{V}}_{\mathrm{CR0, task}}$, with transformed task scores $\tilde U_{i,t,k} = (\mathbf{H}\mathbf{U}_{i,t})_k$ and respondent cross-task scores $c_{i,k}^{\mathrm{cross}} = (\sum_{t=1}^{T_i}\tilde U_{i,t,k})^2 - \sum_{t=1}^{T_i}\tilde U_{i,t,k}^2$.
   - Respondent-scaled cross-task sharpening (**strictly dividing by $T_i - 1$, NEVER $K T_i - 1$**):
     $$C_{\mathrm{cross, sharp}, k} = \sum_{i:\, T_i \ge 2} \frac{c_{i,k}^{\mathrm{cross}}}{T_i - 1}.$$
   - Variance estimators at any $q \in [0, 1]$:
     $$\hat V_{\mathrm{FC}, k}(q) = (\widehat{\mathbf{V}}_{\mathrm{task}})_{kk} + (1 - q)(\mathbf{C}_{\mathrm{cross}})_{kk}, \qquad \hat V_{\mathrm{FC, sharp}, k}(q) = \hat V_{\mathrm{FC}, k}(q) - q\max\!\big(C_{\mathrm{cross, sharp}, k}, 0\big),$$
     plus untruncated diagnostic $\hat V_{\mathrm{FC, lin}, k}(q) = \hat V_{\mathrm{FC}, k}(q) - q C_{\mathrm{cross, sharp}, k}$.
4. **Cross-task heterogeneity estimator, CI, and test:**
   $$\hat\sigma_{\tau, \mathrm{task}, k}^2 = \frac{n_T^2}{P_T}(\mathbf{C}_{\mathrm{cross}})_{kk}, \qquad \hat\sigma_{\tau, \mathrm{task}, k} = \sqrt{\max(\hat\sigma_{\tau, \mathrm{task}, k}^2, 0)},$$
   $$T_{\mathrm{cross}, k} = \frac{\sqrt{N}\,\bar c_k^{\mathrm{cross}}}{s_{c, k}^{\mathrm{cross}}}, \qquad p_{\mathrm{val, cross}, k} = 1 - \Phi(T_{\mathrm{cross}, k}) \ \text{(or } 1 - F_{t_{N-1}} \text{ for } N \le 100\text{)}, \qquad \mathrm{SE}_{\mathrm{naive}}(\hat\sigma_{\tau, \mathrm{task}, k}^2) = \frac{n_T^2}{P_T}\sqrt{N}\,s_{c, k}^{\mathrm{cross}}.$$
5. **No-tie profile constraints (`no_tie_profiles`):** Because tasks $t \neq t'$ remain mutually independent even when identical profiles are disallowed within a task, Route R3 applies directly; studies carrying `no_tie_profiles` in `randomization_restrictions` are flagged via `has_no_tie_profiles = True` for dedicated subgroup reporting in §8.2.
6. **Paired rating tasks ($K \ge 2$ with non-zero-sum outcomes):** Studies presenting $K \ge 2$ side-by-side profiles with independent rating outcomes (`design_subtype == "conjoint_rating"` and `profiles_per_task >= 2`) use Route R2 (profile-round) as primary (since ratings are not mechanically zero-sum) and MUST additionally undergo the Route R3 cross-task sensitivity check (§8.2) to detect comparative anchoring within pairs.
7. **Diagnostic-only naive profile-level columns:** On every $K \ge 2$ forced-choice study, also compute and store naive profile-level `V_hc2_naive`, `C_naive`, `sigma_tau_sq_naive`, and `p_val_naive` strictly in `_naive` diagnostic columns for the forced-choice sensitivity audit (§8.2) and escalation check (§8.8).

---

### 2.4 Restricted-Conjoint IPW and Stratification Rules (`theory/spec.md` §2.1(4))

Unweighted OLS requires mutually independent attribute randomization. Every study's `randomization_restrictions` field and `attributes.json` probability specification determine exact handling:

1. **Non-uniform marginal probabilities with independent attributes (`non_uniform_probs` only, zero `profile_constraints`):**
   - Attributes remain mutually independent across dimensions; standard OLS (R2 or R3) is unbiased without IPW. Record `restriction_handler = "none_indep_nonuniform"`.
2. **Non-uniform joint distribution with strictly positive full support ($\pi(\mathbf{A}_{ij}) > 0$ across the target product support $\pi^*(\mathbf{A}_{ij}) = \prod_{\ell=1}^L \pi_\ell^*(A_{ij}^{(\ell)})$ — Route R4a):**
   - Construct observation-level weights $w_{ij}^{\mathrm{IPW}} = \pi^*(\mathbf{A}_{ij}) / \pi(\mathbf{A}_{ij}) > 0$ directly from the documented randomization probabilities in `attributes.json`, setting $\pi_\ell^*$ to the authors' documented target marginal distribution (uniform by default if unspecified, verified against `repro_check.md`).
   - Run WLS with $\boldsymbol{\Omega}_w = \mathrm{diag}(w_{ij}^{\mathrm{IPW}})$: $\mathbf{H}_w = (\mathbf{W}^\top\boldsymbol{\Omega}_w\mathbf{W})^{-1}$, $\hat{\boldsymbol{\beta}}_w = \mathbf{H}_w\mathbf{W}^\top\boldsymbol{\Omega}_w\mathbf{Y}$, $\hat e_{ij}^w = Y_{ij} - \mathbf{W}_{ij}^\top\hat{\boldsymbol{\beta}}_w$, $h_{ij}^w = w_{ij}^{\mathrm{IPW}}\mathbf{W}_{ij}^\top\mathbf{H}_w\mathbf{W}_{ij}$ (require $h_{ij}^w < 1$), and $\mathbf{u}_{ij}^w = w_{ij}^{\mathrm{IPW}}\mathbf{W}_{ij}\hat e_{ij}^w$.
   - Pass $(\mathbf{H}_w, \mathbf{u}_{ij}^w, h_{ij}^w)$ into §2.1(2)–(3) for $K = 1$ / ratings, or aggregate $\mathbf{U}_{i,t}^w = \sum_{a=1}^K \mathbf{u}_{i,t,a}^w$ into §2.2 for $K \ge 2$ forced choice. Per `theory/spec.md` §2.1(4a), $\frac{n_S^2}{P_S}\mathbf{C}_{w,[-0]}$ (resp. $\frac{n_T^2}{P_T}\mathbf{C}_{w,\mathrm{cross},[-0]}$) is scale-invariant and requires no extra weight rescaling. Record `restriction_handler = "ipw_wls"`.
3. **Strictly prohibited attribute combinations (`profile_constraints` with $\pi(\mathbf{a}) = 0$ — Route R4b):**
   - Partition attributes into (i) **unrestricted attributes** mutually independent of all other attributes (estimated via standard R2/R3; `restriction_handler = "unrestricted_attr_in_restricted_study"`) and (ii) **restricted attributes** whose assignment distribution depends on one or more conditioning attributes with at least one zero-probability cell.
   - For each restricted attribute $\ell$ and non-baseline level $r$, identify the **common-support strata** $\mathcal{R}_0(\ell, r)$ of the conditioning attribute(s) where both level $r$ and baseline $0$ have strictly positive design probability and attribute $\ell$ is independently randomized within each stratum $s \in \mathcal{R}_0(\ell, r)$.
   - Assign target stratum weights $\omega_s > 0$ ($\sum_{s \in \mathcal{R}_0} \omega_s = 1$) matching the authors' headline AMCE weighting (documented design stratum shares $p_s / \sum_{s' \in \mathcal{R}_0} p_{s'}$, or empirical stratum shares $n_s / \sum_{s' \in \mathcal{R}_0} n_{s'}$ when design shares are unreported, verified against `repro_check.md`).
   - Within each stratum $s \in \mathcal{R}_0$, fit OLS on rounds with $S_{ij} = s$ (asserting full rank and $h_{ij}^{(s)} < 1$) to obtain $\hat\beta_k^{(s)}$, $\tilde u_{ij,k}^{(s)} = (\mathbf{H}^{(s)}\mathbf{u}_{ij}^{(s)})_k$, and $(\widehat{\mathbf{V}}_{\mathrm{HC2}}^{(s)})_{kk}$, then aggregate across strata:
     $$\hat\beta_k^{\mathrm{strat}} = \sum_{s \in \mathcal{R}_0} \omega_s \hat\beta_k^{(s)}, \qquad \tilde u_{ij,k}^{\mathrm{strat}} = \sum_{s \in \mathcal{R}_0} \omega_s\,\mathbb{I}(S_{ij} = s)\,\tilde u_{ij,k}^{(s)} \quad (\text{zero if } S_{ij} \notin \mathcal{R}_0).$$
   - **Single-profile / rating restricted conjoint ($K = 1$):** Compute $c_{i,k}^{\mathrm{strat}} = (\sum_{j=1}^{J_i}\tilde u_{ij,k}^{\mathrm{strat}})^2 - \sum_{j=1}^{J_i}(\tilde u_{ij,k}^{\mathrm{strat}})^2$, $\hat V_{\mathrm{HC2}, k}^{\mathrm{strat}} = \sum_{s \in \mathcal{R}_0}\omega_s^2(\widehat{\mathbf{V}}_{\mathrm{HC2}}^{(s)})_{kk}$, $C_k^{\mathrm{strat}} = \sum_{i=1}^N c_{i,k}^{\mathrm{strat}}$, $C_{\mathrm{sharp}, k}^{\mathrm{strat}} = \sum_{i: J_i \ge 2} c_{i,k}^{\mathrm{strat}} / (J_i - 1)$, $\hat\sigma_{\tau, k}^{2, \mathrm{strat}} = \frac{n_S^2}{P_S}C_k^{\mathrm{strat}}$, $\hat V_k^{\mathrm{strat}}(q)$, $\hat V_{\mathrm{sharp}, k}^{\mathrm{strat}}(q)$, and $T_k^{\mathrm{strat}}$.
   - **Forced-choice $K \ge 2$ restricted conjoint:** Combine §2.1(4b) and §2.2 by summing profile-level combined scores within each task: $\tilde U_{i,t,k}^{\mathrm{strat}} = \sum_{a=1}^K \tilde u_{i,t,a,k}^{\mathrm{strat}}$, computing task-clustered base variance $\hat V_{\mathrm{task}, k}^{\mathrm{strat}} = \frac{n_T}{n_T - 1}\sum_{i=1}^N\sum_{t=1}^{T_i}(\tilde U_{i,t,k}^{\mathrm{strat}})^2$, cross-task respondent scores $c_{i,k}^{\mathrm{strat, cross}} = (\sum_{t=1}^{T_i}\tilde U_{i,t,k}^{\mathrm{strat}})^2 - \sum_{t=1}^{T_i}(\tilde U_{i,t,k}^{\mathrm{strat}})^2$, $C_{\mathrm{cross}, k}^{\mathrm{strat}} = \sum_{i=1}^N c_{i,k}^{\mathrm{strat, cross}}$, $C_{\mathrm{cross, sharp}, k}^{\mathrm{strat}} = \sum_{i: T_i \ge 2} c_{i,k}^{\mathrm{strat, cross}} / (T_i - 1)$, and $\hat\sigma_{\tau, \mathrm{task}, k}^{2, \mathrm{strat}} = \frac{n_T^2}{P_T}C_{\mathrm{cross}, k}^{\mathrm{strat}}$.
   - **Support guardrail:** If $\mathcal{R}_0(\ell, r) = \emptyset$ or any stratum $s \in \mathcal{R}_0$ fails full rank or $h_{ij}^{(s)} < 1$, return `NaN` with `est_status = "restricted_support_insufficient"` rather than falling back to biased unweighted OLS. Record `restriction_handler = "stratum_combined"`.

---

### 2.5 Survey-Weighted Studies (`has_weights == True`, `theory/spec.md` §2.6)

For every study whose headline specification uses strictly positive respondent-level survey weights $w_i > 0$ (verified constant across all rounds $j$ of respondent $i$; if weights vary within respondent, verify whether they are profile IPW weights and route to R4a):
1. **Two-arm weighted designs:** Apply `theory/spec.md` §2.6 directly via `pkg/`:
   - Weighted point estimate $\hat\tau_w$, raw scores $u_{ij}^{\mathrm{raw}} = (D_{ij} - \bar D_w)\hat e_{ij}^w$, weighted scores $u_{ij}^w = w_i u_{ij}^{\mathrm{raw}}$, $c_i^{\mathrm{raw}}$, and $c_i^w = w_i^2 c_i^{\mathrm{raw}}$.
   - **Linear-weighted Hájek heterogeneity estimator (CRITICAL: linear $w_i$, NOT $w_i^2$):**
     $$\hat\sigma_{\tau, w}^2 = \frac{\sum_{i=1}^N w_i c_i^{\mathrm{raw}}}{\left(\sum_{i=1}^N w_i\right) J(J - 1)\bar D_w^2(1 - \bar D_w)^2} \quad \left(\text{or } \frac{W_{\mathrm{tot}}^2}{\sum_{i=1}^N w_i J_i(J_i - 1)}\sum_{i=1}^N w_i c_i^{\mathrm{raw, trans}} \text{ for unequal } J_i\right),$$
     with test statistic $T_w = \sqrt{N}\bar z^w / s_{z^w}$ where $z_i^w = w_i c_i^{\mathrm{raw}}$.
   - Weighted variance estimators at inclusion-probability vector $\boldsymbol{\pi}$:
     $$\hat V_w(\boldsymbol{\pi}) = \hat V_{\mathrm{HC2}, w} + \frac{\sum_{i=1}^N (1 - \pi_i) c_i^w}{(S_{DD}^w)^2}, \qquad \hat V_{\mathrm{sharp}, w}(\boldsymbol{\pi}) = \hat V_w(\boldsymbol{\pi}) - \max\!\left(\frac{\sum_{i: J_i \ge 2} \frac{\pi_i c_i^w}{J_i - 1}}{(S_{DD}^w)^2},\ 0\right).$$
2. **Multi-attribute and forced-choice weighted designs:**
   - Use WLS bread $\mathbf{H}_w = (\mathbf{W}^\top\mathrm{diag}(w_i)\mathbf{W})^{-1}$, raw scores $\mathbf{u}_{ij}^{\mathrm{raw}} = \mathbf{W}_{ij}\hat e_{ij}^w$, transformed raw scores $\tilde u_{ij, k}^{\mathrm{raw}} = (\mathbf{H}_w\mathbf{u}_{ij}^{\mathrm{raw}})_k$, and weighted transformed scores $\tilde u_{ij,k}^w = w_i \tilde u_{ij,k}^{\mathrm{raw}}$.
   - For $K = 1$ / rating designs, compute $c_{i,k}^{\mathrm{raw, trans}}$ from $\tilde u_{ij,k}^{\mathrm{raw}}$ and $c_{i,k}^{w, \mathrm{trans}} = w_i^2 c_{i,k}^{\mathrm{raw, trans}}$, with scale-invariant linear-weighted heterogeneity $\hat\sigma_{\tau, w, k}^2 = \frac{W_{\mathrm{tot}}^2}{\sum_i w_i J_i(J_i - 1)}\sum_{i=1}^N w_i c_{i,k}^{\mathrm{raw, trans}}$ (which reduces identically to §2.6 in two-arm mode and to §2.1 when $w_i \equiv 1$), test $T_{w, k}$ on $z_{i,k}^w = w_i c_{i,k}^{\mathrm{raw, trans}}$, and variance $\hat V_{w,k}(\boldsymbol{\pi}), \hat V_{\mathrm{sharp}, w, k}(\boldsymbol{\pi})$ from $c_{i,k}^{w,\mathrm{trans}}$.
   - For $K \ge 2$ forced-choice weighted designs, aggregate $\tilde U_{i,t,k}^{\mathrm{raw}} = \sum_{a=1}^K \tilde u_{i,t,a,k}^{\mathrm{raw}}$ and $\tilde U_{i,t,k}^w = w_i \tilde U_{i,t,k}^{\mathrm{raw}}$ at the task level, with $W_T = \sum_{i=1}^N w_i T_i$, $P_{T,w} = \sum_{i=1}^N w_i T_i(T_i - 1)$, task-clustered base variance $\hat V_{\mathrm{task}, w, k} = \frac{n_T}{n_T - 1}\sum_{i,t}(\tilde U_{i,t,k}^w)^2$, linear-weighted $\hat\sigma_{\tau, \mathrm{task}, w, k}^2 = \frac{W_T^2}{P_{T,w}}\sum_{i=1}^N w_i c_{i,k}^{\mathrm{raw, cross}}$, and task-scaled sharpening dividing by $T_i - 1$.
3. **Mapping $q$ to $\boldsymbol{\pi}$:** Unless explicit respondent-level inclusion probabilities $\pi_i \in (0, 1]$ are archived in the replication data, evaluate uniform $\pi_i \equiv q$ across the three pre-registered targets ($q = 0$, $q = q_{\mathrm{doc}}$, $q = 1$). When respondent-level $\pi_i$ are documented, evaluate $\hat V_w(\boldsymbol{\pi})$ and $\hat V_{\mathrm{sharp}, w}(\boldsymbol{\pi})$ using the exact $\pi_i$ vector as the documented-$q$ specification (and uniform $q \in \{0, 1\}$ for the PATE/SATE endpoints).

---

## 3. Standard Error Comparisons Across $q = 0$, Documented $q$, and $q = 1$

### 3.1 Target-Population Evaluation Grid
For every estimable `(study_id, attribute, level)` row, compute and record standard errors at three target-population anchors:

1. **PATE Endpoint ($q = 0$):**
   - $\mathrm{SE}_{\mathrm{C2}}(0) = \sqrt{\hat V(0)}$ (note: $\hat V_{\mathrm{sharp}}(0) \equiv \hat V(0)$ identically).
   - Reference conventional estimators: $\mathrm{SE}_{\mathrm{CR0}} = \sqrt{\hat V_{\mathrm{CR0}}}$ (unadjusted respondent-clustered), $\mathrm{SE}_{\mathrm{base}}$ ($\sqrt{\hat V_{\mathrm{HC2}}}$ for $K = 1$ / rating designs; $\sqrt{\hat V_{\mathrm{task}}}$ for $K \ge 2$ forced-choice designs), and authors' original reproduced SE (`se_orig`, from `repro_check.md`).
2. **Documented Empirical Sampled Share ($q = q_{\mathrm{doc}} = N/M$, from `data/registry.csv`):**
   - **Tier 1 (`author_exact_frame`) and Tier 2 (`external_official`) finite-population studies:** $q_{\mathrm{doc}} = N / M \in (0, 1]$. Compute both $\mathrm{SE}_{\mathrm{C2}}(q_{\mathrm{doc}}) = \sqrt{\hat V(q_{\mathrm{doc}})}$ and $\mathrm{SE}_{\mathrm{C3}}(q_{\mathrm{doc}}) = \sqrt{\hat V_{\mathrm{sharp}}(q_{\mathrm{doc}})}$ (plus $\mathrm{SE}_{\mathrm{lin}}(q_{\mathrm{doc}})$ diagnostic).
   - **Tier 3b (`general_pop_asymptotic`) studies:** $q_{\mathrm{doc}} = 0.0$ (PATE endpoint; $\mathrm{SE}_{\mathrm{C2}}(q_{\mathrm{doc}}) = \mathrm{SE}_{\mathrm{C3}}(q_{\mathrm{doc}}) = \mathrm{SE}_{\mathrm{C2}}(0)$).
   - **Tier 3a (`elite_undocumented_M`) studies:** $q_{\mathrm{doc}} = \mathrm{NA}$; leave documented-$q$ SE columns `NA` (never impute $M$), evaluate $q = 0$ and $q = 1$, and report the **exact significance-flip threshold $q^* \in (0, 1)$** whenever significance differs between $q = 0$ and $q = 1$ (defined below).
3. **SATE Endpoint ($q = 1$):**
   - **C2 SATE SE:** $\mathrm{SE}_{\mathrm{C2}}(1) = \sqrt{\hat V(1)}$ ($= \mathrm{SE}_{\mathrm{HC2}}$ for independent rounds; $= \mathrm{SE}_{\mathrm{task}}$ for forced choice).
   - **C3 Sharper SATE SE:** $\mathrm{SE}_{\mathrm{C3}}(1) = \sqrt{\hat V_{\mathrm{sharp}}(1)}$.
   - **Untruncated C3 diagnostic:** $\mathrm{SE}_{\mathrm{lin}}(1) = \sqrt{\hat V_{\mathrm{lin}}(1)}$.

### 3.2 Pre-Registered SE Ratios and Precision Metrics
Compute per contrast:
- **Design-consistent clustered-over-robust ratio:**
  $$R_{\mathrm{CR/base}} = \frac{\mathrm{SE}_{\mathrm{CR0}}}{\mathrm{SE}_{\mathrm{base}}}, \qquad R_{\mathrm{PATE/SATE}}^{\mathrm{C2}} = \frac{\mathrm{SE}_{\mathrm{C2}}(0)}{\mathrm{SE}_{\mathrm{C2}}(1)}, \qquad R_{\mathrm{PATE/SATE}}^{\mathrm{C3}} = \frac{\mathrm{SE}_{\mathrm{C2}}(0)}{\mathrm{SE}_{\mathrm{C3}}(1)}.$$
  *(Here $\mathrm{SE}_{\mathrm{base}} = \mathrm{SE}_{\mathrm{HC2}}$ for single-profile/rating designs and $\mathrm{SE}_{\mathrm{task}}$ for $K \ge 2$ forced-choice designs. For $K \ge 2$ forced-choice designs, also record the distorted naive ratio $R_{\mathrm{CR/HC2, naive}} = \mathrm{SE}_{\mathrm{CR0, resp}} / \mathrm{SE}_{\mathrm{HC2, naive}}$ separately in diagnostic columns.)*
- **C3 sharpening gain at SATE ($q = 1$):** $R_{\mathrm{C3/C2}}(1) = \mathrm{SE}_{\mathrm{C3}}(1) / \mathrm{SE}_{\mathrm{C2}}(1) \in (0, 1]$ and percentage CI width reduction $100 \times (1 - R_{\mathrm{C3/C2}}(1))$.
- **Documented-$q$ adjustment relative to conventional clustering (finite-population Tier 1–2 stratum):**
  $$R_{\mathrm{C2}(q_{\mathrm{doc}})/\mathrm{CR0}} = \frac{\mathrm{SE}_{\mathrm{C2}}(q_{\mathrm{doc}})}{\mathrm{SE}_{\mathrm{CR0}}}, \qquad R_{\mathrm{C3}(q_{\mathrm{doc}})/\mathrm{CR0}} = \frac{\mathrm{SE}_{\mathrm{C3}}(q_{\mathrm{doc}})}{\mathrm{SE}_{\mathrm{CR0}}}.$$
- **Exact significance-flip threshold $q^* \in (0, 1)$:** Whenever $S_{\mathrm{C2}(0)} \neq S_{\mathrm{C2}(1)}$ (or $S_{\mathrm{C2}(0)} \neq S_{\mathrm{C3}(1)}$), solve analytically for the unique $q^* \in (0, 1)$ at which $|\hat\tau| / \mathrm{SE}(q^*) = c_{\alpha/2}$:
  $$q_{\mathrm{C2}}^* = 1 - \frac{(\hat\tau / c_{\alpha/2})^2 - \hat V_{\mathrm{base}}}{C}, \qquad q_{\mathrm{C3}}^* = \frac{\hat V_{\mathrm{base}} + C - (\hat\tau / c_{\alpha/2})^2}{C + \max(C_{\mathrm{sharp}}, 0)}$$
  (using $C_{\mathrm{cross}}$ and $C_{\mathrm{cross, sharp}}$ for forced choice). Record `NA` when no flip occurs on $[0, 1]$.

### 3.3 Significance-Flip Definitions and Thresholds
Let $c_{\alpha/2} = z_{1 - \alpha/2}$ for $N > 100$ and $t_{N-1, 1 - \alpha/2}$ for $N \le 100$. Primary threshold is **two-sided $\alpha = 0.05$** (secondary robustness thresholds: $\alpha = 0.01$ and $\alpha = 0.10$). For each variance estimator $m$, define statistical significance indicator $S_m = \mathbb{I}(|\hat\tau| / \mathrm{SE}_m > c_{\alpha/2})$.

Record five mutually transparent flip indicators (and decompose every flip by direction: `gain_sig` vs. `lose_sig`):
1. **`flip_q0_vs_q1_c2`:** $S_{\mathrm{C2}(0)} \neq S_{\mathrm{C2}(1)}$ (PATE vs. C2 SATE).
2. **`flip_q0_vs_q1_c3`:** $S_{\mathrm{C2}(0)} \neq S_{\mathrm{C3}(1)}$ (PATE vs. C3 sharper SATE).
3. **`flip_q1_c2_vs_c3`:** $S_{\mathrm{C2}(1)} \neq S_{\mathrm{C3}(1)}$ (pure C3 sharpening gain over Neyman/HC2/task-clustered at $q = 1$).
4. **`flip_q0_vs_qdoc_c2` and `flip_q0_vs_qdoc_c3`:** $S_{\mathrm{C2}(0)} \neq S_{\mathrm{C2}(q_{\mathrm{doc}})}$ and $S_{\mathrm{C2}(0)} \neq S_{\mathrm{C3}(q_{\mathrm{doc}})}$ (impact of using documented empirical $q = N/M$ instead of default PATE clustering, evaluated on Tier 1–2 finite-population studies and overall across non-missing $q_{\mathrm{doc}}$).
5. **`flip_orig_vs_qdoc_c3`:** $S_{\mathrm{orig}} \neq S_{\mathrm{C3}(q_{\mathrm{doc}})}$ (and vs. $S_{\mathrm{C2}(q_{\mathrm{doc}})}$), measuring how often published significance conclusions change when replacing the authors' reported SE (`orig_se_type`) with the target-appropriate finite-population/PATE estimator.

### 3.4 Heterogeneity Magnitude and Corpus Summary Metrics
- **Signed variance estimate:** $\hat\sigma_\tau^2$ (always report exact fraction with $\hat\sigma_\tau^2 < 0$, without censoring or suppressing negative draws).
- **SD-scale heterogeneity and CI:** $\hat\sigma_\tau = \sqrt{\max(\hat\sigma_\tau^2, 0)}$, with two-sided 95% variance CI $[L, U]$ ($\hat\sigma_\tau^2 \pm c_{0.025}\mathrm{SE}(\hat\sigma_\tau^2)$, using $\mathrm{SE}_{\mathrm{IF}}$ in R1 and $\mathrm{SE}_{\mathrm{naive}}$ in R2–R5) and SD-scale CI $[\sqrt{\max(L, 0)}, \sqrt{\max(U, 0)}]$ (`theory/spec.md` §1.4(3)).
- **Relative heterogeneity ($\hat\sigma_\tau / |\hat\tau|$) and scale-free metrics:**
  1. Unfiltered distribution of $\hat\sigma_\tau / |\hat\tau|$ across all contrasts with $|\hat\tau| > 0$ (`NaN` if $\hat\tau = 0$): median, IQR, P10, P90, and share with $\hat\sigma_\tau > |\hat\tau|$.
  2. Conditioned distribution restricted to contrasts with non-trivial average effects ($|\hat\tau| > c_{0.025}\,\mathrm{SE}_{\mathrm{C2}}(0)$, i.e., 95% significant at $q = 0$, and separately $|\hat\tau| \ge 0.01 \cdot \mathrm{SD}(Y)$), preventing near-zero denominators from inflating summary ratios.
  3. Outcome-SD standardized heterogeneity $\hat\sigma_\tau / \mathrm{SD}(Y)$, always finite and comparable across binary choices and multi-point rating scales.
- **Reporting levels and stratifications:**
  - Report **both** contrast-level distributions (median, IQR, mean, SD, P10, P90) and study-level distributions (equal weight per study; share of studies with $\ge 1$ flip / $\ge 1$ FDR-significant contrast).
  - Stratify all headline tables by:
    1. `design_family`: `conjoint` vs. `non_conjoint_rm`.
    2. `design_subtype`: `conjoint_forced_choice`, `conjoint_rating`, `repeated_vignette`, `multi_round_factorial`, `multi_round_task_game`.
    3. `population_type` and `m_source_tier`: finite-population (Tier 1 + Tier 2, and Tier 1 alone) vs. `general_pop_asymptotic` vs. `elite_undocumented_M`.
    4. Empirical design size / power quartiles (mapping each study's $(N, J)$ or $(N, T)$ onto A3's realistic-region power map).

---

## 4. Within-Study False Discovery Rate (BH-FDR) for Claim C4

### 4.1 Test Family and Primary Procedure
- **Test family:** Within each study $s$, the multiple-testing family comprises all $m_s$ estimable non-baseline attribute-level heterogeneity tests (all rows of study $s$ with finite `p_val_c4`; log exact $m_s$).
- **Primary raw $p$-value:**
  - Route R1 (two-arm single-attribute): influence-function one-sided upper-tail $p_{\mathrm{val, IF}} = 1 - \Phi(T_{\mathrm{IF}})$ (or $1 - F_{t_{N-1}}(T_{\mathrm{IF}})$ if $N \le 100$).
  - Routes R2–R5 (multi-attribute / forced-choice / restricted / weighted): coordinate one-sided upper-tail $p_{\mathrm{val}, k}$ (resp. $p_{\mathrm{val, cross}, k}$, $p_{\mathrm{val}, w, k}$), using $t_{N-1}$ when $N \le 100$.
- **Within-study Benjamini–Hochberg (BH) step-up adjustment:**
  Sort the $m_s$ raw $p$-values within study $s$ as $p_{(1)} \le p_{(2)} \le \dots \le p_{(m_s)}$ and compute BH-adjusted $q$-values:
  $$q_{(r)}^{\mathrm{BH}} = \min\!\left(1,\ \min_{r' \in \{r, \dots, m_s\}} \frac{m_s}{r'}\,p_{(r')}\right), \qquad r = 1, \dots, m_s.$$
  (When $m_s = 1$, $q_{(1)}^{\mathrm{BH}} = p_{(1)}$ identically.)
- **Primary discovery threshold:** Declare persistent heterogeneity detected iff **$q^{\mathrm{BH}} \le 0.05$** (secondary reporting at $q^{\mathrm{BH}} \le 0.10$ and $q^{\mathrm{BH}} \le 0.01$, plus raw unadjusted $p < 0.05$).

### 4.2 Secondary Multiple-Testing Controls and Power-Aware Context
1. **Within-study Benjamini–Yekutieli (BY) FDR ($q^{\mathrm{BY}} \le 0.05$):** Because dummy indicators for levels of the same multi-level attribute share a baseline and are negatively correlated, compute BY-adjusted $q$-values (multiplying by harmonic factor $H_{m_s} = \sum_{r=1}^{m_s} 1/r$) as a dependence-robust sensitivity check.
2. **Corpus-wide BH-FDR ($q_{\mathrm{corpus}}^{\mathrm{BH}} \le 0.05$):** Apply BH across all $\sum_s m_s$ estimable contrasts pooled across the full corpus.
3. **Power-aware interpretation (MDES benchmark):** For each contrast, compute the analytic 80%-power Minimum Detectable Effect Size ($\mathrm{MDES}_{\sigma_\tau, 80\%}$) under the study's empirical $(N, J\text{ or }T, \hat{\mathrm{SE}}(\hat\sigma_\tau^2))$ at both raw $\alpha = 0.05$ and BH-adjusted effective threshold $\alpha / m_s$:
   $$\mathrm{MDES}_{\sigma_\tau, 80\%}(\alpha') = \sqrt{\big(z_{1 - \alpha'} + z_{0.80}\big)\,\mathrm{SE}(\hat\sigma_\tau^2)},$$
   and classify each study against A3's power map (well-powered vs. underpowered for $\sigma_\tau = 0.25\,\mathrm{SD}(\hat e)$ and $\sigma_\tau = 0.50\,\mathrm{SD}(\hat e)$) so non-detections in small-$N$ or small-$T$ designs are not misread as evidence of homogeneous effects.

---

## 5. Mixed-Effects Random-Slopes Benchmark (R `lme4`)

Per `status/pi_decisions.md` (Decision #4), every contrast in the audit is benchmarked against a parametric **linear mixed-effects model with by-respondent random slopes** fit via `lme4::lmer` in the pre-installed R 4.2 environment (`set.seed(20261207)`).

### 5.1 Design-Aligned Model Specification (Estimand-Matched to $\sigma_{\tau, k}^2$)
To ensure the random-slope variance targets the exact same baseline-vs-level contrast $\mathrm{Var}(\tau_{i, \ell, r})$ estimated by C4—while keeping the random-effects covariance matrix tractable and avoiding the non-convergence of fitting $25+$ simultaneous correlated random slopes in multi-attribute conjoints—fit **one mixed model per `(study_id, attribute)`** (with all other randomized attributes entering as fixed effects):

1. **Single-Profile, Repeated-Vignette, and Rating Designs ($K = 1$, or non-zero-sum rating conjoints):**
   For focal attribute $\ell$ with $m_\ell - 1$ non-baseline dummy indicators $\mathbf{X}_{ij, (\ell)}$ (omitting baseline level $0$):
   ```r
   fit_reml <- lme4::lmer(
     outcome ~ <all_attr_dummies> [+ sample_stratum] + (1 + <focal_attr_dummies> | respondent),
     data = df,
     REML = TRUE,
     weights = weight, # included iff has_weights == TRUE (or profile_ipw for R4a)
     control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))
   )
   ```
   Extract the REML random-slope standard deviation $\hat\sigma_{\tau, \mathrm{REML}, k}$ and variance $\hat\sigma_{\tau, \mathrm{REML}, k}^2$ directly for each non-baseline level $k = (\ell, r)$ of attribute $\ell$.

2. **Forced-Choice Paired-Profile Conjoints ($K = 2$, independent profile assignment without per-attribute `no_tie_profiles`):**
   Because $Y_{i,t,1} + Y_{i,t,2} = 1$ induces mechanical within-task residual correlation $-1$ and degenerate zero respondent intercepts on stacked profile rows, fit the **task-level difference specification** (one independent row per respondent-task $t = 1, \dots, T_i$) as the **primary** `lme4` benchmark:
   - Outcome: $Y_{i,t,1} \in \{0, 1\}$ (choice of profile 1 in task $t$).
   - Regressors: within-task attribute-dummy differences $\Delta \mathbf{X}_{i,t} = \mathbf{X}_{i,t,1} - \mathbf{X}_{i,t,2} \in \{-1, 0, +1\}^{K_X}$. Under independent profile assignment, the slope on $\Delta X_{i,t,\ell,r}$ equals the exact AMCE $\tau_{i, \ell, r}$ on the same scale as $\hat\sigma_{\tau, \mathrm{task}, k}^2$, while the random intercept captures respondent left/right position bias.
   - Model:
     ```r
     fit_reml_fc <- lme4::lmer(
       outcome_p1 ~ <delta_all_attr_dummies> [+ sample_stratum] + (1 + <delta_focal_attr_dummies> | respondent),
       data = df_tasks,
       REML = TRUE,
       weights = weight, # if respondent-weighted
       control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))
     )
     ```
   - Additionally fit the **stacked-profile `lme4` model** (as used in applied psychology/political science practice, Barr et al. 2013) on all $2 n_T$ rows and record its estimates in `lme4_stacked_*` diagnostic columns.

3. **Forced-Choice Conjoints with $K \ge 3$ Profiles or Per-Attribute `no_tie_profiles`:**
   - For $K = 2$ with per-attribute `no_tie_profiles` (where $A_{i,t,1}^{(\ell)} \neq A_{i,t,2}^{(\ell)}$ implies the AMCE equals $\frac{m_\ell}{m_\ell - 1}$ times the raw profile-difference coefficient), fit the task-level difference model and scale $\hat\sigma_{\tau, \mathrm{REML}, k}$ by $\frac{m_\ell}{m_\ell - 1}$ (recording both raw and scaled values) alongside the stacked-profile model.
   - For $K \ge 3$ forced-choice tasks, fit the stacked-profile `lme4` model (recording `lme4_model_type = "stacked_k_ge_3"` and noting the within-task zero-sum caveat).

4. **Restricted Conjoints (`profile_constraints` / Route R4b):**
   - For each restricted attribute $\ell$ level $r$, restrict `df` to the common-support strata $S_{ij} \in \mathcal{R}_0(\ell, r)$ and include conditioning-stratum fixed effects alongside `<other_attr_dummies>`, matching the common-support population of C4.

### 5.2 Deterministic Convergence, Singularity, and Fallback Protocol
- **High-dimensional attributes ($m_\ell > 6$) or convergence failure:** If an attribute has $m_\ell > 6$ levels (requiring $\ge 28$ variance-covariance parameters in one block) OR `fit_reml` returns a convergence warning with `bobyqa`, automatically fall back in fixed order:
  1. **Fallback 1 (`pairwise_subset`):** For each level $r$ of attribute $\ell$, subset to rounds with $A_{ij}^{(\ell)} \in \{0, r\}$ (for $K = 1$; or for $K = 2$ forced choice, use `outcome_p1` on the full task table with uncorrelated random slopes `(1 | respondent) + (0 + delta_X_k | respondent)` plus fixed effects for all other levels/attributes) so the random-effects block is at most $2 \times 2$, strictly preserving baseline level $0$ as the reference.
  2. **Fallback 2 (`optimizer_retry`):** Retry with `Nelder_Mead`, then `nloptwrap` (`maxfun = 200000`).
  3. **Failure handling:** If all pre-registered optimizers fail to converge, record `lme4_status = "convergence_failed"` and `NA` (never drop random slopes or manually tweak controls).
- **Boundary / singular fits (`lme4::isSingular(fit, tol = 1e-4)`):** Retain ALL converged singular fits with `lme4_is_singular = TRUE` and $\hat\sigma_{\tau, \mathrm{REML}, k} = 0.0$ (boundary zero). Dropping singular fits would severely bias the benchmark upward under small or null heterogeneity.

### 5.3 Mixed-Model Heterogeneity Test (LRT) and C4 Benchmark Comparison Metrics
- **Level-specific parametric LRT (`p_val_lme4_lrt`):** For each non-baseline contrast $k = (\ell, r)$, fit two ML (`REML = FALSE`) models on the exact baseline-vs-level comparison (or task-difference table for $K = 2$):
  - Null model $M_0$: `(1 | respondent)` (random intercept only).
  - Alternative model $M_1$: `(1 | respondent) + (0 + X_k | respondent)` (uncorrelated random slope for contrast $k$, isolating the 1-parameter boundary test $H_0: \sigma_{\tau, k}^2 = 0$).
  - Compute $\Lambda_k = 2(\ell(M_1) - \ell(M_0)) \ge 0$ and exact 50:50 boundary-mixture $p$-value (Self & Liang 1987; Crainiceanu & Ruppert 2004):
    $$p_{\mathrm{val, lme4}, k} = \begin{cases} 1.0 & \text{if } \Lambda_k \le 0, \\ \frac{1}{2}\big(1 - F_{\chi^2_1}(\Lambda_k)\big) & \text{if } \Lambda_k > 0. \end{cases}$$
  - Apply identical within-study BH-FDR ($q_{\mathrm{lme4}}^{\mathrm{BH}} \le 0.05$) to `p_val_lme4_lrt` for apples-to-apples discovery comparison against C4.
- **Pre-registered C4 vs. `lme4` comparison metrics (reported overall and by `design_family` / `outcome_type`):**
  1. Pearson $r$ and Spearman $\rho$ between $\hat\sigma_{\tau, \mathrm{C4}}$ and $\hat\sigma_{\tau, \mathrm{REML}}$, and between signed $\hat\sigma_{\tau, \mathrm{C4}}^2$ and $\hat\sigma_{\tau, \mathrm{REML}}^2$ (overall, and restricted to non-boundary pairs with $\hat\sigma_{\tau, \mathrm{C4}}^2 > 0$ and $\hat\sigma_{\tau, \mathrm{REML}}^2 > 0$).
  2. Median signed difference ($\hat\sigma_{\tau, \mathrm{C4}} - \hat\sigma_{\tau, \mathrm{REML}}$), median absolute difference, RMSE, and OLS calibration slope of $\hat\sigma_{\tau, \mathrm{C4}}^2$ on $\hat\sigma_{\tau, \mathrm{REML}}^2$.
  3. $2 \times 2$ detection concordance table (C4 BH-FDR vs. `lme4` LRT BH-FDR, and raw $p < 0.05$), Cohen's $\kappa$, and McNemar's exact test.
  4. Operational reliability: convergence rate, singular-fit rate (`lme4_is_singular`), and wall-clock runtime ratio (`lme4` vs. closed-form `pkg/`).

---

## 6. Comparison with Original Authors' Reported Subgroup Heterogeneity

Following `roles/A5_audit.md` Task 6 and `data/inclusion_protocol.md` §9.1–§9.2, evaluate how moderator-free C4 heterogeneity compares against original authors' subgroup analyses on two pre-registered tracks:

### 6.1 Track 1 — Corpus-Wide Structured Concordance (All Included Studies)
Using `orig_subgroup_het_reported`, `orig_subgroup_het_summary` (`data/registry.csv`), and the structured subgroup table in each study's `data/<study_id>/repro_check.md`, classify every `(study_id, attribute, level)` contrast (and roll up to the `(study_id, attribute)` and `study_id` levels) into three mutually exclusive published-heterogeneity categories prior to viewing C4 $p$-values:
- **`orig_het_detected`:** Original authors tested at least one respondent-level subgroup moderator on this attribute/contrast and reported statistically significant subgroup heterogeneity ($p < 0.05$ or authors' explicit significance claim).
- **`orig_het_null`:** Original authors explicitly tested subgroup moderation on this attribute/contrast and reported null/non-significant subgroup differences.
- **`orig_het_not_tested`:** Original authors either did not report subgroup heterogeneity tests (`orig_subgroup_het_reported == False`) or did not test moderators on this attribute.

Compute the $3 \times 2$ cross-tabulation against C4 detection ($q^{\mathrm{BH}} \le 0.05$ vs. $> 0.05$) and report:
1. **Unmodeled / "Hidden" Heterogeneity Rate:** Share of `orig_het_null` and `orig_het_not_tested` contrasts (and studies) where C4 detects statistically significant persistent heterogeneity ($q^{\mathrm{BH}} \le 0.05$), showing heterogeneity missed by tested moderators or omitted from subgroup checks.
2. **Moderator-Confirmed Concordance Rate:** Share of `orig_het_detected` contrasts also detected by C4, stratified by C4 power tier ($\mathrm{MDES}_{\sigma_\tau, 80\%}$) to separate well-powered concordance from underpowered C4 non-detections.

### 6.2 Track 2 — Quantitative Moderator Variance-Explained Decomposition (Studies with Preserved `mod_<name>` Columns)
Whenever clean, non-PII respondent-level moderator column(s) `mod_<name>` are preserved in `data/<study_id>/harmonized.parquet` (`inclusion_protocol.md` §9.1):
1. **Reproduce original subgroup interaction test:** Fit the interacted linear model of `outcome` on attribute dummies $\times$ authors' primary moderator(s) `mod_<name>` with respondent-clustered SEs to obtain the exact subgroup-interaction Wald/F-test $p$-value (`orig_mod_repro_p`).
2. **Lin-interacted residual heterogeneity (`theory/spec.md` §2.4(1)):** Center the respondent-level moderator indicators $\tilde{\mathbf{Z}}_i = \mathbf{Z}_i - \bar{\mathbf{Z}}$ and include $\tilde{\mathbf{Z}}_i$ plus $X_{ij,k} \tilde{\mathbf{Z}}_i$ in the `pkg/` regression (respecting forced-choice cross-task aggregation for $K \ge 2$ and weights for R5) to estimate the **residual (unexplained) cross-round effect variance** $\hat\sigma_{\tau \mid Z, k}^2$ and residual test $p_{\mathrm{val} \mid Z, k}$.
3. **Share of persistent heterogeneity explained by authors' moderators:** For every contrast with $\hat\sigma_{\tau, k}^2 > 0$ (and highlighted among C4 BH-significant contrasts), compute:
   $$\widehat{R}^2_{\mathrm{het}, k} = 1 - \frac{\max(\hat\sigma_{\tau \mid Z, k}^2, 0)}{\hat\sigma_{\tau, k}^2} \in [0, 1]$$
   (recording raw signed $\hat\sigma_{\tau, k}^2 - \hat\sigma_{\tau \mid Z, k}^2$ alongside truncated $\widehat{R}^2_{\mathrm{het}, k}$ so negative noise is never hidden). This directly quantifies how much persistent effect heterogeneity remains *unexplained* even after conditioning on the authors' chosen subgroup moderators.

---

## 7. Pre-Registered Sensitivity Checks and Escalation Criteria

Every sensitivity check below is executed programmatically in Phase 3 and summarized in `audit/sensitivity_summary.csv` and `audit/summary.md`:

| ID | Sensitivity Check | Scope | Exact Comparison & Diagnostic |
| :--- | :--- | :--- | :--- |
| **S1** | **Leave-One-Study-Out (LOSO) & Top-2-Study Influence** | Full corpus | Drop each `study_id` one at a time, and drop the 2 studies with the largest `n_nonbaseline_levels` simultaneously; recompute median $R_{\mathrm{PATE/SATE}}^{\mathrm{C2}}$, $R_{\mathrm{PATE/SATE}}^{\mathrm{C3}}$, 95% significance-flip share ($q=0$ vs. $q=1$), BH-FDR C4 discovery rate, median $\hat\sigma_\tau / |\hat\tau|$, and C4–`lme4` Spearman $\rho$. |
| **S2a** | **Forced-Choice Cross-Task vs. Naive Profile-Level $C$** | All $K \ge 2$ forced-choice studies | Compare primary cross-task estimators ($\mathbf{C}_{\mathrm{cross}}, \hat V_{\mathrm{task}}, \hat V_{\mathrm{FC}}(q), \hat V_{\mathrm{FC, sharp}}(q), \hat\sigma_{\tau,\mathrm{task}}^2, T_{\mathrm{cross}}$) against naive profile-level ($C_{\mathrm{naive}}, \hat V_{\mathrm{HC2}}, \hat\sigma_{\tau,\mathrm{naive}}^2, T_{\mathrm{naive}}$). Report distortion in median $C$, SE ratios, significance flips, and FDR discoveries. |
| **S2b** | **Paired Rating Cross-Task Anchoring Check & `no_tie_profiles` Split** | Paired rating ($K \ge 2$ non-zero-sum) & `no_tie_profiles` forced-choice studies | Re-estimate paired rating studies under task-aggregated cross-task mode (§2.2) vs. primary profile-round mode (§2.1); compare `no_tie_profiles` vs. unrestricted forced-choice studies. |
| **S3a** | **First-Order Interactive Carryover Diagnostic (`theory/spec.md` §3)** | Ordered studies with $J \ge 4$ ($K=1$) or $T \ge 4$ ($K \ge 2$) | Run lag-stratified diagnostic (`drop_round1=True`, using `task_order` if distinct): compute $\hat\sigma_{\tau,\mathrm{adj}}^2$, $\hat\sigma_{\tau,\mathrm{nonadj}}^2$, $T_{\mathrm{carry}}$, two-sided $p_{\mathrm{val, carry}}$, and within-study BH-FDR. Compare primary $\hat\sigma_\tau^2$ vs. carryover-immune $\hat\sigma_{\tau,\mathrm{nonadj}}^2$ (extending to task lags $|t-t'|=1$ vs. $\ge 2$ for forced choice). |
| **S3b** | **Round / Fatigue Effects (`theory/spec.md` §2.3)** | Balanced ordered studies ($J \ge 2$ or $T \ge 2$) | Compare pooled OLS $\hat\sigma_\tau^2$ against Round Fixed Effects (RFE, $\hat\sigma_{\tau,\mathrm{RFE}}^2$) and Round-by-Treatment interactions (RT, $\hat\sigma_{\tau,\mathrm{dem}}^2$) to detect additive fatigue ($\lambda_j$) or round-varying effect drift ($\delta_j$). |
| **S4** | **Finite-Population Provenance Tier Sensitivity** | Finite-population stratum | Compare documented-$q$ SE reductions and significance flips strictly within Tier 1 (`author_exact_frame`) vs. combined Tier 1 + Tier 2 (`external_official`). |
| **S5** | **Restricted-Conjoint Handling Sensitivity** | Studies with `profile_constraints` or `non_uniform_probs` | Compare primary IPW-WLS / stratum-conditional combined-score estimates (§2.1(4)) vs. naive unweighted OLS, and recompute corpus summaries excluding restricted studies. |
| **S6** | **Survey-Weighting Sensitivity** | All `has_weights == True` studies | Compare primary linear-weighted Hájek (§2.6) vs. unweighted estimates, and verify divergence against biased naive $w_i^2$ weighting. |
| **S7** | **Alternative Thresholds, Estimators, Small-$N$ CR2, Unequal $J_i$, and Secondary Outcomes** | Full corpus / applicable subsets | (i) Untruncated $\hat V_{\mathrm{lin}}(q)$ vs. $\hat V_{\mathrm{sharp}}(q)$; (ii) small-$N$ CR2 (§2.5) on $N \le 100$ (and two-arm corpus); (iii) $\alpha \in \{0.01, 0.10\}$ significance flips; (iv) BY within-study and BH corpus-wide FDR + $q_{\mathrm{FDR}} \in \{0.01, 0.10\}$; (v) complete-case balanced $J_i = J_{\max}$ subset on `unequal_j == True` studies; (vi) `outcome_secondary` (rating vs. forced choice on identical profiles when present). |

### 7.1 Mandatory Escalation Triggers (Stop & Report to A0/PI)
Per `roles/A5_audit.md` and `research_schema.md`, A5 MUST escalate immediately to A0/PI during Phase 3 if any of the following occurs:
1. **Single- or Two-Study Fragility (S1):** Dropping any 1 or 2 studies shifts the corpus 95% significance-flip share ($q = 0$ vs. $q = 1$) by $\ge 5$ percentage points, shifts the corpus BH-FDR heterogeneity discovery rate by $\ge 10$ percentage points (or reduces total studies with $\ge 1$ BH-FDR discovery to $< 2$), or changes the implied Gate 3 format tier.
2. **Material Forced-Choice Sensitivity (S2a):** Applying the cross-task forced-choice correction (§2.2) vs. naive profile-level $C$ reverses the qualitative direction/conclusion of the corpus (e.g., flips the sign of median $C$ across forced-choice studies, shifts forced-choice BH-FDR discovery rate by $\ge 10$ percentage points, or shifts forced-choice significance flips by $\ge 5$ percentage points), OR corpus-level conclusions diverge qualitatively between forced-choice conjoints and non-forced-choice designs.
3. **Widespread Carryover Violation (S3a):** More than 25% of eligible studies exhibit BH-FDR-significant interactive carryover ($q_{\mathrm{carry}}^{\mathrm{BH}} \le 0.05$) AND replacing $\hat\sigma_\tau^2$ with $\hat\sigma_{\tau, \mathrm{nonadj}}^2$ alters the headline C4 discovery rate by $\ge 10$ percentage points.
4. **Package / Reproduction Failure:** Any frozen study fails the $|\hat\tau_{\mathrm{pkg}} - \hat\tau_{\mathrm{repro}}| \le 10^{-6}$ parity gate or requires an estimator combination absent from `pkg/`.

---

## 8. Pre-Specified Phase 3 Deliverable Schemas and Traceability Rules

### 8.1 Master Contrast-Level Results Table (`audit/results.parquet` and `audit/results.csv`)
One row per `(study_id, attribute, level)`. Every numeric claim in `audit/summary.md` MUST be programmatically generated from `audit/results.parquet` (and companion summary CSVs below) with zero hardcoded literals.

| Column Group | Exact Columns |
| :--- | :--- |
| **Identifiers & Metadata** | `study_id`, `citation_short`, `journal`, `year`, `design_family`, `design_subtype`, `outcome_type`, `population_type`, `m_source_tier`, `attribute`, `level`, `baseline_level`, `est_route`, `restriction_handler`, `has_no_tie_profiles`, `has_weights`, `unequal_j`, `est_status` |
| **Design Dimensions & $q$** | `n_respondents`, `n_tasks_nominal`, `profiles_per_task`, `j_rounds_nominal`, `j_rounds_median`, `n_obs`, `n_effective_pairs` ($P_S$ or $P_T$), `m_population_size`, `q_documented`, `outcome_sd`, `crit_dist` (`normal` / `t_{N-1}`), `crit_val_05` |
| **Point Estimate & Variance Components** | `tau_hat`, `tau_hat_repro_diff`, `V_hc0`, `V_base` ($\hat V_{\mathrm{HC2}}$ or $\hat V_{\mathrm{task}}$), `V_cr0`, `C_gap`, `C_sharp`, `se_orig`, `orig_se_type` |
| **Target-Population SEs ($q = 0, q_{\mathrm{doc}}, 1$)** | `se_hc2_or_task`, `se_cr0`, `se_q0_c2`, `se_qdoc_c2`, `se_qdoc_c3`, `se_qdoc_lin`, `se_q1_c2`, `se_q1_c3`, `se_q1_lin` |
| **SE Ratios & Flip Indicators ($\alpha = 0.05$, plus $0.01, 0.10$)** | `ratio_cr0_base`, `ratio_pate_sate_c2`, `ratio_pate_sate_c3`, `ratio_c3_c2_q1`, `ratio_qdoc_c3_cr0`, `sig_orig_05`, `sig_q0_c2_05`, `sig_qdoc_c2_05`, `sig_qdoc_c3_05`, `sig_q1_c2_05`, `sig_q1_c3_05`, `flip_q0_q1_c2_05`, `flip_q0_q1_c2_dir`, `flip_q0_q1_c3_05`, `flip_q0_q1_c3_dir`, `flip_q1_c2_c3_05`, `flip_q0_qdoc_c3_05`, `flip_orig_qdoc_c3_05`, `q_star_c2_05`, `q_star_c3_05`, `flip_q0_q1_c3_01`, `flip_q0_q1_c3_10` |
| **C4 Heterogeneity & FDR** | `sigma_tau_sq_hat`, `is_negative_sigma_sq`, `sigma_tau_hat`, `se_sigma_tau_sq`, `se_sigma_method` (`IF` / `naive`), `ci_low_sigma_sq_95`, `ci_high_sigma_sq_95`, `ci_low_sigma_95`, `ci_high_sigma_95`, `ratio_sigma_abs_tau`, `ratio_sigma_outcome_sd`, `T_c4`, `p_val_c4`, `T_c4_baseline`, `p_val_c4_baseline`, `m_tests_in_study`, `q_bh_within_study`, `q_by_within_study`, `q_bh_corpus`, `sig_c4_raw_05`, `sig_c4_bh_05`, `sig_c4_bh_10`, `sig_c4_by_05`, `mdes_sigma_80_raw`, `mdes_sigma_80_bh` |
| **R `lme4` Benchmark** | `lme4_model_type`, `lme4_status`, `lme4_is_singular`, `lme4_sigma_tau_hat`, `lme4_sigma_tau_sq_hat`, `lme4_lrt_stat`, `lme4_p_val_lrt`, `lme4_q_bh_within_study`, `lme4_sig_bh_05`, `lme4_runtime_sec`, `lme4_stacked_sigma_tau_hat` |
| **Original Subgroup Comparison** | `orig_subgroup_het_reported`, `orig_het_category`, `has_mod_cols`, `orig_mod_repro_p`, `sigma_tau_sq_resid_z`, `p_val_resid_z`, `r2_het_explained_raw`, `r2_het_explained_trunc` |
| **Diagnostics & Sensitivities** | `V_hc2_naive`, `C_naive`, `sigma_tau_sq_naive`, `p_val_naive`, `ratio_cr0_hc2_naive`, `sigma_tau_sq_adj`, `sigma_tau_sq_nonadj`, `T_carry`, `p_val_carry`, `q_bh_carry`, `sigma_tau_sq_rfe`, `sigma_tau_sq_rt`, `sigma_tau_sq_cr2`, `p_val_cr2_t`, `sigma_tau_sq_unweighted`, `sigma_tau_sq_complete_j` |

### 8.2 Companion Deliverables, Reproducibility, and Deviation Policy
- **Companion outputs (Phase 3):** `audit/study_summary.csv` (one row per `study_id`), `audit/lme4_comparison.csv`, `audit/subgroup_comparison.csv`, `audit/sensitivity_summary.csv`, `audit/summary.md`, and `audit/README.md`.
- **Deterministic execution:** Register `make run-audit` in `Makefile` (Phase 3 Task 5) with `PYTHONHASHSEED=0`, single-threaded BLAS, and fixed R seed `20261207`, so a single command regenerates all `.parquet`, `.csv`, and summary tables from frozen `data/` and `pkg/`.
- **Strict deviation log:** Any unforeseen data structure or software edge case encountered in Phase 3 MUST be documented verbatim in a dedicated **"Deviations from Pre-Registered Analysis Plan"** table in `audit/summary.md` (recording study ID, affected contrasts, pre-registered rule, applied adjustment, and sensitivity impact).

---

## 9. Gate 3 Evidence Mapping

`audit/summary.md` will close with a concise decision table directly informing the PI's Gate 3 format ruling (`research_schema.md`):

| Gate 3 Format Option | Empirical Evidence Criteria Mapped from This Plan |
| :--- | :--- |
| **Political Analysis Letter ($\le 2{,}500$ words; default)** | Target-population variance adjustments ($q = 0 \to q_{\mathrm{doc}} \to q = 1$) produce clear, meaningful SE differences in finite-population studies and C4 detects persistent heterogeneity in a substantive subset of well-powered studies without overturning a large share of published conclusions. |
| **Full Research Article ($\le 6{,}000$ words)** | Either (a) published 95% significance conclusions change materially between $q = 0$, $q_{\mathrm{doc}}$, and $q = 1$ (or relative to `orig_se_type`), OR (b) BH-FDR-significant persistent heterogeneity is widespread across both conjoint and non-conjoint studies (including unmodeled heterogeneity missed by original subgroup analyses). |
| **Short Report (experimental-methods journal)** | Heterogeneity estimates $\hat\sigma_\tau^2$ are predominantly noise across realistic published sample sizes (low BH-FDR detection rate driven by high sampling variance/negative draws), making the empirical contribution primarily a variance-by-target-population ($q$) note and power caution. |

---

## 10. Freeze and Amendment Log

| Version | Date | Author | Status / Change Summary | SHA-256 (Recorded by A0) |
| :--- | :--- | :--- | :--- | :--- |
| `v1.0` | 7 December 2026 | A5 (Empirical Audit) | Initial Phase 2 pre-registered analysis plan (pre-data access) | *Pending A0 freeze in `status/gate_log.md`* |
