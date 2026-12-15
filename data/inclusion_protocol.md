# Replication Data Inclusion Protocol (`clustered_errors`)

- **Role / Owner:** A4 — Replication Data
- **Phase:** Phase 1 Deliverable (Pre-Search, Pre-Download)
- **Status:** Drafted — Pending Gate 1 A7 Red-Team Sign-Off and PI Freeze
- **Date:** 7 December 2026
- **Authoritative Inputs:** `research_schema.md`, `status/pi_decisions.md`, `roles/A4_replication_data.md`
- **Strict Gate 1 Hold:** **No candidate searches, dataset downloads, or outcome inspections may begin until Gate 1 is marked PASSED in `status/gate_log.md` and this protocol's SHA-256 hash is frozen in `status/sha256_manifest.txt`.**

---

## 1. Purpose, Framing, and Shared Notation

This protocol pre-registers the search strategy, eligibility rules, finite-population verification standards, headline reproduction tolerances, licensing/PII safeguards, and harmonization schemas governing the empirical replication corpus for the `clustered_errors` project.

All definitions strictly follow the shared setup in `research_schema.md` and the locked Pre-Phase 1 decisions in `status/pi_decisions.md`:

- **Target framing:** Repeated-measures survey experiments with **round-level within-respondent treatment randomisation** under a baseline **no-carryover** assumption. Conjoint experiments serve as the leading example, but the corpus is explicitly constructed to cover repeated-measures survey experiments more broadly (including repeated vignettes, multi-round factorial designs, and multi-round experimental survey tasks/games).
- **Shared notation:**
  - $N$: number of sampled respondents $i \in \{1, \dots, N\}$ in the analytic sample.
  - $M$: size of the finite target population of respondents.
  - $q = N/M$: sampled share of the target population, anchoring the two estimand endpoints as **SATE ($q = 1$)** and **PATE ($q \to 0$)**.
  - $J$ (or $J_i$ when unequal): number of rounds $j \in \{1, \dots, J_i\}$ completed by respondent $i$ (for paired/multi-profile conjoints, $T$ tasks $\times$ $K$ profiles per task $= J$ profile-rounds).
  - $D_{ij}$: randomized discrete treatment indicator (or attribute-level indicator) for respondent $i$ in round $j$.
  - $Y_{ij}(1), Y_{ij}(0)$ and $\tau_{ij} = Y_{ij}(1) - Y_{ij}(0)$: potential outcomes and respondent-round treatment effect.
  - $\hat\tau$: pooled OLS difference-in-means / AMCE estimator.
  - $u_{ij} = (D_{ij} - \bar D)\hat e_{ij}$, $c_i = \left(\sum_j u_{ij}\right)^2 - \sum_j u_{ij}^2$, $C = \frac{\sum_i c_i}{\left(\sum_{i,j}(D_{ij} - \bar D)^2\right)^2}$, and $\sigma_\tau^2 = \mathrm{Cov}(\tau_{ij}, \tau_{ik})$ for $j \neq k$ (for paired forced-choice conjoints, cross-products are restricted to distinct tasks $t \neq t'$).
- **Out of scope:** Cluster-randomised experiments, observational panel datasets, single-round ($J = 1$) survey experiments, and individual-respondent effect estimation.

---

## 2. Target Sampling Window and Corpus Quotas

Per `status/pi_decisions.md` (Decisions 1 and 2), the sampling frame and target corpus composition are locked as follows:

### 2.1 Journals and Years
- **Eligible Journals (5):**
  1. *American Political Science Review* (APSR)
  2. *American Journal of Political Science* (AJPS)
  3. *Journal of Politics* (JOP)
  4. *Political Analysis* (PA)
  5. *Journal of Experimental Political Science* (JEPS)
- **Publication Window:** **2018–2026** inclusive.
  - *Operational rule:* An article qualifies if its official issue publication year is in 2018–2026, or if it has a finalized FirstView / Online First publication date in 2018–2026 with a persistent DOI and a publicly released replication archive at the time of Phase 2 search.
  - *Originality rule:* Secondary methodological re-analyses published in 2018–2026 that exclusively re-analyze an underlying survey experiment originally published prior to 2018 are excluded (`E13_DUPLICATE_OR_SUPERSEDED`), so the corpus reflects 2018–2026 experimental practice.

### 2.2 Target Size and Stratum Quotas
- **Minimum total corpus size:** **$\ge 20$ usable studies** (unique published articles passing all eligibility, licensing/PII, and headline reproduction checks).
- **Target working ceiling:** **25–30 usable studies** to ensure broad coverage across journals and design subtypes while keeping manual headline reproduction and forensic checking exhaustive.
- **Mandatory Stratum 1 — Finite-Population / Elite Samples:** **$\ge 5$ usable studies** sampled from an explicitly bounded, enumerated target population with a verified population size $M$ (Tier 1 or Tier 2 per Section 5), so that empirical $q = N/M$ is directly observed.
- **Mandatory Stratum 2 — Non-Conjoint Repeated-Measures Survey Experiments:** **$\ge 5$ usable studies** using non-conjoint repeated-measures designs (repeated vignettes, multi-round factorial survey experiments, or multi-round experimental survey tasks/games with independent round-level randomization), substantiating the PI's broader-than-conjoints framing directive.
- **Conjoint Stratum (Leading Example):** The remainder of the corpus (target $\ge 10$–$15$ studies) spans conjoint designs, actively capturing both **forced-choice paired-profile conjoints** and **single-profile / paired rating conjoints** where present in the search pool.
- **Cross-stratum overlap:** A single study may satisfy both Stratum 1 and Stratum 2 simultaneously (e.g., an elite repeated-vignette experiment with documented $M$), contributing to both stratum floors while counting as 1 unique article toward the $\ge 20$ total floor.

### 2.3 Unit of Inclusion (Multi-Study Articles and Multi-Sample Designs)
- **Article-level counting:** The primary counting unit for the $\ge 20$ target is **distinct published articles** (unique `article_doi`).
- **Multi-experiment articles:** If an article contains multiple independent eligible survey experiments on distinct respondent samples:
  - By default, include the article's **primary headline experiment** (the experiment highlighted first in the abstract/main results table).
  - A second experiment from the same article may also be included *only* if it populates a distinct mandatory stratum not filled by the primary experiment (e.g., Study 1 is a general-population citizen sample and Study 2 is a finite-population legislator sample with documented $M$). Both entries share `article_doi`, are assigned distinct `study_id` values, and count as **1 unique article** toward the $\ge 20$ article floor.
- **Multi-country / multi-wave single experiments:** Follow the article's primary headline specification. If the headline table pools countries/waves, harmonize as one study while retaining a `sample_stratum` indicator column; if separate headline models are reported per country without pooling, select the primary country sample designated by the authors (or the largest $N$ sample if symmetric) and document the rule in `repro_check.md`.
- **Shared underlying dataset deduplication:** If two 2018–2026 articles analyze the exact same underlying survey respondent sample, include only the earliest primary experimental publication and exclude the duplicate (`E13_DUPLICATE_OR_SUPERSEDED`).

---

## 3. Exact Operational Definition of Round-Level Within-Respondent Randomisation

To qualify for inclusion, an experiment must satisfy all four structural conditions below:

1. **Nested Repeated-Measures Structure ($N \ge 30$, $J \ge 2$):**
   - $N \ge 30$ distinct human respondents $i$ in the analytic sample (minimum required for non-degenerate respondent-level variance estimation of $c_i$).
   - Each respondent completes $J_i \ge 2$ distinct experimental rounds/profiles (or $T_i \ge 2$ distinct tasks in paired/multi-profile forced-choice conjoints) yielding observed outcomes $Y_{ij}$.
   - Studies with unequal $J_i$ (e.g., due to item non-response or randomized task counts) are eligible provided at least 80% of analytic respondents complete $J_i \ge 2$ rounds (or $T_i \ge 2$ tasks). Respondents with $J_i = 1$ (or $T_i = 1$) are retained in the harmonized file only if included in the authors' headline regression, and `unequal_j` plus exact $(J_{\min}, J_{\text{median}}, J_{\max})$ are recorded in `data/registry.csv`.

2. **Independent Round-Level (or Task-Level) Treatment Randomisation:**
   - At least one discrete experimental treatment factor $D_{ij}$ (binary or multi-level categorical attribute with $L \ge 2$ levels) is **re-randomized independently across rounds (or tasks) within the same respondent**.
   - **Permitted assignment features (recorded in metadata):**
     - Non-uniform marginal assignment probabilities across attribute levels (e.g., $p \neq 0.5$).
     - Within-profile randomization restrictions / disallowed attribute-level combinations in conjoints (e.g., prohibiting incompatible occupation–education pairs within a single profile), **provided** draws across tasks $t = 1, \dots, T_i$ remain mutually independent.
     - Paired or multi-profile forced-choice tasks ($K \ge 2$ profiles per task, with $\sum_{k=1}^K Y_{itk} = 1$), **provided** the respondent completes $T_i \ge 2$ independent tasks and both `task` and `profile` identifiers exist in the microdata (enabling A5/A6 to restrict cross-products to $t \neq t'$). Paired forced-choice conjoints that prohibit identical profiles within a task ("no-tie" constraints, $D_{i,t,1} \neq D_{i,t,2}$ on an attribute or full profile) remain eligible because cross-task independence ($t \neq t'$) still holds so cross-task $C_{\mathrm{cross}}$ remains valid; such designs are flagged with `no_tie_profiles` in `randomization_restrictions` and documented in `attributes.json`.
     - Paired rating tasks (side-by-side profiles each receiving an independent numeric rating), with `task` and `profile` preserved so A5 can evaluate cross-task sensitivity.
   - **Disqualified assignment schemes:**
     - *Respondent-level randomization (`E03_RESP_LEVEL_RAND`):* Treatment is assigned once per respondent and held fixed across multiple outcome items/questions (zero within-respondent treatment variation).
     - *Within-respondent coupled / without-replacement assignment (`E04_NON_INDEP_ROUNDS`):* Every respondent is deterministically assigned a fixed quota of treatment arms across rounds (e.g., drawing vignettes without replacement so every respondent sees exactly one treated and one control vignette in random order, creating mechanical negative correlation $\mathrm{Cov}(D_{ij}, D_{ik}) < 0$ across rounds). *Exception:* If an experiment randomizes one factor without replacement (e.g., vignette topic/scenario) while independently re-randomizing another experimental treatment factor across rounds with replacement, the study is **eligible** and only the independently re-randomized factor(s) are coded as treatment attributes (while the scenario/topic indicator is recorded as a non-treatment context column).
     - *Single-task paired conjoints ($T = 1$, $K = 2$; `E04_NON_INDEP_ROUNDS`):* Contains zero cross-task pairs ($t \neq t'$), so cross-task $C$ is undefined.
     - *Adaptive or structurally carryover-coupled designs (`E05_STRUCTURAL_CARRYOVER`):* Round $j$ treatment assignment depends on prior-round outcomes $Y_{i,j-1}$ or prior-round treatments $D_{i,j-1}$ (e.g., sequential updating/cumulative story vignettes where round 2 explicitly references round 1's treatment condition, or interactive multi-round games with payoff/partner feedback between rounds). Multi-round survey games/tasks are eligible **only** when treatment parameters (e.g., partner attributes, stakes, or framing) are exogenously re-randomized independently across rounds without history-dependent feedback.

3. **Linear Difference-in-Means / OLS Headline Estimand:**
   - The primary outcome $Y_{ij}$ is binary (choice, endorsement, selection) or numeric (rating scale, feeling thermometer, allocation amount), and the paper's headline treatment effects are estimated via OLS, linear probability model (LPM), or linear AMCE (unweighted or survey-weighted).
   - Studies whose sole headline specification is non-linear with no linear difference-in-means/OLS counterpart (e.g., purely rank-ordered logit without binary/rating choice indicators, or open-text outcomes) or whose only randomized treatment is continuously distributed without discrete experimental arms are excluded (`E11_NON_LINEAR_ONLY_ESTIMAND`).

4. **Baseline No-Carryover Compatibility:**
   - Because no-carryover is an identifying assumption rather than an observable data feature, standard independent multi-round designs are not excluded for potential behavioral fatigue or order effects; instead, exact `task` and `round` (and `task_order` if distinct) indices are preserved during harmonization to enable downstream order/fatigue diagnostics.

---

## 4. Pre-Registered Search Strategy and Blinded Screening Workflow

All Phase 2 searches will be executed programmatically with fixed, logged queries and deterministic screening order to eliminate selection bias.

### 4.1 Search Sources (Dual-Source Coverage)
1. **Official Journal Dataverse Repositories (Harvard Dataverse API):** Query the official replication dataverses for *APSR*, *AJPS*, *JOP*, *PA*, and *JEPS* restricted to publication/deposit years 2018–2026.
2. **Bibliographic Metadata Indexes (Crossref / OpenAlex by Journal ISSN, 2018–2026):** Query article titles and abstracts across all 5 target journals to capture eligible studies whose public replication archives are hosted outside Harvard Dataverse (e.g., OSF, ICPSR public, Zenodo, GitHub, or Cambridge Core / UChicago Press supplementary archives).

### 4.2 Structured Search Tracks
Three parallel keyword tracks will be run over titles, abstracts, and Dataverse metadata across 2018–2026:

- **Track A — Conjoint Survey Experiments:**
  `("conjoint" OR "paired profile" OR "AMCE" OR "average marginal component effect" OR "candidate choice experiment" OR "rating conjoint")`
- **Track B — Non-Conjoint Repeated-Measures Survey Experiments:**
  `("repeated vignette" OR "vignette experiment" OR "factorial survey" OR "within-subject" OR "within-respondent" OR "repeated measures" OR "repeated-measures" OR "multi-round" OR "multiple rounds" OR "multiple vignettes" OR "multiple scenarios" OR "survey game" OR "repeated task" OR "repeated choice") AND ("experiment" OR "randomized" OR "randomised" OR "randomly assigned")`
- **Track C — Finite-Population / Elite Targeted Supplement:**
  `(Track A terms OR Track B terms) AND ("legislator" OR "politician" OR "elected official" OR "local official" OR "mayor" OR "councilor" OR "councillor" OR "member of parliament" OR "bureaucrat" OR "civil servant" OR "public official" OR "elite" OR "judge" OR "party delegate" OR "diplomat" OR "municipal")`

All raw query parameters, execution timestamps, hit counts, and raw metadata exports will be archived in the Phase 2 run log so the full candidate pool is auditable.

### 4.3 Blinded, Deterministic Screening Order (Anti-Cherry-Picking Rule)
1. **Deduplication:** Merge results from Tracks A, B, and C across Dataverse and bibliographic indexes, deduplicating strictly on normalized `article_doi`.
2. **Preliminary Stratification (Metadata-Only):** Using *only* the article title, abstract, and repository metadata (never opening outcome columns or computing SEs), assign each candidate to a screening queue:
   - **Queue 1:** Candidate elite / finite-population repeated-measures studies (any eligible design).
   - **Queue 2:** Candidate non-conjoint repeated-measures studies (general population or unknown $M$).
   - **Queue 3:** Candidate conjoint studies (general population).
3. **Deterministic Pseudo-Random Ordering Within Queues:** To prevent alphabetical, chronological, or subjective selection bias, sort candidates within each queue by ascending SHA-256 hash of `f"{normalized_doi}|clustered_errors_A4_v1"`. To promote balanced journal coverage across all five venues, interleave candidates round-robin by journal within each queue's hash order (cycling APSR $\to$ AJPS $\to$ JOP $\to$ PA $\to$ JEPS; skipping any journal whose queue is exhausted).
4. **Sequential Screening & Stopping Rules:**
   - Process **Queue 1** sequentially until **at least 6 usable finite-population studies** (giving a buffer above the $\ge 5$ floor) pass full reproduction, or until Queue 1 is exhausted.
   - Process **Queue 2** sequentially until **at least 6 usable non-conjoint repeated-measures studies** (giving a buffer above the $\ge 5$ floor, counting any non-conjoint studies already passing from Queue 1) pass full reproduction, or until Queue 2 is exhausted.
   - Process **Queue 3** sequentially until the combined usable corpus reaches **25 usable unique articles** (or up to 30 if needed to satisfy balance across forced-choice and rating conjoints), or until Queue 3 is exhausted.
   - Every screened candidate that does not enter the final corpus is logged in `data/exclusions.csv` with its exact exclusion code (`E01`–`E13`). Unscreened candidates remaining after all quotas are met are logged with `E14_QUOTA_MET_UNSCREENED` (or summarized in the screening flow log) so PRISMA-style attrition counts are exact.
5. **Strict Blinding to Audit Estimands:** A4 **must never** compute $C$, $\hat\sigma_\tau^2$, the heterogeneity test p-value, or the clustered-to-HC2 SE ratio during screening, reproduction, or inclusion decisions. Eligibility depends exclusively on Sections 2, 3, 5, 6, and 7.

---

## 5. Finite-Population / Elite Target Population Size ($M$) Verification Rules

Because claims C2 and C3 evaluate variance as a function of the sampled share $q = N/M$, every study's target population size $M$ must be verified under strict provenance tiers—**never guessed or imputed from memory**.

| `m_source_tier` | Definition & Evidence Standard | Counts Toward $\ge 5$ Finite-Pop Quota? | Value Recorded in `q_documented` |
| :--- | :--- | :--- | :--- |
| `author_exact_frame` **(Tier 1)** | The published article, online appendix, or replication documentation explicitly reports the exact integer size $M$ of the finite target population frame from which the $N$ respondents were sampled/invited (e.g., complete roster of $M$ sitting legislators, mayors, or municipal officials in a defined jurisdiction and year). Must log verbatim quote, page/appendix location, $M$, $N_{\text{invited}}$ (if distinct), and analytic $N$. | **Yes (Primary)** | Exact $N / M \in (0, 1]$ |
| `external_official` **(Tier 2)** | The article names a uniquely defined, date-stamped statutory or institutional finite population (e.g., sitting members of a specific national parliament in a specific legislative term) without printing the integer $M$, AND $M$ is verified from an official government/institutional roster for that exact term/year. Must log exact authoritative citation, URL, and verification date. | **Yes (Secondary; flagged for A5 Tier-1-only sensitivity check)** | Exact $N / M \in (0, 1]$ |
| `elite_undocumented_M` **(Tier 3a)** | Sample consists of elites or specialized institutional actors, but neither the article/appendix nor an unambiguous statutory roster establishes the exact frame size $M$ (e.g., convenience snowball sample of "several hundred policy staffers"). | **No** (eligible for general corpus only) | `NA` |
| `general_pop_asymptotic` **(Tier 3b)** | General adult population probability survey or online panel (e.g., YouGov, Lucid, Prolific, MTurk, national electorate where $M \gg N$ and $N/M < 10^{-3}$ or frame is unbounded). | **No** | `0.0` (anchoring PATE endpoint $q \to 0$) |

**Consistency checks on $M$ and $q$:**
- Verify $0 < N \le M$ for every Tier 1 and Tier 2 study. If $N > M$ (e.g., due to multiple staffers responding per office or panel pooling across terms), resolve the true target population unit against the paper text; if unresolved, downgrade to `elite_undocumented_M` and do not count toward the finite-population quota.
- Distinguish clearly between the **target population size ($M$)** and the **contacted/invited sample ($N_{\text{invited}}$)** when a study samples a subset of the finite population before fielding (e.g., 500 municipalities randomly sampled from $M = 2{,}000$ municipalities, with $N = 180$ responding $\implies$ $q = 180 / 2{,}000 = 0.09$, not $180/500$). Record both $M$ and $N_{\text{invited}}$ in `repro_check.md`.

---

## 6. Inclusion & Exclusion Codebook (`data/exclusions.csv`)

### 6.1 Inclusion Checklist (All 7 Required)
- **I1:** Published (or Online First with DOI) in APSR, AJPS, JOP, PA, or JEPS in 2018–2026 (original empirical data, not a re-analysis of pre-2018 data).
- **I2:** Human repeated-measures survey experiment with analytic $N \ge 30$ respondents and $J \ge 2$ rounds (or $T \ge 2$ tasks for paired/multi-profile conjoints).
- **I3:** At least one discrete experimental treatment factor randomized independently across rounds/tasks within respondents (Section 3).
- **I4:** Primary outcome is binary or numeric analyzed via linear difference-in-means, LPM, OLS, or linear AMCE.
- **I5:** Publicly accessible respondent-round microdata and replication code/documentation (no paywall, embargo, or restricted DUA).
- **I6:** Clean academic secondary-analysis license and zero detected PII (Section 8).
- **I7:** Headline estimates pass independent reproduction within tolerance (Section 7).

### 6.2 Mutually Exclusive Exclusion Codes (Applied Sequentially)

| Code | Screening Stage | Operational Definition |
| :--- | :--- | :--- |
| `E01_OUT_OF_SCOPE_VENUE_YEAR` | `metadata` | Article outside the 5 target journals or outside 2018–2026. |
| `E02_NOT_REPEATED_SURVEY_EXP` | `metadata` / `design` | Not a repeated-measures human survey experiment (e.g., observational panel, cluster-randomized field experiment, single-round $J=1$ survey experiment, or simulation-only paper). |
| `E03_RESP_LEVEL_RAND` | `design` | Treatment assigned once at the respondent level and constant across all rounds/items. |
| `E04_NON_INDEP_ROUNDS` | `design` | Treatment varies within respondent but is deterministically coupled across rounds (e.g., fixed-quota without-replacement crossover with no independently randomized factor, or $T = 1$ single paired task). |
| `E05_STRUCTURAL_CARRYOVER` | `design` | Adaptive, feedback-contingent, or cumulative multi-stage protocol where round $j$ treatment/stimulus depends on prior round treatments or outcomes by construction. |
| `E06_NO_PUBLIC_DATA` | `repository` | Replication archive absent, embargoed, broken, restricted/DUA-only, or contains summary tables only (no respondent-round microdata). |
| `E07_MISSING_KEY_VARS` | `repository` / `design` | Public microdata exist but omit respondent ID, round/task index, randomized treatment indicators, or primary outcome needed to construct $(i, j)$ long format. |
| `E08_LICENSE_RESTRICTED` | `license_pii` | License explicitly prohibits secondary analysis, harmonization/derivatives, or academic archiving (escalate to A0/PI). |
| `E09_PII_DETECTED` | `license_pii` | Direct or indirect personal identifiers detected in raw archive (delete local files immediately and escalate to A0/PI). |
| `E10_REPRO_FAILED` | `reproduction` | Analytic $N$, headline point estimates, or headline SEs fail reproduction tolerances (Section 7) after forensic verification. |
| `E11_NON_LINEAR_ONLY_ESTIMAND` | `design` | Outcome or treatment cannot be mapped to linear difference-in-means / OLS / AMCE (e.g., purely non-numeric outcome, rank-only with no binary/rating response, or strictly continuous unbinned treatment). |
| `E12_SMALL_N_OR_DEGENERATE` | `design` / `reproduction` | Analytic sample has $N < 30$ respondents, $< 80\%$ of respondents with $J_i \ge 2$ (or $T_i \ge 2$), or degenerate treatment variation. |
| `E13_DUPLICATE_OR_SUPERSEDED` | `metadata` / `design` | Duplicate DOI, merged corrigendum, re-analysis of a pre-2018 dataset, or duplicate use of an underlying survey sample already included in the corpus. |
| `E14_QUOTA_MET_UNSCREENED` | `quota` | Candidate remained unscreened in the deterministic queue after all corpus and stratum quotas were satisfied. |

---

## 7. Headline Reproduction Protocol and Tolerances

Before any harmonization or downstream analysis, A4 must independently reproduce each candidate study's headline published estimates and document the full verification in `data/<study>/repro_check.md`.

### 7.1 Target Estimates and Execution Procedure
1. **Archive Integrity:** Record exact download URL, persistent DOI/version, and SHA-256 hashes of raw downloaded files in `repro_check.md`.
2. **Original Code Execution:** Where original R, Stata, or Python replication code is supplied, inspect the data-cleaning and estimation pipeline and run it natively using the sandbox Python `/venv` or pre-installed R 4.2 environment (or translate Stata `.do` cleaning/regression commands verbatim into verified Python/R scripts when Stata is unavailable, logging every translated step line-by-line).
3. **Headline Scope:** Reproduce the paper's **primary headline experimental specification** (the main table or main AMCE/ATE figure for the primary experiment):
   - Analytic sample counts: $N$ (unique respondents) and $N_{\text{obs}}$ (respondent-rounds/profiles).
   - Every reported headline point estimate ($\hat\tau$ / AMCE) across all randomized attributes/treatments.
   - Every reported headline standard error ($\widehat{\text{SE}}$) computed using the **authors' own reported SE specification** (e.g., respondent-clustered CR1/CR2, HC2, classical OLS, or cluster bootstrap).

### 7.2 Quantitative Pass/Fail Tolerances

| Quantity | Published Presentation | `PASS_EXACT` Tolerance | `PASS_MINOR_DIFF` Tolerance | `FAIL_REPRO` (`E10_REPRO_FAILED`) |
| :--- | :--- | :--- | :--- | :--- |
| **Sample size ($N$, $N_{\text{obs}}$)** | Exact integer in text/table | $0$ difference | $\le 1\%$ difference **only if** paper reports rounded/approximate $N$ (e.g., "$\approx 1{,}500$") and discrepancy is documented | Unexplained discrepancy $> 0$ against an exact table integer, or $> 1\%$ against approximate text |
| **Headline point estimates ($\hat\tau$)** | Numeric table reported to $d$ decimal places | $\|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}\| \le 1.0 \times 10^{-d}$ (matches published rounding within $\pm 1$ ULP) | N/A (point estimates in tables must match within rounding) | Any primary headline point estimate differs by $> 1.0 \times 10^{-d}$ (or sign flip) |
| **Headline point estimates ($\hat\tau$)** | Figure-only (no numeric table in main text or appendix) | Authors' plotting code runs and generates identical plotted data; all in-text numeric callouts match within $1.0 \times 10^{-d}$ | Verified graphically/numerically against published figure within $\pm 0.005$ (or $\pm 1\%$ of axis span, whichever is smaller) and all in-text numbers match within rounding | Plotted estimates visibly diverge from published figure or fail in-text numeric callouts |
| **Headline standard errors ($\widehat{\text{SE}}$)** | Analytic SEs (clustered / robust / classical) | $\|\widehat{\text{SE}}_{\text{repro}} - \widehat{\text{SE}}_{\text{pub}}\| \le 1.0 \times 10^{-d}$ | Relative difference $\le 2\%$ attributable to documented software small-sample DoF adjustments (e.g., Stata `vce(cluster)` vs. R `sandwich`/`cregg` CR1/CR2) | Relative difference $> 2\%$ or unexplained SE methodology discrepancy |
| **Headline standard errors ($\widehat{\text{SE}}$)** | Unseeded bootstrap SEs | N/A | Relative difference $\le 5\%$ across $\ge 1{,}000$ resamples (with point estimates meeting `PASS_EXACT`) | Relative difference $> 5\%$ |

### 7.3 Strict No-Tuning Rule
- A4 must **never** alter sample restrictions, drop observations, recode attributes, or swap regression specifications to force a reproduction match.
- Studies classified `FAIL_REPRO` are excluded under `E10_REPRO_FAILED`, with a full forensic log of the discrepancy retained in `data/exclusions.csv` (and reproduction notes) as an empirical record.

---

## 8. Licensing and Personal Identifiable Information (PII) Safeguards

### 8.1 Licensing Verification
1. **Pre-download metadata audit:** Inspect the repository license metadata (e.g., Harvard Dataverse license field, OSF license, README/LICENSE file) before storing microdata.
2. **Acceptable licenses for local analysis and harmonization:**
   - Public domain / permissive open licenses: `CC0 1.0`, `CC BY 4.0`, `CC BY-SA 4.0`, `CC BY-NC 4.0`, `CC BY-NC-SA 4.0`, `MIT`, `BSD`, `Apache-2.0`.
   - Standard journal replication terms (e.g., Harvard Dataverse CC0 default or Cambridge Core / AJPS / APSR replication terms permitting academic secondary analysis).
3. **Restricted or ambiguous licenses:**
   - Any license containing a NoDerivatives (`ND`) clause, an explicit ban on secondary analysis, a click-wrap Data Use Agreement prohibiting derivative processing, or "All Rights Reserved" with no secondary-use permission is classified `E08_LICENSE_RESTRICTED`.
   - **Action:** Do not retain microdata; **escalate immediately to A0/PI**.
4. **Redistribution tracking:** Separately record `redistribution_permitted` (boolean) in `data/registry.csv` so the final manuscript's public replication archive bundles harmonized derivatives *only* where permitted by license (and supplies an automated fetch-and-harmonize script pointing to the original DOI for attribution-restricted or non-redistributable archives).

### 8.2 PII Screening Protocol
Immediately upon downloading any candidate archive—and **before** any statistical processing or harmonization—run an automated + manual PII audit over every file, column header, and string/character column:

1. **Direct Identifiers (Zero Tolerance):**
   - Column names or values matching: personal names (`first_name`, `last_name`, `RecipientFirstName`, `RecipientLastName`), email addresses (`[\w.+-]+@[\w.-]+\.[A-Za-z]{2,}`), phone numbers, street/postal addresses, IP addresses (IPv4/IPv6, Qualtrics `IPAddress`), precise GPS coordinates (Qualtrics `LocationLatitude`, `LocationLongitude`), national IDs/SSNs, or platform worker/panelist identifiers (`workerId`, `MTurkID`, `PROLIFIC_PID`, `ExternalReference`, `RecipientEmail`).
2. **Indirect / Quasi-Identifiers (Special Attention for Elite / Finite-Population Samples):**
   - Combinations of geographic/institutional variables (e.g., exact municipality/district + office title + gender/age/party) that uniquely identify a specific living officeholder in a small finite population.
   - Open-ended text columns containing self-identifying statements, names, or institutional emails.
3. **Mandatory Incident Response on PII Detection:**
   - **Stop immediately:** Halt all processing of the study.
   - **Purge locally:** Permanently delete all downloaded raw and intermediate files for that study from `/home/sandbox/workspace` and `scratch/`.
   - **Sanitized log only:** Record the study in `data/exclusions.csv` under `E09_PII_DETECTED`, noting *only* the flagged column names or PII class—**never writing any actual PII values into logs, markdown, or chat**.
   - **Escalate immediately** to A0/PI per `roles/A4_replication_data.md`. (A4 must *not* silently drop offending columns and proceed without an explicit PI ruling.)
4. **Anonymized Respondent IDs:** For clean studies passing PII screening, replace original study respondent IDs with sequential synthetic keys (`resp_00001`, `resp_00002`, ...) inside `harmonized.parquet` so no raw survey-vendor IDs propagate downstream.

---

## 9. Pre-Specified Phase 2 Deliverable Schemas

Defining all Phase 2 schemas prior to Gate 1 enables A3 (Simulation) and A5 (Audit) to prepare code and pre-register `audit/analysis_plan.md` cleanly before outcome data are accessed.

### 9.1 Harmonized Long-Format Dataset (`data/<study>/harmonized.parquet`)
One row per analytic respondent-round $(i, j)$ (matching the exact analytic sample of the reproduced headline specification). Studies with $\le 10{,}000$ rows also receive a companion `harmonized_preview.csv` (first 200 rows) for visual inspection.

| Column | Type | Required | Specification |
| :--- | :--- | :--- | :--- |
| `study_id` | `string` | Yes | Canonical slug `<firstauthor><year>_<journal>` (lowercase, alphanumeric + underscore; suffixed `_a`/`_b` if needed) |
| `respondent` | `string` | Yes | Anonymized respondent identifier (`resp_00001`, ...) |
| `task` | `int64` | Yes | 1-indexed independent task/choice-set index within respondent ($t = 1, \dots, T_i$). Equals `round` for single-profile/vignette designs ($K = 1$). |
| `profile` | `int64` | Yes | 1-indexed profile position within task ($k \in \{1, \dots, K\}$; $k = 1$ for single-profile designs; $k \in \{1, 2\}$ for paired conjoints). |
| `round` | `int64` | Yes | 1-indexed sequential round/profile index within respondent ($j = 1, \dots, J_i$). |
| `outcome` | `float64` | Yes | Primary headline outcome $Y_{ij}$ on the exact published regression scale (`0.0`/`1.0` for binary; numeric for ratings). |
| `outcome_secondary` | `float64` | Optional | Secondary rating outcome on the exact same profiles (e.g., when a forced-choice conjoint also elicits profile ratings); omitted if absent. |
| `weight` | `float64` | Yes | Analytic survey weight matching the headline specification (`1.0` for unweighted designs). |
| `attr_<name>` | `string` | Yes ($\ge 1$) | One column per independently randomized discrete attribute/treatment factor, storing exact published level labels. |
| `sample_stratum` | `string` | Optional | Country, wave, or randomization block indicator if used in the headline specification. |
| `task_order` | `int64` | Optional | Presentation order if distinct from `task`. |
| `mod_<name>` | `string` / `float64` | Optional | Non-PII respondent-level subgroup moderator(s) explicitly tested in the original authors' published subgroup heterogeneity analysis (preserved when present in clean microdata and passing §8.2 quasi-identifier screening, enabling A5 to quantitatively reproduce original subgroup-interaction $p$-values on the harmonized dataset; omitted when absent or restricted by §8.2). |

Each `data/<study>/` directory additionally includes:
- **`attributes.json`:** Machine-readable specification of every `attr_<name>` column: exact published baseline/reference level, ordered non-baseline levels, marginal assignment probabilities (uniform vs. non-uniform), and any randomization restrictions (within-profile disallowed pairs/combinations and within-task `no_tie_profiles` constraints) so A5 computes exact contrasts without manual lookup.
- **`repro_check.md`:** Archive provenance (URL, DOI, raw file SHA-256s), software versions, exact reproduction script/commands, side-by-side Published vs. Reproduced comparison table ($N$, $N_{\text{obs}}$, all headline $\hat\tau$ and $\widehat{\text{SE}}$), `PASS_EXACT`/`PASS_MINOR_DIFF` verdict, structured record of the original authors' reported subgroup heterogeneity tests/results (the authoritative fallback when `mod_<name>` is not preserved in `harmonized.parquet`), $M$ verification evidence, and license/PII audit sign-off.

### 9.2 Master Study Registry (`data/registry.csv`)
One row per included study, frozen and SHA-256 hashed at Gate 2. Provides A3 with the empirical $(N, J)$ and $(N, T)$ IQRs ("realistic region") and A5 with all study-level covariates.

| Column | Type | Description |
| :--- | :--- | :--- |
| `study_id` | `string` | Primary key matching `data/<study_id>/` |
| `article_doi` | `string` | Normalized article DOI (lowercase, `10.xxxx/...`) |
| `citation_short` | `string` | Author(s) (Year) short citation |
| `authors` | `string` | Full author list |
| `year` | `int` | Publication year (2018–2026) |
| `journal` | `string` | One of `APSR`, `AJPS`, `JOP`, `PA`, `JEPS` |
| `repo_url` | `string` | Replication archive URL |
| `repo_doi` | `string` | Replication archive DOI/persistent ID |
| `license` | `string` | Verified license identifier |
| `redistribution_permitted` | `bool` | Whether license allows redistributing harmonized derivatives |
| `design_family` | `string` | `conjoint` or `non_conjoint_rm` |
| `design_subtype` | `string` | `conjoint_forced_choice`, `conjoint_rating`, `repeated_vignette`, `multi_round_factorial`, or `multi_round_task_game` |
| `n_respondents` | `int` | Analytic respondent count $N$ |
| `n_tasks_nominal` | `int` | Nominal independent tasks per respondent $T$ |
| `profiles_per_task` | `int` | Profiles per task $K$ ($K=1$ for single-profile/vignette; $K \ge 2$ for paired/multi-profile conjoints) |
| `j_rounds_nominal` | `int` | Nominal profile-rounds per respondent $J = T \times K$ |
| `j_rounds_median` | `float` | Empirical median $J_i$ in analytic sample |
| `j_rounds_min` | `int` | Empirical minimum $J_i$ |
| `j_rounds_max` | `int` | Empirical maximum $J_i$ |
| `unequal_j` | `bool` | `true` if $J_{\min} \neq J_{\max}$ |
| `n_obs` | `int` | Total analytic respondent-round observations $\sum_i J_i$ |
| `n_attributes` | `int` | Count of independently randomized discrete attributes/treatments |
| `n_nonbaseline_levels` | `int` | Total estimable non-baseline attribute-level contrasts ($\sum_a (L_a - 1)$) |
| `randomization_restrictions` | `string` | `none`, or semicolon-delimited combination of `profile_constraints`, `no_tie_profiles`, `non_uniform_probs`, and `stratified` |
| `randomization_notes` | `string` | Concise description of assignment probabilities/restrictions (including whether `no_tie_profiles` applies per attribute or full profile) |
| `outcome_type` | `string` | `binary_forced_choice`, `binary_independent`, `continuous_rating`, or `ordinal_rating_ols` |
| `outcome_scale` | `string` | Scale range (e.g., `{0,1}`, `1-7`, `0-100`) |
| `population_type` | `string` | `finite_elite`, `finite_non_elite`, or `general_population` |
| `sampling_frame` | `string` | Concise description of target population and sampling mechanism |
| `m_population_size` | `float` | Documented finite target population size $M$ (`NA` if undocumented/general-pop asymptotic) |
| `m_source_tier` | `string` | `author_exact_frame`, `external_official`, `elite_undocumented_M`, or `general_pop_asymptotic` |
| `m_source_citation` | `string` | Verbatim page/section reference or official roster URL verifying $M$ |
| `q_documented` | `float` | $N / M$ for Tier 1–2 finite populations; `0.0` for `general_pop_asymptotic`; `NA` for `elite_undocumented_M` |
| `has_weights` | `bool` | Whether headline specification uses survey weights |
| `weight_description` | `string` | Brief description of weighting scheme (`none` if unweighted) |
| `orig_estimator` | `string` | Authors' headline estimator (e.g., `OLS_AMCE`, `OLS_LPM`, `OLS_rating`, `WLS_AMCE`) |
| `orig_se_type` | `string` | Authors' reported headline SE method (e.g., `respondent_clustered_CR1`, `respondent_clustered_CR2`, `HC2`, `classical_OLS`, `respondent_bootstrap`) |
| `orig_subgroup_het_reported` | `bool` | Whether the original paper tested subgroup treatment-effect heterogeneity |
| `orig_subgroup_het_summary` | `string` | Structured summary of moderators tested and authors' heterogeneity conclusions (paired with `repro_check.md`, plus optional `mod_<name>` columns in `harmonized.parquet` when preserved, for A5 Task 6) |
| `repro_status` | `string` | `PASS_EXACT` or `PASS_MINOR_DIFF` |
| `repro_max_est_diff` | `float` | Maximum absolute point-estimate difference across headline estimates |
| `repro_max_se_rel_diff` | `float` | Maximum relative SE difference across headline estimates |
| `pii_check_passed` | `bool` | Must be `true` for every row |
| `harmonized_path` | `string` | Relative path `data/<study_id>/harmonized.parquet` |
| `harmonized_sha256` | `string` | SHA-256 hash of `harmonized.parquet` |

*(Note for A3 realistic-region computation: In `data/README.md`, A4 will report both the profile-round $(N, J)$ IQR and the independent-task $(N, T)$ IQR—overall and stratified by conjoint vs. non-conjoint—so A3's realistic region maps unambiguously to both single-profile and paired-profile designs.)*

### 9.3 Exclusion Log (`data/exclusions.csv`)
One row per screened candidate excluded at any stage:

`candidate_id`, `article_doi`, `citation_short`, `journal`, `year`, `search_track`, `screen_queue`, `screen_stage`, `exclusion_code`, `exclusion_reason_detail`, `repo_url`, `screen_date`.

---

## 10. Freeze Governance, Blinding Boundaries, and Escalation Triggers

### 10.1 Gate Governance and Handoff Blinding
1. **Gate 1 Freeze:** This protocol (`data/inclusion_protocol.md`) is audited by A7 (Red Team) and frozen by A0/PI (SHA-256 recorded in `status/gate_log.md` and `status/sha256_manifest.txt`) before A4 initiates any search or download.
2. **Gate 2 Freeze & A5 Pre-Registration Firewall:** Upon completing Phase 2, A4 freezes `data/registry.csv`, `data/exclusions.csv`, every `data/<study>/harmonized.parquet`, and `data/README.md`, registers the deterministic verification/harmonization target in `Makefile`, and logs SHA-256 hashes in `status/gate_log.md`. Per project blinding rules, **A5 may not inspect any files under `data/<study>/` until `audit/analysis_plan.md` is saved, frozen, and hashed in `status/gate_log.md`.**
3. **Protocol Amendments:** Any post-Gate-1 change to inclusion criteria, quotas, or tolerances requires explicit PI approval and a dated entry in Section 11 below, with re-hashing in `status/gate_log.md`.

### 10.2 Mandatory Escalation Triggers
A4 must stop and escalate immediately to A0/PI if any of the following occurs in Phase 2:

1. **Severe corpus shortfall (Hard Escalation):** Fewer than **10 usable studies** qualify across the entire 2018–2026 five-journal search pool.
2. **Quota shortfall (PI Decision Required):** Exhausting the 2018–2026 five-journal pool yields fewer than **20 total usable studies**, fewer than **5 verified finite-population / elite studies**, or fewer than **5 non-conjoint repeated-measures studies**. A4 will report exact screened/excluded attrition counts and ask the PI whether to expand the year window, add journals, or freeze the achieved corpus—never silently relaxing eligibility rules.
3. **Licensing conflict:** Any candidate dataset has a restrictive, `ND`, DUA-bound, or ambiguous license blocking secondary analysis or derivative archiving (`E08_LICENSE_RESTRICTED`).
4. **PII detection:** Any candidate dataset contains direct or indirect personal identifiers (`E09_PII_DETECTED`); raw files are purged immediately prior to escalation.
5. **Design-assumption edge case:** A recurring experimental design variant in the 2018–2026 literature raises an unforeseen theoretical ambiguity regarding cross-round independence or carryover, requiring an A2 theory ruling before classification.

---

## 11. Amendment Log

| Version | Date | Author | Summary of Approved Change | PI Approval |
| :--- | :--- | :--- | :--- | :--- |
| `v1.0` | 7 December 2026 | A4 (Replication Data) | Initial Phase 1 pre-registration draft | Pending Gate 1 |
| `v1.1` | 7 December 2026 | A4 (Replication Data) | Addressed A7 `MINOR-6`: added optional `mod_<name>` moderator preservation convention (with `repro_check.md`/`registry.csv` fallback) and `no_tie_profiles` flag in `randomization_restrictions` for paired forced-choice conjoints | Pending Gate 1 |
