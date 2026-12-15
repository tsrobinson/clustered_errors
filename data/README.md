# Empirical Replication Corpus (`clustered_errors` — Phase 2 Deliverable, Reconciled Pre-Gate-2)

- **Role / Owner:** A4 — Replication Data
- **Protocol Reference:** `data/inclusion_protocol.md` (v1.1, frozen at Gate 1; SHA-256 `fcdfad30ad3613daeeb269109114faae91bbf880763893bd6d8030f2cd3dc22a`)
- **Sampling Window:** *APSR*, *AJPS*, *JOP*, *Political Analysis* (PA), and *Journal of Experimental Political Science* (JEPS), 2018–2026 inclusive
- **Reconciliation Rule:** Pre-Gate-2 Option 1 — Strict Queue Contiguity (`1..K_q`, zero skipped `E14` ranks below `K_q`) & Deterministic SHA-256 Round-Robin Provenance (`data/screening_log.csv`)
- **Verification Target:** `make verify-data` (`python3 -u data/verify_corpus.py`)
- **Completion Date:** 8 December 2026

---

## 1. Corpus Overview & Quota Compliance

All pre-registered Phase 1 corpus and stratum quotas (`data/inclusion_protocol.md` §2) are met or exceeded across all five target journals under strict `1..K_q` sequential queue contiguity (`(K_1, K_2, K_3) = (220, 32, 0)`):

| Pre-Registered Requirement | Target Quota | Achieved | Status |
| :--- | :---: | :---: | :---: |
| Total usable unique published articles (`article_doi`) | $\ge 20$ | **33** (31 `Queue1_Elite`, 2 `Queue2_NonConjoint`, 0 `Queue3_Conjoint`) | **EXCEEDED** |
| Stratum 1: Finite-population / elite studies with verified $M$ (Tier 1–2) | $\ge 5$ | **5** (all Tier 1 `author_exact_frame`; plus 4 Tier 3a elite studies = **9** elite total) | **MET** |
| Stratum 2: Non-conjoint repeated-measures survey experiments | $\ge 5$ | **7** (5 `repeated_vignette`, 2 `multi_round_factorial`) | **EXCEEDED** |
| Conjoint leading-example stratum | 10–15+ | **26** (24 `conjoint_forced_choice` [23 paired $K=2$, 1 single-profile $K=1$], 2 `conjoint_rating`) | **EXCEEDED** |
| Target journals represented (2018–2026) | 5 journals | **All 5** (*JOP* 10, *APSR* 8, *AJPS* 7, *JEPS* 7, *PA* 1) | **MET** |
| Headline reproduction pass rate | 100% of included | **33 / 33** (14 `PASS_EXACT`, 19 `PASS_MINOR_DIFF`) | **MET** |
| Zero-tolerance PII audit pass rate | 100% of included | **33 / 33** (11 candidate archives purged under `E09_PII_DETECTED`) | **MET** |
| Deterministic queue contiguity & 1-to-1 partition | 0 gaps, 0 out-of-queue | **327 / 327** (`33 INCLUDED + 294 exclusions`, `K_1=220/220`, `K_2=32/32`, `K_3=0/75`) | **MET** |

Across the 33 harmonized studies, the corpus comprises **61,475** unique analytic respondents, **608,517** respondent-round observations, **199** independently randomized discrete attributes/treatment factors, and **426** estimable non-baseline attribute-level contrasts.

---

## 2. Realistic-Region Empirical $(N, J)$ and $(N, T)$ IQRs for A3

Per `data/inclusion_protocol.md` §9.2, both **profile-round counts** ($J = T \times K$, matching total respondent-round observations per respondent) and **independent task counts** ($T$, matching cross-task blocks for paired/multi-profile conjoints) are computed directly from `data/registry.csv` using `numpy.percentile(..., method="linear")`:

| Stratum | Studies ($n$) | $N$: Median [IQR] (Min–Max) | $J$ (profile-rounds): Median [IQR] (Min–Max) | $T$ (indep. tasks): Median [IQR] (Min–Max) | Empirical $J_i$ median: Median [IQR] (Min–Max) | $N_{\text{obs}}$: Median [IQR] (Min–Max) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **All included studies** | **33** | **1,485.0 [699.0, 2,179.0]** (85–13,308) | **10.0 [6.0, 12.0]** (2–30) | **5.0 [3.0, 6.0]** (2–18) | **10.0 [6.0, 12.0]** (2–28) | **9,810.0 [4,550.0, 18,012.0]** (936–239,356) |
| Conjoint (all) | 26 | 1,493.0 [718.8, 2,178.5] (85–13,308) | 10.0 [8.0, 12.0] (4–30) | 5.0 [4.0, 6.0] (2–15) | 10.0 [8.0, 12.0] (4–28) | 12,756.5 [6,473.5, 19,168.0] (936–239,356) |
| &nbsp;&nbsp;Conjoint: forced-choice | 24 | 1,493.0 [758.2, 2,177.5] (85–3,641) | 10.0 [7.5, 12.0] (4–30) | 5.0 [4.0, 6.0] (2–15) | 10.0 [7.5, 12.0] (4–28) | 12,756.5 [6,972.5, 19,064.0] (936–32,000) |
| &nbsp;&nbsp;Conjoint: rating | 2 | 6,743.0 [3,460.5, 10,025.5] (178–13,308) | 17.0 [15.5, 18.5] (14–20) | 8.5 [7.8, 9.2] (7–10) | 17.0 [15.5, 18.5] (14–20) | 120,924.0 [61,708.0, 180,140.0] (2,492–239,356) |
| Non-conjoint repeated-measures | 7 | 1,299.0 [740.5, 2,134.5] (617–3,162) | 3.0 [2.5, 5.5] (2–18) | 3.0 [2.5, 5.5] (2–18) | 3.0 [2.5, 5.5] (2–12) | 4,550.0 [3,004.5, 9,557.5] (1,851–9,810) |
| Finite-population / elite (all) | 9 | 677.0 [178.0, 2,153.0] (85–3,641) | 10.0 [6.0, 14.0] (6–16) | 6.0 [4.0, 7.0] (3–8) | 10.0 [6.0, 14.0] (6–16) | 3,920.0 [2,544.0, 12,671.0] (936–21,846) |
| &nbsp;&nbsp;Tier 1 verified $M$ (`author_exact_frame`) | 5 | 2,153.0 [916.0, 2,179.0] (178–3,641) | 8.0 [6.0, 10.0] (6–14) | 4.0 [3.0, 5.0] (3–7) | 8.0 [6.0, 10.0] (6–14) | 12,671.0 [7,222.0, 19,012.0] (2,492–21,846) |
| General population (asymptotic) | 24 | 1,651.0 [804.8, 2,319.5] (390–13,308) | 9.0 [5.8, 12.0] (2–30) | 5.0 [3.0, 6.0] (2–18) | 9.0 [5.8, 12.0] (2–28) | 11,152.0 [7,847.0, 18,314.0] (1,851–239,356) |

### Tier 1 Finite-Population Sampled Share ($q = N/M$) Distribution ($n = 5$)

| `study_id` | Citation | Journal | Year | $N$ | Verified $M$ | Observed $q = N/M$ | $T$ | $J$ | $N_{\text{obs}}$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `toral2024_ajps` | Toral (2024) | AJPS | 2024 | 916 | 1,027 | **0.891918** | 4 | 8 | 7,222 |
| `eady2025_apsr` | Eady & Rasmussen (2025) | APSR | 2025 | 2,153 | 23,318 | **0.092332** | 5 | 10 | 19,012 |
| `teele2018_apsr` | Teele, Kalla & Rosenbluth (2018) | APSR | 2018 | 2,179 | 34,095 | **0.063910** | 3 | 6 | 12,671 |
| `blair2025_ajps` | Blair, Custer & Roessler (2025) | AJPS | 2025 | 3,641 | 99,898 | **0.036447** | 3 | 6 | 21,846 |
| `worldbank2024_apsr` | Heinzel, Weaver & Jorgensen (2025) | APSR | 2025 | 178 | 4,949 | **0.035967** | 7 | 14 | 2,492 |

Observed Tier 1 $q = N/M$ summary: **median = 0.063910**, **IQR = [0.036447, 0.092332]**, **range = [0.035967, 0.891918]**.

---

## 3. Master Corpus Summary (33 Included Studies)

Full study-level metadata (45 columns) live in `data/registry.csv`, ordered deterministically by `(screen_queue, queue_rank)`. Each study folder `data/<study_id>/` contains `harmonized.parquet` (plus `harmonized_preview.csv` when $N_{\text{obs}} \le 10{,}000$), `attributes.json`, and `repro_check.md`.

| `study_id` | Citation | Journal | Year | Design Subtype | $N$ | $T$ | $K$ | $J$ | $N_{\text{obs}}$ | $M$ Tier | $q$ | Repro Status | Redist. |
| :--- | :--- | :---: | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :--- | :---: | :--- | :---: |
| `vecchiato2025_jeps` | Vecchiato & Munger (2025) | JEPS | 2025 | `conjoint_forced_choice` | 500 | 10 | 2 | 20 | 10,000 | `general_pop_asymptotic` | 0.0 | `PASS_MINOR_DIFF` | Yes |
| `reptrap2026_apsr` | Allie (2026) | APSR | 2026 | `multi_round_factorial` | 2,307 | 2 | 1 | 2 | 4,550 | `general_pop_asymptotic` | 0.0 | `PASS_EXACT` | Yes |
| `horiuchi2018_pa` | Horiuchi, Smith & Yamamoto (2018) | PA | 2018 | `conjoint_forced_choice` | 1,922 | 5 | 2 | 10 | 19,220 | `general_pop_asymptotic` | 0.0 | `PASS_MINOR_DIFF` | Yes |
| `frederiksen2024_jop` | Frederiksen (2024) | JOP | 2024 | `conjoint_rating` | 13,308 | 10 | 2 | 20 | 239,356 | `general_pop_asymptotic` | 0.0 | `PASS_MINOR_DIFF` | Yes |
| `debruin2025_apsr` | De Bruin et al. (2025) | APSR | 2025 | `conjoint_forced_choice` | 2,357 | 5 | 2 | 10 | 23,004 | `general_pop_asymptotic` | 0.0 | `PASS_EXACT` | No |
| `eggers2018_jop` | Eggers, Vivyan & Wagner (2018) | JOP | 2018 | `repeated_vignette` | 1,962 | 5 | 1 | 5 | 9,810 | `general_pop_asymptotic` | 0.0 | `PASS_MINOR_DIFF` | Yes |
| `martin2021_jeps` | Martin (2021) | JEPS | 2021 | `conjoint_forced_choice` | 778 | 4 | 2 | 8 | 6,224 | `general_pop_asymptotic` | 0.0 | `PASS_MINOR_DIFF` | Yes |
| `cordell2026_ajps` | Cordell (2026) | AJPS | 2026 | `conjoint_forced_choice` | 3,200 | 5 | 2 | 10 | 32,000 | `general_pop_asymptotic` | 0.0 | `PASS_EXACT` | No |
| `heinzel2026_jop` | Heinzel, Reinsberg & Siauwijaya (2026) | JOP | 2026 | `conjoint_forced_choice` | 280 | 7 | 2 | 14 | 3,920 | `elite_undocumented_M` | NA | `PASS_EXACT` | Yes |
| `castanhosilva2023_jeps` | Castanho Silva, Neuner & Wratil (2023) | JEPS | 2023 | `conjoint_forced_choice` | 1,485 | 5 | 2 | 10 | 14,786 | `general_pop_asymptotic` | 0.0 | `PASS_MINOR_DIFF` | Yes |
| `costa2021_ajps` | Costa (2021) | AJPS | 2021 | `conjoint_forced_choice` | 1,501 | 6 | 2 | 12 | 18,012 | `general_pop_asymptotic` | 0.0 | `PASS_MINOR_DIFF` | No |
| `peterson2018_jop` | Peterson & Simonovits (2018) | JOP | 2018 | `conjoint_forced_choice` | 3,120 | 4 | 2 | 8 | 24,960 | `general_pop_asymptotic` | 0.0 | `PASS_MINOR_DIFF` | Yes |
| `gaudette2025_ajps` | Gaudette (2025) | AJPS | 2025 | `conjoint_forced_choice` | 1,801 | 5 | 2 | 10 | 18,010 | `general_pop_asymptotic` | 0.0 | `PASS_MINOR_DIFF` | No |
| `mbozi2025_jeps` | Mbozi (2025) | JEPS | 2025 | `conjoint_forced_choice` | 390 | 3 | 2 | 6 | 2,298 | `general_pop_asymptotic` | 0.0 | `PASS_MINOR_DIFF` | Yes |
| `gift2026_jeps` | Gift & Lastra-Anadón (2026) | JEPS | 2026 | `repeated_vignette` | 3,162 | 3 | 1 | 3 | 9,486 | `general_pop_asymptotic` | 0.0 | `PASS_MINOR_DIFF` | Yes |
| `neuner2026_jeps` | Neuner (2026) | JEPS | 2026 | `conjoint_forced_choice` | 699 | 6 | 2 | 12 | 8,388 | `general_pop_asymptotic` | 0.0 | `PASS_EXACT` | Yes |
| `thomas2024_ajps` | Thomas et al. (2024) | AJPS | 2024 | `conjoint_forced_choice` | 1,999 | 4 | 2 | 8 | 15,968 | `general_pop_asymptotic` | 0.0 | `PASS_EXACT` | No |
| `worldbank2024_apsr` | Heinzel, Weaver & Jorgensen (2025) | APSR | 2025 | `conjoint_rating` | 178 | 7 | 2 | 14 | 2,492 | `author_exact_frame` | 0.0360 | `PASS_EXACT` | Yes |
| `eady2025_apsr` | Eady & Rasmussen (2025) | APSR | 2025 | `conjoint_forced_choice` | 2,153 | 5 | 2 | 10 | 19,012 | `author_exact_frame` | 0.0923 | `PASS_EXACT` | Yes |
| `jiang2026_apsr` | Jiang & Yang (2026) | APSR | 2026 | `conjoint_forced_choice` | 159 | 8 | 2 | 16 | 2,544 | `elite_undocumented_M` | NA | `PASS_EXACT` | Yes |
| `blair2025_ajps` | Blair, Custer & Roessler (2025) | AJPS | 2025 | `conjoint_forced_choice` | 3,641 | 3 | 2 | 6 | 21,846 | `author_exact_frame` | 0.0364 | `PASS_MINOR_DIFF` | No |
| `barnett2025_jop` | Barnett, Blackman & Shalaby (2025) | JOP | 2025 | `conjoint_forced_choice` | 927 | 6 | 1 | 6 | 5,507 | `general_pop_asymptotic` | 0.0 | `PASS_MINOR_DIFF` | No |
| `bush2024_apsr` | Bush, Donno & Zetterberg (2024) | APSR | 2024 | `conjoint_forced_choice` | 85 | 6 | 2 | 12 | 936 | `elite_undocumented_M` | NA | `PASS_EXACT` | No |
| `mayne2026_apsr` | Mayne & Singh (2026) | APSR | 2026 | `conjoint_forced_choice` | 2,177 | 3 | 2 | 6 | 12,842 | `general_pop_asymptotic` | 0.0 | `PASS_MINOR_DIFF` | Yes |
| `youthwings2026_jop` | Seeberg (2026) | JOP | 2026 | `repeated_vignette` | 677 | 6 | 1 | 6 | 3,411 | `elite_undocumented_M` | NA | `PASS_MINOR_DIFF` | Yes |
| `teele2018_apsr` | Teele, Kalla & Rosenbluth (2018) | APSR | 2018 | `conjoint_forced_choice` | 2,179 | 3 | 2 | 6 | 12,671 | `author_exact_frame` | 0.0639 | `PASS_MINOR_DIFF` | No |
| `hartmann2026_jop` | Hartmann (2026) | JOP | 2026 | `conjoint_forced_choice` | 805 | 6 | 2 | 12 | 9,660 | `general_pop_asymptotic` | 0.0 | `PASS_EXACT` | Yes |
| `chu2025_jop` | Chu & Williamson (2025) | JOP | 2025 | `repeated_vignette` | 1,299 | 2 | 1 | 2 | 2,598 | `general_pop_asymptotic` | 0.0 | `PASS_EXACT` | Yes |
| `finseraas2026_jop` | Finseraas et al. (2026) | JOP | 2026 | `conjoint_forced_choice` | 3,137 | 2 | 2 | 4 | 12,304 | `general_pop_asymptotic` | 0.0 | `PASS_MINOR_DIFF` | Yes |
| `driscoll2022_jop` | Driscoll & Nelson (2023) | JOP | 2022 | `conjoint_forced_choice` | 950 | 15 | 2 | 30 | 24,000 | `general_pop_asymptotic` | 0.0 | `PASS_EXACT` | Yes |
| `toral2024_ajps` | Toral (2024) | AJPS | 2024 | `conjoint_forced_choice` | 916 | 4 | 2 | 8 | 7,222 | `author_exact_frame` | 0.8919 | `PASS_MINOR_DIFF` | No |
| `animosity2020_ajps` | Orr & Huber (2020) | AJPS | 2020 | `repeated_vignette` | 617 | 3 | 1 | 3 | 1,851 | `general_pop_asymptotic` | 0.0 | `PASS_MINOR_DIFF` | No |
| `conspiracy2023_jeps` | Clifford & Sullivan (2023) | JEPS | 2023 | `multi_round_factorial` | 804 | 18 | 1 | 18 | 9,629 | `general_pop_asymptotic` | 0.0 | `PASS_EXACT` | Yes |

### Data Hygiene Notes (`redteam/report.md` §19)
- **`P2-CLOSE-MINOR-1` (Single-profile conjoints, `profiles_per_task = 1`):** `bowen2023_jop` was dropped cleanly under `K_3 = 0`. The retained corpus includes one single-profile binary-choice conjoint, `barnett2025_jop` (`profiles_per_task = 1`, `K = 1`, `T = 6`), which explicitly documents `profiles_per_task = 1` in both `data/barnett2025_jop/repro_check.md` and `randomization_notes` so downstream A5/A6 estimators route paired-profile cross-task logic strictly on `profiles_per_task >= 2`.
- **`P2-CLOSE-MINOR-2` (`attributes.json` marginal uniformity audit):** Every attribute across all 33 included studies was audited programmatically against `harmonized.parquet` (and is now enforced by `make verify-data`). Every attribute whose empirical marginal share deviates by $>5$ percentage points from uniform $1/L$ or reflects cross-attribute restrictions / respondent-constant conditioning (`blair2025_ajps`, `eady2025_apsr`, `animosity2020_ajps`, `castanhosilva2023_jeps`, `cordell2026_ajps`, `costa2021_ajps`, `finseraas2026_jop`, `frederiksen2024_jop`, `gaudette2025_ajps`, `gift2026_jeps`, `mbozi2025_jeps`, `thomas2024_ajps`, `vecchiato2025_jeps`, `youthwings2026_jop`) is accurately labeled `non_uniform`, `restricted_uniform`, or `conditional` with observed shares documented; `harmonized.parquet` values were left untouched.

---

## 4. Pre-Gate-2 Reconciliation & PRISMA Attrition (`data/screening_log.csv` & `data/exclusions.csv`)

Deterministic dual-source discovery across Harvard Dataverse journal collections and Crossref (2018–2026, Tracks A–C), stratified deterministically into `Queue1_Elite` ($M_1 = 220$), `Queue2_NonConjoint` ($M_2 = 32$), and `Queue3_Conjoint` ($M_3 = 75$), and ordered strictly by ascending `SHA-256(f"{normalized_doi}|clustered_errors_A4_v1")` interleaved round-robin (`APSR -> AJPS -> JOP -> PA -> JEPS`), yielded **327 unique published articles**.

- **`worldbank2024_apsr` Provenance Resolution:** Verified in Harvard Dataverse (`doi:10.7910/DVN/U090WG`) under its true published APSR (2025) article DOI `10.1017/s0003055424000376` (replacing an earlier draft typo `10.1017/s0003055424000285`). Under the single unified Crossref + Dataverse discovery rule (§4.2 keywords), it enters `Queue1_Elite` deterministically at **rank 136** (`cand_queue1_136`) and is **RETAINED** in `data/registry.csv` (and available for A6's worked example).
- **Strict Sequential Stopping Ranks:**
  - `Queue1_Elite`: **`K_1 = 220 / 220`** (exhaustively screened ranks `1..220`, `0 E14`, **31 INCLUDED**, `189 E01–E13`)
  - `Queue2_NonConjoint`: **`K_2 = 32 / 32`** (exhaustively screened ranks `1..32`, `0 E14`, **2 INCLUDED**, `30 E01–E13`)
  - `Queue3_Conjoint`: **`K_3 = 0 / 75`** (all 75 items assigned `E14_QUOTA_MET_UNSCREENED` with zero skips, since `Queue1_Elite` + `Queue2_NonConjoint` already yielded 33 usable unique articles exceeding every §4.3 quota and the 25–30 corpus ceiling)
- **Corpus Additions (+20 from `Queue1_Elite`):** `vecchiato2025_jeps`, `horiuchi2018_pa`, `frederiksen2024_jop`, `debruin2025_apsr`, `eggers2018_jop`, `martin2021_jeps`, `cordell2026_ajps`, `castanhosilva2023_jeps`, `costa2021_ajps`, `peterson2018_jop`, `gaudette2025_ajps`, `mbozi2025_jeps`, `gift2026_jeps`, `neuner2026_jeps`, `thomas2024_ajps`, `jiang2026_apsr`, `barnett2025_jop`, `mayne2026_apsr`, `hartmann2026_jop`, `driscoll2022_jop`.
- **Corpus Removals (-13 former `Queue3_Conjoint` studies, directories deleted under `K_3 = 0`):** `blankshain2025_apsr`, `partycomp2020_ajps`, `ofosu2026_jop`, `frederiksen2022_apsr`, `bansak2018_pa`, `ornstein2025_jeps`, `paci2026_ajps`, `bowen2023_jop`, `jung2025_apsr`, `alizade2026_ajps`, `hartmann2024_pa`, `cso2023_jeps`, `doherty2019_jop`.

| Disposition / Exclusion Code | `Queue1_Elite` ($K_1=220$) | `Queue2_NonConjoint` ($K_2=32$) | `Queue3_Conjoint` ($K_3=0$) | **Total** |
| :--- | :---: | :---: | :---: | :---: |
| **`INCLUDED` (`data/registry.csv`)** | **31** | **2** | **0** | **33** |
| `E02_NOT_REPEATED_SURVEY_EXP` | 153 | 21 | 0 | **174** |
| `E03_RESP_LEVEL_RAND` | 19 | 7 | 0 | **26** |
| `E04_NON_INDEP_ROUNDS` | 2 | 0 | 0 | **2** |
| `E06_NO_PUBLIC_DATA` | 1 | 0 | 0 | **1** |
| **`E09_PII_DETECTED` (Purged & Escalated)** | **9** | **2** | **0** | **11** |
| `E11_NON_LINEAR_ONLY_ESTIMAND` | 3 | 0 | 0 | **3** |
| `E12_SMALL_N_OR_DEGENERATE` | 1 | 0 | 0 | **1** |
| `E13_DUPLICATE_OR_SUPERSEDED` | 1 | 0 | 0 | **1** |
| `E14_QUOTA_MET_UNSCREENED` | 0 | 0 | 75 | **75** |
| **Total (`data/screening_log.csv`)** | **220** | **32** | **75** | **327** |

Exact 1-to-1 partition: `33 included (data/registry.csv) + 294 excluded/unscreened (data/exclusions.csv) = 327 (data/screening_log.csv)`, zero DOI overlap, zero out-of-queue studies.

---

## 5. Licensing & Derivative Redistribution Summary (§8.1)

Zero candidate studies triggered `E08_LICENSE_RESTRICTED`. Derivative redistribution rights are tracked explicitly per study in `redistribution_permitted`:

| Verified License Category | Studies ($n$) | Secondary Analysis Permitted | Derivative Redistribution (`redistribution_permitted`) | Archiving Action for Manuscript Replication Package |
| :--- | :---: | :---: | :---: | :--- |
| `CC0 1.0` | **22** | Yes | **`true`** | Harmonized `harmonized.parquet` derivatives may be bundled directly in the public replication archive. |
| `Harvard Dataverse AJPS Notice (limited info)` | **5** | Yes (journal replication terms) | **`false`** | Do not redistribute derivative microdata publicly; supply automated fetch-and-harmonize script pointing to original Dataverse DOI. |
| `Harvard Dataverse APSR / Restricted TOU (no external redistribution)` | **3** | Yes (journal replication terms) | **`false`** | Do not redistribute derivative microdata publicly; supply automated fetch-and-harmonize script pointing to original Dataverse DOI. |
| `Unknown (Harvard Dataverse limited-use TOU)` | **2** | Yes (journal replication terms) | **`false`** | Do not redistribute derivative microdata publicly; supply automated fetch-and-harmonize script pointing to original Dataverse DOI. |
| `CC BY-NC 4.0` | **1** | Yes (non-commercial) | **`false`** | Conservatively flagged `false` for public derivative bundling; supply fetch-and-harmonize script pointing to original Dataverse DOI. |

---

## 6. Sanitized PII Incident Escalations (`E09_PII_DETECTED` — §8.2 & §10.2)

Eleven screened candidate archives in `Queue1_Elite` (9) and `Queue2_NonConjoint` (2) triggered the zero-tolerance PII screen upon download (3 from initial screening + 8 newly discovered during exhaustive `Queue1_Elite` screening). Every raw and intermediate file for all flagged archives was **immediately and permanently deleted locally**, zero raw PII values were logged or retained anywhere in the workspace, and all 11 incidents are escalated to A0/PI (note: two earlier Queue 3 PII archives, `10.1017/xps.2020.30` and `10.1017/xps.2025.10006`, are now unscreened at `K_3 = 0` in `Queue3_Conjoint`, and their previously purged local files remain permanently absent):

| Candidate ID | Article DOI | Citation | Journal | Year | Repository URL | Flagged File & Column / PII Class (Sanitized) |
| :--- | :--- | :--- | :---: | :---: | :--- | :--- |
| `cand_queue1_033` | `10.1086/737779` | Gagnon et al. (2025) | JOP | 2025 | https://doi.org/10.7910/DVN/E4OOYT | `first_survey_formatted.rds` (`last_name`, n=40,512); `follow_up_survey_formatted.rds` (`last_name`, n=15,738); `follow_up_survey_rakuten.tab` (`IPAddress` n=3,229, `Recipient*`/`ExternalReference` n=2, GPS lat/lon n=3,027) |
| `cand_queue1_045` | `10.1017/xps.2020.19` | Freire et al. (2021) | JEPS | 2021 | https://doi.org/10.7910/DVN/VTA5OA | `freire-mignozzetti-skarbek.RData`: GPS columns `cj.LocationLatitude`, `cj.LocationLongitude` (n=7,462; elite sample) |
| `cand_queue1_048` | `10.1086/736335` | Carr (2026) | JOP | 2026 | https://doi.org/10.7910/DVN/2TZKB3 | `study1_JOP.tab` (`IPAddress` n=1,122, GPS lat/lon n=1,121); `study2_JOP.tab` (`IPAddress` n=1,253, GPS lat/lon n=1,170) |
| `cand_queue1_114` | `10.1017/xps.2023.40` | Miller & Smith (2025) | JEPS | 2025 | https://doi.org/10.7910/DVN/KA7DLE | `Study1_Raw.csv` (email regex in `Q100`, n=2); `Study2_Raw.csv` (`RecipientLastName`, `RecipientFirstName`, `RecipientEmail`, `ExternalReference`, n=2 each) |
| `cand_queue1_121` | `10.1086/729943` | Holland et al. (2024) | JOP | 2024 | https://doi.org/10.7910/DVN/PZZB1Z | `colombia_clean.RDS` (`ip_address`, `latitude`, `longitude`, `home_phone`, n=1,005 each); `venezuelans_clean.RDS` (`ip_address`, `latitude`, `longitude`, n=1,612 each) |
| `cand_queue1_125` | `10.1086/716301` | Gerber et al. (2022) | JOP | 2022 | https://doi.org/10.7910/DVN/X5RBRB | `gpt_jop_replication.tab` (`ipaddress`, GPS lat/lon, `phone`, n=1,613 each); `gpt_replication_pooled.tab` (`ipaddress`, GPS lat/lon, `phone`, n=4,839 each) |
| `cand_queue1_132` | `10.1086/723996` | Bracic et al. (2023) | JOP | 2023 | https://doi.org/10.7910/DVN/WDQB4C | `conjoint_judgesdata.tab`: `IPAddress` (n=5,169), `Recipient*`/`ExternalReference` (n=1), GPS lat/lon (n=4,437) |
| `cand_queue1_144` | `10.1086/735437` | Vargiu et al. (2026) | JOP | 2026 | https://doi.org/10.7910/DVN/SJL3S8 | `DataPretest.tab`: `IPAddress` (n=2,007), GPS lat/lon (n=2,006), `workerId` (n=2,006) |
| `cand_queue1_213` | `10.1086/740724` | Suntay (2026) | JOP | 2026 | https://doi.org/10.7910/DVN/8GBESJ | `pretest.RData`: `pretest.IPAddress`, `pretest.LocationLatitude`, `pretest.LocationLongitude` (n=446 each) |
| `cand_queue2_005` | `10.1017/xps.2023.18` | Krakowski & Kursani (2024) | JEPS | 2024 | https://doi.org/10.7910/DVN/KD3ZUN | `kosovo_survey.tab`: GPS columns `LATITUDE`, `LONGITUDE` (n=2,405) |
| `cand_queue2_019` | `10.1017/pan.2021.16` | Porter & Velez (2022) | PA | 2022 | https://doi.org/10.7910/DVN/4PYOXP | `placebo_experiment.csv`: email-address regex matches in `placebo.text` (n=7) |

---

## 7. Blinding Attestation & A5 Pre-Registration Firewall (§4.3 & §10.1)

- **A4 Blinding Compliance:** Throughout candidate discovery, exhaustive sequential screening, headline reproduction, and harmonization, A4 remained **strictly blinded** to all downstream audit estimands: $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios were never computed or inspected.
- **A5 Pre-Registration Firewall:** Per `status/gate_log.md`, `audit/analysis_plan.md` was frozen pre-data at SHA-256 `b67b23771488e635301308dd4fa050de7dc1e3661b721dd117e40e0c5725ed06` before any `data/<study>/` folder or `data/registry.csv` existed. **A5 must not access files under `data/<study>/` until Gate 2 is signed off by A7/PI and the reconciled Phase 2 hashes below are frozen in `status/gate_log.md` and `status/sha256_manifest.txt`.**

---

## 8. Gate 2 Freeze Checksums (SHA-256)

Core reconciled corpus tables (verified deterministically by `make verify-data`):
- `data/registry.csv`: `18b35554a7d95da3d654038275341dbc86c63eb0913ff47558644287c67f5950`
- `data/exclusions.csv`: `d84b05ef3e25f1162a4031459d29b44452759babfd45a752fe5c46bd8bb3f32b`
- `data/screening_log.csv`: `61ba326814f6ae67862a786acfd41670c5404f03ad2075fbc1509ecdf2001d1b`
- All 33 `data/<study>/harmonized.parquet` SHA-256 hashes are recorded in the `harmonized_sha256` column of `data/registry.csv` and verified live by `make verify-data`.
