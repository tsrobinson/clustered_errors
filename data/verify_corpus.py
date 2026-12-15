#!/usr/bin/env python3
"""Deterministic integrity, provenance, contiguity, schema, PII, and blinding audit
for the reconciled Phase 2 replication corpus.

Verifies all deliverables defined in data/inclusion_protocol.md (v1.1) §§2–9 and
Pre-Gate-2 Reconciliation (Option 1 — Strict Queue Contiguity & Deterministic Provenance):
  - data/screening_log.csv (exact 15 columns, 327 candidates across 3 queues)
  - data/registry.csv (exact 45 columns, strict enums, quotas, Tier 1 M/q checks)
  - data/exclusions.csv (exact 12 columns, valid exclusion codes, zero DOI overlap, zero PII leaks)
  - Exact 1-to-1 partition: screening_log.csv == registry.csv (INCLUDED) U exclusions.csv (E01-E14)
  - Exact deterministic ordering: recomputed SHA-256(f"{doi}|clustered_errors_A4_v1") +
    round-robin APSR -> AJPS -> JOP -> PA -> JEPS interleaving per queue matching queue_rank 1..M_q
  - Strict contiguity per queue: max(rank of INCLUDED or E01-E13) < min(rank of E14), zero gaps
  - Exact directory parity under data/ (zero orphan study folders, zero purged PII dirs)
  - data/<study>/{harmonized.parquet, attributes.json, repro_check.md, [harmonized_preview.csv]}
  - Zero banned PII column names or value patterns across all harmonized Parquets and CSV logs
  - P2-CLOSE-MINOR-2 check: no attribute labeled "uniform" deviates >5 pp from uniform

Strictly blinded: never computes C, sigma_tau^2, heterogeneity p-values, or clustered-to-HC2 SE ratios.
"""

from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"

REG_COLS = [
    "study_id", "article_doi", "citation_short", "authors", "year", "journal",
    "repo_url", "repo_doi", "license", "redistribution_permitted",
    "design_family", "design_subtype", "n_respondents", "n_tasks_nominal",
    "profiles_per_task", "j_rounds_nominal", "j_rounds_median", "j_rounds_min",
    "j_rounds_max", "unequal_j", "n_obs", "n_attributes", "n_nonbaseline_levels",
    "randomization_restrictions", "randomization_notes", "outcome_type",
    "outcome_scale", "population_type", "sampling_frame", "m_population_size",
    "m_source_tier", "m_source_citation", "q_documented", "has_weights",
    "weight_description", "orig_estimator", "orig_se_type",
    "orig_subgroup_het_reported", "orig_subgroup_het_summary", "repro_status",
    "repro_max_est_diff", "repro_max_se_rel_diff", "pii_check_passed",
    "harmonized_path", "harmonized_sha256",
]

EX_COLS = [
    "candidate_id", "article_doi", "citation_short", "journal", "year",
    "search_track", "screen_queue", "screen_stage", "exclusion_code",
    "exclusion_reason_detail", "repo_url", "screen_date",
]

LOG_COLS = [
    "candidate_id", "screen_queue", "queue_rank", "article_doi", "citation_short",
    "journal", "year", "search_track", "doi_sha256", "disposition", "study_id",
    "screen_stage", "exclusion_reason_detail", "repo_url", "screen_date",
]

ROUND_ROBIN_JOURNALS = ["APSR", "AJPS", "JOP", "PA", "JEPS"]
VALID_JOURNALS = set(ROUND_ROBIN_JOURNALS)
VALID_QUEUES = ["Queue1_Elite", "Queue2_NonConjoint", "Queue3_Conjoint"]
VALID_DESIGN_FAMILY = {"conjoint", "non_conjoint_rm"}
VALID_DESIGN_SUBTYPE = {
    "conjoint_forced_choice", "conjoint_rating", "repeated_vignette",
    "multi_round_factorial", "multi_round_task_game",
}
VALID_OUTCOME_TYPE = {
    "binary_forced_choice", "binary_independent",
    "continuous_rating", "ordinal_rating_ols",
}
VALID_RESTR_TOKENS = {
    "profile_constraints", "no_tie_profiles", "non_uniform_probs", "stratified",
}
VALID_POP_TYPE = {"finite_elite", "finite_non_elite", "general_population"}
VALID_M_TIER = {
    "author_exact_frame", "external_official",
    "elite_undocumented_M", "general_pop_asymptotic",
}
VALID_REPRO_STATUS = {"PASS_EXACT", "PASS_MINOR_DIFF"}
VALID_EX_CODES = {
    "E01_OUT_OF_SCOPE_VENUE_YEAR", "E02_NOT_REPEATED_SURVEY_EXP",
    "E03_RESP_LEVEL_RAND", "E04_NON_INDEP_ROUNDS", "E05_STRUCTURAL_CARRYOVER",
    "E06_NO_PUBLIC_DATA", "E07_MISSING_KEY_VARS", "E08_LICENSE_RESTRICTED",
    "E09_PII_DETECTED", "E10_REPRO_FAILED", "E11_NON_LINEAR_ONLY_ESTIMAND",
    "E12_SMALL_N_OR_DEGENERATE", "E13_DUPLICATE_OR_SUPERSEDED",
    "E14_QUOTA_MET_UNSCREENED",
}

BANNED_COL_RE = re.compile(
    r"(first_?name|last_?name|recipient|email|e_mail|ip_?address|locationlat|locationlon|"
    r"latitude|longitude|phone|mobile|street|postal|zipcode|\bzip\b|ssn|national_?id|"
    r"worker_?id|mturk|prolific|externalreference)",
    re.IGNORECASE,
)
EMAIL_RE = re.compile(r"[\w.+-]+@[\w.-]+\.[A-Za-z]{2,}")
IPV4_RE = re.compile(r"\b(?:(?:25[0-5]|2[0-4]\d|[01]?\d\d?)\.){3}(?:25[0-5]|2[0-4]\d|[01]?\d\d?)\b")
PROLIFIC_HEX_RE = re.compile(r"^[0-9a-f]{24}$")
SYNTH_RESP_RE = re.compile(r"^resp_\d{5}$")

PURGED_SLUGS = [
    "freire2021_jeps",
    "placebo2022_pa",
    "horvath2022_jeps",
    "kosovo2024_jeps",
    "ferrari2025_jeps",
    "gagnon2025_jop",
    "carr2026_jop",
    "miller2025_jeps",
    "holland2024_jop",
    "gerber2022_jop",
    "bracic2023_jop",
    "vargiu2026_jop",
    "suntay2026_jop",
]

HASH_SALT = "clustered_errors_A4_v1"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def doi_sort_hash(doi: str) -> str:
    norm = str(doi).strip().lower()
    return hashlib.sha256(f"{norm}|{HASH_SALT}".encode("utf-8")).hexdigest()


def main() -> int:
    errors: list[str] = []

    reg_path = DATA_DIR / "registry.csv"
    ex_path = DATA_DIR / "exclusions.csv"
    log_path = DATA_DIR / "screening_log.csv"
    readme_path = DATA_DIR / "README.md"

    for req in (reg_path, ex_path, log_path, readme_path):
        if not req.exists() or req.stat().st_size == 0:
            errors.append(f"Missing or empty required deliverable: {req}")
    if errors:
        for e in errors:
            print(f"[FAIL] {e}")
        return 1

    # 1. Verify data/registry.csv
    reg = pd.read_csv(reg_path, keep_default_na=True, na_values=["NA", ""])
    if list(reg.columns) != REG_COLS:
        errors.append(f"registry.csv columns mismatch: got {len(reg.columns)} cols")

    n_studies = len(reg)
    n_unique_dois = reg["article_doi"].astype(str).str.strip().str.lower().nunique()
    if n_studies < 20 or n_unique_dois < 20:
        errors.append(f"Corpus total quota failed: studies={n_studies}, unique_dois={n_unique_dois}")
    if reg["study_id"].nunique() != n_studies:
        errors.append("Duplicate study_id in registry.csv")
    if n_unique_dois != n_studies:
        errors.append("Duplicate article_doi in registry.csv")

    n_tier12 = int(reg["m_source_tier"].isin({"author_exact_frame", "external_official"}).sum())
    n_noncj = int((reg["design_family"] == "non_conjoint_rm").sum())
    if n_tier12 < 5:
        errors.append(f"Stratum 1 finite-population Tier 1/2 quota failed: {n_tier12} < 5")
    if n_noncj < 5:
        errors.append(f"Stratum 2 non-conjoint RM quota failed: {n_noncj} < 5")

    # Enum checks
    for col, allowed in [
        ("journal", VALID_JOURNALS),
        ("design_family", VALID_DESIGN_FAMILY),
        ("design_subtype", VALID_DESIGN_SUBTYPE),
        ("outcome_type", VALID_OUTCOME_TYPE),
        ("population_type", VALID_POP_TYPE),
        ("m_source_tier", VALID_M_TIER),
        ("repro_status", VALID_REPRO_STATUS),
    ]:
        bad = set(reg[col].dropna()) - allowed
        if bad:
            errors.append(f"registry.csv invalid {col} values: {bad}")

    if not reg["year"].between(2018, 2026).all():
        errors.append("registry.csv contains publication years outside 2018-2026")
    if not (reg["pii_check_passed"] == True).all():
        errors.append("registry.csv has pii_check_passed != True")

    for _, row in reg.iterrows():
        sid = str(row["study_id"])
        restr = str(row["randomization_restrictions"])
        if restr != "none":
            toks = set(restr.split(";"))
            if not toks.issubset(VALID_RESTR_TOKENS):
                errors.append(f"{sid}: invalid randomization_restrictions '{restr}'")

        tier = str(row["m_source_tier"])
        if tier in ("author_exact_frame", "external_official"):
            m_val = row["m_population_size"]
            q_val = row["q_documented"]
            n_val = int(row["n_respondents"])
            if pd.isna(m_val) or pd.isna(q_val) or not (0 < n_val <= m_val):
                errors.append(f"{sid}: invalid Tier 1/2 M={m_val}, N={n_val}, q={q_val}")
            elif abs(q_val - (n_val / m_val)) > 1e-5:
                errors.append(f"{sid}: q_documented={q_val} != N/M={n_val/m_val:.6f}")
        elif tier == "general_pop_asymptotic":
            if pd.isna(row["q_documented"]) or float(row["q_documented"]) != 0.0:
                errors.append(f"{sid}: general_pop_asymptotic must have q_documented=0.0")
        elif tier == "elite_undocumented_M":
            if pd.notna(row["q_documented"]):
                errors.append(f"{sid}: elite_undocumented_M must have q_documented=NA")

    # 2. Verify directory parity under data/ (zero orphan folders)
    disk_dirs = {d.name for d in DATA_DIR.iterdir() if d.is_dir() and not d.name.startswith(".")}
    reg_sids = set(reg["study_id"].astype(str))
    orphan_dirs = disk_dirs - reg_sids
    missing_dirs = reg_sids - disk_dirs
    if orphan_dirs:
        errors.append(f"Orphan study directories under data/ not in registry.csv: {sorted(orphan_dirs)}")
    if missing_dirs:
        errors.append(f"Missing study directories under data/ listed in registry.csv: {sorted(missing_dirs)}")

    # 3. Verify each study folder, Parquet, attributes.json, repro_check.md, PII, and hashes
    total_obs_verified = 0
    for _, row in reg.iterrows():
        sid = str(row["study_id"])
        sdir = DATA_DIR / sid
        pq_path = sdir / "harmonized.parquet"
        aj_path = sdir / "attributes.json"
        rc_path = sdir / "repro_check.md"
        pv_path = sdir / "harmonized_preview.csv"

        for f in (pq_path, aj_path, rc_path):
            if not f.exists() or f.stat().st_size == 0:
                errors.append(f"{sid}: missing or empty {f.name}")
                continue

        actual_sha = sha256_file(pq_path)
        if actual_sha != str(row["harmonized_sha256"]):
            errors.append(f"{sid}: parquet SHA-256 mismatch (disk={actual_sha}, reg={row['harmonized_sha256']})")

        pq = pd.read_parquet(pq_path)
        total_obs_verified += len(pq)

        req_pq_cols = {"study_id", "respondent", "task", "profile", "round", "outcome", "weight"}
        missing_cols = req_pq_cols - set(pq.columns)
        if missing_cols:
            errors.append(f"{sid}: parquet missing required columns {missing_cols}")

        attr_cols = [c for c in pq.columns if c.startswith("attr_")]
        if len(attr_cols) != int(row["n_attributes"]):
            errors.append(f"{sid}: attr_* count {len(attr_cols)} != registry {row['n_attributes']}")

        resp_vals = pq["respondent"].astype(str)
        if not resp_vals.map(lambda s: bool(SYNTH_RESP_RE.match(s))).all():
            errors.append(f"{sid}: non-synthetic respondent ID detected")
        if pq.duplicated(subset=["respondent", "round"]).any():
            errors.append(f"{sid}: duplicate (respondent, round) rows detected")

        n_resp = int(pq["respondent"].nunique())
        n_obs = int(len(pq))
        j_counts = pq.groupby("respondent").size()
        t_counts = pq.groupby("respondent")["task"].nunique()
        if n_resp != int(row["n_respondents"]) or n_obs != int(row["n_obs"]):
            errors.append(f"{sid}: count mismatch pq=({n_resp},{n_obs}) vs reg=({row['n_respondents']},{row['n_obs']})")
        if n_resp < 30:
            errors.append(f"{sid}: N={n_resp} < 30")
        pct_j2 = float((j_counts >= 2).mean())
        pct_t2 = float((t_counts >= 2).mean())
        if pct_j2 < 0.80:
            errors.append(f"{sid}: pct(J_i >= 2)={pct_j2:.4f} < 0.80")
        if int(row["profiles_per_task"]) >= 2 and pct_t2 < 0.80:
            errors.append(f"{sid}: pct(T_i >= 2)={pct_t2:.4f} < 0.80")
        if n_obs <= 10000 and (not pv_path.exists() or pv_path.stat().st_size == 0):
            errors.append(f"{sid}: N_obs={n_obs} <= 10,000 missing harmonized_preview.csv")

        if pq["outcome"].isna().any():
            errors.append(f"{sid}: NA values found in outcome")
        if pq["weight"].isna().any() or (pq["weight"] <= 0).any():
            errors.append(f"{sid}: non-positive or NA weights found")

        for col in pq.columns:
            if BANNED_COL_RE.search(col):
                errors.append(f"{sid}: banned PII column name '{col}'")
            if pq[col].dtype == object or str(pq[col].dtype) == "string":
                uniq_vals = pd.Series(pq[col].dropna().astype(str).unique())
                if uniq_vals.str.contains(EMAIL_RE).any():
                    errors.append(f"{sid}: email pattern detected in column '{col}'")
                if uniq_vals.str.contains(IPV4_RE).any():
                    errors.append(f"{sid}: IPv4 pattern detected in column '{col}'")
                if uniq_vals.map(lambda s: bool(PROLIFIC_HEX_RE.match(s))).any():
                    errors.append(f"{sid}: 24-hex Prolific/MongoDB ID pattern detected in column '{col}'")

        aj = json.loads(aj_path.read_text())
        aj_attrs = aj.get("attributes", {})
        if set(aj_attrs.keys()) != set(attr_cols):
            errors.append(f"{sid}: attributes.json keys {set(aj_attrs.keys())} != parquet attr_* {set(attr_cols)}")
        total_nb = sum(len(v.get("levels", [])) for v in aj_attrs.values())
        if total_nb != int(row["n_nonbaseline_levels"]):
            errors.append(f"{sid}: attributes.json non-baseline contrasts {total_nb} != registry {row['n_nonbaseline_levels']}")
        for ac, meta in aj_attrs.items():
            if not meta.get("baseline"):
                errors.append(f"{sid}: attributes.json missing baseline for {ac}")
            declared = {str(meta.get("baseline"))} | {str(lv) for lv in meta.get("levels", [])}
            observed = set(pq[ac].dropna().astype(str).unique())
            if not observed.issubset(declared):
                errors.append(f"{sid}: {ac} observed levels {observed - declared} not declared in attributes.json")
            # P2-CLOSE-MINOR-2 check: no attribute labeled "uniform" may deviate > 5 pp from uniform
            if str(meta.get("assignment_probabilities", "uniform")) == "uniform":
                vc = pq[ac].dropna().astype(str).value_counts(normalize=True)
                if len(vc) > 0:
                    max_dev = float((vc - (1.0 / len(vc))).abs().max())
                    if max_dev > 0.05:
                        errors.append(f"{sid}: {ac} labeled 'uniform' in attributes.json but empirical max_dev={max_dev:.4f} > 0.05")

    # 4. Verify data/exclusions.csv
    ex = pd.read_csv(ex_path, keep_default_na=True, na_values=["NA", ""])
    if list(ex.columns) != EX_COLS:
        errors.append(f"exclusions.csv columns mismatch: got {list(ex.columns)}")
    ex_dois = ex["article_doi"].astype(str).str.strip().str.lower()
    reg_dois = reg["article_doi"].astype(str).str.strip().str.lower()
    if ex_dois.nunique() != len(ex):
        errors.append("Duplicate article_doi rows in exclusions.csv")
    overlap = set(ex_dois) & set(reg_dois)
    if overlap:
        errors.append(f"DOI overlap between registry.csv and exclusions.csv: {overlap}")
    bad_codes = set(ex["exclusion_code"].dropna()) - VALID_EX_CODES
    if bad_codes:
        errors.append(f"Invalid exclusion codes in exclusions.csv: {bad_codes}")
    ex_details = ex["exclusion_reason_detail"].fillna("").astype(str)
    if ex_details.str.contains(EMAIL_RE).any():
        errors.append("Email pattern leaked into exclusions.csv exclusion_reason_detail")
    if ex_details.str.contains(IPV4_RE).any():
        errors.append("IPv4 pattern leaked into exclusions.csv exclusion_reason_detail")

    # 5. Verify data/screening_log.csv — exact 1-to-1 partition, SHA-256 round-robin ordering, strict contiguity
    log = pd.read_csv(log_path, keep_default_na=True, na_values=["NA", ""])
    if list(log.columns) != LOG_COLS:
        errors.append(f"screening_log.csv columns mismatch: got {list(log.columns)}")
    log_dois = log["article_doi"].astype(str).str.strip().str.lower()
    if log_dois.nunique() != len(log):
        errors.append("Duplicate article_doi rows in screening_log.csv")
    if log["candidate_id"].nunique() != len(log):
        errors.append("Duplicate candidate_id rows in screening_log.csv")
    log_details = log["exclusion_reason_detail"].fillna("").astype(str)
    if log_details.str.contains(EMAIL_RE).any() or log_details.str.contains(IPV4_RE).any():
        errors.append("PII pattern leaked into screening_log.csv exclusion_reason_detail")

    # (a) Exact 1-to-1 partition: screening_log == registry (INCLUDED) U exclusions (E01-E14)
    log_inc = log[log["disposition"] == "INCLUDED"]
    log_exc = log[log["disposition"] != "INCLUDED"]
    bad_disp = set(log_exc["disposition"].dropna()) - VALID_EX_CODES
    if bad_disp:
        errors.append(f"screening_log.csv contains invalid dispositions: {bad_disp}")
    if set(log_inc["article_doi"].str.strip().str.lower()) != set(reg_dois):
        errors.append("Partition mismatch: screening_log INCLUDED DOIs != registry.csv DOIs")
    if set(log_inc["study_id"].astype(str)) != set(reg["study_id"].astype(str)):
        errors.append("Partition mismatch: screening_log INCLUDED study_ids != registry.csv study_ids")
    if set(log_exc["article_doi"].str.strip().str.lower()) != set(ex_dois):
        errors.append("Partition mismatch: screening_log excluded DOIs != exclusions.csv DOIs")
    if len(log) != len(reg) + len(ex):
        errors.append(f"Partition count mismatch: screening_log={len(log)} != registry({len(reg)}) + exclusions({len(ex)})")

    # Cross-check exact disposition <-> exclusion_code alignment per DOI
    ex_code_map = dict(zip(ex_dois, ex["exclusion_code"].astype(str)))
    for _, r in log_exc.iterrows():
        d = str(r["article_doi"]).strip().lower()
        if ex_code_map.get(d) != str(r["disposition"]):
            errors.append(f"Disposition mismatch for {d}: log={r['disposition']} vs exclusions={ex_code_map.get(d)}")

    # (b) Exact deterministic ordering: recompute SHA-256 + round-robin APSR->AJPS->JOP->PA->JEPS per queue
    # (c) Strict contiguity: max(rank of INCLUDED or E01-E13) < min(rank of E14) with zero gaps in 1..K_q
    stopping_ranks: dict[str, tuple[int, int, int, int]] = {}
    if set(log["screen_queue"].unique()) != set(VALID_QUEUES):
        errors.append(f"Unexpected screen_queue set in screening_log.csv: {set(log['screen_queue'].unique())}")

    for qname in VALID_QUEUES:
        sub = log[log["screen_queue"] == qname].copy()
        m_q = len(sub)
        sub["doi_norm"] = sub["article_doi"].astype(str).str.strip().str.lower()
        sub["recomp_sha"] = sub["doi_norm"].map(doi_sort_hash)
        if not (sub["recomp_sha"] == sub["doi_sha256"].astype(str)).all():
            errors.append(f"{qname}: doi_sha256 mismatch against recomputed SHA-256(doi|{HASH_SALT})")

        # Exact ranks 1..M_q
        ranks_sorted = sorted(int(x) for x in sub["queue_rank"].tolist())
        if ranks_sorted != list(range(1, m_q + 1)):
            errors.append(f"{qname}: queue_rank does not form exact contiguous 1..{m_q}")

        # Exact round-robin interleaving order
        buckets = {
            j: list(sub[sub["journal"] == j].sort_values("recomp_sha")["doi_norm"])
            for j in ROUND_ROBIN_JOURNALS
        }
        expected_order: list[str] = []
        while any(buckets.values()):
            for j in ROUND_ROBIN_JOURNALS:
                if buckets[j]:
                    expected_order.append(buckets[j].pop(0))
        actual_order = list(sub.sort_values("queue_rank")["doi_norm"])
        if expected_order != actual_order:
            errors.append(f"{qname}: queue_rank ordering does not match deterministic SHA-256 round-robin interleaving")

        # Strict contiguity check
        screened = sub[sub["disposition"] != "E14_QUOTA_MET_UNSCREENED"]
        unscreened = sub[sub["disposition"] == "E14_QUOTA_MET_UNSCREENED"]
        k_q = int(screened["queue_rank"].max()) if len(screened) else 0
        if len(screened) != k_q:
            errors.append(f"{qname}: gap inside screened prefix 1..{k_q} (found {len(screened)} screened rows)")
        if len(unscreened):
            min_e14 = int(unscreened["queue_rank"].min())
            if not (k_q < min_e14 and min_e14 == k_q + 1):
                errors.append(f"{qname}: contiguity violation max_screened={k_q} vs min_E14={min_e14}")
        n_q_inc = int((sub["disposition"] == "INCLUDED").sum())
        stopping_ranks[qname] = (k_q, m_q, n_q_inc, len(unscreened))

    # 6. Verify zero residual files for all purged E09_PII_DETECTED archives under data/
    for slug in PURGED_SLUGS:
        if (DATA_DIR / slug).exists():
            errors.append(f"Purged PII study directory still exists under data/: {slug}")

    if errors:
        print(f"CORPUS VERIFICATION FAILED ({len(errors)} error(s)):")
        for e in errors:
            print(f"  [FAIL] {e}")
        return 1

    n_e09 = int((ex["exclusion_code"] == "E09_PII_DETECTED").sum())
    print("=" * 76)
    print("PHASE 2 REPLICATION CORPUS VERIFICATION (RECONCILED): ALL CHECKS PASSED")
    print("=" * 76)
    print(f"  Master screening log (3 queues):   {len(log)} candidates (1-to-1 partition: {n_studies} + {len(ex)})")
    for qname in VALID_QUEUES:
        k_q, m_q, n_q_inc, n_e14 = stopping_ranks[qname]
        print(f"    {qname:20s}: K_q={k_q:3d}/{m_q:3d} | INCLUDED={n_q_inc:2d} | E14={n_e14:2d} | Contiguity & SHA-256 RR: PASS")
    print(f"  Included studies (unique DOIs):    {n_studies} (>= 20 quota: PASS)")
    print(f"  Tier 1-2 finite-pop w/ verified M: {n_tier12} (>= 5 quota: PASS)")
    print(f"  Elite studies total (T1 + T3a):    {int((reg['population_type']=='finite_elite').sum())}")
    print(f"  Non-conjoint RM studies:           {n_noncj} (>= 5 quota: PASS)")
    print(f"  Conjoint studies:                  {int((reg['design_family']=='conjoint').sum())}")
    print(f"  Total analytic respondents (N):    {int(reg['n_respondents'].sum()):,}")
    print(f"  Total observations (N_obs):        {total_obs_verified:,}")
    print(f"  Excluded / unscreened logged:      {len(ex)} (0 DOI overlap; {n_e09} E09_PII_DETECTED purged)")
    print(f"  PII checks ({n_studies} Parquets + logs):   PASS (zero banned columns, zero PII patterns)")
    print(f"  P2-CLOSE-MINOR-2 attributes audit: PASS (zero mislabeled uniform attributes >5 pp)")
    print(f"  registry.csv SHA-256:              {sha256_file(reg_path)}")
    print(f"  exclusions.csv SHA-256:            {sha256_file(ex_path)}")
    print(f"  screening_log.csv SHA-256:         {sha256_file(log_path)}")
    print(f"  README.md SHA-256:                 {sha256_file(readme_path)}")
    print("=" * 76)
    return 0


if __name__ == "__main__":
    sys.exit(main())
