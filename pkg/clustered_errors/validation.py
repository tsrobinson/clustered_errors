"""Input validation, IEEE-754 float64 coercion, and non-degeneracy helpers.

Implements Section 0.1 and Section 0.2 of theory/spec.md (v1.2).
"""

from __future__ import annotations

from typing import Iterable, Literal, Sequence

import numpy as np
import pandas as pd
from scipy import stats

InferenceMode = Literal["normal", "t", "auto"]


def validate_q(q: float) -> float:
    """Validate sampled respondent share q in [0, 1]."""
    try:
        qf = float(q)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"q must be a numeric scalar in [0, 1], got {q!r}.") from exc
    if not np.isfinite(qf) or qf < 0.0 or qf > 1.0:
        raise ValueError(f"q must lie in [0, 1], got {q!r}.")
    return qf


def validate_alpha(alpha: float) -> float:
    """Validate significance level alpha in (0, 1)."""
    try:
        af = float(alpha)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"alpha must be a numeric scalar in (0, 1), got {alpha!r}.") from exc
    if not np.isfinite(af) or af <= 0.0 or af >= 1.0:
        raise ValueError(f"alpha must lie strictly in (0, 1), got {alpha!r}.")
    return af


def validate_inference_mode(inference: str) -> InferenceMode:
    """Validate inference distribution mode."""
    if inference not in ("normal", "t", "auto"):
        raise ValueError(
            f"inference must be one of 'normal', 't', or 'auto', got {inference!r}."
        )
    return inference  # type: ignore[return-value]


def resolve_inference_mode(inference: InferenceMode, n_respondents: int) -> Literal["normal", "t"]:
    """Resolve 'auto' to 't' for N <= 100 and 'normal' for N > 100."""
    if inference == "auto":
        return "t" if n_respondents <= 100 else "normal"
    return inference


def check_dataframe_columns(df: pd.DataFrame, required: Iterable[str]) -> None:
    """Ensure df is a non-empty DataFrame containing all required columns without missing values."""
    if not isinstance(df, pd.DataFrame):
        raise ValueError(f"df must be a pandas DataFrame, got {type(df).__name__}.")
    if len(df) == 0:
        raise ValueError("Input DataFrame must not be empty.")
    missing_cols = [col for col in required if col not in df.columns]
    if missing_cols:
        raise ValueError(f"Missing required column(s): {missing_cols}.")
    for col in required:
        s = df[col]
        if s.isna().any():
            raise ValueError(f"Required column {col!r} contains missing/NaN values.")


def coerce_float64_finite(series: pd.Series, name: str) -> np.ndarray:
    """Cast a Series to IEEE-754 float64 and reject NaN/inf."""
    try:
        arr = series.to_numpy(dtype=np.float64, copy=True)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Column {name!r} could not be converted to float64.") from exc
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"Column {name!r} contains NaN or non-finite values.")
    return arr


def coerce_binary_treatment(series: pd.Series, name: str) -> np.ndarray:
    """Cast treatment column to float64 and verify values lie strictly in {0, 1}."""
    arr = coerce_float64_finite(series, name)
    if not np.all((arr == 0.0) | (arr == 1.0)):
        bad = np.unique(arr[(arr != 0.0) & (arr != 1.0)])[:5]
        raise ValueError(
            f"Binary treatment column {name!r} contains values outside {{0, 1}}: {bad.tolist()}."
        )
    return arr


def check_unique_keys(df: pd.DataFrame, key_cols: Sequence[str]) -> None:
    """Reject duplicate rows on key_cols."""
    if df.duplicated(subset=list(key_cols)).any():
        raise ValueError(f"Duplicate rows detected on key columns {tuple(key_cols)}.")


def factorize_ids(series: pd.Series) -> tuple[np.ndarray, np.ndarray]:
    """Factorize arbitrary hashable IDs preserving first-seen order."""
    codes, uniques = pd.factorize(series, sort=False)
    return codes.astype(np.int64, copy=False), uniques.to_numpy()


def sample_sd(x: np.ndarray) -> float:
    """Compute sample standard deviation (ddof=1) with exact zero detection.

    Explicitly returns 0.0 when all elements are identical to eliminate
    1-ULP floating-point residuals around a constant vector.
    """
    n = x.size
    if n < 2:
        return float("nan")
    if not np.all(np.isfinite(x)):
        return float("nan")
    if np.all(x == x[0]):
        return 0.0
    mean = float(np.mean(x))
    diff = x - mean
    var = float(np.dot(diff, diff) / (n - 1))
    if var <= 0.0:
        return 0.0
    return float(np.sqrt(var))


def studentize_one_sided(
    numerator: float,
    se: float,
    n_respondents: int,
    flags: list[str],
    zero_se_flag: str = "zero_se",
) -> tuple[float, float, float]:
    """Compute one-sided upper-tail test statistic and normal / t_{N-1} p-values.

    Deliberate spec override (Section 0.2(3)): if se == 0, return NaN for
    T and p-values with flag 'zero_se' rather than +/-inf.
    """
    if not np.isfinite(numerator) or not np.isfinite(se):
        return float("nan"), float("nan"), float("nan")
    if se == 0.0:
        if zero_se_flag not in flags:
            flags.append(zero_se_flag)
        return float("nan"), float("nan"), float("nan")
    t_stat = float(numerator / se)
    p_norm = float(stats.norm.sf(t_stat))
    if n_respondents >= 2:
        p_t = float(stats.t.sf(t_stat, df=n_respondents - 1))
    else:
        p_t = float("nan")
    return t_stat, p_norm, p_t


def studentize_two_sided(
    numerator: float,
    se: float,
    n_respondents: int,
    flags: list[str],
    zero_se_flag: str = "zero_se",
) -> tuple[float, float, float]:
    """Compute two-sided test statistic and normal / t_{N-1} p-values."""
    if not np.isfinite(numerator) or not np.isfinite(se):
        return float("nan"), float("nan"), float("nan")
    if se == 0.0:
        if zero_se_flag not in flags:
            flags.append(zero_se_flag)
        return float("nan"), float("nan"), float("nan")
    t_stat = float(numerator / se)
    p_norm = float(2.0 * stats.norm.sf(abs(t_stat)))
    if n_respondents >= 2:
        p_t = float(2.0 * stats.t.sf(abs(t_stat), df=n_respondents - 1))
    else:
        p_t = float("nan")
    return t_stat, p_norm, p_t


def compute_ci(
    estimate: float,
    se: float,
    alpha: float,
    n_respondents: int,
) -> tuple[tuple[float, float], tuple[float, float]]:
    """Return ((low_norm, high_norm), (low_t, high_t)) two-sided (1 - alpha) CIs."""
    if not np.isfinite(estimate) or not np.isfinite(se) or se < 0.0:
        nan_pair = (float("nan"), float("nan"))
        return nan_pair, nan_pair
    z_crit = float(stats.norm.ppf(1.0 - alpha / 2.0))
    ci_norm = (float(estimate - z_crit * se), float(estimate + z_crit * se))
    if n_respondents >= 2:
        t_crit = float(stats.t.ppf(1.0 - alpha / 2.0, df=n_respondents - 1))
        ci_t = (float(estimate - t_crit * se), float(estimate + t_crit * se))
    else:
        ci_t = (float("nan"), float("nan"))
    return ci_norm, ci_t


def sd_ci_from_var_ci(var_ci: tuple[float, float]) -> tuple[float, float]:
    """Map variance-scale CI [L, U] to SD-scale CI [sqrt(max(L, 0)), sqrt(max(U, 0))]."""
    low, high = var_ci
    if not np.isfinite(low) or not np.isfinite(high):
        return (float("nan"), float("nan"))
    return (float(np.sqrt(max(low, 0.0))), float(np.sqrt(max(high, 0.0))))


def safe_sqrt(val: float) -> float:
    """Return sqrt(val) for finite non-negative val, else NaN."""
    if not np.isfinite(val) or val < 0.0:
        return float("nan")
    return float(np.sqrt(val))


def build_reference_dummy_matrix(
    df: pd.DataFrame,
    attributes: Sequence[str],
    reference_levels: dict[str, object] | None = None,
    pre_encoded: bool = False,
) -> tuple[np.ndarray, list[str], dict[str, object]]:
    """Construct intercept + reference-level dummy design matrix W = [1, X].

    Parameters
    ----------
    df : pd.DataFrame
        Input data table.
    attributes : Sequence[str]
        Attribute column names.
    reference_levels : dict, optional
        Mapping from attribute name to baseline level to omit. Ignored when
        ``pre_encoded=True``. If omitted for an attribute, the sorted first
        unique level (or ``0`` if the attribute is binary ``{0, 1}``) is used.
    pre_encoded : bool, default False
        If True, treat each column in ``attributes`` as an already-encoded
        numeric regressor (cast to float64) without dummy expansion.

    Returns
    -------
    W : np.ndarray of shape (n_S, 1 + K_X)
        Full design matrix with leading intercept column.
    coef_names : list[str]
        Names of the K_X non-intercept coordinates (excluding intercept).
    resolved_refs : dict[str, object]
        Baseline level used for each categorical attribute.
    """
    if not attributes:
        raise ValueError("attributes must be a non-empty sequence of column names.")
    check_dataframe_columns(df, attributes)
    n_obs = len(df)
    ref_map = dict(reference_levels) if reference_levels is not None else {}

    unknown_refs = set(ref_map) - set(attributes)
    if unknown_refs:
        raise ValueError(f"reference_levels specified unknown attribute(s): {sorted(unknown_refs)}.")

    cols: list[np.ndarray] = [np.ones(n_obs, dtype=np.float64)]
    coef_names: list[str] = []
    resolved_refs: dict[str, object] = {}

    if pre_encoded:
        for attr in attributes:
            arr = coerce_float64_finite(df[attr], attr)
            cols.append(arr)
            coef_names.append(str(attr))
        W = np.column_stack(cols).astype(np.float64, copy=False)
        return W, coef_names, resolved_refs

    for attr in attributes:
        series = df[attr]
        raw_uniques = pd.unique(series)
        try:
            uniques = sorted(raw_uniques.tolist())
        except TypeError:
            uniques = raw_uniques.tolist()
        if len(uniques) < 2:
            raise ValueError(
                f"Attribute column {attr!r} must have at least 2 distinct levels, got {len(uniques)}."
            )
        if attr in ref_map:
            ref = ref_map[attr]
            if ref not in uniques:
                raise ValueError(
                    f"Reference level {ref!r} for attribute {attr!r} not found in data levels {uniques!r}."
                )
        else:
            ref = uniques[0]
        resolved_refs[attr] = ref
        vals = series.to_numpy()
        for lvl in uniques:
            if lvl == ref:
                continue
            dummy = (vals == lvl).astype(np.float64)
            cols.append(dummy)
            coef_names.append(f"{attr}[{lvl}]")

    W = np.column_stack(cols).astype(np.float64, copy=False)
    return W, coef_names, resolved_refs


def check_balanced_rounds(
    df: pd.DataFrame,
    respondent_col: str,
    round_col: str,
    require_consecutive_int: bool = False,
) -> tuple[np.ndarray, np.ndarray, int, int, np.ndarray]:
    """Verify balanced panel with identical rounds across all respondents.

    Returns
    -------
    resp_codes : np.ndarray (n_S,)
        0..N-1 respondent index per row.
    round_pos : np.ndarray (n_S,)
        0..J-1 ordered round position per row.
    N : int
        Number of respondents.
    J : int
        Common number of rounds per respondent.
    sorted_rounds : np.ndarray (J,)
        Sorted common round labels.
    """
    resp_codes, _ = factorize_ids(df[respondent_col])
    N = int(resp_codes.max()) + 1
    round_vals = df[round_col].to_numpy()

    if require_consecutive_int:
        try:
            round_float = df[round_col].to_numpy(dtype=np.float64, copy=True)
        except (TypeError, ValueError) as exc:
            raise ValueError(
                f"Column {round_col!r} must contain ordered integers for this estimator."
            ) from exc
        if not np.all(np.isfinite(round_float)) or not np.all(np.floor(round_float) == round_float):
            raise ValueError(
                f"Column {round_col!r} must contain integer round indices."
            )
        round_vals = round_float.astype(np.int64)

    try:
        sorted_rounds = np.sort(pd.unique(round_vals))
    except TypeError as exc:
        raise ValueError(
            f"Column {round_col!r} must contain mutually orderable round identifiers."
        ) from exc

    J = int(len(sorted_rounds))
    if J < 2:
        raise ValueError(f"Balanced estimator requires J >= 2 rounds, got J = {J}.")

    if require_consecutive_int:
        diffs = np.diff(sorted_rounds)
        if not np.all(diffs == 1):
            raise ValueError(
                f"Ordered rounds must be consecutive integers (step 1), got {sorted_rounds.tolist()}."
            )

    if len(df) != N * J:
        raise ValueError(
            f"Estimator requires a balanced design (every respondent observed in all {J} rounds); "
            f"got {len(df)} rows for N = {N} respondents and {J} unique rounds."
        )

    round_to_pos = {val: idx for idx, val in enumerate(sorted_rounds.tolist())}
    round_pos = np.fromiter((round_to_pos[v] for v in round_vals.tolist()), dtype=np.int64, count=len(df))

    counts_per_resp = np.bincount(resp_codes, minlength=N)
    if not np.all(counts_per_resp == J):
        raise ValueError("Estimator requires equal J_i across all respondents.")

    # Because (respondent, round) uniqueness was already verified and every respondent
    # has J rows drawn from the J unique rounds, every respondent has the exact same set of rounds.
    return resp_codes, round_pos, N, J, sorted_rounds


def validate_respondent_constant_positive(
    series: pd.Series,
    resp_codes: np.ndarray,
    n_respondents: int,
    name: str,
) -> tuple[np.ndarray, np.ndarray]:
    """Validate strictly positive respondent-constant weights; return (obs_arr, resp_arr)."""
    obs = coerce_float64_finite(series, name)
    if np.any(obs <= 0.0):
        raise ValueError(f"Weight column {name!r} must be strictly positive.")
    first_idx = np.empty(n_respondents, dtype=np.int64)
    first_idx[resp_codes] = np.arange(len(obs), dtype=np.int64)
    resp_vals = obs[first_idx]
    if not np.allclose(obs, resp_vals[resp_codes], rtol=0.0, atol=1e-12):
        raise ValueError(
            f"Survey weight column {name!r} must be constant across all rows of each respondent."
        )
    return obs, resp_vals


def validate_respondent_constant_prob(
    series: pd.Series,
    resp_codes: np.ndarray,
    n_respondents: int,
    name: str,
) -> tuple[np.ndarray, np.ndarray]:
    """Validate respondent-constant inclusion probabilities in [0, 1]; return (obs_arr, resp_arr)."""
    obs = coerce_float64_finite(series, name)
    if np.any((obs < 0.0) | (obs > 1.0)):
        raise ValueError(f"inclusion_prob column {name!r} must lie in [0, 1].")
    first_idx = np.empty(n_respondents, dtype=np.int64)
    first_idx[resp_codes] = np.arange(len(obs), dtype=np.int64)
    resp_vals = obs[first_idx]
    if not np.allclose(obs, resp_vals[resp_codes], rtol=0.0, atol=1e-12):
        raise ValueError(
            f"inclusion_prob column {name!r} must be constant within each respondent."
        )
    return obs, resp_vals


def build_reference_dummy_matrix_meta(
    df: pd.DataFrame,
    attributes: Sequence[str],
    reference_levels: dict[str, object] | None = None,
    pre_encoded: bool = False,
) -> tuple[np.ndarray, list[str], dict[str, object], dict[str, str], dict[str, int]]:
    """Construct [1, X] plus mapping from each term name to its parent attribute and level count."""
    if not attributes:
        raise ValueError("attributes must be a non-empty sequence of column names.")
    check_dataframe_columns(df, attributes)
    n_obs = len(df)
    ref_map = dict(reference_levels) if reference_levels is not None else {}

    unknown_refs = set(ref_map) - set(attributes)
    if unknown_refs:
        raise ValueError(f"reference_levels specified unknown attribute(s): {sorted(unknown_refs)}.")

    cols: list[np.ndarray] = [np.ones(n_obs, dtype=np.float64)]
    coef_names: list[str] = []
    resolved_refs: dict[str, object] = {}
    term_to_attr: dict[str, str] = {}
    attr_n_levels: dict[str, int] = {}

    if pre_encoded:
        for attr in attributes:
            arr = coerce_float64_finite(df[attr], attr)
            cols.append(arr)
            name = str(attr)
            coef_names.append(name)
            term_to_attr[name] = name
            attr_n_levels[name] = int(len(pd.unique(arr)))
        W = np.column_stack(cols).astype(np.float64, copy=False)
        return W, coef_names, resolved_refs, term_to_attr, attr_n_levels

    for attr in attributes:
        series = df[attr]
        raw_uniques = pd.unique(series)
        try:
            uniques = sorted(raw_uniques.tolist())
        except TypeError:
            uniques = raw_uniques.tolist()
        if len(uniques) < 2:
            raise ValueError(
                f"Attribute column {attr!r} must have at least 2 distinct levels, got {len(uniques)}."
            )
        if attr in ref_map:
            ref = ref_map[attr]
            if ref not in uniques:
                raise ValueError(
                    f"Reference level {ref!r} for attribute {attr!r} not found in data levels {uniques!r}."
                )
        else:
            ref = uniques[0]
        resolved_refs[attr] = ref
        attr_n_levels[attr] = len(uniques)
        vals = series.to_numpy()
        for lvl in uniques:
            if lvl == ref:
                continue
            dummy = (vals == lvl).astype(np.float64)
            term = f"{attr}[{lvl}]"
            cols.append(dummy)
            coef_names.append(term)
            term_to_attr[term] = attr

    W = np.column_stack(cols).astype(np.float64, copy=False)
    return W, coef_names, resolved_refs, term_to_attr, attr_n_levels


def build_covariate_matrix(
    df: pd.DataFrame,
    covariates: Sequence[str],
    *,
    categorical_covariates: Sequence[str] | None = None,
    covariate_reference_levels: dict[str, object] | None = None,
) -> tuple[np.ndarray, list[str], dict[str, object]]:
    """Encode numeric and/or categorical pre-treatment covariates into a float64 matrix Z."""
    if not covariates:
        raise ValueError("covariates must be a non-empty sequence of column names.")
    cov_list = list(covariates)
    check_dataframe_columns(df, cov_list)

    cat_set = set(categorical_covariates) if categorical_covariates is not None else set()
    unknown_cats = cat_set - set(cov_list)
    if unknown_cats:
        raise ValueError(
            f"categorical_covariates specified column(s) not in covariates: {sorted(unknown_cats)}."
        )
    ref_map = dict(covariate_reference_levels) if covariate_reference_levels is not None else {}
    unknown_refs = set(ref_map) - set(cov_list)
    if unknown_refs:
        raise ValueError(
            f"covariate_reference_levels specified unknown covariate(s): {sorted(unknown_refs)}."
        )

    cols: list[np.ndarray] = []
    names: list[str] = []
    resolved_refs: dict[str, object] = {}

    for col in cov_list:
        series = df[col]
        is_cat = (
            (col in cat_set)
            or (col in ref_map)
            or isinstance(series.dtype, pd.CategoricalDtype)
            or pd.api.types.is_object_dtype(series.dtype)
            or pd.api.types.is_string_dtype(series.dtype)
        )
        if not is_cat:
            arr = coerce_float64_finite(series, col)
            cols.append(arr)
            names.append(str(col))
        else:
            raw_uniques = pd.unique(series)
            try:
                uniques = sorted(raw_uniques.tolist())
            except TypeError:
                uniques = raw_uniques.tolist()
            if len(uniques) < 2:
                raise ValueError(
                    f"Categorical covariate {col!r} must have at least 2 distinct levels, got {len(uniques)}."
                )
            if col in ref_map:
                ref = ref_map[col]
                if ref not in uniques:
                    raise ValueError(
                        f"Reference level {ref!r} for covariate {col!r} not found in data levels {uniques!r}."
                    )
            else:
                ref = uniques[0]
            resolved_refs[col] = ref
            vals = series.to_numpy()
            for lvl in uniques:
                if lvl == ref:
                    continue
                cols.append((vals == lvl).astype(np.float64))
                names.append(f"{col}[{lvl}]")

    Z = np.column_stack(cols).astype(np.float64, copy=False)
    return Z, names, resolved_refs


def augment_design_with_covariates(
    W_base: np.ndarray,
    base_names: Sequence[str],
    df: pd.DataFrame,
    resp_codes: np.ndarray,
    n_respondents: int,
    *,
    covariates: Sequence[str],
    lin: bool = False,
    categorical_covariates: Sequence[str] | None = None,
    covariate_reference_levels: dict[str, object] | None = None,
    w_resp: np.ndarray | None = None,
) -> tuple[np.ndarray, list[str], dict[str, object]]:
    """Augment W_base = [1, X] with additive or Lin-interacted covariates.

    When ``lin=True``, verifies respondent-level constancy of every encoded
    covariate column, centers each column at the respondent mean (or
    survey-weighted respondent mean when ``w_resp`` is supplied), and appends
    both centered main effects and interactions with every column of ``X``.
    """
    Z, z_names, cov_refs = build_covariate_matrix(
        df,
        covariates,
        categorical_covariates=categorical_covariates,
        covariate_reference_levels=covariate_reference_levels,
    )
    n_obs = W_base.shape[0]
    X_base = W_base[:, 1:]
    base_list = list(base_names)

    if not lin:
        W_aug = np.column_stack([W_base, Z]).astype(np.float64, copy=False)
        return W_aug, base_list + z_names, cov_refs

    first_idx = np.empty(n_respondents, dtype=np.int64)
    first_idx[resp_codes] = np.arange(n_obs, dtype=np.int64)
    Z_resp = Z[first_idx, :]  # (N, r)
    if not np.allclose(Z, Z_resp[resp_codes, :], rtol=0.0, atol=1e-12):
        raise ValueError(
            "Lin-interacted mode (lin=True) requires respondent-level covariates "
            "that are constant across rounds/tasks within each respondent."
        )

    if w_resp is None:
        Z_mean_resp = np.mean(Z_resp, axis=0)
    else:
        Z_mean_resp = np.sum(w_resp[:, None] * Z_resp, axis=0) / float(np.sum(w_resp))

    Z_tilde = Z - Z_mean_resp[None, :]
    extra_cols: list[np.ndarray] = []
    extra_names: list[str] = []

    for j_idx, z_name in enumerate(z_names):
        extra_cols.append(Z_tilde[:, j_idx])
        extra_names.append(f"{z_name}_centered")

    for k_idx, b_name in enumerate(base_list):
        x_col = X_base[:, k_idx]
        for j_idx, z_name in enumerate(z_names):
            extra_cols.append(x_col * Z_tilde[:, j_idx])
            extra_names.append(f"{b_name}:{z_name}_centered")

    W_aug = np.column_stack([W_base, *extra_cols]).astype(np.float64, copy=False)
    return W_aug, base_list + extra_names, cov_refs

