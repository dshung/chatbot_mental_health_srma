#!/usr/bin/env python3
"""
derive_effects.py - single-source-of-truth derivation of Hedges' g for the
AI-chatbot vs control loneliness meta-analysis.

Reads `extracted_inputs.csv`, dispatches each row to the correct derivation
path, and writes:
    * primary_effects.csv   - inputs to run_meta_analysis.R (yi, vi, se,
                              analysis_n, design_type, n_intervention,
                              n_comparator, label, study_id, ...)
    * effect_audit.csv      - per-row audit trail including structured
                              derivation_inputs_json and free-text
                              derivation_notes.
    * extracted_inputs.md   - human-readable supplement of the inputs.

All Hedges' g standard errors use the Borenstein, Hedges, Higgins & Rothstein
(2009, eq. 4.18-4.22) variance formula:

    J        = 1 - 3 / (4 * (n1 + n2 - 2) - 1)
    Var(d)   = (n1 + n2) / (n1 * n2)  +  d**2 / (2 * (n1 + n2))
    g        = J * d
    Var(g)   = J**2 * Var(d)
    se(g)    = sqrt(Var(g))

This is mathematically equivalent to metafor::escalc(measure="SMD",
vtype="LS2"). It is deterministic; no random numbers are used.

Sign convention contract
------------------------
TARGET_CONVENTION = "neg_favors_intervention" -- a negative Hedges' g means
the intervention reduced loneliness relative to comparator. Every input row
declares its `source_sign_convention`; the dispatcher flips iff it does not
match TARGET_CONVENTION. The flag `sign_flipped` is recorded per row.

Coupling with run_meta_analysis.R
---------------------------------
run_meta_analysis.R performs a second sign flip for the forest plot display
only (`plot_dat$yi <- -plot_dat$yi`) so that positive axis values point
toward LESS loneliness. The R-side flip is a *display* flip; this script
already delivers `yi` in target (neg-favors-intervention) convention. Do not
double-flip silently: a comment in both files documents the coupling.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Constants and enums
# ---------------------------------------------------------------------------

TARGET_CONVENTION = "neg_favors_intervention"
FORMULA_USED = "borenstein_2009"

ALLOWED_METHODS = {"reported_d", "paired_t_per_arm", "raw_data", "reported_g_ci"}

ALLOWED_DESIGN_TYPES = {
    "parallel_rct",
    "parallel_multi_arm_rct",
    "longitudinal_rct",
    "post_test_only_rct",
    "counterbalanced_within_subject_crossover",
    "factorial_rct",
}

ALLOWED_SIGN_CONVENTIONS = {
    "neg_favors_intervention",
    "pos_favors_intervention",
}

ALLOWED_SCORING_TYPES = {"item_sum"}

CROSSOVER_DESIGN = "counterbalanced_within_subject_crossover"

# Required columns per method.
REQUIRED_COLUMNS_BASE = [
    "study_id", "publication", "substudy", "design_type",
    "intervention_arm", "comparator_arm", "outcome_measure", "timepoint",
    "risk_of_bias_overall", "method", "source_sign_convention",
    "source_page", "source_table_or_text", "extraction_notes",
]

REQUIRED_BY_METHOD = {
    "reported_d": [
        "n_intervention", "n_comparator", "a_cohens_d",
    ],
    "paired_t_per_arm": [
        "n_intervention", "n_comparator",
        "b_int_m_pre", "b_int_m_post", "b_int_t_paired",
        "b_ctrl_m_pre", "b_ctrl_m_post", "b_ctrl_t_paired",
    ],
    "raw_data": [
        "c_data_path", "c_data_sha256", "c_data_source_url",
        "c_scoring_type", "c_item_prefix", "c_item_suffix",
        "c_condition_column", "c_intervention_code", "c_comparator_code",
    ],
    "reported_g_ci": [
        "n_intervention", "n_comparator",
        "d_hedges_g", "d_ci_lower", "d_ci_upper", "d_design_subtype",
    ],
}


# ---------------------------------------------------------------------------
# Dataclass
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class DerivationRecord:
    """Per-row derivation result in SOURCE sign convention.

    The dispatcher applies the sign flip (if any) afterward. All numerics
    are float; `intermediate` carries path-specific quantities for the
    audit trail.
    """

    study_id: str
    g_source_sign: float
    vi: float
    se: float
    ci_lo: float
    ci_hi: float
    intermediate: dict[str, float] = field(default_factory=dict)
    formula_used: str = FORMULA_USED
    derivation_inputs_json: str = ""
    derivation_notes: str = ""


# ---------------------------------------------------------------------------
# Core math (Borenstein 2009 eq. 4.18-4.22)
# ---------------------------------------------------------------------------

def hedges_g_borenstein(d: float, n1: int, n2: int) -> dict[str, float]:
    """Return J, g, var_d, var_g, se_g from Cohen's d under Borenstein 2009.

    Parameters
    ----------
    d : float
        Cohen's d on the between-groups scale.
    n1, n2 : int
        Per-arm sample sizes.

    Returns
    -------
    dict with keys: J, g, var_d, var_g, se_g.
    """
    if n1 <= 0 or n2 <= 0:
        raise ValueError(f"n1 and n2 must be positive; got n1={n1}, n2={n2}")
    df = n1 + n2 - 2
    if df <= 0:
        raise ValueError(f"n1 + n2 - 2 must be > 0; got {df}")
    J = 1.0 - 3.0 / (4.0 * df - 1.0)
    var_d = (n1 + n2) / (n1 * n2) + d * d / (2.0 * (n1 + n2))
    g = J * d
    var_g = J * J * var_d
    se_g = math.sqrt(var_g)
    return {"J": J, "g": g, "var_d": var_d, "var_g": var_g, "se_g": se_g}


def _ci_normal(g: float, se: float, z: float = 1.96) -> tuple[float, float]:
    """Normal-approx 95% CI; widely used downstream display."""
    return g - z * se, g + z * se


# ---------------------------------------------------------------------------
# Path A: reported between-group Cohen's d
# ---------------------------------------------------------------------------

def derive_path_a_reported_d(d: float, n1: int, n2: int) -> DerivationRecord:
    """Path A. Convert reported between-group Cohen's d to Hedges' g
    (Borenstein 2009). Sign is preserved from the source.
    """
    parts = hedges_g_borenstein(d, n1, n2)
    g, vi, se = parts["g"], parts["var_g"], parts["se_g"]
    ci_lo, ci_hi = _ci_normal(g, se)
    notes = (
        f"reported d={d:.4f}; n1={n1}, n2={n2}; "
        f"J={parts['J']:.6f}; g={g:.6f}; "
        f"Borenstein Var(d)={parts['var_d']:.6f}, vi=Var(g)={vi:.6f}; se={se:.6f}."
    )
    inputs_json = json.dumps(
        {"path": "a_reported_d", "d": d, "n1": n1, "n2": n2,
         "J": parts["J"], "var_d": parts["var_d"]},
        sort_keys=True,
    )
    return DerivationRecord(
        study_id="",
        g_source_sign=g,
        vi=vi, se=se, ci_lo=ci_lo, ci_hi=ci_hi,
        intermediate={"d": d, **{k: parts[k] for k in ("J", "var_d", "var_g", "se_g")}},
        derivation_inputs_json=inputs_json,
        derivation_notes=notes,
    )


# ---------------------------------------------------------------------------
# Path B: paired-t per arm (back-derive change SDs, pool, compute d)
# ---------------------------------------------------------------------------

def _sd_change_from_paired_t(m_pre: float, m_post: float, t_paired: float,
                             n: int) -> float:
    """Back-derive SD of change scores from |t_paired| and the mean change.

    For a one-sample t on change scores: |t| = |mean_change| * sqrt(n) / SD_change.
    Therefore SD_change = |mean_change| * sqrt(n) / |t|.
    """
    mean_change = m_pre - m_post
    if t_paired <= 0:
        raise ValueError(f"t_paired must be > 0 (use absolute value); got {t_paired}")
    if n <= 1:
        raise ValueError(f"n must be > 1; got {n}")
    return abs(mean_change) * math.sqrt(n) / t_paired


def derive_path_b_paired_t(m_pre_int: float, m_post_int: float, t_int: float,
                           n_int: int,
                           m_pre_ctrl: float, m_post_ctrl: float, t_ctrl: float,
                           n_ctrl: int) -> DerivationRecord:
    """Path B. Back-derive each arm's change-score SD from the paired-t
    statistic, then compute Cohen's d on the between-arm change-score
    difference using the pooled SD-of-change.

    Sign returned is in pos_favors_intervention convention WHEN the outcome
    is coded such that lower = better (e.g. UCLA loneliness sum-score):
    positive d means the intervention arm reduced more from pre to post.
    """
    change_int = m_pre_int - m_post_int
    change_ctrl = m_pre_ctrl - m_post_ctrl
    sd_change_int = _sd_change_from_paired_t(m_pre_int, m_post_int, t_int, n_int)
    sd_change_ctrl = _sd_change_from_paired_t(m_pre_ctrl, m_post_ctrl, t_ctrl, n_ctrl)
    sp_change = math.sqrt(
        ((n_int - 1) * sd_change_int**2 + (n_ctrl - 1) * sd_change_ctrl**2)
        / (n_int + n_ctrl - 2)
    )
    if sp_change <= 0:
        raise ValueError("pooled SD of change is non-positive; check inputs")
    diff = change_int - change_ctrl
    d = diff / sp_change
    parts = hedges_g_borenstein(d, n_int, n_ctrl)
    g, vi, se = parts["g"], parts["var_g"], parts["se_g"]
    ci_lo, ci_hi = _ci_normal(g, se)
    notes = (
        f"change_int={change_int:.4f} (sd={sd_change_int:.4f}); "
        f"change_ctrl={change_ctrl:.4f} (sd={sd_change_ctrl:.4f}); "
        f"pooled sd_change={sp_change:.4f}; "
        f"d={d:.4f}; J={parts['J']:.6f}; g={g:.6f}; "
        f"Borenstein vi={vi:.6f}; se={se:.6f}."
    )
    inputs_json = json.dumps(
        {
            "path": "b_paired_t",
            "n_int": n_int, "n_ctrl": n_ctrl,
            "m_pre_int": m_pre_int, "m_post_int": m_post_int, "t_int": t_int,
            "m_pre_ctrl": m_pre_ctrl, "m_post_ctrl": m_post_ctrl, "t_ctrl": t_ctrl,
            "change_int": change_int, "change_ctrl": change_ctrl,
            "sd_change_int": sd_change_int, "sd_change_ctrl": sd_change_ctrl,
            "sp_change": sp_change, "d": d,
            "J": parts["J"], "var_d": parts["var_d"],
        },
        sort_keys=True,
    )
    return DerivationRecord(
        study_id="",
        g_source_sign=g,
        vi=vi, se=se, ci_lo=ci_lo, ci_hi=ci_hi,
        intermediate={
            "change_int": change_int, "change_ctrl": change_ctrl,
            "sd_change_int": sd_change_int, "sd_change_ctrl": sd_change_ctrl,
            "sp_change": sp_change, "d": d,
            **{k: parts[k] for k in ("J", "var_d", "var_g", "se_g")},
        },
        derivation_inputs_json=inputs_json,
        derivation_notes=notes,
    )


# ---------------------------------------------------------------------------
# Path C: raw participant-level data
# ---------------------------------------------------------------------------

def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def derive_path_c_raw_data(data_path: str | Path,
                           scoring_type: str,
                           item_prefix: str,
                           item_suffix: str,
                           condition_column: str,
                           intervention_code: Any,
                           comparator_code: Any,
                           workdir: Path | None = None) -> DerivationRecord:
    """Path C. Compute Hedges' g from participant-level raw data.

    For `scoring_type == "item_sum"`, the outcome per participant is the
    sum (per-row, requires at least one non-missing item) of all numeric
    columns whose names start with `item_prefix` and end with `item_suffix`.

    Sign returned is (M_intervention - M_comparator) / sp; when the outcome
    is coded so HIGHER = WORSE (e.g. UCLA loneliness sum), positive d means
    the intervention is worse than comparator -- i.e. negative d favors
    intervention. This is already the TARGET_CONVENTION
    ("neg_favors_intervention") for loneliness-style outcomes; the dispatcher
    should be told `source_sign_convention=neg_favors_intervention` and will
    not flip.
    """
    if scoring_type not in ALLOWED_SCORING_TYPES:
        raise ValueError(
            f"unknown scoring_type {scoring_type!r}; allowed: {sorted(ALLOWED_SCORING_TYPES)}"
        )
    input_path_str = str(data_path)
    p = Path(data_path)
    if workdir is not None and not p.is_absolute():
        p = (workdir / p).resolve()
    if not p.exists():
        raise FileNotFoundError(f"raw data file not found: {p}")
    sha = _sha256_file(p)
    dat = pd.read_csv(p)
    if condition_column not in dat.columns:
        raise KeyError(f"condition column {condition_column!r} not in data columns")
    item_cols = [
        c for c in dat.columns
        if c.startswith(item_prefix) and c.endswith(item_suffix) and "_score" not in c
    ]
    if not item_cols:
        raise ValueError(
            f"no item columns match prefix={item_prefix!r}, suffix={item_suffix!r}"
        )
    scored = dat[item_cols].apply(pd.to_numeric, errors="coerce").sum(axis=1, min_count=1)
    intervention_mask = dat[condition_column] == intervention_code
    comparator_mask = dat[condition_column] == comparator_code
    s_int = scored[intervention_mask].dropna()
    s_ctrl = scored[comparator_mask].dropna()
    n_int, n_ctrl = int(len(s_int)), int(len(s_ctrl))
    if n_int < 2 or n_ctrl < 2:
        raise ValueError(f"need >=2 rows per arm; got {n_int}, {n_ctrl}")
    m_int, m_ctrl = float(s_int.mean()), float(s_ctrl.mean())
    sd_int = float(s_int.std(ddof=1))
    sd_ctrl = float(s_ctrl.std(ddof=1))
    sp = math.sqrt(
        ((n_int - 1) * sd_int**2 + (n_ctrl - 1) * sd_ctrl**2) / (n_int + n_ctrl - 2)
    )
    if sp <= 0:
        raise ValueError("pooled SD is non-positive; check raw data")
    d = (m_int - m_ctrl) / sp
    parts = hedges_g_borenstein(d, n_int, n_ctrl)
    g, vi, se = parts["g"], parts["var_g"], parts["se_g"]
    ci_lo, ci_hi = _ci_normal(g, se)
    notes = (
        f"raw data items={len(item_cols)}; n_int={n_int}, n_ctrl={n_ctrl}; "
        f"M_int={m_int:.4f} (SD={sd_int:.4f}); M_ctrl={m_ctrl:.4f} (SD={sd_ctrl:.4f}); "
        f"sp={sp:.4f}; d={d:.4f}; J={parts['J']:.6f}; g={g:.6f}; "
        f"Borenstein vi={vi:.6f}; se={se:.6f}; sha256={sha}."
    )
    inputs_json = json.dumps(
        {
            "path": "c_raw_data",
            "data_path": input_path_str,
            "data_sha256": sha,
            "scoring_type": scoring_type,
            "item_prefix": item_prefix, "item_suffix": item_suffix,
            "n_items_matched": len(item_cols),
            "condition_column": condition_column,
            "intervention_code": intervention_code,
            "comparator_code": comparator_code,
            "n_int": n_int, "n_ctrl": n_ctrl,
            "m_int": m_int, "m_ctrl": m_ctrl,
            "sd_int": sd_int, "sd_ctrl": sd_ctrl,
            "sp": sp, "d": d,
            "J": parts["J"], "var_d": parts["var_d"],
        },
        sort_keys=True,
    )
    return DerivationRecord(
        study_id="",
        g_source_sign=g,
        vi=vi, se=se, ci_lo=ci_lo, ci_hi=ci_hi,
        intermediate={
            "n_int": n_int, "n_ctrl": n_ctrl,
            "m_int": m_int, "m_ctrl": m_ctrl,
            "sd_int": sd_int, "sd_ctrl": sd_ctrl,
            "sp": sp, "d": d,
            "data_sha256_at_derivation": sha,
            **{k: parts[k] for k in ("J", "var_d", "var_g", "se_g")},
        },
        derivation_inputs_json=inputs_json,
        derivation_notes=notes,
    )


# ---------------------------------------------------------------------------
# Path D: reported g and CI (e.g. crossover)
# ---------------------------------------------------------------------------

def derive_path_d_reported_g_ci(g: float, ci_lo: float, ci_hi: float,
                                n1: int, n2: int,
                                design_subtype: str) -> DerivationRecord:
    """Path D. Compute Var(g) directly from the reported 95% CI half-width
    (z=1.96), preserving the as-reported SE rather than imputing rho for
    crossover designs. The Borenstein-style closed-form Var(g) is reported
    in the intermediate dict for comparison but vi is taken from the CI.
    """
    if not (ci_lo <= g <= ci_hi):
        raise ValueError(
            f"reported g={g} is not inside CI [{ci_lo}, {ci_hi}]; check input"
        )
    half_width = (ci_hi - ci_lo) / 2.0
    se = half_width / 1.96
    vi = se * se
    parts = hedges_g_borenstein(g, n1, n2)  # comparison only
    notes = (
        f"reported g={g}, CI=[{ci_lo}, {ci_hi}], n1={n1}, n2={n2}; "
        f"se=(ci_hi-ci_lo)/2/1.96={se:.6f}; vi=se^2={vi:.6f}; "
        f"design_subtype={design_subtype}; "
        f"(Borenstein closed-form Var(g) at n1=n2 = {parts['var_g']:.6f} for reference only)."
    )
    inputs_json = json.dumps(
        {
            "path": "d_reported_g_ci",
            "g": g, "ci_lo": ci_lo, "ci_hi": ci_hi,
            "n1": n1, "n2": n2,
            "design_subtype": design_subtype,
            "se_from_ci": se, "vi_from_ci": vi,
            "borenstein_var_g_reference": parts["var_g"],
        },
        sort_keys=True,
    )
    return DerivationRecord(
        study_id="",
        g_source_sign=g,
        vi=vi, se=se, ci_lo=ci_lo, ci_hi=ci_hi,
        intermediate={
            "g_reported": g, "se_from_ci": se, "vi_from_ci": vi,
            "borenstein_var_g_reference": parts["var_g"],
            "J_reference": parts["J"], "var_d_reference": parts["var_d"],
        },
        derivation_inputs_json=inputs_json,
        derivation_notes=notes,
    )


# ---------------------------------------------------------------------------
# Crossover SE sensitivity (Ho 2025): Borenstein eq. for paired-design vi
# ---------------------------------------------------------------------------

def crossover_vi_for_rho(d: float, n: int, rho: float) -> float:
    """Borenstein 2009 Ch.5 (eq. 5.4-5.6): for a within-subject design with
    correlation rho between paired observations,

        Var(d_within) = (2 * (1 - rho) / n) * (1 + d^2 / (2*n))

    where n is the within-subject sample size. Used for crossover sensitivity
    analysis; not used as the primary variance for Ho 2025.
    """
    if not (0 < rho < 1):
        raise ValueError(f"rho must be in (0, 1); got {rho}")
    if n <= 0:
        raise ValueError(f"n must be positive; got {n}")
    return (2.0 * (1.0 - rho) / n) * (1.0 + d * d / (2.0 * n))


# ---------------------------------------------------------------------------
# Schema validation and dispatch
# ---------------------------------------------------------------------------

def _isnan(x: Any) -> bool:
    try:
        return bool(pd.isna(x))
    except (TypeError, ValueError):
        return False


def _require(row: pd.Series, cols: list[str]) -> None:
    missing = [c for c in cols if c not in row.index or _isnan(row[c]) or row[c] == ""]
    if missing:
        raise ValueError(
            f"row study_id={row.get('study_id', '?')}: missing required columns "
            f"for method={row.get('method', '?')}: {missing}"
        )


def _validate_enums(row: pd.Series) -> None:
    if row["method"] not in ALLOWED_METHODS:
        raise ValueError(f"unknown method {row['method']!r}; allowed: {sorted(ALLOWED_METHODS)}")
    if row["design_type"] not in ALLOWED_DESIGN_TYPES:
        raise ValueError(
            f"unknown design_type {row['design_type']!r}; allowed: {sorted(ALLOWED_DESIGN_TYPES)}"
        )
    if row["source_sign_convention"] not in ALLOWED_SIGN_CONVENTIONS:
        raise ValueError(
            f"unknown source_sign_convention {row['source_sign_convention']!r}; "
            f"allowed: {sorted(ALLOWED_SIGN_CONVENTIONS)}"
        )


def _coerce_bool(x: Any) -> bool:
    if isinstance(x, bool):
        return x
    if _isnan(x):
        return False
    s = str(x).strip().lower()
    if s in {"true", "1", "yes", "y"}:
        return True
    if s in {"false", "0", "no", "n", ""}:
        return False
    raise ValueError(f"cannot coerce to bool: {x!r}")


def dispatch_row(row: pd.Series, workdir: Path) -> DerivationRecord:
    """Validate per-method required columns and route the row to its
    derive_path_*() function.
    """
    _validate_enums(row)
    _require(row, REQUIRED_COLUMNS_BASE)
    method = row["method"]
    _require(row, REQUIRED_BY_METHOD[method])

    if method == "reported_d":
        rec = derive_path_a_reported_d(
            d=float(row["a_cohens_d"]),
            n1=int(row["n_intervention"]),
            n2=int(row["n_comparator"]),
        )
    elif method == "paired_t_per_arm":
        rec = derive_path_b_paired_t(
            m_pre_int=float(row["b_int_m_pre"]),
            m_post_int=float(row["b_int_m_post"]),
            t_int=float(row["b_int_t_paired"]),
            n_int=int(row["n_intervention"]),
            m_pre_ctrl=float(row["b_ctrl_m_pre"]),
            m_post_ctrl=float(row["b_ctrl_m_post"]),
            t_ctrl=float(row["b_ctrl_t_paired"]),
            n_ctrl=int(row["n_comparator"]),
        )
    elif method == "raw_data":
        rec = derive_path_c_raw_data(
            data_path=row["c_data_path"],
            scoring_type=row["c_scoring_type"],
            item_prefix=row["c_item_prefix"],
            item_suffix=row["c_item_suffix"],
            condition_column=row["c_condition_column"],
            intervention_code=_coerce_code(row["c_intervention_code"]),
            comparator_code=_coerce_code(row["c_comparator_code"]),
            workdir=workdir,
        )
        expected_sha = str(row["c_data_sha256"]).strip().lower()
        actual_sha = rec.intermediate["data_sha256_at_derivation"]
        if expected_sha and expected_sha != actual_sha:
            raise RuntimeError(
                f"SHA-256 mismatch for {row['c_data_path']!r}: input-authoring "
                f"sha={expected_sha!r}, current sha={actual_sha!r}. "
                f"Re-authoring required."
            )
    elif method == "reported_g_ci":
        rec = derive_path_d_reported_g_ci(
            g=float(row["d_hedges_g"]),
            ci_lo=float(row["d_ci_lower"]),
            ci_hi=float(row["d_ci_upper"]),
            n1=int(row["n_intervention"]),
            n2=int(row["n_comparator"]),
            design_subtype=str(row["d_design_subtype"]),
        )
    else:  # pragma: no cover - guarded by _validate_enums above
        raise AssertionError(f"unreachable method {method}")

    return DerivationRecord(
        study_id=row["study_id"],
        g_source_sign=rec.g_source_sign,
        vi=rec.vi, se=rec.se, ci_lo=rec.ci_lo, ci_hi=rec.ci_hi,
        intermediate=rec.intermediate,
        formula_used=rec.formula_used,
        derivation_inputs_json=rec.derivation_inputs_json,
        derivation_notes=rec.derivation_notes,
    )


def _coerce_code(x: Any) -> Any:
    """Cast intervention_code/comparator_code to int if it parses cleanly,
    else leave as string. Allows both `0`/`1` and `"control"`/`"chatbot"`.
    """
    s = str(x).strip()
    if s == "":
        return s
    try:
        return int(float(s))
    except (TypeError, ValueError):
        return s


# ---------------------------------------------------------------------------
# Sign flip
# ---------------------------------------------------------------------------

def apply_sign_flip(rec: DerivationRecord,
                    source_convention: str) -> tuple[float, float, float, bool]:
    """Return (g_target, ci_lo_target, ci_hi_target, sign_flipped)."""
    if source_convention == TARGET_CONVENTION:
        return rec.g_source_sign, rec.ci_lo, rec.ci_hi, False
    return -rec.g_source_sign, -rec.ci_hi, -rec.ci_lo, True


# ---------------------------------------------------------------------------
# analysis_n
# ---------------------------------------------------------------------------

def compute_analysis_n(design_type: str, n_intervention: int, n_comparator: int) -> int:
    """Sample-size denominator for forest-plot display.

    Crossover designs report a single within-subject N; parallel designs
    report the sum across arms. Coupling: the regex `grepl("crossover", ...)`
    that previously lived in run_meta_analysis.R is replaced by this closed
    enum match.
    """
    if design_type == CROSSOVER_DESIGN:
        return int(n_intervention)
    return int(n_intervention) + int(n_comparator)


# ---------------------------------------------------------------------------
# Reconciliation with prior CSV (kept for the audit trail)
# ---------------------------------------------------------------------------

PRIOR_CSV_VI = {
    "freitas_2012_s3": 0.039313,
    "freitas_2012_s4": 0.005962,
    "freitas_2012_s5": 0.004371,
    "freitas_2012_s6": 0.005708,
    "guingrich_2024":  0.025792,
    "ho_2361":         0.020408,
}

PRIOR_UNREPRODUCIBLE = {"freitas_2012_s5"}


# ---------------------------------------------------------------------------
# Writers
# ---------------------------------------------------------------------------

LABELS = {
    "freitas_2012_s3": "Freitas 2024 Study 3",
    "freitas_2012_s4": "Freitas 2024 Study 4 Day 5",
    "freitas_2012_s5": "Freitas 2024 Study 5",
    "freitas_2012_s6": "Freitas 2024 Study 6",
    "guingrich_2024":  "Guingrich 2025",
    "ho_2361":         "Ho 2025",
}


def build_outputs(inputs: pd.DataFrame, workdir: Path
                  ) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (primary_effects_df, effect_audit_df)."""
    primary_rows: list[dict[str, Any]] = []
    audit_rows: list[dict[str, Any]] = []

    for _, row in inputs.iterrows():
        rec = dispatch_row(row, workdir=workdir)
        g_target, ci_lo_target, ci_hi_target, sign_flipped = apply_sign_flip(
            rec, row["source_sign_convention"]
        )

        # Per-method derivation_method label (audit only).
        derivation_method = f"path_{row['method']}_{FORMULA_USED}"

        # Sample-size logic.
        if row["method"] == "raw_data":
            n_int = int(rec.intermediate["n_int"])
            n_ctrl = int(rec.intermediate["n_ctrl"])
        else:
            n_int = int(row["n_intervention"])
            n_ctrl = int(row["n_comparator"])
        analysis_n = compute_analysis_n(row["design_type"], n_int, n_ctrl)

        # Reconciliation with prior CSV.
        prior_vi = PRIOR_CSV_VI.get(row["study_id"])
        delta_vi = (rec.vi - prior_vi) if prior_vi is not None else None
        prior_unreproducible = row["study_id"] in PRIOR_UNREPRODUCIBLE

        label = LABELS.get(row["study_id"], row["study_id"])

        primary_rows.append({
            "study_id": row["study_id"],
            "label": label,
            "publication": row["publication"],
            "substudy": row["substudy"],
            "design_type": row["design_type"],
            "yi": g_target,
            "vi": rec.vi,
            "se": rec.se,
            "n_intervention": n_int,
            "n_comparator": n_ctrl,
            "analysis_n": analysis_n,
            "effect_source": derivation_method,
            "notes": rec.derivation_notes,
        })

        audit_rows.append({
            "study_id": row["study_id"],
            "publication": row["publication"],
            "substudy": row["substudy"],
            "design_type": row["design_type"],
            "intervention_arm": row["intervention_arm"],
            "comparator_arm": row["comparator_arm"],
            "outcome_measure": row["outcome_measure"],
            "timepoint": row["timepoint"],
            "risk_of_bias_overall": row["risk_of_bias_overall"],
            "method": row["method"],
            "derivation_method": derivation_method,
            "formula_used": rec.formula_used,
            "source_sign_convention": row["source_sign_convention"],
            "target_sign_convention": TARGET_CONVENTION,
            "sign_flipped": sign_flipped,
            "g": g_target,
            "vi": rec.vi,
            "se": rec.se,
            "ci_lo": ci_lo_target,
            "ci_hi": ci_hi_target,
            "n_intervention": n_int,
            "n_comparator": n_ctrl,
            "analysis_n": analysis_n,
            "n_assumed_equal_from_total": _coerce_bool(row.get("n_assumed_equal_from_total", False)),
            "prior_csv_vi": prior_vi,
            "delta_vi_from_prior": delta_vi,
            "prior_csv_unreproducible": prior_unreproducible,
            "data_sha256_at_derivation":
                rec.intermediate.get("data_sha256_at_derivation", ""),
            "data_sha256_at_input_authoring":
                "" if _isnan(row.get("c_data_sha256", ""))
                else str(row.get("c_data_sha256", "") or ""),
            "source_page": row["source_page"],
            "source_table_or_text": row["source_table_or_text"],
            "extraction_notes": row["extraction_notes"],
            "derivation_notes": rec.derivation_notes,
            "derivation_inputs_json": rec.derivation_inputs_json,
        })

    return pd.DataFrame(primary_rows), pd.DataFrame(audit_rows)


def render_extracted_inputs_md(inputs: pd.DataFrame, primary: pd.DataFrame
                               ) -> str:
    """Render a one-section-per-row markdown file with only populated cells.
    This is the human-readable supplement of inputs for reviewers.
    """
    lines = [
        "# Extracted inputs to the loneliness-RCT meta-analysis",
        "",
        "Auto-generated by `derive_effects.py` from `extracted_inputs.csv`. "
        "Do not edit by hand; edit the CSV and re-run.",
        "",
        f"Target sign convention: **{TARGET_CONVENTION}** "
        "(negative Hedges' g favors the intervention arm; lower loneliness).",
        "",
        f"Variance formula: **{FORMULA_USED}** "
        "(Borenstein, Hedges, Higgins & Rothstein 2009, eq. 4.18--4.22).",
        "",
    ]

    primary_by_id = {r["study_id"]: r for _, r in primary.iterrows()}

    for _, row in inputs.iterrows():
        sid = row["study_id"]
        method = row["method"]
        method_label = {
            "reported_d": "Path A (reported between-group d)",
            "paired_t_per_arm": "Path B (paired-t per arm)",
            "raw_data": "Path C (raw participant-level data)",
            "reported_g_ci": "Path D (reported g and 95% CI)",
        }[method]
        lines.append(f"## {sid} -- {method_label}")
        lines.append("")
        lines.append(
            f"- Publication: {row['publication']} ({row['substudy']})"
        )
        lines.append(f"- Design: `{row['design_type']}`")
        lines.append(f"- Outcome: {row['outcome_measure']} at {row['timepoint']}")
        lines.append(f"- Intervention arm: {row['intervention_arm']}")
        lines.append(f"- Comparator arm: {row['comparator_arm']}")

        # Sample sizes block (skip for raw_data: ns are computed from data).
        if method != "raw_data":
            n_int = int(row["n_intervention"])
            n_ctrl = int(row["n_comparator"])
            assumed = _coerce_bool(row.get("n_assumed_equal_from_total", False))
            assumed_note = " (allocation assumed equal from total N)" if assumed else ""
            lines.append(f"- N: intervention={n_int}, comparator={n_ctrl}{assumed_note}")
        else:
            pr = primary_by_id[sid]
            lines.append(
                f"- N (from raw data): intervention={int(pr['n_intervention'])}, "
                f"comparator={int(pr['n_comparator'])}"
            )

        # Path-specific block.
        if method == "reported_d":
            lines.append(f"- Reported Cohen's d: {float(row['a_cohens_d']):.4f}")
        elif method == "paired_t_per_arm":
            lines.append(
                f"- Intervention: M_pre={float(row['b_int_m_pre'])}, "
                f"M_post={float(row['b_int_m_post'])}, "
                f"|t_paired|={float(row['b_int_t_paired'])}"
            )
            lines.append(
                f"- Comparator: M_pre={float(row['b_ctrl_m_pre'])}, "
                f"M_post={float(row['b_ctrl_m_post'])}, "
                f"|t_paired|={float(row['b_ctrl_t_paired'])}"
            )
        elif method == "raw_data":
            lines.append(f"- Data path: `{row['c_data_path']}`")
            lines.append(f"- SHA-256: `{row['c_data_sha256']}`")
            lines.append(f"- Data source URL: {row['c_data_source_url']}")
            lines.append(
                f"- Scoring: `{row['c_scoring_type']}` over items matching "
                f"`{row['c_item_prefix']}*{row['c_item_suffix']}`; "
                f"condition column `{row['c_condition_column']}` "
                f"(intervention code `{row['c_intervention_code']}`, "
                f"comparator code `{row['c_comparator_code']}`)"
            )
        elif method == "reported_g_ci":
            lines.append(
                f"- Reported Hedges' g = {float(row['d_hedges_g']):.4f}, "
                f"95% CI = [{float(row['d_ci_lower']):.4f}, "
                f"{float(row['d_ci_upper']):.4f}]; "
                f"design subtype = `{row['d_design_subtype']}`"
            )

        lines.append(f"- Source sign convention: `{row['source_sign_convention']}`")
        lines.append(f"- Source page: {row['source_page']}")
        lines.append(f"- Source table/text: {row['source_table_or_text']}")
        lines.append(f"- Extraction notes: {row['extraction_notes']}")
        lines.append(f"- Risk of bias (overall): {row['risk_of_bias_overall']}")

        if sid in primary_by_id:
            pr = primary_by_id[sid]
            lines.append(
                f"- Derived: g = {pr['yi']:+.4f}, vi = {pr['vi']:.6f}, "
                f"se = {pr['se']:.6f} (target convention `{TARGET_CONVENTION}`)"
            )
        lines.append("")

    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--workdir", type=Path, default=None,
        help="Working directory containing extracted_inputs.csv "
             "(defaults to this script's directory)."
    )
    args = parser.parse_args(argv)

    workdir = args.workdir or Path(__file__).resolve().parent
    workdir = workdir.resolve()

    inputs_path = workdir / "extracted_inputs.csv"
    if not inputs_path.exists():
        print(f"ERROR: {inputs_path} not found", file=sys.stderr)
        return 2

    inputs = pd.read_csv(inputs_path, dtype=str, keep_default_na=False)
    # Re-add numeric NaN sentinel for empty cells so coercion downstream
    # works; we read as str to preserve enum strings, then mark blanks.
    with pd.option_context("future.no_silent_downcasting", True):
        inputs = inputs.replace({"": np.nan}).infer_objects(copy=False)

    # Resolve raw-data paths relative to the repo root (one level above
    # workdir/meta_analysis/loneliness_rct). Since c_data_path is given as
    # repo-relative ("osf_data/..."), use the repo root as the lookup base.
    repo_root = workdir.parent.parent

    primary, audit = build_outputs(inputs, workdir=repo_root)

    primary_path = workdir / "primary_effects.csv"
    audit_path = workdir / "effect_audit.csv"
    md_path = workdir / "extracted_inputs.md"

    primary.to_csv(primary_path, index=False, float_format="%.6f")
    audit.to_csv(audit_path, index=False, float_format="%.6f")
    md_path.write_text(render_extracted_inputs_md(inputs, primary))

    print(f"wrote {primary_path}")
    print(f"wrote {audit_path}")
    print(f"wrote {md_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
