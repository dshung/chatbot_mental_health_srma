# Pre-registration deviations log

Every change from the prior state of `meta_analysis/loneliness_rct/` and
`osf_data/` is logged here. Each entry: what changed, why, magnitude, and
whether the change is decision-stable.

## 1. Variance-formula switch (HO substitute-*g* + ad-hoc → Borenstein 2009)

- **What changed.** The prior `primary_effects.csv` used an inconsistent mix
  of variance formulas: Hedges & Olkin 1985's substitute-*g* form for Path A
  / B rows, Borenstein 2009 for one row, and one historically unreproducible
  value (see entry 2). The canonical state uses Borenstein, Hedges, Higgins
  & Rothstein (2009, eq. 4.18-4.22) for every SMD-style path. Path D
  (Ho 2025) is unaffected because it derives SE from the reported CI.
- **Why.** Modern textbook standard; equivalent to
  `metafor::escalc(measure="SMD", vtype="LS2")`; the inconsistent mix had
  no defensible methodological rationale beyond historical accident.
- **Magnitude.** 4th--5th decimal of vi for 5 of 6 rows; Study 6 reproduces
  by construction.
- **Decision-stability.** Pooled REML *g* shifts from -0.3122 to -0.3124
  (|Delta| = 2.2e-4, well under the |Delta| < 0.01 acceptance criterion);
  sign and significance unchanged (see `README.md` "Variance-formula
  robustness").

## 2. Freitas Study 5 prior CSV value (vi = 0.004371) replaced

- **What changed.** The prior `primary_effects.csv` value `vi=0.004371` for
  `freitas_2012_s5` is unreproducible from any standard variance formula
  applied to the reported inputs (`d=0.50`, `n=492/448`). Replaced with the
  canonical Borenstein value `vi=0.004391`. The `prior_csv_unreproducible`
  column in `effect_audit.csv` is `true` for this row.
- **Why.** Reproducibility requirement: every vi must be derivable from
  documented inputs by the documented formula.
- **Magnitude.** Delta vi = +2.0e-5; negligible at the 4th-decimal level.
- **Decision-stability.** Decision-stable.

## 3. Freitas Study 6 per-arm allocation assumption

- **What changed.** Study 6 reports total N = 713 but not per-arm allocation.
  We adopt `n_intervention = 357` and `n_comparator = 356` with the boolean
  flag `n_assumed_equal_from_total = true` recorded in
  `extracted_inputs.csv` and surfaced in `effect_audit.csv` and
  `extracted_inputs.md`.
- **Why.** The Borenstein variance is symmetric in (n1, n2) at fixed total,
  so the assumption affects vi by less than 1e-6; the assumption must
  nevertheless be logged for review.
- **Magnitude.** Imperceptible to 6 decimal places.
- **Decision-stability.** Stable.

## 4. Guingrich 2025 rounding fix

- **What changed.** The prior CSV value `vi=0.025792` was effectively
  computed from rounded *g*/SE intermediates. The canonical computation
  recomputes from the SHA-256-pinned raw data (`dat.csv`) under the
  Borenstein formula, yielding `vi=0.025555`.
- **Why.** Rounding intermediates before computing Var(*g*) produces a
  spurious 4th-decimal shift. Recomputing end-to-end from raw data with
  pinned SHA-256 eliminates the issue.
- **Magnitude.** Delta vi = -2.4e-4.
- **Decision-stability.** Stable.

## 5. Sign-convention contract made explicit

- **What changed.** The prior CSV implicitly assumed
  "negative-favors-intervention" but did not enforce it. The canonical state
  introduces a closed enum `source_sign_convention` per row, a
  `TARGET_CONVENTION = "neg_favors_intervention"` constant, and a
  `sign_flipped` audit column. The forest-plot display flip in
  `run_meta_analysis.R` is now explicitly documented as a *second*,
  display-only flip; both files carry comments to prevent silent double-flip
  on future edits.
- **Why.** Sign coupling between the Python derivation and R display was a
  hidden bug class; making it explicit removes the risk.
- **Magnitude.** No effect on values; affects only documentation and
  guard-rails.
- **Decision-stability.** Stable.

## 6. `analysis_n` source-of-truth shift (R → Python)

- **What changed.** `analysis_n` was previously recomputed inside
  `run_meta_analysis.R` from a regex match against the free-text
  `design_type` string (`grepl("crossover", ...)`). It now ships from
  `derive_effects.py` and is read directly by the R script. `design_type`
  itself is now a closed enum
  `{parallel_rct, parallel_multi_arm_rct, longitudinal_rct,
   post_test_only_rct, counterbalanced_within_subject_crossover,
   factorial_rct}` validated on read.
- **Why.** A single source of truth for sample-size logic; the regex
  coupling was brittle.
- **Magnitude.** None on values (the regex happened to match correctly).
- **Decision-stability.** Stable.

## 7. Excluded-studies relocation (`effect_audit.csv` → `exclusions.csv`)

- **What changed.** The three excluded primary records (`lu_332`,
  `fang_2005`, `kirk_2073`) used to live in `effect_audit.csv` with
  `in_primary_pool = false`. They now live in a dedicated `exclusions.csv`
  with structured reasons; `effect_audit.csv` contains only included rows.
- **Why.** Separates "primary pool" from "exclusion record" cleanly; allows
  per-table schemas to differ.
- **Magnitude.** No effect on the meta-analytic estimate.
- **Decision-stability.** Stable.

## 8. Crossover SE sensitivity for Ho 2025 added

- **What changed.** A new sensitivity analysis re-pools the random-effects
  estimate after replacing Ho 2025's CI-derived vi with the within-subject
  Borenstein 2009 (ch. 5) variance for *rho* in {0.3, 0.5, 0.7}. Results
  in `README.md` under "Ho 2025 crossover SE sensitivity".
- **Why.** The CI-derived SE assumes a within-subject correlation embedded
  in the source paper's reporting; reviewers may legitimately ask for the
  *rho*-sensitivity. Pre-emptively reporting it removes a review-cycle
  delay.
- **Magnitude.** Pooled *g* shifts by 0.0046 across the *rho* range
  (-0.3155 at *rho*=0.3 to -0.3078 at *rho*=0.7).
- **Decision-stability.** Stable: all four scenarios (as-reported + three
  *rho* values) reject the null at alpha = 0.05 with the same sign.

## 9. `osf_data/` script retirement

- **What changed.** Three scripts under `osf_data/` overlapped or duplicated
  the canonical pipeline:
  - `osf_data/freitas_effect_sizes.py` -- converted to a thin
    runtime-deprecated wrapper that prints a pointer to
    `meta_analysis/loneliness_rct/derive_effects.py` and exits with
    non-zero status. The CSV of inputs for Studies 3, 5, 6 has moved into
    `extracted_inputs.csv`.
  - `osf_data/guingrich_2024/compute_loneliness_effect.py` -- converted to
    the same deprecation wrapper; the Day 21 sum-score computation lives in
    `derive_effects.py::derive_path_c_raw_data`.
  - `osf_data/meta_analysis_loneliness.py` -- deleted (entirely superseded
    by `run_meta_analysis.R`'s `metafor::rma` REML model).
- **Why.** A publication-grade repo cannot ship two implementations of the
  same computation; reviewers must not be left to guess which is canonical.
- **Magnitude.** No effect on values (the supplement bundle uses only
  `derive_effects.py` + `run_meta_analysis.R`).
- **Decision-stability.** Stable.
