# Loneliness-RCT meta-analysis: effect-size derivation supplement

This directory is a self-contained methods supplement for the AI-chatbot vs.
control random-effects meta-analysis of loneliness outcomes. It derives
Hedges' *g* and its sampling variance for every included primary study from
a single hand-authored input table, runs the random-effects model with
`metafor`, and produces audit, supplement, and sensitivity artifacts that
travel with the publication.

## Plain-language methods paragraph

> Effect sizes were derived using a single Python script (`derive_effects.py`)
> from a hand-authored CSV (`extracted_inputs.csv`). Each row's method of
> derivation is selected from a closed enum (reported Cohen's *d*; back-derived
> from per-arm paired-*t* statistics; computed from participant-level raw data;
> or reported Hedges' *g* with 95% confidence interval). The bias-corrected
> standardised mean difference (Hedges' *g*) and its sampling variance were
> computed under the textbook Borenstein, Hedges, Higgins & Rothstein (2009,
> chapter 4, eq. 4.18-4.22) formula, equivalent to
> `metafor::escalc(measure="SMD", vtype="LS2")`. Signs of effect were
> standardised to the convention "negative *g* favours the intervention arm
> (lower loneliness)" with the source-paper convention declared per row. The
> random-effects model was fit in `metafor` (Viechtbauer 2010) using REML.
> All derivations are deterministic; no random numbers are used. Code and
> inputs are version-pinned in `pyproject.toml`.

## Variance formula and citations

For two arms with sample sizes \(n_1, n_2\) and between-group Cohen's *d*:

\[
J = 1 - \frac{3}{4(n_1 + n_2 - 2) - 1}, \qquad
\mathrm{Var}(d) = \frac{n_1 + n_2}{n_1 n_2} + \frac{d^2}{2(n_1 + n_2)},
\]
\[
g = J \cdot d, \qquad \mathrm{Var}(g) = J^2 \cdot \mathrm{Var}(d),
\qquad \mathrm{SE}(g) = \sqrt{\mathrm{Var}(g)}.
\]

Citations:

- Hedges, L. V. (1981). Distribution theory for Glass's estimator of effect
  size and related estimators. *Journal of Educational Statistics*, 6(2),
  107--128.
- Hedges, L. V., & Olkin, I. (1985). *Statistical methods for meta-analysis.*
  Academic Press.
- Borenstein, M., Hedges, L. V., Higgins, J. P. T., & Rothstein, H. R.
  (2009). *Introduction to meta-analysis.* Wiley. Chapter 4
  ("Effect sizes based on means"), eq. 4.18--4.22.
- Viechtbauer, W. (2010). Conducting meta-analyses in R with the metafor
  package. *Journal of Statistical Software*, 36(3), 1--48.

Borenstein 2009 is committed to as the canonical form. Hedges & Olkin 1985's
"substitute-*g*" alternative differs only in the 4th--5th decimal of vi and
has no effect on substantive conclusions (see "Robustness" below).

## Path-by-path description with worked examples

Every input row declares `method` from `{reported_d, paired_t_per_arm,
raw_data, reported_g_ci}` and the dispatcher routes accordingly.

**Path A -- reported between-group Cohen's *d*** (`method=reported_d`).
The reported *d* is converted to Hedges' *g* by multiplying by Hedges' *J*
correction; Var(*g*) is computed from the Borenstein closed form.

Worked example (Freitas 2024 Study 5):

```
d = 0.50, n1 = 492, n2 = 448
df = 938; J = 1 - 3/3751 = 0.999200
g = 0.999200 * 0.50 = 0.499600
Var(d) = 940/(492*448) + 0.50^2/(2*940) = 0.004398
vi = Var(g) = J^2 * Var(d) = 0.004391
se = sqrt(vi) = 0.066262
```

**Path B -- per-arm paired-*t* back-derivation** (`method=paired_t_per_arm`).
When the source paper reports per-arm pre/post means and paired-*t* statistics
but no between-arm Cohen's *d* on change scores, the change-score SD per arm
is back-derived from \(\mathrm{SD}_{\Delta} = |\bar{\Delta}| \sqrt{n} / |t|\),
pooled across arms, and used to standardise the difference in change scores.

Worked example (Freitas 2024 Study 3):

```
AI arm:        M_pre=33.51, M_post=26.75, t(53)=3.85
                Delta = +6.76; SD_Delta = 6.76 * sqrt(54)/3.85 = 12.903
Do-nothing:    M_pre=41.19, M_post=46.10, |t(57)|=2.86
                Delta = -4.91; SD_Delta = 4.91 * sqrt(58)/2.86 = 13.075
Pooled SD_Delta = sqrt((53*12.903^2 + 57*13.075^2)/110) = 12.992
d = (6.76 - (-4.91)) / 12.992 = 0.898
J = 1 - 3/439 = 0.993166
g = 0.892; vi = 0.038826; se = 0.197
```

**Path C -- raw participant-level data** (`method=raw_data`). The data file
is sum-scored per the declared `c_scoring_type` over columns matching
`c_item_prefix*c_item_suffix`. Arm membership comes from `c_condition_column`
against `c_intervention_code` / `c_comparator_code`. Cohen's *d* is the
standardised between-arm mean difference at the requested timepoint; *g* and
Var(*g*) follow Borenstein 2009 as above. The SHA-256 of the input file is
recorded both at input authoring time (in `extracted_inputs.csv`) and at
each derivation run (in `effect_audit.csv`); mismatch raises a runtime error.

Worked example (Guingrich 2025, Day 21 UCLA-20 sum):

```
items sum-scored: lonely_1..20 at t-21 (20 items)
n_intervention = 78  M=19.41  SD=17.59
n_comparator   = 77  M=19.52  SD=14.47
pooled SD = sqrt((77*17.59^2 + 76*14.47^2)/153) = 16.113
d = (19.41 - 19.52)/16.113 = -0.00678
J = 0.99509;  g = -0.00674;  vi = 0.025555
SHA-256 = 5ae0a4ed279a2c3aea28c67f04d9b45499ab62019a3f430e402c591946993174
```

**Path D -- reported Hedges' *g* with 95% CI** (`method=reported_g_ci`).
The reported *g* is taken verbatim and the SE is recovered from the CI
half-width (\(\mathrm{SE} = (\mathrm{CI}_\mathrm{hi} - \mathrm{CI}_\mathrm{lo}) / (2 \cdot 1.96)\)).
For crossover designs the as-reported SE already reflects the
within-subject correlation implicit in the source paper's CI computation;
the Borenstein closed-form Var(*g*) is reported alongside *for reference only*.
For Ho 2025 the as-reported SE is the primary input; a *rho*-sensitivity
analysis is reported under "Sensitivity analyses".

Worked example (Ho 2025):

```
g = 0.01, 95% CI = [-0.27, 0.29], n_within = 52
half_width = 0.28;  se = 0.28/1.96 = 0.142857;  vi = 0.020408
```

## Sign-convention contract

```
TARGET_CONVENTION = "neg_favors_intervention"
```

A negative Hedges' *g* in `primary_effects.csv` means the intervention arm
reduced loneliness relative to comparator. Each input row declares its
source-paper convention from the closed enum
`{neg_favors_intervention, pos_favors_intervention}`. The dispatcher flips
*g* and its CI iff `source_sign_convention != TARGET_CONVENTION`; the flag
`sign_flipped` is recorded per row in `effect_audit.csv`.

The forest plot in `run_meta_analysis.R` performs a second sign flip purely
for display, so the x-axis points toward "Less lonely" for the reader. The
display flip is documented in both files; do not move it back into the
derivation step.

## Determinism

All derivations are deterministic; no random numbers are used. The same
`extracted_inputs.csv` + `osf_data/guingrich_2024/dat.csv` (verified by
SHA-256) always produce byte-identical `primary_effects.csv` and
`effect_audit.csv` outputs.

## Reproducibility

Run order:

```bash
python derive_effects.py        # generates primary_effects.csv, effect_audit.csv, extracted_inputs.md
python -m unittest test_derive_effects.py -v
Rscript run_meta_analysis.R     # generates meta_results.txt, forest_primary.png
```

Pinned versions (from `pyproject.toml` and the run-of-record):

- Python 3.10 or newer (run-of-record: 3.12.8 on Apple Silicon)
- `pandas == 2.3.3`, `numpy == 2.3.5`
- R 4.5.2; `metafor == 5.0-1`

## Primary result (canonical state)

Random-effects REML pooled across k = 6 effects from 5 publications:

| Quantity | Value |
|---|---|
| Pooled Hedges' *g* | -0.3124 |
| Standard error | 0.1262 |
| 95% CI | [-0.5598, -0.0651] |
| *z*; *p* | -2.4755; 0.0133 |
| tau^2 (REML) | 0.0803 |
| I^2 | 89.24% |
| Q(df=5); *p* | 31.3455; <.0001 |

Negative *g* indicates the AI-chatbot arm reduced loneliness relative to
comparator. Significant at alpha = 0.05.

## Sensitivity analyses

### Variance-formula robustness

The pooled estimate is decision-stable across the choice of variance
formula (prior CSV's inconsistent mix vs. canonical Borenstein 2009).

| Scenario | vi source | Pooled *g* | 95% CI | *p* |
|---|---|---|---|---|
| Prior CSV | Inconsistent mix (HO substitute-*g* + Borenstein + unreproducible) | -0.3122 | [-0.5591, -0.0653] | 0.0132 |
| Canonical | Borenstein 2009 (eq. 4.18-4.22) | -0.3124 | [-0.5598, -0.0651] | 0.0133 |

Delta in pooled *g* = -0.00022. Sign and significance unchanged.
Acceptance criterion (|Delta g_pooled| < 0.01 and conclusion-stable) is met.

### Ho 2025 crossover SE sensitivity

For Ho 2025 (within-subject crossover), the as-reported CI-derived SE assumes
a within-subject correlation embedded in the source paper's CI computation.
We re-pool under Borenstein 2009 chapter 5 (eq. 5.4-5.6) within-subject
variance \(\mathrm{Var}(d_{within}) = (2(1-\rho)/n)(1 + d^2/(2n))\) for
\(\rho \in \{0.3, 0.5, 0.7\}\).

| ρ | Ho vi | Pooled *g* | 95% CI | *p* |
|---|---|---|---|---|
| as-reported (CI-derived) | 0.020408 | -0.3124 | [-0.5598, -0.0651] | 0.0133 |
| 0.3 | 0.026923 | -0.3155 | [-0.5619, -0.0690] | 0.0121 |
| 0.5 | 0.019231 | -0.3118 | [-0.5594, -0.0643] | 0.0135 |
| 0.7 | 0.011538 | -0.3078 | [-0.5567, -0.0589] | 0.0153 |

All four scenarios reject the null at alpha = 0.05 in the same direction.
The substantive conclusion is stable across the plausible *rho* range.

### Design-based sensitivity (already in `meta_results.txt`)

- Excluding the crossover study (Ho): pooled *g* = -0.3724 [-0.6356, -0.1093],
  *p* = 0.0055.
- Excluding the post-test-only study (Freitas S6): pooled *g* = -0.2949
  [-0.6073, 0.0175], *p* = 0.0643.
- Leave-one-out diagnostics are printed in `meta_results.txt`.

## Reference deltas vs. prior CSV (under Borenstein)

| `study_id` | Prior vi | Borenstein vi | Delta |
|---|---|---|---|
| `freitas_2012_s3` | 0.039313 | 0.038826 | -4.9e-4 |
| `freitas_2012_s4` | 0.005962 | 0.005948 | -1.4e-5 |
| `freitas_2012_s5` | 0.004371 | 0.004391 | +2.0e-5 |
| `freitas_2012_s6` | 0.005708 | 0.005710 | +2e-6 (reproduces) |
| `guingrich_2024`  | 0.025792 | 0.025555 | -2.4e-4 |
| `ho_2361`         | 0.020408 | 0.020408 | 0 (Path D unchanged) |

Borenstein commits to a consistent formula across all SMD-style paths.
By construction it reproduces Study 6 (which was historically computed this
way) and shifts S3, S5, and Guingrich in the 4th--5th decimal of vi.

## Path C data integrity

Every Path C row records:

1. `c_data_sha256` -- SHA-256 of the input file at the time of input
   authoring.
2. `c_data_source_url` -- canonical URL (OSF DOI / repository link) where the
   file can be re-downloaded.
3. `data_sha256_at_derivation` (in `effect_audit.csv`) -- SHA-256 computed at
   every run.

A mismatch between `data_sha256_at_input_authoring` and
`data_sha256_at_derivation` raises a runtime error: the input must be
re-authored from the current data file rather than silently re-computed.

## Supplement bundle (what travels with the publication)

The publication releases this bundle. Each file is reproducible from the
others under the listed dependencies.

- `extracted_inputs.csv` -- single source of truth (hand-authored).
- `exclusions.csv` -- excluded primary records with reasons (hand-authored).
- `pyproject.toml` -- pinned dependency versions.
- `derive_effects.py` -- derivation tool (~600 lines, fully unit-tested).
- `test_derive_effects.py` -- unit tests + acceptance test against the
  reference deltas table.
- `primary_effects.csv` *(generated)* -- inputs to `metafor`, including
  `analysis_n`.
- `effect_audit.csv` *(generated)* -- per-row audit trail incl. machine-
  checkable `derivation_inputs_json` and human-readable `derivation_notes`.
- `extracted_inputs.md` *(generated)* -- one-section-per-row markdown for
  reviewers.
- `run_meta_analysis.R` -- meta-analysis driver (REML in `metafor`).
- `meta_results.txt` *(generated)* -- primary results, sensitivity analyses,
  leave-one-out.
- `forest_primary.png` *(generated)* -- forest plot.
- `README.md` -- this document.
- `DEVIATIONS.md` -- pre-registration deviations log.
- `osf_data/guingrich_2024/dat.csv` -- Path C raw data (or pointer to OSF
  DOI in `c_data_source_url` if licensing precludes redistribution).

Everything else in the wider repository is out of scope for the supplement.

## Out-of-scope

- Automated wiring from `quantitative_extraction/outputs/*.json` into
  `extracted_inputs.csv` -- the latter remains manually authored; per-study
  provenance is documented via `source_page` and `source_table_or_text`.
- Changes to `metafor` or REML model choice in `run_meta_analysis.R`.
- PRISMA flow diagram and table-of-included-studies characteristics
  (those live in the main paper).
