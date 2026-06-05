# Loneliness-RCT meta-analysis — code & data supplement

Code and data supplement for the systematic review and meta-analysis (SRMA)
of AI-chatbot trials on mental-health outcomes.

This repository is designed to live alongside the parent paper as a
publication-grade, fully reproducible artifact: cloning it and running two
commands regenerates every reported number, every audit row, the forest
plot, and every sensitivity analysis.

The first published meta-analysis from this SRMA is the **loneliness RCT
pool** under `meta_analysis/loneliness_rct/`. Future quantitative pools
(e.g. depression, anxiety, social functioning) will live as sibling
directories under `meta_analysis/` and reuse the same derivation toolchain.

---

## Repository layout

```
.
├── meta_analysis/
│   └── loneliness_rct/           # ← current pool (k = 6 effects, 5 publications)
│       ├── derive_effects.py     # single-file effect-size derivation tool
│       ├── test_derive_effects.py# 18 unit + 1 acceptance test
│       ├── extracted_inputs.csv  # hand-authored single source of truth
│       ├── exclusions.csv        # excluded studies + reasons
│       ├── primary_effects.csv   # GENERATED: inputs to metafor (ships analysis_n)
│       ├── effect_audit.csv      # GENERATED: per-row audit trail (incl. SHA-256, sign-flip, JSON inputs)
│       ├── extracted_inputs.md   # GENERATED: per-row supplement markdown
│       ├── run_meta_analysis.R   # metafor REML driver
│       ├── meta_results.txt      # GENERATED: pooled estimate + design-based sensitivities
│       ├── forest_primary.png    # GENERATED: forest plot
│       ├── pyproject.toml        # pinned Python deps
│       ├── README.md             # methods-supplement prose (citations, worked examples)
│       └── DEVIATIONS.md         # pre-registration deviations log
├── osf_data/
│   └── guingrich_2024/
│       └── dat.csv               # Path C raw data, SHA-256 pinned in extracted_inputs.csv
├── .github/workflows/reproduce.yml  # CI: end-to-end reproduction check on every push
├── Makefile                          # `make all` reproduces everything
├── LICENSE                           # MIT (with OSF-data carve-out)
├── .gitignore
└── README.md                         # this file
```

The complete methods write-up (formulas, citations, worked examples per
derivation path, sign-convention contract, sensitivity-analysis results)
lives in `meta_analysis/loneliness_rct/README.md`. The full change log
relative to the pre-registered protocol lives in
`meta_analysis/loneliness_rct/DEVIATIONS.md`.

## Quick start

```bash
git clone https://github.com/dshung/chatbot_mental_health_srma.git
cd chatbot_mental_health_srma

# Python deps (pinned in meta_analysis/loneliness_rct/pyproject.toml)
python -m venv .venv && source .venv/bin/activate
pip install --upgrade pip
pip install -e meta_analysis/loneliness_rct

# R deps (one-time)
Rscript -e 'install.packages("metafor", repos = "https://cloud.r-project.org")'

# Reproduce everything
make all
```

Or, without `make`:

```bash
cd meta_analysis/loneliness_rct
python derive_effects.py             # writes primary_effects.csv, effect_audit.csv, extracted_inputs.md
python -m unittest test_derive_effects.py -v
Rscript run_meta_analysis.R          # writes meta_results.txt, forest_primary.png
```

## Pinned environment

- Python ≥ 3.10 (run-of-record: 3.12.8 on Apple Silicon)
- `pandas == 2.3.3`, `numpy == 2.3.5`
- R 4.5.2 with `metafor == 5.0-1`

## Methods, in one paragraph

Effect sizes were derived in Python (`derive_effects.py`) from a single
hand-authored CSV (`extracted_inputs.csv`). Each row's derivation method is
selected from a closed enum:

| Method | When it applies |
|---|---|
| `reported_d` (Path A) | The paper reports a between-group Cohen's *d* and per-arm *n*. |
| `paired_t_per_arm` (Path B) | The paper reports per-arm pre/post means and paired-*t* statistics but no between-arm *d* on change scores. |
| `raw_data` (Path C) | Participant-level data is available (e.g. from OSF). |
| `reported_g_ci` (Path D) | The paper reports a Hedges' *g* with 95% CI (e.g. for crossover designs). |

Hedges' *g* and its sampling variance were computed under the textbook
Borenstein, Hedges, Higgins & Rothstein (2009, ch. 4, eq. 4.18–4.22)
formula, equivalent to `metafor::escalc(measure="SMD", vtype="LS2")`. Signs
were standardised to a `TARGET_CONVENTION = "neg_favors_intervention"`
contract (a negative *g* means the chatbot reduced loneliness). The
random-effects model was fit in `metafor` (Viechtbauer 2010) using REML.
All derivations are deterministic; no random numbers are used.

Citations:

- Hedges, L. V. (1981). *Journal of Educational Statistics*, 6(2), 107–128.
- Hedges, L. V., & Olkin, I. (1985). *Statistical methods for meta-analysis.* Academic Press.
- Borenstein, M., Hedges, L. V., Higgins, J. P. T., & Rothstein, H. R. (2009). *Introduction to meta-analysis.* Wiley.
- Viechtbauer, W. (2010). *Journal of Statistical Software*, 36(3), 1–48.

## Primary result (loneliness RCT pool)

Random-effects REML across *k* = 6 effects from 5 publications:

| Quantity | Value |
|---|---|
| Pooled Hedges' *g* | **−0.3124** |
| 95% CI | [−0.5598, −0.0651] |
| *z*; *p* | −2.4755; 0.0133 |
| τ² (REML) | 0.0803 |
| I² | 89.24% |
| Q(df = 5); *p* | 31.3455; <.0001 |

Negative *g* favors the AI-chatbot arm (lower loneliness). Significant at
α = 0.05.

**Decision-stability checks** (full tables in
`meta_analysis/loneliness_rct/README.md`):

- Variance-formula robustness (prior inconsistent mix vs. canonical
  Borenstein 2009): |Δg_pooled| = 2.2 × 10⁻⁴, sign and significance
  unchanged.
- Ho 2025 crossover SE sensitivity across ρ ∈ {0.3, 0.5, 0.7}: pooled *g*
  stays in [−0.3155, −0.3078]; all four scenarios (as-reported + three ρ)
  reject the null at α = 0.05.
- Excluding the crossover study (Ho): *g* = −0.3724 [−0.6356, −0.1093],
  *p* = 0.0055.
- Excluding the post-test-only study (Freitas S6): *g* = −0.2949
  [−0.6073, 0.0175], *p* = 0.0643.

## What is generated vs. hand-authored

| File | Origin | In git? |
|---|---|---|
| `extracted_inputs.csv` | Hand-authored from study PDFs / OSF deposits | yes |
| `exclusions.csv` | Hand-authored | yes |
| `primary_effects.csv` | Generated by `derive_effects.py` | yes |
| `effect_audit.csv` | Generated by `derive_effects.py` | yes |
| `extracted_inputs.md` | Generated by `derive_effects.py` | yes |
| `meta_results.txt` | Generated by `run_meta_analysis.R` | yes |
| `forest_primary.png` | Generated by `run_meta_analysis.R` | yes |

Generated files are committed deliberately so reviewers can diff PRs without
re-running R. `make all` overwrites them in place; CI fails the build if
any of them drift from a clean re-run.

## CI

`.github/workflows/reproduce.yml` runs on every push and pull request:

1. installs pinned Python + R + `metafor` on a clean Ubuntu runner,
2. snapshots the committed generated files,
3. runs `make all`,
4. diffs regenerated outputs against the snapshot and fails the build if
   anything drifted.

This gives reviewers a public badge that the supplement reproduces on a
clean machine.

## License

MIT — see `LICENSE`. The Guingrich (2025) raw data at
`osf_data/guingrich_2024/dat.csv` is included under the Open Science
Framework licence terms of the original deposit; redistribute that file
only under those terms, not under this MIT licence.

## How to cite

Update the placeholder with your final citation once the parent paper is
out:

> [authors] (2026). Code and data supplement for *[paper title].*
> https://github.com/dshung/chatbot_mental_health_srma.

## Adding a new pool to the SRMA

Future quantitative pools (e.g. depression, anxiety) should follow the
same pattern under `meta_analysis/<pool_name>/`:

1. Author `extracted_inputs.csv` (closed enums for `design_type`, `method`,
   `source_sign_convention`) and `exclusions.csv`.
2. Reuse `derive_effects.py` as-is; extend the `scoring_type` enum only if
   a new Path C scoring scheme is needed.
3. Pin Path C raw-data SHA-256 in the inputs CSV.
4. Add a pool-specific `run_meta_analysis.R` (or reuse the existing one as
   a template) plus a `README.md` + `DEVIATIONS.md`.
5. Wire the new pool into the top-level `Makefile` and CI workflow.
