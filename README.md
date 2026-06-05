# Loneliness-RCT meta-analysis — code & data supplement

This repository is the publication-grade supplement for the random-effects
meta-analysis of AI-chatbot vs. control trials on loneliness. It is
self-contained: cloning it and running two commands reproduces every
number in the paper's methods section, the forest plot, every sensitivity
analysis, and the full per-row audit trail.

## Layout

```
.
├── meta_analysis/loneliness_rct/
│   ├── derive_effects.py          # single-file derivation tool
│   ├── test_derive_effects.py     # 18 unit + 1 acceptance test
│   ├── extracted_inputs.csv       # hand-authored single source of truth (6 rows)
│   ├── exclusions.csv             # 3 excluded studies with reasons
│   ├── primary_effects.csv        # GENERATED: inputs to metafor (ships analysis_n)
│   ├── effect_audit.csv           # GENERATED: per-row audit trail
│   ├── extracted_inputs.md        # GENERATED: per-row supplement markdown
│   ├── run_meta_analysis.R        # metafor REML driver
│   ├── meta_results.txt           # GENERATED: pooled estimate + sensitivities
│   ├── forest_primary.png         # GENERATED: forest plot
│   ├── pyproject.toml             # pinned Python deps
│   ├── README.md                  # methods supplement (citations, worked examples)
│   └── DEVIATIONS.md              # pre-registration deviations log
├── osf_data/guingrich_2024/
│   └── dat.csv                    # Path C raw data (SHA-256 pinned in extracted_inputs.csv)
├── Makefile                       # `make` reproduces everything end-to-end
├── LICENSE                        # MIT
├── .gitignore
└── README.md                      # this file
```

The full methods write-up — formulas, citations, worked examples per
derivation path, sign-convention contract, and sensitivity-analysis results
— lives in `meta_analysis/loneliness_rct/README.md`. The change log relative
to the prior state lives in `meta_analysis/loneliness_rct/DEVIATIONS.md`.

## Quick start

```bash
# 1. Clone
git clone <your-fork-url> loneliness-rct-meta-supplement
cd loneliness-rct-meta-supplement

# 2. Python deps (pinned in meta_analysis/loneliness_rct/pyproject.toml)
python -m venv .venv && source .venv/bin/activate
pip install --upgrade pip
pip install -e meta_analysis/loneliness_rct

# 3. R deps (one-time)
Rscript -e 'install.packages("metafor", repos = "https://cloud.r-project.org")'

# 4. Reproduce everything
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

- Python 3.10+ (run-of-record: 3.12.8 on Apple Silicon)
- `pandas == 2.3.3`, `numpy == 2.3.5`
- R 4.5.2; `metafor == 5.0-1`

## What gets committed vs. regenerated

The generated CSVs / markdown / `meta_results.txt` / `forest_primary.png`
are checked in deliberately so reviewers can diff PRs without re-running R.
Every `make all` overwrites them; CI (if you add it) should fail if any of
them drift from a clean rerun.

## Primary result

Random-effects REML across *k* = 6 effects from 5 publications:

- Pooled Hedges' *g* = **−0.3124** (95% CI [−0.5598, −0.0651], *p* = 0.0133)
- Negative *g* favors the AI-chatbot arm (lower loneliness)
- Variance formula: Borenstein, Hedges, Higgins & Rothstein 2009, eq. 4.18–4.22
- Decision-stable across (a) prior-vs-canonical variance-formula choice and
  (b) Ho 2025 within-subject correlation ρ ∈ {0.3, 0.5, 0.7}; full tables in
  `meta_analysis/loneliness_rct/README.md`.

## License

MIT — see `LICENSE`. Citations for the underlying RCT data are in each
study's PDF / OSF record; redistribute the Guingrich `dat.csv` only under
the original OSF licence terms.

## How to cite this supplement

Update with your final citation; placeholder:

> [authors] (2026). Code and data supplement for *AI chatbots and
> loneliness: a random-effects meta-analysis of randomized trials.*
> Available at https://github.com/<owner>/loneliness-rct-meta-supplement.
