## Canonical reproduction targets for the loneliness-RCT meta-analysis
## supplement. Run from the repo root:
##
##     make all          # derive + test + run R model
##     make derive       # python derive_effects.py
##     make test         # python -m unittest test_derive_effects.py
##     make model        # Rscript run_meta_analysis.R
##     make clean        # remove generated artifacts (CSVs, md, png, txt)
##
## Generated outputs are intentionally committed so reviewers can diff PRs
## without re-running R; `make all` overwrites them in place.

PYTHON ?= python3
RSCRIPT ?= Rscript

PKG := meta_analysis/loneliness_rct
GENERATED := \
	$(PKG)/primary_effects.csv \
	$(PKG)/effect_audit.csv \
	$(PKG)/extracted_inputs.md \
	$(PKG)/meta_results.txt \
	$(PKG)/forest_primary.png

.PHONY: all derive test model clean

all: derive test model

derive:
	cd $(PKG) && $(PYTHON) derive_effects.py

test:
	cd $(PKG) && $(PYTHON) -m unittest test_derive_effects.py -v

model:
	cd $(PKG) && $(RSCRIPT) run_meta_analysis.R

clean:
	rm -f $(GENERATED)
