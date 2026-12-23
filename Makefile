PYTHON ?= python
.PHONY: help verify render pdf simulate
help:
	$(PYTHON) -m reviewer_code --help
verify:
	$(PYTHON) -m reviewer_code verify
render:
	$(PYTHON) -m reviewer_code render --check-tables
pdf:
	$(PYTHON) -m reviewer_code render --check-tables --pdf
simulate:
	$(PYTHON) -m reviewer_code simulate --compare
