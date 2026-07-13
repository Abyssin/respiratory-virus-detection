# Respiratory virus detection pipeline.
# Usage:
#   make env       # one-time: fetch binaries + venv (see env/setup.sh)
#   make refdb     # build curated reference DB from refdb/panel.tsv
#   make detect    # map pools -> LCA -> confidence tables + plots
#   make all
PY = .venv/bin/python
export PATH := $(CURDIR)/bin:$(PATH)

.PHONY: all refdb detect report contam clean-work

all: refdb detect report

contam: results/contamination/summary.tsv
results/contamination/summary.tsv: results/detection_summary.tsv src/contam.py
	$(PY) src/contam.py

typing-panels: refdb/typing/typing_meta.tsv
refdb/typing/typing_meta.tsv: refdb/typing_panel.tsv src/build_typing.py
	$(PY) src/build_typing.py

subtype: refdb/typing/typing_meta.tsv results/detection_summary.tsv
	$(PY) src/subtyping.py --selftest
	$(PY) src/subtyping.py

refdb: refdb/refdb.fasta
refdb/refdb.fasta: refdb/panel.tsv src/build_refdb.py src/ncbi.py
	$(PY) src/build_refdb.py

detect: results/detection_summary.tsv
results/detection_summary.tsv: refdb/refdb.fasta src/detect.py src/mapping.py src/lca.py src/metrics.py
	$(PY) src/detect.py

report: results/REPORT.md
results/REPORT.md: results/detection_summary.tsv src/report.py
	$(PY) src/report.py

clean-work:
	rm -f work/*.paf work/*.mmi
