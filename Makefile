# veririsk-mrm: one entry point, `make reproduce`. Needs GNU make 4.3+.
SHELL         := /bin/bash
.SHELLFLAGS   := -euo pipefail -c
.DEFAULT_GOAL := help
.DELETE_ON_ERROR:
.PHONY: help reproduce toolcheck contract data engine calibrate run golden validate dashboard report hashes bless clean preview serve supplement test-web

export SOURCE_DATE_EPOCH := 1782777600
export OMP_NUM_THREADS   ?= $(shell nproc)

D   := data/v1
C   := docs/contract
G   := $(C)/golden
O   := out
R   := $(O)/run
VR  := engine/build/veririsk
PY  := uv run --project mrm --locked python
MRM := $(PY) -m mrm
IN  := --config $(D)/config.json --market $(D)/market.json --portfolio $(D)/portfolio.json

DATA    := $(wildcard $(D)/*) $(wildcard $(C)/schemas/*)
CPP_SRC := $(shell find engine -path engine/build -prune -o -type f -print 2>/dev/null)
PY_SRC  := $(shell find mrm -name '*.py' 2>/dev/null) mrm/uv.lock
SUPP    := $(wildcard dashboard/supplement/*.csv)
WEB_SRC := $(shell find dashboard -path dashboard/data -prune -o -type f -print 2>/dev/null)
CHAL    := docs/figures/data
MEMO    := $(addprefix $(CHAL)/,fourier_vs_simulation.csv copula_uplift.csv sqrt10_comparison.csv summary.json) $(wildcard engine/results/*.csv)
TEX_SRC := docs/mrm_report.tex docs/make_numbers.py docs/benchmarks.json README.md $(SUPP) $(MEMO)
RUNS    := $(addprefix $(O)/.,price market backtest explain stress credit bench converge)

help:
	@echo "make reproduce   build, test, run, validate, dashboard and report"
	@echo "make <step>      toolcheck contract data engine calibrate run golden validate dashboard report hashes"
	@echo "make preview     dashboard and memo from the reference results: needs only python3 and latexmk"
	@echo "make serve       open the dashboard at http://localhost:8000/dashboard/"
	@echo "make supplement  recompute the copula and correlation curves (four minutes, optional)"

reproduce: toolcheck contract data engine calibrate run golden validate dashboard report hashes
	@echo "reproduced: dashboard/index.html  $(O)/report/mrm_report.pdf"

toolcheck: | $(O)
	bash engine/tools/toolcheck.sh engine/tools/versions.txt

$(O) $(R):
	mkdir -p $@

# gates before anything runs: schemas, semantic rules, generated data
contract: $(O)/.contract
data: $(O)/.data
$(O)/.contract: $(DATA) $(PY_SRC) | toolcheck $(O)
	$(MRM) check-contract --schemas $(C)/schemas --data $(D)
	touch $@
$(O)/.data: $(DATA) $(PY_SRC) $(O)/.contract
	$(MRM) gen-data --spec $(D)/generator.json --check $(D)
	touch $@

# engine: build, unit tests, frozen vectors
engine: $(O)/.engine
$(O)/.engine: $(CPP_SRC) $(G)/vectors.json | toolcheck $(O)
	cmake -S engine -B engine/build -DCMAKE_BUILD_TYPE=Release
	cmake --build engine/build --parallel
	ctest --test-dir engine/build --output-on-failure
	$(VR) selftest --vectors $(G)/vectors.json
	touch $@

calibrate: $(O)/.calibrate
$(O)/.calibrate: $(O)/.data
	$(MRM) calibrate --data $(D) --out $(O)/calib
	touch $@

# engine runs: one stamp per command, all writing CSV into out/run
run: $(RUNS)
$(O)/.price:    ARGS = price
$(O)/.market:   ARGS = market   --history $(D)/history.csv
$(O)/.backtest: ARGS = backtest --history main=$(D)/history.csv --history null=$(D)/history_null.csv
$(O)/.explain:  ARGS = explain  --history $(D)/history.csv
$(O)/.stress:   ARGS = stress   --stress $(D)/stress.json
$(O)/.credit:   ARGS = credit   --stress $(D)/stress.json
$(O)/.bench:    ARGS = bench
$(O)/.converge: ARGS = converge
$(RUNS): $(O)/.engine $(O)/.contract | $(R)
	$(VR) $(ARGS) $(IN) --out $(R)
	touch $@

# class-correlation stress: Python, on the engine's scenario P&L
$(O)/.corr: $(O)/.market $(PY_SRC)
	$(MRM) corr-stress --scenarios $(R)/scenarios.csv --stress $(D)/stress.json --out $(R)/class_corr_stress.csv
	touch $@

# integration gate: our outputs against the frozen reference results
golden: $(O)/.golden
$(O)/.golden: $(RUNS) $(O)/.corr $(wildcard $(G)/*) $(C)/tolerances.json
	$(MRM) compare --golden $(G) --run $(R) --tol $(C)/tolerances.json
	touch $@

# exits 1 only on an integrity failure; model findings are recorded, not fatal
validate: $(O)/validation.json
$(O)/validation.json: $(O)/.golden $(O)/.calibrate $(PY_SRC)
	$(MRM) validate --data $(D) --run $(R) --calib $(O)/calib --out $@

# The page has no build step. This refreshes dashboard/data from the run, and fails if the
# supplement curves do not belong to it. dashboard/data is committed, so GitHub Pages serves it.
dashboard: $(O)/.dashboard
$(O)/.dashboard: $(O)/validation.json $(WEB_SRC) $(CHAL)/fourier_vs_simulation.csv $(CHAL)/copula_uplift.csv
	$(PY) dashboard/publish.py --data $(D) --run $(R) --validation $<
	$(MAKE) --no-print-directory test-web
	touch $@

test-web:
	@if command -v node >/dev/null; then node --test dashboard/tests/model.test.js; \
	else echo "node not found: skipped the dashboard's own tests"; fi

# The memo is one self-contained .tex. Its generated number block, and the README table, are
# refreshed from the run, then it is compiled.
LATEX = latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=$(O)/report docs/mrm_report.tex
report: $(O)/report/mrm_report.pdf
$(O)/report/mrm_report.pdf: $(O)/validation.json $(TEX_SRC)
	mkdir -p $(@D)
	$(PY) docs/make_numbers.py --run $(R) --validation $<
	$(LATEX)
	touch $@

# the same two outputs without building or running the engine
preview: | $(O)
	mkdir -p $(O)/report
	python3 dashboard/publish.py
	$(MAKE) --no-print-directory test-web
	python3 docs/make_numbers.py
	$(LATEX)

serve:
	python3 -m http.server 8000

supplement:
	$(PY) dashboard/tools/supplement.py --data $(D)

# byte-for-byte, promised only on the pinned toolchain
# The file appears after the first `make bless`; until then this step says so and passes.
hashes: report dashboard golden
	@if [ -f $(C)/SHA256SUMS ]; then sha256sum --check --quiet $(C)/SHA256SUMS && echo "hashes match"; \
	else echo "hashes: no $(C)/SHA256SUMS yet, nothing compared. Run make bless once on the pinned toolchain."; fi

bless: golden validate
	sha256sum $(D)/* $(R)/*.csv $(O)/validation.json > $(C)/SHA256SUMS

clean:
	rm -rf out engine/build
