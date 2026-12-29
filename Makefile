JULIA ?= julia
DOCUMENTER_LITERATE_WORKERS ?= 2

SHELL := /bin/bash
comma := ,
empty :=
space := $(empty) $(empty)

JOBS ?= auto
TEST_LOG ?= test-run.log
QUALITY := $(basename $(notdir $(wildcard test/quality/*.jl)))
ifeq ($(QUALITY),)
$(error no gate files found in test/quality/)
endif
RUNIC_VERSION ?= 1

.PHONY: test test-serial quality gates format docs servedocs benchmark ttfx changelog deps update help

help: ## Show this help
	@grep -E '^[a-zA-Z_-]+:.*?## .*$$' $(MAKEFILE_LIST) | sort | awk 'BEGIN {FS = ":.*?## "}; {printf "\033[36m%-14s\033[0m %s\n", $$1, $$2}'

test: ## Run the test suite in parallel (log: test-run.log)
	set -o pipefail; $(JULIA) --project=test test/runtests.jl $(if $(filter auto,$(JOBS)),,--jobs=$(JOBS)) 2>&1 | tee $(TEST_LOG)

test-serial: ## Run the test suite on one worker
	set -o pipefail; $(JULIA) --project=test test/runtests.jl --jobs=1 2>&1 | tee $(TEST_LOG)

quality/%:
	@echo "== $*"
	$(JULIA) --project=test/quality test/quality/$*.jl

quality: ## Run every gate in test/quality/ (one: make quality/<name>)
	@set -e; for f in $(QUALITY); do $(MAKE) --no-print-directory quality/$$f; done

gates: ## Print the gate list as a JSON array (the CI matrix reads it)
	@echo 'quality=[$(subst $(space),$(comma),$(patsubst %,"%",$(QUALITY)))]'

format: ## Format sources, tests, examples, benchmarks, and docs with Runic
	$(JULIA) --project=@runic -e 'using Pkg; Pkg.add(name="Runic", version="$(RUNIC_VERSION)")' >/dev/null
	$(JULIA) --project=@runic -m Runic --inplace src/ test/ examples/ benchmarks/ docs/

docs: ## Instantiate and build the documentation
	$(JULIA) --project=docs -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'
	DOCUMENTER_LITERATE_WORKERS=$(DOCUMENTER_LITERATE_WORKERS) $(JULIA) --project=docs docs/make.jl

servedocs: ## Serve documentation locally with LiveServer
	DOCUMENTER_LITERATE_WORKERS=$(DOCUMENTER_LITERATE_WORKERS) $(JULIA) --project=docs docs/make_md_examples.jl
	$(JULIA) --project=docs -e 'using LiveServer; LiveServer.servedocs()'

benchmark: ## Run benchmarks and compare against the previous saved run
	$(JULIA) --project=benchmarks -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'
	$(JULIA) --project=benchmarks --threads=2 --gcthreads=1 benchmarks/run.jl

ttfx: ## Measure package load time and time-to-first-execution
	$(JULIA) --project=. benchmarks/ttfx/ttfx_check.jl

changelog: ## Format Changelog.md with Changelog.jl
	$(JULIA) -e 'using Changelog; Changelog.generate(Changelog.CommonMark(), "Changelog.md"; repo = "QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl")'

deps: ## Instantiate the workspace
	$(JULIA) --project -e 'using Pkg; Pkg.instantiate()'

update: ## Update the workspace
	$(JULIA) --project -e 'using Pkg; Pkg.update()'
