.DEFAULT_GOAL := help
UV_RUN = uv run --locked --no-default-groups
UV_TEST = $(UV_RUN) --group test --extra report --extra hybrid --extra bench
UV_QUALITY = $(UV_RUN) --group quality --extra report --extra hybrid --extra bench
PYTHON_PATHS = src tests scripts
DOCKER_IMAGE ?= muconespan:local
# sdist-only compiled extensions that must not be built for the local CPU.
PORTABLE_EXTENSIONS ?= pyabpoa
# pytest-xdist worker processes for the unit targets. A fixed count, not "auto": each
# worker holds a full pipeline in memory, and 4 matches GitHub's standard runners.
PYTEST_WORKERS ?= 4
PYTEST_PARALLEL = -n $(PYTEST_WORKERS)
# Heavy synthetic safety sweeps (full pipeline runs; pytest marker `safety_sweep`). They
# run in `test-unit`/`ci-check`, `test-fast` and their own CI job, never skipped.
SWEEPS = safety_sweep

.PHONY: help init install-uv install dev conda-setup test test-fast test-unit test-core test-core-cov test-sweeps test-int portable-check lint lint-fix format format-check type-check file-size workflow-check quality check ci-check docs-check security-check security-check-runtime security-check-full build-check hooks clean generate-testdata lock sync docker-build docker-test docker-smoke

help:  ## Show available commands
	@awk 'BEGIN {FS = ":.*## "} /^[a-zA-Z_-]+:.*## / {printf "%-22s %s\n", $$1, $$2}' $(MAKEFILE_LIST)

init: dev hooks  ## Set up development dependencies and Git hooks (requires uv)

install-uv:  ## Show the uv installation documentation
	@echo "Install uv: https://docs.astral.sh/uv/getting-started/installation/"

install:  ## Install the locked runtime and report dependencies
	uv sync --locked --no-default-groups --extra report

dev:  ## Install all locked development, report, and documentation dependencies
	uv sync --locked --all-groups --all-extras

conda-setup:  ## Create bioinformatics tools environment
	conda env create -f conda/environment.yml

sync: dev  ## Synchronize the development environment without changing uv.lock

lock:  ## Resolve dependency changes deliberately
	uv lock

hooks: dev  ## Install pre-commit and pre-push hooks
	$(UV_RUN) --group dev pre-commit install --install-hooks

lint:  ## Lint package, tests, and helper scripts
	$(UV_QUALITY) ruff check $(PYTHON_PATHS)

lint-fix:  ## Apply Ruff lint fixes
	$(UV_QUALITY) ruff check --fix $(PYTHON_PATHS)

format:  ## Format package, tests, and helper scripts
	$(UV_QUALITY) ruff format $(PYTHON_PATHS)

format-check:  ## Verify formatting without editing files
	$(UV_QUALITY) ruff format --check $(PYTHON_PATHS)

type-check:  ## Check package and helper script types
	$(UV_QUALITY) mypy src/muc_one_span scripts

file-size:  ## Reject source/configuration files with 650 or more physical lines
	$(UV_RUN) python scripts/check_file_size.py

workflow-check:  ## Validate GitHub Actions syntax and expressions
	$(UV_QUALITY) actionlint -shellcheck=

quality: lint format-check type-check file-size workflow-check  ## Run the same static checks as CI

test:  ## Run all tests (external tests skip when prerequisites are absent)
	$(UV_TEST) pytest

test-fast:  ## Run unit tests (safety sweeps included) without coverage
	$(UV_TEST) pytest tests/unit --no-cov -x $(PYTEST_PARALLEL)

test-unit:  ## Run every unit test (safety sweeps included) with the coverage gate
	$(UV_TEST) pytest tests/unit --cov-fail-under=80 $(PYTEST_PARALLEL)

test-core:  ## Run unit tests except the safety sweeps, without coverage (CI matrix)
	$(UV_TEST) pytest tests/unit -m "not $(SWEEPS)" --no-cov $(PYTEST_PARALLEL)

test-core-cov:  ## Run unit tests except the safety sweeps with the coverage gate (CI)
	$(UV_TEST) pytest tests/unit -m "not $(SWEEPS)" --cov-fail-under=80 $(PYTEST_PARALLEL)

test-sweeps:  ## Run only the heavy safety sweeps, without coverage (their own CI job)
	$(UV_TEST) pytest tests/unit -m $(SWEEPS) --no-cov $(PYTEST_PARALLEL)

test-int:  ## Run bioinformatics tool integration tests
	$(UV_TEST) pytest tests/integration -m integration --no-cov

portable-check:  ## Fail if an sdist-built extension uses AVX-family instructions (x86-64; needs objdump)
	$(UV_RUN) python scripts/check_portable_build.py $(PORTABLE_EXTENSIONS)

ci-check: quality test-unit  ## Run CI static checks and unit coverage gate locally

check: ci-check docs-check security-check build-check  ## Run all portable release checks

docs-check:  ## Build documentation with warnings treated as errors
	$(UV_RUN) --extra docs mkdocs build --strict

security-check-runtime:  ## Audit shipped runtime and all extras against published Python advisories
	uv export --locked --no-default-groups --all-extras --no-emit-project --format requirements-txt --output-file .audit-requirements.txt --quiet
	$(UV_RUN) --group security pip-audit -r .audit-requirements.txt --require-hashes --disable-pip --strict

security-check-full:  ## Audit full workspace and dev tools against published Python advisories (Python >=3.11)
	uv export --locked --all-groups --all-extras --no-emit-project --format requirements-txt --output-file .audit-requirements.txt --quiet
	$(UV_RUN) --group security pip-audit -r .audit-requirements.txt --require-hashes --disable-pip --strict

security-check: security-check-runtime  ## Audit locked runtime (and full workspace on Python >=3.11)
	@if $(UV_RUN) --group security python -c "import sys; raise SystemExit(0 if sys.version_info >= (3, 11) else 1)"; then \
		$(MAKE) --no-print-directory security-check-full; \
	else \
		echo "Skipping full workspace audit on Python < 3.11 (Tier 2 requires Python >=3.11)."; \
	fi

build-check:  ## Build wheel/sdist and verify bundled resources in an isolated environment
	uv build --clear
	$(UV_RUN) python scripts/check_distribution.py

docker-build:  ## Build the production runtime image locally
	docker build -f docker/Dockerfile -t $(DOCKER_IMAGE) .

docker-test:  ## Test the runtime in BuildKit without exporting/loading an image
	docker buildx build --target test --output type=cacheonly -f docker/Dockerfile .

docker-smoke:  ## Exercise an already-built image via Docker, including its entrypoint
	bash scripts/check_container.sh $(DOCKER_IMAGE)

generate-testdata:  ## Generate MucOneUp test data (requires external tools)
	$(UV_RUN) python scripts/generate_testdata.py

clean:  ## Remove build, coverage and documentation artifacts
	rm -rf build dist htmlcov site .coverage coverage.xml .audit-requirements.txt
