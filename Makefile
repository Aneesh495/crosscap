.PHONY: bootstrap doctor build test data demo bench stress docs acceptance verify release mesh topology spectrum worldsheet validate paper lab lint-prose clean

RUN_ID ?= dev-$(shell date +%Y%m%d-%H%M%S)
PROFILE ?= diagnostic
EVIDENCE ?= artifacts/runs/$(RUN_ID)
PORT ?= 8420
PY := $(if $(wildcard .venv/bin/python),.venv/bin/python,python3)

bootstrap:
	@echo "Checking toolchains and bootstrapping local environment..."
	cargo fetch
	@if [ ! -d .venv ]; then uv venv .venv; fi
	uv pip install --python .venv/bin/python mpmath pytest ruff mypy
	@if [ -f package.json ] && [ ! -d node_modules ]; then \
		if command -v bun >/dev/null 2>&1; then bun install; else npm install; fi; \
	fi

doctor:
	@echo "=== Crosscap Host Doctor ==="
	@uname -a
	@rustc --version
	@cargo --version
	@python3 --version
	@uv --version
	@bun --version
	@dot -V 2>&1 || true
	@df -k .
	@if [ -x target/release/crosscap ] || [ -x target/debug/crosscap ]; then \
		cargo run --quiet --bin crosscap -- doctor; \
	else \
		echo "CLI not yet built; run 'make build' first."; \
	fi

build:
	cargo build --workspace
	cargo build --release -p crosscap-cli -p crosscap-verify
	@if [ -f web/src/main.ts ]; then bun build web/src/main.ts --outdir web/dist --minify; fi

test:
	cargo test --workspace
	@if [ -d tests/python ]; then PYTHONPATH=python $(PY) -m pytest tests/python; fi

data:
	@echo "Generating frozen fixture manifests..."
	cargo run --quiet --bin crosscap -- fixtures --out artifacts/fixtures

mesh:
	cargo run --quiet --bin crosscap -- mesh --out artifacts/runs/$(RUN_ID)/mesh

topology:
	cargo run --quiet --bin crosscap -- topology --out artifacts/runs/$(RUN_ID)/topology

spectrum:
	cargo run --quiet --bin crosscap -- spectrum --out artifacts/runs/$(RUN_ID)/spectrum

worldsheet:
	cargo run --quiet --bin crosscap -- worldsheet --out artifacts/runs/$(RUN_ID)/worldsheet

demo: build
	cargo run --quiet --bin crosscap -- walkthrough --out artifacts/runs/demo

bench:
	cargo run --release --bin crosscap -- bench --out artifacts/runs/bench

stress:
	cargo run --release --bin crosscap -- stress --out artifacts/runs/stress

docs: lint-prose
	@mkdir -p docs/diagrams/svg
	@set -e; for f in docs/diagrams/*.dot; do \
		[ -e "$$f" ] || continue; \
		base=$$(basename "$$f" .dot); \
		dot -Tsvg "$$f" -o "docs/diagrams/svg/$$base.svg"; \
	done

lint-prose:
	@python3 -c 'import pathlib, sys; bad=[]; \
	[bad.append(str(p)) for p in list(pathlib.Path("docs").rglob("*.md")) + [pathlib.Path("README.md")] if p.exists() and "\u2014" in p.read_text(encoding="utf-8")]; \
	sys.exit("Forbidden em-dash found in: " + ", ".join(bad)) if bad else print("Prose lint passed.")'

validate: test lint-prose
	cargo run --quiet --bin crosscap -- validate --out artifacts/runs/$(RUN_ID)/validate

acceptance: build
	cargo run --release --bin crosscap -- acceptance --run-id $(RUN_ID) --profile $(PROFILE) --out artifacts/runs/$(RUN_ID)

verify:
	@test -n "$(EVIDENCE)" || (echo "EVIDENCE path required" && exit 1)
	cargo run --release --bin crosscap-verify -- --evidence "$(EVIDENCE)"

EVIDENCE ?= artifacts/runs/diag-check

paper:
	@if [ -d "$(EVIDENCE)" ]; then \
		PYTHONPATH=python $(PY) -m crosscap_lab.figures --evidence "$(EVIDENCE)" --out docs/thesis/figures && \
		PYTHONPATH=python $(PY) -m crosscap_lab.table_emitter --acceptance "$(EVIDENCE)" --out docs/thesis/tables; \
	else \
		PYTHONPATH=python $(PY) -m crosscap_lab.figures --out docs/thesis/figures; \
	fi
	PYTHONPATH=python $(PY) -m crosscap_lab.verify_claims --docs docs

lab: build
	cargo run --release --bin crosscap -- serve --port $(PORT)

release: build test docs
	mkdir -p releases/$(RUN_ID)
	cargo run --release --bin crosscap -- package --run-id $(RUN_ID) --out releases/$(RUN_ID)

clean:
	rm -rf target/debug/incremental
