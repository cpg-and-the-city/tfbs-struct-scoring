PY := .venv/bin/python
CONFIG ?= config/config.yaml

.PHONY: setup x3dna amber gate fetch contacts prepare mutate methylate score all test clean

setup:
	python3 -m venv .venv
	$(PY) -m pip install --quiet -e ".[test]"
	$(PY) scripts/setup_env.py --config $(CONFIG)

X3DNA_HOME := $(shell $(PY) -c "import yaml; print(yaml.safe_load(open('$(CONFIG)'))['x3dna']['home'])" 2>/dev/null)
X3DNA_URL := $(shell $(PY) -c "import yaml; print(yaml.safe_load(open('$(CONFIG)'))['x3dna']['url'])" 2>/dev/null)

x3dna:
	mkdir -p tools
	test -f tools/x3dna.zip || curl -sL -o tools/x3dna.zip $(X3DNA_URL)
	test -d $(X3DNA_HOME) || unzip -q tools/x3dna.zip -d tools
	$(MAKE) -C $(X3DNA_HOME)/src

gate:
	$(PY) scripts/gate.py --config $(CONFIG)

fetch:
	$(PY) scripts/fetch.py --config $(CONFIG)

contacts:
	$(PY) scripts/contacts.py --config $(CONFIG)

AMBER_HOME := $(shell $(PY) -c "import yaml; print(yaml.safe_load(open('$(CONFIG)'))['amber']['home'])" 2>/dev/null)

amber:
	test -d $(AMBER_HOME) || conda create -y -p $(AMBER_HOME) -c conda-forge --override-channels ambertools python=3.11
	PATH=$(AMBER_HOME)/bin:$$PATH AMBERHOME=$(AMBER_HOME) $(AMBER_HOME)/bin/python amber/build_5cm.py

mutate:
	$(PY) scripts/mutate.py --config $(CONFIG)

prepare:
	$(PY) scripts/prepare.py --config $(CONFIG)

methylate:
	@echo "make $@: not implemented yet" && exit 1

score:
	$(PY) scripts/score.py --config $(CONFIG)

all: fetch contacts prepare mutate methylate score

test:
	$(PY) -m pytest -q

clean:
	rm -rf data/raw data/prepared data/mutants logs
