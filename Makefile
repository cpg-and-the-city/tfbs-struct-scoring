PY := .venv/bin/python
# biopython 1.84 has no Python 3.13+ wheels; use 3.12 or 3.11
PYTHON ?= $(shell command -v python3.12 || command -v python3.11 || echo python3)
CONFIG ?= config/config.yaml

.PHONY: setup x3dna amber gate fetch contacts prepare mutate methylate decoys qc proflex score pi-survey replicate-null discrimination relax score-relaxed baseline motif part2 compare figures report-figures report-structures report-structures-cxc report-sessions all test clean

setup:
	$(PYTHON) -m venv .venv
	$(PY) -m pip install --quiet -e ".[test]"
	$(PY) scripts/setup_env.py --config $(CONFIG)

X3DNA_HOME = $(shell $(PY) -c "import yaml; print(yaml.safe_load(open('$(CONFIG)'))['x3dna']['home'])" 2>/dev/null)
X3DNA_URL = $(shell $(PY) -c "import yaml; print(yaml.safe_load(open('$(CONFIG)'))['x3dna']['url'])" 2>/dev/null)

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

AMBER_HOME = $(shell $(PY) -c "import yaml; print(yaml.safe_load(open('$(CONFIG)'))['amber']['home'])" 2>/dev/null)

amber:
	test -d $(AMBER_HOME) || conda create -y -p $(AMBER_HOME) -c conda-forge --override-channels ambertools python=3.11
	PATH=$(AMBER_HOME)/bin:$$PATH AMBERHOME=$(AMBER_HOME) $(AMBER_HOME)/bin/python amber/build_5cm.py

mutate:
	$(PY) scripts/mutate.py --config $(CONFIG)

prepare:
	$(PY) scripts/prepare.py --config $(CONFIG)

methylate:
	$(PY) scripts/methylate.py --config $(CONFIG)

# Member 2: D12 decoy controls -> data/mutants/, manifest
decoys:
	$(PY) scripts/decoys.py --config $(CONFIG)

# Member 2 geometry QC -> results/member2/qc/
qc:
	$(PY) scripts/qc.py --config $(CONFIG)

# Member 3: ProFlex 5.1 (FIRST), the paper's H-bond tool, pinned; needs a C/C++ compiler and gfortran
# CPP pins C++98: ProFlex compares ifstreams to NULL, which compilers defaulting to C++11+ (e.g. Apple clang) reject
PROFLEX_COMMIT := 5808636
proflex:
	test -d tools/ProFlex || git clone https://github.com/psa-lab/ProFlex.git tools/ProFlex
	git -C tools/ProFlex checkout -q $(PROFLEX_COMMIT)
	-cd tools/ProFlex/proflex && PROFLEX_HOME=$$PWD/prog F77=gfortran $(MAKE) CPP="g++ -std=gnu++98" > ../build.log 2>&1
	test -x tools/ProFlex/proflex/prog/first/bin/proflex  # only the optional PostScript utility fails on new compilers

score:
	$(PY) scripts/score_proflex.py --config $(CONFIG)

# geometry survey behind DECISIONS D2: are there pi-type contacts at the window at all?
pi-survey:
	$(PY) scripts/pi_survey.py --config $(CONFIG)

# how much the H-bond term tells the bases apart, as built vs relaxed (needs make score score-relaxed)
discrimination:
	$(PY) scripts/discrimination.py --config $(CONFIG)

# noise floor of a relaxed dHB: 8 re-minimizations per build from jittered starts; needs AmberTools.
# PAIRS=null (default) the distant decoys and the two pockets; proximal the three cases under test;
# part1 the native/substitution pairs behind the 1.27 discrimination threshold; all of them.
PAIRS ?= null
replicate-null:
	$(PY) scripts/replicate_null.py --config $(CONFIG) --replicates 8 --matched --pairs $(PAIRS)

# comparison only (not the paper protocol): minimize every build, then score; set AMBERHOME if not in config
relax:
	$(PY) scripts/relax.py --config $(CONFIG)

score-relaxed:
	$(PY) scripts/score_proflex.py --config $(CONFIG) --relaxed

# Member 4: stand-in baseline (task 4.2) and motif construction (task 4.3)
baseline:
	$(PY) scripts/baseline.py --config $(CONFIG) $(SET)

motif:
	$(PY) scripts/motif.py --config $(CONFIG) $(SET)

# Fixed and relaxed Part 2 component contrasts
part2:
	$(PY) scripts/part2_table.py --config $(CONFIG) $(SET)
	$(PY) scripts/part2_normalize.py --config $(CONFIG) $(SET)
	$(PY) scripts/part2_scores.py --config $(CONFIG) --arm $(if $(filter --relaxed,$(SET)),relaxed,fixed)

# Predicted motifs vs JASPAR (docs/DECISIONS.md D4, D5, C1, C2) -> results/compare/
# Deliberately not part of `all`: it refuses to run until tag design-lock-v1 is in HEAD's history.
compare:
	$(PY) scripts/compare.py --config $(CONFIG)

# Raw PDB files to predicted motifs, in order (run serially, not with -j).
# Needs `make setup x3dna amber proflex` once first. Stops before `compare` (lock-before-look).
all: fetch contacts prepare mutate methylate decoys qc score baseline motif part2

# Member 4 results figures (task 4.6) -> docs/figures/member4_*.png
# Runs before the lock: the motif logos are final, the per-column PCC slots fill in after `compare`.
figures:
	$(PY) scripts/results_figures.py --config $(CONFIG)
	$(PY) scripts/part2_model_figure.py

# Final-report figures, locked theme (scripts/figtheme.py) -> docs/figures/report/
report-figures:
	$(PY) scripts/report_figures.py

# Structure panels P1-P3. Needs PyMOL and the prepared builds; set PYMOL and
# TFBS_BUILDS if they are not in the default places.
PYMOL ?= /Applications/PyMOL.app/Contents/MacOS/PyMOL
report-structures:
	TFBS_REPO=$(CURDIR) $(PYMOL) -cq scripts/report_structures.py

# Same three panels in ChimeraX instead (ChimeraX 1.12, not the Chimera 1.8 the
# minimization arm pins). Runs with the GUI on purpose: the macOS build has no
# OSMesa, so --offscreen fails. A window opens, renders and closes itself.
# The file is passed as an argument, not via --cmd "open ...": with --cmd,
# ChimeraX exits before the script's queued commands run and writes nothing.
CHIMERAX ?= /Applications/ChimeraX-1.12.app/Contents/bin/ChimeraX
# ChimeraX resolves relative paths against its OWN working directory, not the
# shell's, and a path that does not resolve opens a modal dialog instead of
# printing an error — so the run hangs with an empty log. Prepending `cd` keeps
# the scripts free of absolute paths.
report-structures-cxc:
	@{ echo "cd $(CURDIR)"; cat scripts/report_structures.cxc; } > $(CURDIR)/.cxrun.cxc
	$(CHIMERAX) $(CURDIR)/.cxrun.cxc
	@rm -f $(CURDIR)/.cxrun.cxc

# Three ChimeraX sessions, styled and ready to orient by hand, into
# docs/figures/report/sessions/. Open one, set the view, then save the PNG with
# the command at the foot of the script.
report-sessions:
	@mkdir -p docs/figures/report/sessions
	@{ echo "cd $(CURDIR)"; cat scripts/report_sessions.cxc; } > $(CURDIR)/.cxrun.cxc
	$(CHIMERAX) $(CURDIR)/.cxrun.cxc
	@rm -f $(CURDIR)/.cxrun.cxc

test:
	$(PY) -m pytest -q

clean:
	rm -rf data/raw data/prepared data/mutants logs

# Full methylation experiment including both structural sensitivity checks and the noise controls.
.PHONY: part2-full
part2-full:
	$(MAKE) -j1 fetch contacts prepare mutate methylate decoys qc score baseline part2
	$(PY) scripts/verify_5ef6_strands.py --config $(CONFIG)
	$(MAKE) -j1 relax score-relaxed
	$(MAKE) -j1 baseline part2 SET=--relaxed
	$(PY) scripts/replicate_null.py --config $(CONFIG) --replicates 8 --matched --pairs null
	$(PY) scripts/replicate_null.py --config $(CONFIG) --replicates 8 --pairs null
	$(PY) scripts/replicate_null.py --config $(CONFIG) --replicates 8 --matched --pairs proximal
	$(PY) scripts/part2_two_template.py --config $(CONFIG)
	$(PY) scripts/part2_normalize.py --config $(CONFIG) --two-template
	$(PY) scripts/part2_summary.py --config $(CONFIG)
	$(PY) scripts/part2_scores.py --config $(CONFIG) --arm two_template
	for arm in matched independent proximal_matched; do $(PY) scripts/part2_scores.py --config $(CONFIG) --arm $$arm || exit 1; done
