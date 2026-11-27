# make            -> runs + all figures with the Yanai (1973) sounding  (~1.5 min)
# make jordan     -> the same with the Jordan (1958) sounding
# make docs       -> build the derivations site into derivations/_build/html
#                    (pip install -r derivations/requirements.txt)
PY ?= python

all: yanai

yanai jordan:
	$(PY) scripts/run_experiments.py --sounding $@
	$(PY) scripts/make_figures.py --sounding $@
	$(PY) scripts/make_paperstyle_figures.py --sounding $@

docs:
	cd derivations && jupyter-book build --html --strict   # Jupyter Book 2; preview: cd derivations && jupyter-book start

clean:
	rm -rf output derivations/_build

.PHONY: all yanai jordan docs clean
