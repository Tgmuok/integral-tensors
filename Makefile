PDFLATEX ?= pdflatex
PYTHON ?= python3
FLAGS := -no-shell-escape -halt-on-error -file-line-error -interaction=nonstopmode

# Pin the clock for this edition. Run from the build directory so that
# the input filename is always main.tex, including in the PDF trailer.
export SOURCE_DATE_EPOCH := 1798416000
export FORCE_SOURCE_DATE := 1
export TZ := UTC

.PHONY: all pdf example check clean
all: pdf

pdf: paper/main.tex
	@mkdir -p build
	@cp $< build/main.tex
	@set -e; cd build; \
	for pass in 1 2 3; do \
	  echo "pdfLaTeX pass $$pass of 3"; \
	  $(PDFLATEX) $(FLAGS) main.tex >pass-$$pass.txt 2>&1 || \
	    { tail -n 40 pass-$$pass.txt; exit 1; }; \
	done
	@cp build/main.pdf integral-tensors.pdf
	@echo "Built integral-tensors.pdf"

example:
	$(PYTHON) -B examples/matchings.py

check: example
	$(PYTHON) -B examples/coefficients.py
	$(PYTHON) -B examples/relative_groups.py
	$(PYTHON) -B examples/relative_stages.py
	$(PYTHON) -B examples/minimal_ranks.py
	$(PYTHON) -B examples/cut_prices.py
	$(PYTHON) -B checks/verify.py
	$(PYTHON) -B checks/local_windows.py
	$(PYTHON) -B checks/geometric_tests.py
	$(PYTHON) -B checks/rectangle_tests.py
	$(PYTHON) -B checks/profiles.py
	$(PYTHON) -B checks/jets.py
	$(PYTHON) -B checks/line_tests.py
	$(PYTHON) -B checks/positive_line.py
	$(PYTHON) -B checks/mixed_line.py

clean:
	@rm -f build/main.tex build/main.aux build/main.log build/main.out \
	  build/main.toc build/main.pdf build/pass-1.txt build/pass-2.txt build/pass-3.txt
