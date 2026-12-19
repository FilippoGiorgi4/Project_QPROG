#!/bin/sh
# Copies the tables and plots produced by Experiments/scripts/make_figures_and_tables.py
# and compiles the report. Run from Documentation/latex_source.
set -e
mkdir -p tables figures
cp ../../Experiments/results/tables/*.tex tables/
cp ../../Experiments/results/plots/*.png figures/
pdflatex -interaction=nonstopmode -halt-on-error report.tex > /dev/null
pdflatex -interaction=nonstopmode -halt-on-error report.tex > /dev/null
cp report.pdf ../report.pdf
echo "Documentation/report.pdf written"
