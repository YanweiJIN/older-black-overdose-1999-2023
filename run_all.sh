#!/bin/sh
# Reproduce everything, from the raw CDC WONDER files to the figures and tables.
# Run from the repository root:  sh run_all.sh
set -e
cd code
jupyter nbconvert --to notebook --execute --inplace 01_process_cdc.ipynb
cd ..
Rscript code/03_joinpoint_olderblack_national.R
cd code
jupyter nbconvert --to notebook --execute --inplace 02_plot_figures.ipynb
jupyter nbconvert --to notebook --execute --inplace 04_paper_values.ipynb
echo "Done."
