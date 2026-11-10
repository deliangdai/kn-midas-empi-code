#!/bin/bash
# Builds everything that the final version reads from the raw simulation results. Usage: bash build_results_final_26_11_05.sh [outroot] [partial]
# With outroot it writes there, for testing. Without it, it writes to the folders of this version. The argument partial allows missing files while the runs are going.
HERE="$(cd "$(dirname "$0")/.." && pwd)"; ROOT="$(dirname "$HERE")"
export PATH="$PATH:/c/Program Files/R/R-4.6.2/bin"
OUT="${1:-$HERE/results}"; PART="${2:-}"
REB="$ROOT/rebuild_26_11_04"; RAW="$REB/results/raw_26_11_04"; SCALED="$ROOT/manuscript_revision_weather_26_11_05/results/raw_fnp_arch_scaled_26_11_05"
set -e
# the merged raw results, with the scaled FNP and, for comparison, with the FNP of the first run
Rscript "$HERE/code/merge_raw_final_26_11_05.R" "$OUT/raw_merged_final_26_11_05" final $PART
Rscript "$HERE/code/merge_raw_final_26_11_05.R" "$OUT/raw_merged_first_26_11_05" first $PART
# summaries, by the unchanged script of the rebuild
Rscript "$REB/summarise_simulation_26_11_04.R" "$OUT/raw_merged_final_26_11_05" "$REB/design_26_11_04.csv" "$OUT/summary_final_26_11_05"
Rscript "$REB/summarise_simulation_26_11_04.R" "$OUT/raw_merged_first_26_11_05" "$REB/design_26_11_04.csv" "$OUT/summary_first_26_11_05"
# the sensitivity analyses, which stay on the first 100 replications of grids A and B
Rscript "$HERE/code/summarise_sensitivity_final_26_11_05.R" "$RAW" "$REB/results/raw_sens_fnp_26_11_04" "$REB/results/raw_sens_se_26_11_04" "$SCALED" "$OUT/summary_final_26_11_05" "$OUT/tables_final_26_11_05"
# tables and figures, by the unchanged script of the rebuild, then carried into the manuscript format
Rscript "$REB/make_tables_figures_26_11_04.R" "$OUT/summary_final_26_11_05" "$OUT/tables_final_26_11_05"
