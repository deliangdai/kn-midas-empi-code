#!/bin/bash
# The 1000-replication run was paused after 13 cells so that the rerun of NP and FNP could use the workers. This waits for that rerun to end, then resumes the
# simulation from the first unfinished cell. Finished cell files are never redone. Usage: bash queue_sim1000_b_26_11_05.sh
HERE="$(cd "$(dirname "$0")/.." && pwd)"; ROOT="$(dirname "$HERE")"
export PATH="$PATH:/c/Program Files/R/R-4.6.2/bin"
count_app() { powershell.exe -NoProfile -Command '(Get-CimInstance Win32_Process | Where-Object { $_.Name -match "Rscript" -and $_.CommandLine -match "run_np_fnp_scaled" } | Measure-Object).Count' | tr -d '\r\n '; }
while [ "$(count_app)" != "0" ]; do sleep 60; done
echo "rerun of NP and FNP ended at $(date +%H:%M:%S), resuming replications 101 to 1000" >> "$HERE/logs/queue_sim1000_26_11_05.txt"
Rscript "$ROOT/rebuild_26_11_04/run_simulation_26_11_04.R" "$HERE/results/raw_sim1000_26_11_05" 14 "$ROOT/rebuild_26_11_04/design_AB_26_11_04.csv" 101 1000 >> "$HERE/logs/run_sim1000_26_11_05.txt" 2>&1
