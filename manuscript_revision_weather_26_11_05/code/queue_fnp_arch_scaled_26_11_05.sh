#!/bin/bash
# Waits until the 1000-replication run has written its last line and its process has ended, then runs FNP-MIDAS with the scaled regressor on the 93 ARCH cells on 14 workers.
# If the simulation stops early, this keeps waiting until the simulation is resumed and finishes, so that the two never compete for the workers.
# Usage: bash queue_fnp_arch_scaled_26_11_05.sh
HERE="$(cd "$(dirname "$0")/.." && pwd)"
export PATH="$PATH:/c/Program Files/R/R-4.6.2/bin"
LOG="$HERE/logs/run_sim1000_26_11_05.txt"
count_sim() { powershell.exe -NoProfile -Command '(Get-CimInstance Win32_Process | Where-Object { $_.Name -match "Rscript" -and $_.CommandLine -match "run_simulation_26_11_04" } | Measure-Object).Count' | tr -d '\r\n '; }
until grep -q "^finished in" "$LOG" && [ "$(count_sim)" = "0" ]; do sleep 60; done
echo "simulation ended, scaled FNP started at $(date +%H:%M:%S)" >> "$HERE/logs/queue_fnp_arch_scaled_26_11_05.txt"
Rscript "$HERE/code/run_fnp_arch_scaled_26_11_05.R" "$HERE/results/raw_fnp_arch_scaled_26_11_05" 14 200 >> "$HERE/logs/run_fnp_arch_scaled_26_11_05.txt" 2>&1
echo "scaled FNP ended at $(date +%H:%M:%S) with exit code $?" >> "$HERE/logs/queue_fnp_arch_scaled_26_11_05.txt"
