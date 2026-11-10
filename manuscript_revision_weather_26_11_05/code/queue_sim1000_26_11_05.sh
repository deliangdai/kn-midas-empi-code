#!/bin/bash
# Waits until the application run has ended, then runs replications 101 to 1000 of grids A and B of the simulation.
# The script and the design are those of 4 November. FNP-MIDAS stops at replication 200, as the design file states. Seeds depend only on the
# cell and the replication, so replications 1 to 100 of the stored run remain valid and are not redone.
# Results go to a new folder here, and the folder rebuild_26_11_04 is not changed. The run is resumable: rerun this script after an interruption.
HERE="$(cd "$(dirname "$0")/.." && pwd)"
ROOT="$(dirname "$HERE")"
count_app() { powershell.exe -NoProfile -Command '(Get-CimInstance Win32_Process | Where-Object { $_.Name -match "Rscript" -and $_.CommandLine -match "run_empirical_weather" } | Measure-Object).Count' | tr -d '\r\n '; }
while [ "$(count_app)" != "0" ]; do sleep 60; done
echo "application run ended at $(date '+%H:%M:%S'), starting replications 101 to 1000" >> "$HERE/logs/queue_sim1000_26_11_05.txt"
"/c/Program Files/R/R-4.6.2/bin/Rscript.exe" "$ROOT/rebuild_26_11_04/run_simulation_26_11_04.R" "$HERE/results/raw_sim1000_26_11_05" 14 "$ROOT/rebuild_26_11_04/design_AB_26_11_04.csv" 101 1000 > "$HERE/logs/run_sim1000_26_11_05.txt" 2>&1
tail -n 2 "$HERE/logs/run_sim1000_26_11_05.txt"
