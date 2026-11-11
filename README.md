# KN-MIDAS: code for the simulation study and the application

R code for the manuscript "Kernel Nonparametric MIDAS Regression for Mixed-Frequency Forecasting with Long Lag Windows" by Yuli Liang, Ruike Wang, Bin Zhang and Deliang Dai.

The repository holds the estimation code, the Monte Carlo study, the application to weekly ozone in Beijing, the numerical checks of the theoretical results, the tests and verification scripts, and the runs that were added in the revision of November 2026. It holds code only. Data, stored results, logs, tables and figures are not included.

## Requirements

- R. The results were produced with R 4.6.2 on Windows 11 (x86_64-w64-mingw32), on a machine with 8 cores and 16 threads.
- Base R and the package `parallel`, which ships with R. Two scripts of the revision of November 2026, `sim_extension_26_11_10.R` and `emp_job_surface_26_11_11.R`, also use `mgcv`, a recommended package that comes with the standard distribution of R (version 1.9.4 in the stored runs). No other package is needed. If `midasr` is installed, `test_kn_midas_26_11_04.R` runs two extra cross-checks against it. Without `midasr` it reports them as skipped.
- Run every script with `Rscript` from a shell. Each script finds its own folder from the command line of `Rscript`, so a script that is sourced in an interactive session does not find the other files.
- On Linux and macOS, clone into a path without spaces. Most scripts read their own path without decoding the way `Rscript` writes a space on these systems.
- Scripts that take `<n_workers>` start that many R worker processes with `makeCluster`. The results do not depend on the number of workers, because every replication and every forecast origin has its own seed.

## Layout

The folder names carry the date on which the code was written, and the scripts call each other through these names. For that reason the layout of the working archive is kept unchanged.

| Folder | Content |
|---|---|
| `rebuild_26_11_04/` | Estimators and benchmarks for one regressor, the design of the Monte Carlo study, the main run script, summaries, tables, figures, pilots and unit tests |
| `manuscript_revision_26_11_05/code/` | Estimators for several regressors, grid E, the first version of the application, the numerical checks of the theory |
| `manuscript_revision_weather_26_11_05/code/` | The final application with corrected dates and with weather, the data checks, FNP-MIDAS with a scaled regressor, the scripts that queued the long runs |
| `manuscript_revision_final_26_11_05/code/` | Merging of the raw simulation results, the final summaries and tables, verification of the numbers quoted in the manuscript |
| `manuscript_revision_26_11_10/code/` | The runs of the revision of November 2026: a check of the algorithm and of the bound, an experiment on the length of the lag window, a further design with three more comparators, an ablation of the simplex, and a penalised surface model in the application |

Every script states its purpose and its usage in the comment at its top.

The two files that hold the methods are

- `rebuild_26_11_04/kn_midas_core_26_11_04.R`: the data generator `sim_data`, KN-MIDAS (`kn_fit_cv`, `kn_bcd`, `kn_predict`), the benchmarks NP-MIDAS (`np_fit_cv`), NL-MIDAS (`nl_fit`), kernel ridge regression (`krr_fit_cv`), the single-index benchmark (`si_fit`) and FNP-MIDAS (`fnp_fit`), and `run_one`, which runs one replication of one cell,
- `manuscript_revision_26_11_05/code/kn_midas_multi_26_11_05.R`: the same methods for several high-frequency regressors (`kn_multi_fit_cv`, `np_multi_fit_cv`, `nl_multi_fit`, `fnp_multi_fit`) and `run_one_multi`.

## Output folders

The scripts write to folders named `results`, `tables`, `figures` and `logs`. In `rebuild_26_11_04/` these folders sit in the folder itself, and in the four other folders they sit next to `code/`. Some scripts create the folder they write to and some expect it to exist, so create all of them once after cloning.

```bash
mkdir -p rebuild_26_11_04/{results,logs} manuscript_revision_26_11_05/{results,tables,figures,logs} manuscript_revision_weather_26_11_05/{results,tables,figures,logs,weather_data} manuscript_revision_final_26_11_05/{results,tables,figures,logs} manuscript_revision_26_11_10/{results,tables,logs}
```

These folders are listed in `.gitignore`.

## Quick check

Two test scripts need neither data nor stored results.

```bash
Rscript rebuild_26_11_04/test_kn_midas_26_11_04.R
Rscript manuscript_revision_26_11_05/code/test_kn_multi_26_11_05.R
```

Without `midasr` the first script ends with `53 passed, 0 failed` and the second with `25 passed, 0 failed`. They take less than a minute together.

## Simulation study

### Design

The design has 495 cells in four grids. The design files are included, and the two design scripts write them again.

| Grid | Cells | Content |
|---|---|---|
| A | 216 | Three component functions, three regressor processes, T in {100, 200}, J in {50, 100, 200}, m in {3, 7}, two noise levels, slow-decay weights |
| B | 24 | Fast-decay and nearly flat weights at J = 100, m = 7, i.i.d. regressor |
| C | 243 | The design of Wei and Nason (2025), Section 5.1, with J = m |
| D | 12 | A lag profile that changes sign, at J = 100, m = 7, i.i.d. regressor |

FNP-MIDAS is the most expensive method. It runs in 315 cells: all of grids B, C and D, and the cells of grid A with J = 100 and m = 7. In grids A and B it runs on replications 1 to 200 only.

```bash
Rscript rebuild_26_11_04/make_design_26_11_04.R
Rscript rebuild_26_11_04/make_sensitivity_design_26_11_04.R
```

### Runs

`run_simulation_26_11_04.R <outdir> <n_workers> <design_csv> [from_rep] [to_rep]` writes one file per cell and batch of replications. A finished file is never redone, so an interrupted run is resumed by the same command. The seed of a replication depends only on the cell and the replication.

The commands below repeat the stored runs. Set `W` to the number of workers.

```bash
W=14
A=rebuild_26_11_04
B=manuscript_revision_weather_26_11_05
Rscript $A/run_simulation_26_11_04.R $A/results/raw_26_11_04 $W $A/design_AB_26_11_04.csv 1 100
Rscript $A/run_simulation_26_11_04.R $A/results/raw_26_11_04 $W $A/design_C_26_11_04.csv
Rscript $A/run_simulation_26_11_04.R $A/results/raw_26_11_04 $W $A/design_D_26_11_04.csv 1 100
Rscript $A/run_simulation_26_11_04.R $A/results/raw_sens_se_26_11_04 $W $A/design_sens_se_26_11_04.csv
Rscript $A/run_simulation_26_11_04.R $A/results/raw_sens_se_26_11_04 $W $A/design_sens_se2_26_11_04.csv
Rscript $A/run_simulation_26_11_04.R $A/results/raw_sens_fnp_26_11_04 $W $A/design_sens_fnp_26_11_04.csv
Rscript $A/run_simulation_26_11_04.R $B/results/raw_sim1000_26_11_05 $W $A/design_AB_26_11_04.csv 101 1000
Rscript $B/code/run_fnp_arch_scaled_26_11_05.R $B/results/raw_fnp_arch_scaled_26_11_05 $W 200
```

| Run | Content | Time of the stored run |
|---|---|---|
| Grids A and B, replications 1 to 100 | 240 cells | about 1.8 hours on 12 workers |
| Grid C, replications 1 to 200 | 243 cells | about 1.8 hours on 12 workers |
| Grid D, replications 1 to 100 | 12 cells | about 12 minutes on 12 workers |
| KN-MIDAS without the one-standard-error rule | 303 and 180 cells | about 23 and 40 minutes on 12 workers |
| FNP-MIDAS with damping 0.1 and 0.5 | 15 cells | about 10 minutes on 12 workers |
| Grids A and B, replications 101 to 1000 | 240 cells | about 10 hours on 14 workers |
| FNP-MIDAS with the scaled regressor | 93 ARCH cells, replications 1 to 200 | about 45 minutes on 14 workers |

### Grid E and the numerical checks of the theory

Grid E has two high-frequency regressors. `summarise_grid_e_26_11_05.R` also reads the output of the two scripts with the numerical checks, so it comes last.

```bash
C=manuscript_revision_26_11_05/code
Rscript $C/run_grid_e_26_11_05.R $W
Rscript $C/theory_checks_26_11_05.R $W
Rscript $C/theory_checks_ext_26_11_05.R $W
Rscript $C/summarise_grid_e_26_11_05.R
Rscript $C/review_checks_26_11_05.R
```

In the stored runs grid E took 78 minutes on 6 workers, the first script with numerical checks took under one hour on 2 workers, and the second took about 7 minutes on 12 workers. `review_checks_26_11_05.R` checks the algebra of the theoretical results numerically and needs no stored results.

### Summaries, tables and figures

`build_results_final_26_11_05.sh` merges the replications of each cell into one file, computes the summaries with `summarise_simulation_26_11_04.R`, compares the sensitivity runs with the main run, and writes the tables and figures with `make_tables_figures_26_11_04.R`. `convert_tables_final_26_11_05.R` then carries the tables into the format of the manuscript. `figure_curves_26_11_04.R` computes the fitted component functions and lag weights that one of the figures shows, and it runs before the build script.

```bash
F=manuscript_revision_final_26_11_05
Rscript rebuild_26_11_04/figure_curves_26_11_04.R
bash $F/code/build_results_final_26_11_05.sh
Rscript $F/code/convert_tables_final_26_11_05.R $F/results/tables_final_26_11_05 $F/tables $F/figures
```

The scripts `pilot_26_11_04.R` and `pilot2_26_11_04.R` to `pilot6_26_11_04.R` are the pilot runs that fixed the tuning grids and rules before the main run. `check_fnp_arch_scale_26_11_05.R`, `check_np_penalty_change_26_11_05.R` and `compare_fnp_arch_runs_26_11_05.R` document why FNP-MIDAS was rerun with a scaled regressor in the ARCH cells and what the rerun changed.

## Application

The application forecasts the log of the weekly mean of daily ozone in Beijing from daily series, with weeks from Monday to Sunday and a rolling window of 260 weeks.

There are two versions, and the final manuscript reports the second.

1. `manuscript_revision_26_11_05/code/run_empirical_26_11_05.R` uses the pollutant file with its dates as labelled.
2. `check_date_alignment_26_11_05.R` gives the evidence that the file labels ozone and nitrogen dioxide one day before the true date. `run_empirical_weather_26_11_05.R` moves these series forward one day, adds four daily weather series and evaluates 338 target weeks. Its header states the full design.

The first version has to be run as well, because the summary of the second version compares with it and one unit test reads one of its files.

```bash
C=manuscript_revision_26_11_05/code
D=manuscript_revision_weather_26_11_05/code
Rscript $C/run_empirical_26_11_05.R $W
Rscript $C/summarise_empirical_26_11_05.R
Rscript $D/check_weather_26_11_05.R
Rscript $D/check_date_alignment_26_11_05.R
Rscript $D/run_empirical_weather_26_11_05.R $W
Rscript $D/run_np_fnp_scaled_26_11_05.R $W
Rscript $D/summarise_empirical_weather_26_11_05.R
Rscript $D/table_data_checks_26_11_05.R
```

In the stored runs the first version took 107 minutes on 8 workers, the run with weather 3.6 hours on 14 workers and the rerun of NP-MIDAS and FNP-MIDAS with scaled regressors about 3 hours on 14 workers.

Further checks of the application are `check_robust_tests_weather_26_11_05.R` (other variance estimators for the tests of equal accuracy), `check_units_26_11_05.R <n_workers>` (dependence of each method on the units of the regressors), `reproduce_weather_runs_26_11_05.R <n_workers>` (random forecast origins rerun and compared with the stored forecasts) and `test_weather_26_11_05.R <n_workers>` (unit tests of the data and the forecast job).

## Revision of November 2026

The folder `manuscript_revision_26_11_10/code/` holds the runs that were added in the revision of the manuscript. They call the estimators of `rebuild_26_11_04/kn_midas_core_26_11_04.R` as they are, they have seeds of their own, and they change no stored result of the runs above. The four simulation scripts read the number of workers and the number of replications from the environment variables `KN_WORKERS` and `KN_REPS`. With the argument `time` they run one replication that is outside the design and print its run time.

| Script | Content | Time of the stored run |
|---|---|---|
| `check_theory_26_11_10.R` | Six cells, 500 replications, thirteen starting values in each replication. Records whether the objective ever rose, the gap between the better of two starts and the lowest value among thirteen, and both sides of the bound on the in-sample prediction error | 2 to 8 minutes per cell |
| `sim_long_window_26_11_10.R` | T = 200 with lag windows of 50, 100, 200, 400 and 800 lags, two noise levels, 100 replications, errors on 200 new rows | 70 minutes |
| `sim_extension_26_11_10.R` | A design of 24 cells that was fixed before it was run, with three further comparators: a penalised surface model, a lag profile with one parameter, and FNP-MIDAS tuned by cross-validation | about 2 minutes per cell on 14 workers |
| `sim_ablation_26_11_11.R` | 54 cells, 100 replications. KN-MIDAS on the grid of the paper, on a wider grid of the penalty on the weights, and on the hyperplane in place of the simplex | 4 to 40 seconds per cell on 14 workers |
| `check_linear_profile_26_11_11.R` | 180 fits on short windows. Shape of the fitted weights at the top of the penalty grid and scaling of the penalty with the length of the window. Prints its results and writes no file | 17 seconds on one core in a rerun |
| `make_tables_26_11_11.R` | Reads the four result files of the simulation scripts, writes nine tables and prints the numbers that the text quotes | seconds |
| `make_pilot_table_26_11_11.R` | Table of all ten cells of the pilot `pilot4_26_11_04.R` from its stored results | seconds |
| `run_emp_surface_26_11_11.R <n_workers>` | The penalised surface model on the 13 configurations of the application. The job of one forecast origin is `emp_job_surface_26_11_11.R` | 81 minutes on 14 workers |
| `summarise_emp_surface_26_11_11.R` | Compares the surface model with the stored forecasts of the other methods, runs the tests and writes one table | seconds |

```bash
R=manuscript_revision_26_11_10/code
KN_REPS=500 Rscript $R/check_theory_26_11_10.R
Rscript $R/sim_long_window_26_11_10.R
Rscript $R/sim_extension_26_11_10.R
Rscript $R/sim_ablation_26_11_11.R
Rscript $R/check_linear_profile_26_11_11.R
Rscript $R/make_tables_26_11_11.R
Rscript $R/run_emp_surface_26_11_11.R $W
Rscript $R/summarise_emp_surface_26_11_11.R
```

Points to note.

- `check_theory_26_11_10.R` runs 200 replications unless `KN_REPS` is set. The stored run used 500.
- The two scripts of the surface model in the application need the two data files below and the stored forecasts of `run_empirical_weather_26_11_05.R` and `run_np_fnp_scaled_26_11_05.R`, so they come after the runs under Application. The run script recomputes the AR(1) and the low-frequency forecasts, and the summary stops unless they agree with the stored ones, which checks that both runs use the same rows.
- `run_emp_surface_26_11_11.R <n_workers> timing` fits three forecast origins of each set of regressors and prints run times, effective degrees of freedom and warnings, and no forecast. The basis of the surface model was fixed after this timing run and before any of its forecasts was computed.
- `make_pilot_table_26_11_11.R` reads `rebuild_26_11_04/results/pilot4_26_11_04.rds` through a relative path. Write that file first with the pilot script, with 40 replications as in the stored run, and then call the table script from its own folder.

```bash
Rscript rebuild_26_11_04/pilot4_26_11_04.R rebuild_26_11_04/results/pilot4_26_11_04.rds $W 40
(cd manuscript_revision_26_11_10/code && Rscript make_pilot_table_26_11_11.R)
```

## Data that the scripts expect

No data file is part of this repository. The scripts stop with an error when a file is missing.

| File | Place | Format |
|---|---|---|
| `beijing-air-quality.csv` | the root of the repository | Daily pollutant concentrations for Beijing with columns `date, pm25, pm10, o3, no2, so2, co` and dates written as `2025/10/1` |
| `nasa_power_beijing_daily_26_11_05.csv` | `manuscript_revision_weather_26_11_05/weather_data/` | NASA POWER daily point data in CSV format with its header block, latitude 39.9042, longitude 116.4074, 1 January 2014 to 28 September 2025, parameters `T2M_MAX`, `RH2M`, `WS2M`, `ALLSKY_SFC_SW_DWN` |
| `gsod_54511099999_<year>_26_11_05.csv`, for the years 2014 to 2025 | `manuscript_revision_weather_26_11_05/weather_data/` | NOAA Global Summary of the Day, one file per year for station 54511099999, Beijing Capital International Airport |

The station files serve only to check the NASA POWER series against a station. The forecasts use the NASA POWER series.

## Verification scripts

The `verify_*` scripts recompute the numbers quoted in the text of the manuscript from the stored results and compare them with the quoted values after rounding. `check_reproduce_sim1000_26_11_05.R`, `reproduce_new_runs_26_11_05.R` and `reproduce_weather_runs_26_11_05.R` rerun random replications and forecast origins from their seeds and compare them with the stored rows. `test_fnp_arch_scaled_26_11_05.R` tests the job of the rerun of FNP-MIDAS against the stored main run.

All of these need the stored results, so they run only after the runs above. `verify_weather_numbers_26_11_05.R` and `verify_numbers_final_26_11_05.R` also read the console output of four earlier checks from `manuscript_revision_weather_26_11_05/logs/`. Before running these two scripts, store that output under the name of the script that wrote it.

```bash
B=manuscript_revision_weather_26_11_05
Rscript $B/code/check_robust_tests_weather_26_11_05.R > $B/logs/check_robust_tests_weather_26_11_05.txt
Rscript $B/code/check_units_26_11_05.R $W > $B/logs/check_units_26_11_05.txt
Rscript $B/code/test_fnp_arch_scaled_26_11_05.R $W > $B/logs/test_fnp_arch_scaled_26_11_05.txt
Rscript $B/code/check_np_penalty_change_26_11_05.R $W 100 > $B/logs/check_np_penalty_change_26_11_05.txt
```

The last command uses 100 replications, as in the stored check.

## Notes

- The three `queue_*.sh` scripts chained the long runs on the machine of the stored runs. They count running R processes with `powershell.exe` and call R by its Windows path, so they work only on Windows with Git Bash. They are kept as a record. The commands that they start are listed under Runs.
- `build_results_final_26_11_05.sh` appends the Windows path of R 4.6.2 to `PATH`. On other systems it uses the `Rscript` that is already on the `PATH`.
- `figure_curves_26_11_04.R` starts 12 workers and `pilot_26_11_04.R`, `pilot2_26_11_04.R` and `pilot3_26_11_04.R` start 14. The number is set in the code of these four scripts.
- The file names end with the date of writing in the form `_yy_mm_dd`.

## Differences from the code as run

The code is the code that produced the results of the manuscript, with two changes that do not touch any computation.

1. Fourteen scripts held the absolute path of `rebuild_26_11_04` on the machine of the stored runs in one line that starts with `root <-`. In this repository that line finds the folder from the location of the script. The scripts are the thirteen scripts of `rebuild_26_11_04/` other than `kn_midas_core_26_11_04.R` and `summarise_simulation_26_11_04.R`, and `manuscript_revision_final_26_11_05/code/summarise_sensitivity_final_26_11_05.R`.
2. All files have Unix line endings.

After these changes the two design scripts write design files that are identical to the stored ones, and the two test scripts under Quick check pass.
