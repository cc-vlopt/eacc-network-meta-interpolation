# reviewer-study1-nmi-eacc-demo

This folder is a minimal runnable demo for the first simulation study:

- `NMI`
- `EACC`
- `Fullboot-EACC`
- `Fullboot-EACC-Rematch`

It uses synthetic external databases and a single lightweight scenario.  
It is intended for reviewer-facing method demonstration, not for reproducing the exact paper results.

## Files

```text
data/
  demo_external_db1.csv
  demo_external_db2.csv
  generate_demo_data.R

R/
  utils.R
  core_methods.R

run_demo_study1.R
outputs_demo/
```

## Required packages

```r
install.packages(c("dplyr", "readr", "tibble", "purrr", "MASS"))
```

## Run

From this folder:

```r
source("run_demo_study1.R")
```

or

```powershell
Rscript run_demo_study1.R
```

## Output

The script writes:

- `outputs_demo/study1_all_reps.csv`
- `outputs_demo/study1_summary.csv`
