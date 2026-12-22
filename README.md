# Concordance between CGM and HbA1c targets in older adults with diabetes

## Overview

This repository contains R code for a simulation investigating the alignment between continuous glucose monitoring (CGM) targets and HbA1c targets in older adults with diabetes. It examines the distributions of the glucose management indicator (GMI) derived from simulated glucose profiles satisfying prespecified CGM targets, using both the original GMI equation (2018) and the updated GMI equation (2026).

The simulation includes 20,000 virtual individuals per health status group (Healthy and Intermediate), each with 288 glucose measurements at 5-minute intervals over 24 hours. All glucose profiles are simulated; no individual-level clinical data are required or included.

## Repository contents

- `cgm_hba1c_simulation_ADA2027.R`: Complete simulation and analysis script, including descriptive analyses, comparisons with prespecified HbA1c targets, and illustrative figures.

## Requirements

Install R and the following R packages:

```r
install.packages(c("dplyr", "ggplot2", "tidyr"))
```

A current version of R and these packages is recommended.

## Running the simulation

Download the script and set the working directory to the folder containing it. In R or RStudio, run:

```r
source("cgm_hba1c_simulation_ADA2027.R")
```

Alternatively, run the script from a terminal in the repository directory:

```bash
Rscript cgm_hba1c_simulation_ADA2027.R
```

The simulation uses a fixed random seed (`42`), with a separate seed (`43`) for the selection of illustrative individual glucose profiles. The simulation parameters are defined at the beginning of the script.

## Simulation approach

1. Enumerate admissible combinations of glucose counts satisfying the prespecified time below range (TBR), time in range (TIR), and time above range (TAR) constraints.
2. Sample admissible count combinations and generate glucose measurements within each interval using scaled beta distributions with individual- and interval-specific parameters.
3. Introduce temporal dependence by rank-ordering the glucose values according to a latent stationary autoregressive process of order one (AR(1)), preserving their marginal distribution and derived CGM metrics.
4. Apply acceptance-rejection sampling to retain glucose profiles with a coefficient of variation (CV) strictly below 36%.
5. Calculate the original and updated GMI values from the mean simulated glucose and compare them with the prespecified HbA1c targets.

The 24-hour glucose profiles are assumed to represent stable glycaemic distributions over the three-month period relevant to HbA1c. The simulation does not explicitly generate 90 consecutive days of glucose measurements.

## Results

The script generates the following R objects:

| Object | Description |
| --- | --- |
| `res_all` | Simulated individual-level CGM metrics and GMI values |
| `glucose_all` | Matrix of simulated glucose measurements |
| `summary_all` | Descriptive statistics for both GMI equations |
| `results_all` | Counts and percentages of GMI values within the prespecified HbA1c targets |
| `summary_cgm` | Descriptive statistics for simulated CGM metrics |
| `table_cgm` | CGM metrics summarised as median (5th–95th percentile) |
| `p` | GMI density distributions |
| `p_profiles` | Illustrative individual glucose profiles |

To inspect the target comparison table after sourcing the script in R, run:

```r
print(results_all, n = Inf, width = Inf)
```

Optional export commands for the simulated data, target achievement results, and density figure are included as comments in the script. Uncomment them to save the corresponding files locally.

To record the software environment used in a run, use:

```r
sessionInfo()
```

## Interpretation and limitations

The simulation assumptions, including the beta-distribution hyperparameters and latent temporal dependence, were not calibrated to individual-level clinical CGM data. Rank-based temporal dependence does not ensure physiologically realistic glucose kinetics. GMI is a CGM-derived metric rather than laboratory-measured HbA1c.

The observed proportions are conditional on the simulation assumptions and should not be interpreted as estimates of discordance in clinical practice.

## Citation

If you use this code in your research, please cite the accompanying article. The bibliographic reference and DOI will be added upon publication.
