# Clustering Compresses Attractors

Reproducibility code for:

**Clustering Compresses Attractors in Watts-Strogatz Threshold Boolean Networks**

Authors: Maram Alqarni, Mark Cooper, Diane Donovan, and James Lefevre  
Journal: *Journal of Complex Networks*  
Article DOI: `10.1093/comnet/cnag027`

## Contents

- `src/detect_attractor_rcpp.cpp`  
  Exact synchronous attractor detection using packed-state hashing.

- `R/01_simulate_ws_networks.R`  
  Generates the 330 directed, signed Watts-Strogatz graph instances and runs
  100 random initial states per graph.

- `R/02_aggregate_results.R`  
  Combines the raw simulation files and creates
  `data/aggregated_results_SW_log.csv`.

- `R/03_analysis_tables_figures.R`  
  Fits the statistical models and generates the main tables, figures, model
  comparisons, cross-validation summaries, and diagnostics.

- `run_all.R`  
  Runs simulation, aggregation, and analysis in order.

- `install_packages.R`  
  Installs the required R packages.

## Experimental settings

The code uses:

- network sizes `N = 10, 20, ..., 100`;
- degree inputs `d = 1, ..., floor(N/10)`;
- rewiring probabilities `p = 0.01, 0.05, 0.10, 0.20, 0.40, 0.60`;
- 330 graph instances in total;
- 100 random initial states per graph;
- strict threshold comparison `>`;
- threshold perturbation standard deviation `1e-4`;
- attractor-detection cap `10^6` updates per run;
- master random seed `2024`.

The manuscript and proof should state an iteration cap of `10^6` if this is
the code being deposited.

## Requirements

Install R, a C++ compiler compatible with Rcpp, and the required packages.

Run:

```r
source("install_packages.R")
```

## Run the complete workflow

From the repository root:

```r
source("run_all.R")
```

The full simulation can require substantial computation time and storage.
Existing graph-result files are skipped unless `overwrite = TRUE` is used.

## Run only aggregation

If the raw simulation CSV files are already present in `raw_results/`:

```r
source(file.path("R", "02_aggregate_results.R"))

aggregate_ws_results(
  raw_dir = "raw_results",
  output_file = file.path(
    "data",
    "aggregated_results_SW_log.csv"
  )
)
```

## Run only the analysis

If `data/aggregated_results_SW_log.csv` is already present:

```r
source(file.path("R", "03_analysis_tables_figures.R"))

run_paper_analysis(
  input_file = file.path(
    "data",
    "aggregated_results_SW_log.csv"
  ),
  output_dir = "outputs"
)
```

## Important reproducibility note

The original local simulation script generated the graph before setting a
recorded graph-level seed. Consequently, exact regeneration of the historical
graph instances is not possible from that script alone unless the original raw
CSV files or graph objects are retained.

This repository uses explicit graph-level and run-level seeds so that future
runs are reproducible. For exact reproduction of the numerical results in the
published article, include the actual final
`data/aggregated_results_SW_log.csv` used for the paper.

## Output

The aggregation step creates:

```text
data/aggregated_results_SW_log.csv
```

The analysis step creates:

```text
outputs/
├── tables/
├── figures/
└── diagnostics/
```

## License

The software is released under the MIT License. The data should be accompanied
by an appropriate data license and cited together with the associated article.
