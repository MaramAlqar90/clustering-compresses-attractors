# Run this file from the repository root.

source(file.path("R", "01_simulate_ws_networks.R"))
source(file.path("R", "02_aggregate_results.R"))
source(file.path("R", "03_analysis_tables_figures.R"))

run_ws_experiment(
  output_dir = "raw_results",
  num_initial_states = 100L,
  max_iterations = 1e6,
  master_seed = 2024L,
  overwrite = FALSE
)

aggregate_ws_results(
  raw_dir = "raw_results",
  output_file = file.path(
    "data",
    "aggregated_results_SW_log.csv"
  )
)

run_paper_analysis(
  input_file = file.path(
    "data",
    "aggregated_results_SW_log.csv"
  ),
  output_dir = "outputs"
)
