suppressPackageStartupMessages({
  library(data.table)
})

mode_character <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x)]
  if (length(x) == 0L) {
    return(NA_character_)
  }
  names(sort(table(x), decreasing = TRUE))[1]
}

aggregate_ws_results <- function(
    raw_dir = "raw_results",
    output_file = file.path("data", "aggregated_results_SW_log.csv")) {

  files <- list.files(
    raw_dir,
    pattern = "^results_.*\\.csv$",
    full.names = TRUE
  )

  if (length(files) == 0L) {
    stop("No raw result CSV files were found in: ", raw_dir)
  }

  raw <- rbindlist(lapply(files, fread), fill = TRUE)

  required <- c(
    "GraphID",
    "AttractorPeriod",
    "NumberOfNodes",
    "NumberOfEdges",
    "MeanShortestPath",
    "AverageDegree",
    "ClusteringCoefficient",
    "AvgDiameter",
    "AvgBetweennessCentrality",
    "AvgEigenvectorCentrality",
    "AvgDegreeInput",
    "Indeg",
    "RewireProb",
    "Found",
    "TimedOut",
    "RuntimeSeconds"
  )

  missing_columns <- setdiff(required, names(raw))
  if (length(missing_columns) > 0L) {
    stop(
      "Missing required columns: ",
      paste(missing_columns, collapse = ", ")
    )
  }

  raw[, AttractorPeriod := as.numeric(AttractorPeriod)]
  raw[, Found := as.logical(Found)]
  raw[, TimedOut := as.logical(TimedOut)]

  finished <- raw[
    Found == TRUE &
      TimedOut == FALSE &
      is.finite(AttractorPeriod) &
      AttractorPeriod > 0
  ]

  if (nrow(finished) == 0L) {
    stop("No completed runs with positive attractor periods were found.")
  }

  finished[, LogAttractorPeriod := log(AttractorPeriod)]

  aggregated <- finished[
    ,
    .(
      Nameofgraph = first(GraphID),
      NumberOfNodes = first(NumberOfNodes),
      NumberOfEdges = first(NumberOfEdges),
      MeanShortestPath = first(MeanShortestPath),
      AverageDegree = first(AverageDegree),
      ClusteringCoefficient = first(ClusteringCoefficient),
      AvgDiameter = first(AvgDiameter),
      AvgBetweennessCentrality = first(AvgBetweennessCentrality),
      AvgEigenvectorCentrality = first(AvgEigenvectorCentrality),
      AvgDegreeInput = first(AvgDegreeInput),
      Indeg = first(Indeg),
      RewireProb = first(RewireProb),
      Iteration_1 = mean(Iteration_1, na.rm = TRUE),
      Iteration_2 = mean(Iteration_2, na.rm = TRUE),
      AvgLogPeriod = mean(LogAttractorPeriod, na.rm = TRUE),
      GeometricMeanPeriod = exp(mean(LogAttractorPeriod, na.rm = TRUE)),
      ArithmeticMeanPeriod = mean(AttractorPeriod, na.rm = TRUE),
      PropFixed = mean(AttractorPeriod == 1, na.rm = TRUE),
      PropShort = mean(AttractorPeriod <= 4, na.rm = TRUE),
      CompletedRuns = .N,
      MeanRuntimeSeconds = mean(RuntimeSeconds, na.rm = TRUE)
    ),
    by = GraphID
  ]

  run_counts <- raw[
    ,
    .(
      RequestedRuns = .N,
      TimeoutRuns = sum(TimedOut %in% TRUE, na.rm = TRUE),
      FailedRuns = sum(
        !(Found %in% TRUE) & !(TimedOut %in% TRUE),
        na.rm = TRUE
      )
    ),
    by = GraphID
  ]

  aggregated <- merge(
    aggregated,
    run_counts,
    by = "GraphID",
    all.x = TRUE
  )

  setorder(
    aggregated,
    NumberOfNodes,
    AvgDegreeInput,
    RewireProb
  )

  dir.create(
    dirname(output_file),
    recursive = TRUE,
    showWarnings = FALSE
  )

  fwrite(aggregated, output_file)

  message(
    "Aggregated ",
    nrow(aggregated),
    " graph rows and wrote: ",
    normalizePath(output_file)
  )

  if (nrow(aggregated) != 330L) {
    warning(
      "Expected 330 graph rows, but found ",
      nrow(aggregated),
      ". Check missing or failed raw files."
    )
  }

  invisible(aggregated)
}
