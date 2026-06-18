suppressPackageStartupMessages({
  library(data.table)
  library(mgcv)
  library(ggplot2)
})

rmse <- function(observed, predicted) {
  sqrt(mean((observed - predicted)^2, na.rm = TRUE))
}

heldout_r2 <- function(observed, predicted, training_mean) {
  denominator <- sum((observed - training_mean)^2, na.rm = TRUE)
  if (!is.finite(denominator) || denominator <= 0) {
    return(NA_real_)
  }
  1 - sum((observed - predicted)^2, na.rm = TRUE) / denominator
}

n_unique <- function(x) {
  length(unique(na.omit(x)))
}

cap_basis <- function(x, target) {
  max(3L, min(target, n_unique(x) - 1L))
}

decile_factor <- function(x) {
  number_observed <- sum(!is.na(x))

  if (number_observed <= 1L ||
      length(unique(na.omit(x))) <= 1L) {
    return(factor(rep(NA_character_, length(x))))
  }

  percentile_rank <- (
    rank(x, ties.method = "average", na.last = "keep") - 1
  ) / (number_observed - 1)

  cut(
    percentile_rank,
    breaks = seq(0, 1, by = 0.1),
    include.lowest = TRUE,
    labels = sprintf("D%02d", 1:10)
  )
}

make_group_folds <- function(group, k = 10L, seed = 2024L) {
  group_values <- unique(as.character(group))
  set.seed(seed)
  group_values <- sample(group_values, length(group_values))

  data.table(
    GraphID = group_values,
    Fold = rep(
      seq_len(min(k, length(group_values))),
      length.out = length(group_values)
    )
  )
}

fit_gam <- function(formula, data, method = "REML") {
  gam(
    formula = formula,
    data = data,
    method = method,
    select = TRUE
  )
}

cross_validate_model <- function(
    model_name,
    formula,
    data,
    fold_map) {

  fold_results <- vector(
    "list",
    length(unique(fold_map$Fold))
  )

  for (fold in sort(unique(fold_map$Fold))) {
    heldout_graphs <- fold_map[
      Fold == fold,
      GraphID
    ]

    training <- data[!(GraphID %in% heldout_graphs)]
    testing <- data[GraphID %in% heldout_graphs]

    fitted_model <- fit_gam(
      formula,
      training,
      method = "REML"
    )

    predicted <- as.numeric(
      predict(
        fitted_model,
        newdata = testing,
        type = "link"
      )
    )

    fold_results[[fold]] <- data.table(
      Model = model_name,
      Fold = fold,
      TestRows = nrow(testing),
      CV_RMSE = rmse(testing$logPeriod, predicted),
      Heldout_R2 = heldout_r2(
        testing$logPeriod,
        predicted,
        mean(training$logPeriod)
      )
    )
  }

  rbindlist(fold_results)
}

run_paper_analysis <- function(
    input_file = file.path("data", "aggregated_results_SW_log.csv"),
    output_dir = "outputs") {

  if (!file.exists(input_file)) {
    stop("Input file not found: ", input_file)
  }

  table_dir <- file.path(output_dir, "tables")
  figure_dir <- file.path(output_dir, "figures")
  diagnostic_dir <- file.path(output_dir, "diagnostics")

  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(diagnostic_dir, recursive = TRUE, showWarnings = FALSE)

  dt <- fread(input_file)
  setnames(dt, make.unique(trimws(names(dt)), sep = "_"))

  required <- c(
    "GraphID",
    "AvgLogPeriod",
    "NumberOfNodes",
    "AverageDegree",
    "ClusteringCoefficient",
    "MeanShortestPath",
    "AvgBetweennessCentrality"
  )

  missing_columns <- setdiff(required, names(dt))
  if (length(missing_columns) > 0L) {
    stop(
      "Missing required columns: ",
      paste(missing_columns, collapse = ", ")
    )
  }

  numeric_columns <- setdiff(required, "GraphID")
  dt[
    ,
    (numeric_columns) := lapply(
      .SD,
      function(x) suppressWarnings(as.numeric(x))
    ),
    .SDcols = numeric_columns
  ]

  dt[, logPeriod := AvgLogPeriod]
  dt <- dt[
    complete.cases(
      dt[
        ,
        .(
          logPeriod,
          NumberOfNodes,
          AverageDegree,
          ClusteringCoefficient,
          MeanShortestPath,
          AvgBetweennessCentrality
        )
      ]
    )
  ]

  if (nrow(dt) == 0L) {
    stop("No complete rows are available for analysis.")
  }

  k_n <- cap_basis(dt$NumberOfNodes, 8L)
  k_degree <- cap_basis(dt$AverageDegree, 10L)
  k_clustering <- cap_basis(dt$ClusteringCoefficient, 8L)
  k_msp <- cap_basis(dt$MeanShortestPath, 8L)
  k_abc <- cap_basis(dt$AvgBetweennessCentrality, 8L)

  formula_main <- logPeriod ~
    NumberOfNodes +
    AverageDegree +
    ClusteringCoefficient +
    MeanShortestPath +
    ti(
      NumberOfNodes,
      AverageDegree,
      k = c(k_n, k_degree)
    ) +
    ti(
      ClusteringCoefficient,
      AverageDegree,
      k = c(k_clustering, k_degree)
    )

  formula_smooth_c <- logPeriod ~
    NumberOfNodes +
    AverageDegree +
    s(
      ClusteringCoefficient,
      k = k_clustering,
      bs = "cr"
    ) +
    MeanShortestPath +
    ti(
      NumberOfNodes,
      AverageDegree,
      k = c(k_n, k_degree)
    ) +
    ti(
      ClusteringCoefficient,
      AverageDegree,
      k = c(k_clustering, k_degree)
    )

  formula_fully_smooth <- logPeriod ~
    s(NumberOfNodes, k = k_n, bs = "cs") +
    s(AverageDegree, k = k_degree, bs = "cs") +
    s(
      ClusteringCoefficient,
      k = k_clustering,
      bs = "cs"
    ) +
    s(MeanShortestPath, k = k_msp, bs = "cs") +
    s(
      AvgBetweennessCentrality,
      k = k_abc,
      bs = "cs"
    ) +
    ti(
      NumberOfNodes,
      AverageDegree,
      k = c(k_n, k_degree)
    ) +
    ti(
      ClusteringCoefficient,
      AverageDegree,
      k = c(k_clustering, k_degree)
    )

  formula_main_abc <- update(
    formula_main,
    . ~ . + AvgBetweennessCentrality
  )

  formula_additive <- logPeriod ~
    NumberOfNodes +
    AverageDegree +
    ClusteringCoefficient +
    MeanShortestPath

  formula_no_c_degree_interaction <- logPeriod ~
    NumberOfNodes +
    AverageDegree +
    ClusteringCoefficient +
    MeanShortestPath +
    ti(
      NumberOfNodes,
      AverageDegree,
      k = c(k_n, k_degree)
    )

  model_formulas <- list(
    main_linear_C = formula_main,
    smooth_C = formula_smooth_c,
    fully_smooth = formula_fully_smooth,
    main_plus_ABC = formula_main_abc
  )

  models_reml <- lapply(
    model_formulas,
    fit_gam,
    data = dt,
    method = "REML"
  )

  models_ml <- lapply(
    model_formulas,
    fit_gam,
    data = dt,
    method = "ML"
  )

  main_model <- models_reml$main_linear_C
  smooth_c_model <- models_reml$smooth_C

  # -----------------------------------------------------------------------
  # Table 1: parametric coefficients for the main model
  # -----------------------------------------------------------------------

  p_table <- as.data.table(
    summary(main_model)$p.table,
    keep.rownames = "Term"
  )

  setnames(
    p_table,
    old = names(p_table),
    new = c(
      "Term",
      "Estimate",
      "StdError",
      "TestStatistic",
      "PValue"
    )
  )

  p_table[
    ,
    `:=`(
      CI_low = Estimate - 1.96 * StdError,
      CI_high = Estimate + 1.96 * StdError,
      Ratio_per_plus_1 = exp(Estimate)
    )
  ]

  fwrite(
    p_table,
    file.path(table_dir, "Table1_main_model_coefficients.csv")
  )

  # -----------------------------------------------------------------------
  # Table 2: information criteria and grouped cross-validation
  # -----------------------------------------------------------------------

  fold_map <- make_group_folds(
    dt$GraphID,
    k = 10L,
    seed = 2024L
  )

  cv_by_fold <- rbindlist(
    lapply(names(model_formulas), function(model_name) {
      cross_validate_model(
        model_name,
        model_formulas[[model_name]],
        dt,
        fold_map
      )
    })
  )

  cv_summary <- cv_by_fold[
    ,
    .(
      CV_RMSE = weighted.mean(
        CV_RMSE,
        TestRows,
        na.rm = TRUE
      ),
      Heldout_R2 = weighted.mean(
        Heldout_R2,
        TestRows,
        na.rm = TRUE
      )
    ),
    by = Model
  ]

  information_criteria <- rbindlist(
    lapply(names(models_ml), function(model_name) {
      data.table(
        Model = model_name,
        AIC = AIC(models_ml[[model_name]]),
        BIC = BIC(models_ml[[model_name]])
      )
    })
  )

  model_comparison <- merge(
    information_criteria,
    cv_summary,
    by = "Model",
    all.x = TRUE
  )

  fwrite(
    model_comparison,
    file.path(table_dir, "Table2_model_comparison.csv")
  )

  fwrite(
    cv_by_fold,
    file.path(
      diagnostic_dir,
      "grouped_cross_validation_by_fold.csv"
    )
  )

  # -----------------------------------------------------------------------
  # Table 3: cross-validated clustering effect
  # -----------------------------------------------------------------------

  c_q10 <- as.numeric(
    quantile(
      dt$ClusteringCoefficient,
      0.10,
      na.rm = TRUE
    )
  )

  c_q90 <- as.numeric(
    quantile(
      dt$ClusteringCoefficient,
      0.90,
      na.rm = TRUE
    )
  )

  delta_c <- c_q90 - c_q10

  cv_effect <- rbindlist(
    lapply(sort(unique(fold_map$Fold)), function(fold) {
      heldout_graphs <- fold_map[
        Fold == fold,
        GraphID
      ]

      training <- dt[!(GraphID %in% heldout_graphs)]
      fitted_model <- fit_gam(
        formula_main,
        training,
        method = "REML"
      )

      beta_c <- unname(
        coef(fitted_model)[["ClusteringCoefficient"]]
      )

      data.table(
        Fold = fold,
        beta_C = beta_c,
        Ratio_plus_0_10 = exp(0.10 * beta_c),
        Ratio_C10_to_C90 = exp(delta_c * beta_c)
      )
    })
  )

  summarise_cv_quantity <- function(x, label) {
    interval <- quantile(
      x,
      c(0.025, 0.975),
      na.rm = TRUE,
      names = FALSE
    )

    data.table(
      Quantity = label,
      Mean = mean(x, na.rm = TRUE),
      SD = sd(x, na.rm = TRUE),
      Percentile_2_5 = interval[1],
      Percentile_97_5 = interval[2]
    )
  }

  table3 <- rbindlist(
    list(
      summarise_cv_quantity(
        cv_effect$beta_C,
        "beta_C"
      ),
      summarise_cv_quantity(
        cv_effect$Ratio_plus_0_10,
        "Ratio for +0.10 in C"
      ),
      summarise_cv_quantity(
        cv_effect$Ratio_C10_to_C90,
        "Ratio for C10 to C90"
      )
    )
  )

  fwrite(
    table3,
    file.path(
      table_dir,
      "Table3_cross_validated_clustering_effect.csv"
    )
  )

  fwrite(
    cv_effect,
    file.path(
      diagnostic_dir,
      "cross_validated_clustering_effect_by_fold.csv"
    )
  )

  # -----------------------------------------------------------------------
  # Table 4 and Figure 3: geometric mean period by clustering decile
  # -----------------------------------------------------------------------

  dt[
    ,
    GeometricMeanPeriod := exp(logPeriod)
  ]

  dt[
    ,
    ClusteringDecile := decile_factor(
      ClusteringCoefficient
    )
  ]

  table4 <- dt[
    !is.na(ClusteringDecile),
    .(
      n = .N,
      Median_Lgeo = median(
        GeometricMeanPeriod,
        na.rm = TRUE
      ),
      IQR_Lgeo = IQR(
        GeometricMeanPeriod,
        na.rm = TRUE
      ),
      C_mid = mean(
        ClusteringCoefficient,
        na.rm = TRUE
      )
    ),
    by = ClusteringDecile
  ][order(C_mid)]

  fwrite(
    table4,
    file.path(
      table_dir,
      "Table4_period_by_clustering_decile.csv"
    )
  )

  theme_publication <- theme_minimal(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold"),
      axis.title = element_text(face = "bold")
    )

  figure3 <- ggplot(
    dt[!is.na(ClusteringDecile)],
    aes(
      x = ClusteringDecile,
      y = GeometricMeanPeriod
    )
  ) +
    geom_violin(
      fill = "grey85",
      colour = "grey50"
    ) +
    geom_boxplot(
      width = 0.12,
      outlier.size = 0.6
    ) +
    scale_y_log10() +
    labs(
      x = "Clustering decile",
      y = "Geometric mean attractor period (log scale)",
      title = "Geometric mean period by clustering decile"
    ) +
    theme_publication

  ggsave(
    file.path(
      figure_dir,
      "Figure3_period_by_clustering_decile.png"
    ),
    figure3,
    width = 7,
    height = 4.8,
    dpi = 300
  )

  # -----------------------------------------------------------------------
  # Figure 1: clustering-degree surface
  # -----------------------------------------------------------------------

  c_sequence <- seq(
    min(dt$ClusteringCoefficient),
    max(dt$ClusteringCoefficient),
    length.out = 100L
  )

  degree_sequence <- seq(
    min(dt$AverageDegree),
    max(dt$AverageDegree),
    length.out = 100L
  )

  grid_c_degree <- CJ(
    ClusteringCoefficient = c_sequence,
    AverageDegree = degree_sequence
  )

  grid_c_degree[
    ,
    `:=`(
      NumberOfNodes = median(dt$NumberOfNodes),
      MeanShortestPath = median(dt$MeanShortestPath),
      AvgBetweennessCentrality =
        median(dt$AvgBetweennessCentrality)
    )
  ]

  grid_c_degree[
    ,
    PredictedLogPeriod := as.numeric(
      predict(
        main_model,
        newdata = grid_c_degree,
        type = "link"
      )
    )
  ]

  fwrite(
    grid_c_degree,
    file.path(
      table_dir,
      "Figure1_data_clustering_degree_surface.csv"
    )
  )

  figure1 <- ggplot(
    grid_c_degree,
    aes(
      x = ClusteringCoefficient,
      y = AverageDegree,
      z = PredictedLogPeriod
    )
  ) +
    geom_contour_filled() +
    labs(
      x = "Clustering coefficient (C)",
      y = "Average degree",
      fill = "Predicted log period",
      title = paste(
        "Predicted log(mean period) over",
        "clustering and mean degree"
      )
    ) +
    theme_publication

  ggsave(
    file.path(
      figure_dir,
      "Figure1_clustering_degree_surface.png"
    ),
    figure1,
    width = 7.2,
    height = 4.8,
    dpi = 300
  )

  # -----------------------------------------------------------------------
  # Figure 2: size-degree surface with design points
  # -----------------------------------------------------------------------

  n_sequence <- seq(
    min(dt$NumberOfNodes),
    max(dt$NumberOfNodes),
    length.out = 100L
  )

  grid_n_degree <- CJ(
    NumberOfNodes = n_sequence,
    AverageDegree = degree_sequence
  )

  grid_n_degree[
    ,
    `:=`(
      ClusteringCoefficient =
        median(dt$ClusteringCoefficient),
      MeanShortestPath = median(dt$MeanShortestPath),
      AvgBetweennessCentrality =
        median(dt$AvgBetweennessCentrality)
    )
  ]

  grid_n_degree[
    ,
    PredictedLogPeriod := as.numeric(
      predict(
        main_model,
        newdata = grid_n_degree,
        type = "link"
      )
    )
  ]

  fwrite(
    grid_n_degree,
    file.path(
      table_dir,
      "Figure2_data_size_degree_surface.csv"
    )
  )

  figure2 <- ggplot(
    grid_n_degree,
    aes(
      x = NumberOfNodes,
      y = AverageDegree,
      z = PredictedLogPeriod
    )
  ) +
    geom_contour_filled() +
    geom_point(
      data = unique(
        dt[
          ,
          .(
            NumberOfNodes,
            AverageDegree
          )
        ]
      ),
      aes(
        x = NumberOfNodes,
        y = AverageDegree
      ),
      inherit.aes = FALSE,
      size = 0.8
    ) +
    labs(
      x = "Number of nodes (N)",
      y = "Average degree",
      fill = "Predicted log period",
      title = paste(
        "Predicted log(mean period) over",
        "size and mean degree with design points"
      )
    ) +
    theme_publication

  ggsave(
    file.path(
      figure_dir,
      "Figure2_size_degree_surface.png"
    ),
    figure2,
    width = 7.2,
    height = 4.8,
    dpi = 300
  )

  # -----------------------------------------------------------------------
  # Figure 4: adjusted clustering effect and partial residuals
  # -----------------------------------------------------------------------

  held_values <- data.table(
    NumberOfNodes = median(dt$NumberOfNodes),
    AverageDegree = median(dt$AverageDegree),
    MeanShortestPath = median(dt$MeanShortestPath),
    AvgBetweennessCentrality =
      median(dt$AvgBetweennessCentrality),
    ClusteringCoefficient = c_sequence
  )

  linear_terms <- predict(
    main_model,
    newdata = held_values,
    type = "terms",
    se.fit = TRUE
  )

  linear_term_name <- "ClusteringCoefficient"
  linear_index <- which(
    colnames(linear_terms$fit) == linear_term_name
  )

  if (length(linear_index) != 1L) {
    stop("Could not identify the linear clustering term.")
  }

  smooth_terms <- predict(
    smooth_c_model,
    newdata = held_values,
    type = "terms",
    se.fit = TRUE
  )

  smooth_index <- grep(
    "^s\\(ClusteringCoefficient\\)",
    colnames(smooth_terms$fit)
  )

  if (length(smooth_index) != 1L) {
    stop("Could not identify the smooth clustering term.")
  }

  linear_curve <- data.table(
    C = c_sequence,
    Fit = linear_terms$fit[, linear_index],
    Lower = linear_terms$fit[, linear_index] -
      1.96 * linear_terms$se.fit[, linear_index],
    Upper = linear_terms$fit[, linear_index] +
      1.96 * linear_terms$se.fit[, linear_index]
  )

  smooth_curve <- data.table(
    C = c_sequence,
    Fit = smooth_terms$fit[, smooth_index],
    Lower = smooth_terms$fit[, smooth_index] -
      1.96 * smooth_terms$se.fit[, smooth_index],
    Upper = smooth_terms$fit[, smooth_index] +
      1.96 * smooth_terms$se.fit[, smooth_index]
  )

  beta_c <- unname(
    coef(main_model)[["ClusteringCoefficient"]]
  )

  partial_residuals <- data.table(
    C = dt$ClusteringCoefficient,
    PartialResidual =
      residuals(main_model, type = "response") +
      beta_c * dt$ClusteringCoefficient
  )

  fwrite(
    linear_curve,
    file.path(
      table_dir,
      "Figure4_data_linear_clustering_effect.csv"
    )
  )

  fwrite(
    smooth_curve,
    file.path(
      table_dir,
      "Figure4_data_smooth_clustering_effect.csv"
    )
  )

  fwrite(
    partial_residuals,
    file.path(
      table_dir,
      "Figure4_data_partial_residuals.csv"
    )
  )

  figure4 <- ggplot() +
    geom_point(
      data = partial_residuals,
      aes(
        x = C,
        y = PartialResidual
      ),
      alpha = 0.4,
      size = 1.2
    ) +
    geom_ribbon(
      data = linear_curve,
      aes(
        x = C,
        ymin = Lower,
        ymax = Upper
      ),
      alpha = 0.25
    ) +
    geom_line(
      data = linear_curve,
      aes(
        x = C,
        y = Fit
      ),
      linewidth = 1
    ) +
    geom_ribbon(
      data = smooth_curve,
      aes(
        x = C,
        ymin = Lower,
        ymax = Upper
      ),
      alpha = 0.18
    ) +
    geom_line(
      data = smooth_curve,
      aes(
        x = C,
        y = Fit
      ),
      linewidth = 1,
      linetype = "dashed"
    ) +
    labs(
      x = "Clustering coefficient (C)",
      y = "Partial residual on log-period scale",
      title = paste(
        "Adjusted clustering effect and",
        "partial residuals"
      )
    ) +
    theme_publication

  ggsave(
    file.path(
      figure_dir,
      "Figure4_adjusted_clustering_effect.png"
    ),
    figure4,
    width = 7,
    height = 4.8,
    dpi = 300
  )

  # -----------------------------------------------------------------------
  # Interaction tests and model diagnostics
  # -----------------------------------------------------------------------

  additive_model <- fit_gam(
    formula_additive,
    dt,
    method = "REML"
  )

  no_c_interaction_model <- fit_gam(
    formula_no_c_degree_interaction,
    dt,
    method = "REML"
  )

  capture.output(
    anova(
      additive_model,
      main_model,
      test = "Chisq"
    ),
    file = file.path(
      diagnostic_dir,
      "interaction_test_additive_vs_full.txt"
    )
  )

  capture.output(
    anova(
      no_c_interaction_model,
      main_model,
      test = "Chisq"
    ),
    file = file.path(
      diagnostic_dir,
      "interaction_test_C_degree.txt"
    )
  )

  capture.output(
    anova(
      main_model,
      smooth_c_model,
      test = "Chisq"
    ),
    file = file.path(
      diagnostic_dir,
      "linear_vs_smooth_C_test.txt"
    )
  )

  prediction <- as.numeric(
    predict(main_model, type = "link")
  )

  diagnostic_data <- data.table(
    Observed = dt$logPeriod,
    Predicted = prediction,
    Residual = residuals(
      main_model,
      type = "deviance"
    )
  )

  fwrite(
    diagnostic_data,
    file.path(
      diagnostic_dir,
      "main_model_predictions_and_residuals.csv"
    )
  )

  predicted_observed_plot <- ggplot(
    diagnostic_data,
    aes(
      x = Predicted,
      y = Observed
    )
  ) +
    geom_point(alpha = 0.45, size = 1) +
    geom_abline(linetype = "dashed") +
    labs(
      x = "Predicted log period",
      y = "Observed log period",
      title = "Predicted versus observed"
    ) +
    theme_publication

  ggsave(
    file.path(
      diagnostic_dir,
      "predicted_versus_observed.png"
    ),
    predicted_observed_plot,
    width = 6.5,
    height = 4.5,
    dpi = 300
  )

  capture.output(
    summary(main_model),
    file = file.path(
      diagnostic_dir,
      "main_model_summary.txt"
    )
  )

  capture.output(
    sessionInfo(),
    file = file.path(
      diagnostic_dir,
      "session_info.txt"
    )
  )

  saveRDS(
    models_reml,
    file.path(
      diagnostic_dir,
      "fitted_models_REML.rds"
    )
  )

  message(
    "Analysis complete.\nTables: ",
    normalizePath(table_dir),
    "\nFigures: ",
    normalizePath(figure_dir),
    "\nDiagnostics: ",
    normalizePath(diagnostic_dir)
  )

  invisible(
    list(
      data = dt,
      models = models_reml,
      model_comparison = model_comparison
    )
  )
}
