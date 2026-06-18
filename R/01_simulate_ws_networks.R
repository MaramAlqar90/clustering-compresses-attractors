suppressPackageStartupMessages({
  library(Rcpp)
  library(igraph)
  library(data.table)
})

# -------------------------------------------------------------------------
# Experimental settings used in the manuscript
# -------------------------------------------------------------------------

N_VALUES <- seq(10L, 100L, by = 10L)
P_VALUES <- c(0.01, 0.05, 0.10, 0.20, 0.40, 0.60)
NUM_INITIAL_STATES <- 100L
MAX_ITERATIONS <- 1e6
THRESHOLD_SD <- 1e-4
MASTER_SEED <- 2024L

# The design has sum_{r=1}^{10} r * 6 = 330 graph instances.
EXPECTED_GRAPH_COUNT <- sum(N_VALUES / 10L) * length(P_VALUES)

# -------------------------------------------------------------------------
# Watts-Strogatz graph construction
# -------------------------------------------------------------------------

make_ring_lattice <- function(n, kappa) {
  stopifnot(n >= 3L, kappa >= 1L, 2L * kappa < n)

  edge_matrix <- do.call(
    rbind,
    lapply(seq_len(n), function(u) {
      v <- ((u - 1L + seq_len(kappa)) %% n) + 1L
      cbind(u, v)
    })
  )

  graph_from_edgelist(edge_matrix, directed = FALSE)
}

rewire_ring_lattice <- function(g, p_rewire) {
  stopifnot(!is_directed(g), p_rewire >= 0, p_rewire <= 1)

  original_edges <- ends(g, E(g), names = FALSE)

  for (row_id in seq_len(nrow(original_edges))) {
    if (runif(1) >= p_rewire) {
      next
    }

    u <- original_edges[row_id, 1]
    v <- original_edges[row_id, 2]

    edge_id <- get.edge.ids(g, c(u, v), directed = FALSE, error = FALSE)
    if (edge_id == 0L) {
      next
    }

    current_neighbours <- as.integer(neighbors(g, u, mode = "all"))
    candidates <- setdiff(seq_len(vcount(g)), c(u, current_neighbours))

    if (length(candidates) == 0L) {
      next
    }

    w <- sample(candidates, size = 1L)
    g <- delete_edges(g, edge_id)
    g <- add_edges(g, c(u, w))
  }

  simplify(g, remove.multiple = TRUE, remove.loops = TRUE)
}

generate_ws_undirected <- function(n, d, p_rewire) {
  kappa <- max(floor(d / 2), 1L)
  g <- make_ring_lattice(n, kappa)
  rewire_ring_lattice(g, p_rewire)
}

orient_edges_once <- function(g_undirected) {
  edge_matrix <- ends(g_undirected, E(g_undirected), names = FALSE)
  reverse_edge <- as.logical(rbinom(nrow(edge_matrix), size = 1L, prob = 0.5))

  if (any(reverse_edge)) {
    edge_matrix[reverse_edge, ] <- edge_matrix[reverse_edge, 2:1, drop = FALSE]
  }

  g_directed <- make_empty_graph(n = vcount(g_undirected), directed = TRUE)
  add_edges(g_directed, as.vector(t(edge_matrix)))
}

generate_signed_adjacency <- function(g_directed) {
  adjacency <- as.matrix(
    as_adjacency_matrix(g_directed, sparse = FALSE)
  )
  storage.mode(adjacency) <- "integer"

  nonzero <- which(adjacency != 0L)
  adjacency[nonzero] <- sample(
    c(-1L, 1L),
    size = length(nonzero),
    replace = TRUE
  )

  adjacency
}

# -------------------------------------------------------------------------
# Structural descriptors
# -------------------------------------------------------------------------

calculate_graph_metrics <- function(g_directed, g_undirected) {
  directed_dist <- mean_distance(
    g_directed,
    directed = TRUE,
    unconnected = TRUE
  )

  directed_diameter <- diameter(
    g_directed,
    directed = TRUE,
    unconnected = TRUE
  )

  list(
    NumberOfNodes = vcount(g_directed),
    NumberOfEdges = ecount(g_directed),
    MeanShortestPath = directed_dist,
    AverageDegree = mean(degree(g_directed, mode = "all")),
    AverageIndegree = mean(degree(g_directed, mode = "in")),
    ClusteringCoefficient = transitivity(
      g_undirected,
      type = "global",
      isolates = "zero"
    ),
    Diameter = directed_diameter,
    AvgBetweennessCentrality = mean(
      betweenness(
        g_directed,
        directed = TRUE,
        normalized = FALSE
      )
    ),
    AvgEigenvectorCentrality = mean(
      eigen_centrality(
        g_directed,
        directed = TRUE,
        scale = TRUE
      )$vector
    )
  )
}

# -------------------------------------------------------------------------
# Simulation
# -------------------------------------------------------------------------

initialise_state <- function(n) {
  rbinom(n, size = 1L, prob = 0.5)
}

safe_numeric <- function(x) {
  if (length(x) == 0L || is.null(x)) {
    return(NA_real_)
  }
  as.numeric(x)
}

run_ws_experiment <- function(
    output_dir = "raw_results",
    num_initial_states = NUM_INITIAL_STATES,
    max_iterations = MAX_ITERATIONS,
    master_seed = MASTER_SEED,
    overwrite = FALSE) {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  sourceCpp(file.path("src", "detect_attractor_rcpp.cpp"))

  graph_index <- 0L

  for (n in N_VALUES) {
    for (d in seq_len(floor(n / 10L))) {
      for (p_rewire in P_VALUES) {
        graph_index <- graph_index + 1L
        p_label <- sprintf("%.2f", p_rewire)
        graph_id <- sprintf("Graph_n%d_d%d_p%s", n, d, p_label)
        output_file <- file.path(
          output_dir,
          sprintf("results_n_%d_d_%d_p_%s.csv", n, d, p_label)
        )

        if (file.exists(output_file) && !overwrite) {
          message("Skipping existing file: ", output_file)
          next
        }

        message(
          sprintf(
            "[%d/%d] n=%d, d=%d, p=%s",
            graph_index,
            EXPECTED_GRAPH_COUNT,
            n,
            d,
            p_label
          )
        )

        # One graph and one signed adjacency matrix per (n, d, p) instance.
        graph_seed <- master_seed + graph_index
        set.seed(graph_seed)

        g_undirected <- generate_ws_undirected(n, d, p_rewire)
        g_directed <- orient_edges_once(g_undirected)
        A <- generate_signed_adjacency(g_directed)
        metrics <- calculate_graph_metrics(g_directed, g_undirected)

        result_list <- vector("list", num_initial_states)

        for (sim in seq_len(num_initial_states)) {
          run_seed <- master_seed + graph_index * 10000L + sim
          set.seed(run_seed)

          initial_state <- initialise_state(n)

          # The threshold perturbation is drawn independently for each run,
          # matching the original simulation script.
          thresholds <- colSums(A) / 2 + rnorm(
            n,
            mean = 0,
            sd = THRESHOLD_SD
          )

          start_time <- proc.time()[["elapsed"]]

          detected <- tryCatch(
            detect_attractor_rcpp(
              A = A,
              initial_state = as.integer(initial_state),
              thresholds = thresholds,
              max_iters = as.integer(max_iterations)
            ),
            error = function(e) {
              warning(
                sprintf(
                  "Detection failed for %s, run %d: %s",
                  graph_id,
                  sim,
                  conditionMessage(e)
                )
              )
              NULL
            }
          )

          runtime <- proc.time()[["elapsed"]] - start_time

          if (is.null(detected)) {
            result_list[[sim]] <- data.table(
              GraphID = graph_id,
              RunID = sim,
              GraphSeed = graph_seed,
              RunSeed = run_seed,
              NumberOfNodes = metrics$NumberOfNodes,
              NumberOfEdges = metrics$NumberOfEdges,
              MeanShortestPath = metrics$MeanShortestPath,
              AverageDegree = metrics$AverageDegree,
              ClusteringCoefficient = metrics$ClusteringCoefficient,
              AvgDiameter = metrics$Diameter,
              AvgBetweennessCentrality =
                metrics$AvgBetweennessCentrality,
              AvgEigenvectorCentrality =
                metrics$AvgEigenvectorCentrality,
              AvgDegreeInput = d,
              Indeg = metrics$AverageIndegree,
              RewireProb = p_rewire,
              Iteration_1 = NA_integer_,
              Iteration_2 = NA_integer_,
              AttractorPeriod = NA_integer_,
              Found = FALSE,
              TimedOut = FALSE,
              RuntimeSeconds = runtime
            )
          } else {
            result_list[[sim]] <- data.table(
              GraphID = graph_id,
              RunID = sim,
              GraphSeed = graph_seed,
              RunSeed = run_seed,
              NumberOfNodes = metrics$NumberOfNodes,
              NumberOfEdges = metrics$NumberOfEdges,
              MeanShortestPath = metrics$MeanShortestPath,
              AverageDegree = metrics$AverageDegree,
              ClusteringCoefficient = metrics$ClusteringCoefficient,
              AvgDiameter = metrics$Diameter,
              AvgBetweennessCentrality =
                metrics$AvgBetweennessCentrality,
              AvgEigenvectorCentrality =
                metrics$AvgEigenvectorCentrality,
              AvgDegreeInput = d,
              Indeg = metrics$AverageIndegree,
              RewireProb = p_rewire,
              Iteration_1 = safe_numeric(detected$iteration_1),
              Iteration_2 = safe_numeric(detected$iteration_2),
              AttractorPeriod = safe_numeric(detected$attractor_period),
              Found = isTRUE(detected$found),
              TimedOut = isTRUE(detected$timed_out),
              RuntimeSeconds = runtime
            )
          }
        }

        graph_results <- rbindlist(result_list, fill = TRUE)
        fwrite(graph_results, output_file)
      }
    }
  }

  message("Raw simulation files written to: ", normalizePath(output_dir))
}
