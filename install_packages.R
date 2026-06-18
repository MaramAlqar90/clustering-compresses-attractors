required_packages <- c(
  "Rcpp",
  "igraph",
  "data.table",
  "mgcv",
  "ggplot2"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (length(missing_packages) > 0L) {
  install.packages(missing_packages)
}

message("Required R packages are installed.")
