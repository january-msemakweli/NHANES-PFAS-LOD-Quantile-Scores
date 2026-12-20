# Locate the repository root and define shared paths.
# Run scripts from the repository root, or with Rscript R/<script>.R.

find_repo_root <- function() {
  wd <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  if (file.exists(file.path(wd, "run_all.R"))) {
    return(wd)
  }
  parent <- normalizePath(file.path(wd, ".."), winslash = "/", mustWork = TRUE)
  if (file.exists(file.path(parent, "run_all.R"))) {
    return(parent)
  }
  stop("Run this script from the repository root, or use Rscript R/<script>.R.")
}

repo_root <- find_repo_root()
raw_dir <- file.path(repo_root, "data", "raw")
output_dir <- file.path(repo_root, "output")
dir.create(raw_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

q_bins <- 4L
share_threshold <- 1 / q_bins
rank_seed <- 20261219L
mice_seed <- 20261219L
mice_m <- 20L
mice_maxit <- 20L

primary_cycles <- list(
  list(
    cycle = "2015-2016",
    file = "PFAS_I",
    weight = "WTSB2YR",
    demo = "DEMO_I.xpt",
    bmx = "BMX_I.xpt"
  ),
  list(
    cycle = "2017-2018",
    file = "PFAS_J",
    weight = "WTSB2YR",
    demo = "DEMO_J.xpt",
    bmx = "BMX_J.xpt"
  ),
  list(
    cycle = "2021-2023",
    file = "PFAS_L",
    weight = "WTSPF2YR",
    demo = "DEMO_L.xpt",
    bmx = "BMX_L.xpt"
  )
)
