# Rebuild Table 1 and Figure 1 from the public CDC NHANES files.

if (!file.exists("run_all.R")) {
  stop("Run this script from the repository root: Rscript run_all.R")
}

source(file.path("R", "00_paths.R"))
source(file.path("R", "02_quantile_score.R"))

message("1/4 Download CDC files")
source(file.path("R", "01_download_nhanes.R"))

message("2/4 Table 1A identification")
source(file.path("R", "03_table1a_identification.R"))

message("3/4 Table 1B BMI contrasts")
source(file.path("R", "04_table1b_bmi.R"))

message("4/4 Figure 1")
source(file.path("R", "05_figure1.R"))

lean_bin <- Sys.which("lean")
if (nzchar(lean_bin)) {
  message("Lean share-rule check")
  status <- system2(lean_bin, file.path("lean", "quantile_collapse.lean"))
  if (!identical(status, 0L)) {
    stop("Lean check failed.")
  }
} else {
  message("Lean is not on PATH. Table 1 and Figure 1 were still rebuilt.")
}

message("Done. Outputs are in output/.")
print(utils::sessionInfo())
