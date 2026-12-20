# Download the public CDC NHANES files used in this analysis.
# Existing files in data/raw are kept.

if (!exists("repo_root")) {
  if (file.exists(file.path("R", "00_paths.R"))) {
    source(file.path("R", "00_paths.R"))
  } else {
    source("00_paths.R")
  }
}

files <- data.frame(
  file = c(
    "PFAS_I.xpt", "PFAS_J.xpt", "PFAS_L.xpt",
    "DEMO_I.xpt", "BMX_I.xpt",
    "DEMO_J.xpt", "BMX_J.xpt",
    "DEMO_L.xpt", "BMX_L.xpt"
  ),
  url = c(
    "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2015/DataFiles/PFAS_I.xpt",
    "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/PFAS_J.xpt",
    "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/PFAS_L.xpt",
    "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2015/DataFiles/DEMO_I.xpt",
    "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2015/DataFiles/BMX_I.xpt",
    "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/DEMO_J.xpt",
    "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/BMX_J.xpt",
    "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/DEMO_L.xpt",
    "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/BMX_L.xpt"
  ),
  stringsAsFactors = FALSE
)

for (i in seq_len(nrow(files))) {
  dest <- file.path(raw_dir, files$file[i])
  if (file.exists(dest) && file.info(dest)$size > 1000) {
    message("Already present: ", files$file[i])
    next
  }
  message("Downloading ", files$url[i])
  utils::download.file(files$url[i], destfile = dest, mode = "wb", quiet = TRUE)
  if (!file.exists(dest) || file.info(dest)$size < 1000) {
    stop("Download failed or file too small: ", dest)
  }
  message("Wrote ", dest, " (", file.info(dest)$size, " bytes)")
}
