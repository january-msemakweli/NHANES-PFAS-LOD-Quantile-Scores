# Table 1A and Figure 1A.
# Below-LOD shares and retained quantile bins after the CDC fill.
# Cycles are kept separate. No health model.

if (!exists("repo_root")) {
  if (file.exists(file.path("R", "00_paths.R"))) {
    source(file.path("R", "00_paths.R"))
    source(file.path("R", "02_quantile_score.R"))
  } else {
    source("00_paths.R")
    source("02_quantile_score.R")
  }
}

if (!requireNamespace("haven", quietly = TRUE)) {
  stop("haven is required")
}

rows <- list()

for (cy in primary_cycles) {
  dat <- read_xpt_df(file.path(raw_dir, paste0(cy$file, ".xpt")))

  nfoa <- num(dat$LBXNFOA)
  bfoa <- num(dat$LBXBFOA)
  nfos <- num(dat$LBXNFOS)
  mfos <- num(dat$LBXMFOS)
  nfoa_f <- num(dat$LBDNFOAL)
  bfoa_f <- num(dat$LBDBFOAL)
  nfos_f <- num(dat$LBDNFOSL)
  mfos_f <- num(dat$LBDMFOSL)

  total_pfoa <- nfoa + bfoa
  total_pfos <- nfos + mfos
  pfoa_both <- ifelse(
    is.na(nfoa_f) | is.na(bfoa_f),
    NA_real_,
    as.numeric(nfoa_f == 1 & bfoa_f == 1)
  )
  pfos_both <- ifelse(
    is.na(nfos_f) | is.na(mfos_f),
    NA_real_,
    as.numeric(nfos_f == 1 & mfos_f == 1)
  )

  specs <- list(
    list(compound = "Total PFOA", flag = pfoa_both, conc = total_pfoa, panel = "primary"),
    list(compound = "Total PFOS", flag = pfos_both, conc = total_pfos, panel = "primary"),
    list(compound = "PFHxS", flag = dat$LBDPFHSL, conc = dat$LBXPFHS, panel = "primary"),
    list(compound = "PFNA", flag = dat$LBDPFNAL, conc = dat$LBXPFNA, panel = "primary"),
    list(compound = "PFDeA", flag = dat$LBDPFDEL, conc = dat$LBXPFDE, panel = "secondary"),
    list(compound = "PFUA", flag = dat$LBDPFUAL, conc = dat$LBXPFUA, panel = "secondary"),
    list(
      compound = "Me-PFOSA-AcOH",
      flag = dat$LBDMPAHL,
      conc = dat$LBXMPAH,
      panel = "secondary"
    )
  )

  for (spec in specs) {
    rows[[length(rows) + 1]] <- summarize_below_lod(
      spec$flag, spec$conc, cy$cycle, cy$file, spec$compound, spec$panel,
      q = q_bins
    )
  }
}

table1a <- do.call(rbind, rows)
out_path <- file.path(output_dir, "table1a_identification.csv")
write.csv(table1a, out_path, row.names = FALSE)
print(
  table1a[, c("cycle", "compound", "n", "n_below", "share_pct", "bins")],
  row.names = FALSE
)
message("Wrote ", out_path)
