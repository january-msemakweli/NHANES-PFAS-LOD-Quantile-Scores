# Table 1B and Figure 1B.
# Illustrative survey-weighted BMI contrast on the secondary-panel
# mixture score. Adults 20 years and older. Cycles kept separate.
# Outcome model: BMI ~ mixture + age + sex.

if (!exists("repo_root")) {
  if (file.exists(file.path("R", "00_paths.R"))) {
    source(file.path("R", "00_paths.R"))
    source(file.path("R", "02_quantile_score.R"))
  } else {
    source("00_paths.R")
    source("02_quantile_score.R")
  }
}

suppressPackageStartupMessages({
  library(haven)
  library(survey)
  library(mitools)
  library(mice)
  library(qgcomp)
  library(survival)
})

set.seed(rank_seed)

fit_contrast <- function(dat, mix_name) {
  des <- survey::svydesign(
    ids = ~SDMVPSU,
    strata = ~SDMVSTRA,
    weights = ~wt,
    nest = TRUE,
    data = dat
  )
  fml <- stats::as.formula(
    paste("BMXBMI ~", mix_name, "+ RIDAGEYR + RIAGENDR")
  )
  if (nrow(dat) < 10) {
    stop("Analytic sample too small for contrast: n = ", nrow(dat))
  }
  fit <- survey::svyglm(fml, design = des)
  cf <- summary(fit)$coefficients
  beta <- unname(cf[mix_name, "Estimate"])
  se <- unname(cf[mix_name, "Std. Error"])
  p <- unname(cf[mix_name, "Pr(>|t|)"])
  ci <- beta + c(-1, 1) * stats::qt(0.975, df = fit$df.residual) * se
  list(
    n = nrow(dat),
    beta = beta,
    se = se,
    ci_low = ci[1],
    ci_high = ci[2],
    p = p,
    mix_min = min(dat[[mix_name]], na.rm = TRUE),
    mix_max = max(dat[[mix_name]], na.rm = TRUE),
    mix_levels = length(unique(dat[[mix_name]])),
    fit = fit
  )
}

read_outcome <- function(demo_file, bmx_file, data_dir, reader, to_num) {
  demo <- reader(file.path(data_dir, demo_file))
  bmx <- reader(file.path(data_dir, bmx_file))
  demo_keep <- c(
    "SEQN", "RIDAGEYR", "RIAGENDR", "RIDRETH3", "DMDEDUC2",
    "INDFMPIR", "DMDHHSIZ", "SDMVPSU", "SDMVSTRA"
  )
  missing_demo <- setdiff(demo_keep, names(demo))
  if (length(missing_demo) > 0) {
    stop("DEMO file missing columns: ", paste(missing_demo, collapse = ", "))
  }
  out <- merge(
    demo[, demo_keep],
    bmx[, c("SEQN", "BMXBMI")],
    by = "SEQN",
    all.x = TRUE
  )
  out$SEQN <- to_num(out$SEQN)
  out$RIDAGEYR <- to_num(out$RIDAGEYR)
  out$RIAGENDR <- to_num(out$RIAGENDR)
  out$RIDRETH3 <- to_num(out$RIDRETH3)
  out$DMDEDUC2 <- to_num(out$DMDEDUC2)
  out$INDFMPIR <- to_num(out$INDFMPIR)
  out$DMDHHSIZ <- to_num(out$DMDHHSIZ)
  out$BMXBMI <- to_num(out$BMXBMI)
  out$SDMVPSU <- to_num(out$SDMVPSU)
  out$SDMVSTRA <- to_num(out$SDMVSTRA)
  out
}

preserve_rng <- function(expr) {
  seed_name <- ".Random.seed"
  had_seed <- exists(seed_name, envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) {
    get(seed_name, envir = .GlobalEnv)
  } else {
    NULL
  }
  on.exit({
    if (had_seed) {
      assign(seed_name, old_seed, envir = .GlobalEnv)
    } else if (exists(seed_name, envir = .GlobalEnv, inherits = FALSE)) {
      rm(list = seed_name, envir = .GlobalEnv)
    }
  }, add = TRUE)
  force(expr)
}

impute_secondary_mice <- function(
    dat0, compounds, lods, m_imp, maxit, seed, clip_fun) {
  educ <- dat0$DMDEDUC2
  educ[educ %in% c(7, 9)] <- NA_real_
  imp <- data.frame(
    PFDeA = ifelse(
      dat0[[compounds$PFDeA["flag"]]] == 1,
      NA_real_,
      dat0[[compounds$PFDeA["conc"]]]
    ),
    PFUA = ifelse(
      dat0[[compounds$PFUA["flag"]]] == 1,
      NA_real_,
      dat0[[compounds$PFUA["conc"]]]
    ),
    MeFOSAA = ifelse(
      dat0[[compounds$MeFOSAA["flag"]]] == 1,
      NA_real_,
      dat0[[compounds$MeFOSAA["conc"]]]
    ),
    RIDAGEYR = dat0$RIDAGEYR,
    RIAGENDR = factor(dat0$RIAGENDR),
    RIDRETH3 = factor(dat0$RIDRETH3),
    DMDEDUC2 = factor(educ, levels = 1:5, ordered = TRUE),
    INDFMPIR = dat0$INDFMPIR,
    DMDHHSIZ = dat0$DMDHHSIZ,
    BMXBMI = dat0$BMXBMI,
    wt = dat0$wt
  )
  meth <- mice::make.method(imp)
  meth[] <- ""
  meth["PFDeA"] <- "leftcenslognorm"
  meth["PFUA"] <- "leftcenslognorm"
  meth["MeFOSAA"] <- "leftcenslognorm"
  if (anyNA(imp$DMDEDUC2)) meth["DMDEDUC2"] <- "polr"
  if (anyNA(imp$INDFMPIR)) meth["INDFMPIR"] <- "pmm"
  pred <- mice::make.predictorMatrix(imp)
  lod <- c(
    PFDeA = unname(lods[["PFDeA"]]),
    PFUA = unname(lods[["PFUA"]]),
    MeFOSAA = unname(lods[["MeFOSAA"]]),
    RIDAGEYR = NA_real_,
    RIAGENDR = NA_real_,
    RIDRETH3 = NA_real_,
    DMDEDUC2 = NA_real_,
    INDFMPIR = NA_real_,
    DMDHHSIZ = NA_real_,
    BMXBMI = NA_real_,
    wt = NA_real_
  )
  fit <- mice::mice(
    imp,
    m = m_imp,
    maxit = maxit,
    method = meth,
    predictorMatrix = pred,
    lod = lod,
    seed = seed,
    printFlag = FALSE
  )
  completed <- vector("list", m_imp)
  for (i in seq_len(m_imp)) {
    comp <- mice::complete(fit, i)
    filled <- dat0
    for (nm in names(compounds)) {
      conc <- compounds[[nm]]["conc"]
      flag <- compounds[[nm]]["flag"]
      x <- dat0[[conc]]
      below <- dat0[[flag]] == 1
      x[below] <- comp[[nm]][below]
      x <- clip_fun(x, dat0[[flag]], lods[[nm]])
      detected <- dat0[[conc]][dat0[[flag]] == 0]
      if (any(x[below] >= min(detected, na.rm = TRUE))) {
        stop("Imputed ", nm, " reached or exceeded a detected value.")
      }
      if (any(x[below] >= lods[[nm]])) {
        stop("Imputed ", nm, " reached or exceeded the LOD.")
      }
      filled[[conc]] <- x
    }
    completed[[i]] <- filled
  }
  completed
}

compounds <- list(
  PFDeA = c(conc = "LBXPFDE", flag = "LBDPFDEL"),
  PFUA = c(conc = "LBXPFUA", flag = "LBDPFUAL"),
  MeFOSAA = c(conc = "LBXMPAH", flag = "LBDMPAHL")
)

score_labels <- c(
  collapsed = "Collapsed",
  rank_tiebreak = "Rank tie-break",
  mi_mice = "Truncated MICE"
)

rows <- list()
bin_rows <- list()

for (cy in primary_cycles) {
  pfas <- read_xpt_df(file.path(raw_dir, paste0(cy$file, ".xpt")))
  pfas$SEQN <- num(pfas$SEQN)
  pfas$wt <- num(pfas[[cy$weight]])
  keep_pfas <- c("SEQN", "wt", unlist(compounds, use.names = FALSE))
  dat0 <- merge(
    pfas[, keep_pfas],
    read_outcome(cy$demo, cy$bmx, raw_dir, read_xpt_df, num),
    by = "SEQN",
    all.x = FALSE
  )
  dat0 <- dat0[
    is.finite(dat0$wt) & dat0$wt > 0 &
      is.finite(dat0$BMXBMI) &
      is.finite(dat0$RIDAGEYR) & dat0$RIDAGEYR >= 20 &
      is.finite(dat0$RIAGENDR) &
      is.finite(dat0$SDMVPSU) & is.finite(dat0$SDMVSTRA),
  ]
  for (nm in names(compounds)) {
    dat0[[compounds[[nm]]["conc"]]] <- num(dat0[[compounds[[nm]]["conc"]]])
    dat0[[compounds[[nm]]["flag"]]] <- num(dat0[[compounds[[nm]]["flag"]]])
  }
  ok <- Reduce(`&`, lapply(compounds, function(v) {
    is.finite(dat0[[v["conc"]]]) & is.finite(dat0[[v["flag"]]])
  }))
  dat0 <- dat0[ok, ]

  lods <- vapply(names(compounds), function(nm) {
    compound_lod(
      dat0[[compounds[[nm]]["conc"]]],
      dat0[[compounds[[nm]]["flag"]]]
    )
  }, numeric(1))

  dat_c <- dat0
  for (nm in names(compounds)) {
    sc <- qgcomp_style_score(dat_c[[compounds[[nm]]["conc"]]], q = q_bins)
    dat_c[[paste0("q_", nm)]] <- sc
    bin_rows[[length(bin_rows) + 1]] <- data.frame(
      cycle = cy$cycle, method = "collapsed", compound = nm,
      n_bins = n_bins(sc), stringsAsFactors = FALSE
    )
  }
  dat_c$mix <- dat_c$q_PFDeA + dat_c$q_PFUA + dat_c$q_MeFOSAA
  fit_c <- fit_contrast(dat_c, "mix")

  dat_r <- dat0
  for (nm in names(compounds)) {
    sc <- rank_tiebreak_score(
      dat_r[[compounds[[nm]]["conc"]]],
      dat_r[[compounds[[nm]]["flag"]]],
      q = q_bins
    )
    dat_r[[paste0("q_", nm)]] <- sc
    bin_rows[[length(bin_rows) + 1]] <- data.frame(
      cycle = cy$cycle, method = "rank_tiebreak", compound = nm,
      n_bins = n_bins(sc), stringsAsFactors = FALSE
    )
  }
  dat_r$mix <- dat_r$q_PFDeA + dat_r$q_PFUA + dat_r$q_MeFOSAA
  fit_r <- fit_contrast(dat_r, "mix")

  mi_sets <- preserve_rng(impute_secondary_mice(
    dat0, compounds, lods, mice_m, mice_maxit, mice_seed, clip_below_lod
  ))
  mi_fits <- vector("list", mice_m)
  mi_bins <- matrix(
    NA_integer_,
    nrow = mice_m,
    ncol = 3,
    dimnames = list(NULL, names(compounds))
  )
  mi_mix_levels <- integer(mice_m)
  for (i in seq_len(mice_m)) {
    dat_i <- mi_sets[[i]]
    for (nm in names(compounds)) {
      sc <- qgcomp_style_score(dat_i[[compounds[[nm]]["conc"]]], q = q_bins)
      dat_i[[paste0("q_", nm)]] <- sc
      mi_bins[i, nm] <- n_bins(sc)
    }
    dat_i$mix <- dat_i$q_PFDeA + dat_i$q_PFUA + dat_i$q_MeFOSAA
    mi_mix_levels[i] <- length(unique(dat_i$mix))
    mi_fits[[i]] <- fit_contrast(dat_i, "mix")$fit
  }
  pooled <- mitools::MIcombine(mi_fits)
  beta_mi <- unname(pooled$coefficients["mix"])
  se_mi <- sqrt(pooled$variance["mix", "mix"])
  df_mi <- pooled$df["mix"]
  ci_mi <- beta_mi + c(-1, 1) * stats::qt(0.975, df = df_mi) * se_mi
  p_mi <- 2 * stats::pt(-abs(beta_mi / se_mi), df = df_mi)

  for (nm in names(compounds)) {
    bin_rows[[length(bin_rows) + 1]] <- data.frame(
      cycle = cy$cycle, method = "mi_mice", compound = nm,
      n_bins = as.integer(round(mean(mi_bins[, nm]))),
      stringsAsFactors = FALSE
    )
  }

  add_row <- function(method, fit, extra_levels = NA_integer_) {
    levels <- if (is.na(extra_levels)) fit$mix_levels else extra_levels
    data.frame(
      cycle = cy$cycle,
      file = cy$file,
      method = method,
      score = unname(score_labels[[method]]),
      n = fit$n,
      mix_levels = levels,
      mix_min = fit$mix_min,
      mix_max = fit$mix_max,
      beta = fit$beta,
      se = fit$se,
      ci_low = fit$ci_low,
      ci_high = fit$ci_high,
      p = fit$p,
      full_range = fit$beta * (levels - 1),
      beta_display = round(fit$beta, 2),
      full_range_display = round(fit$beta, 2) * (levels - 1),
      stringsAsFactors = FALSE
    )
  }

  rows[[length(rows) + 1]] <- add_row("collapsed", fit_c)
  rows[[length(rows) + 1]] <- add_row("rank_tiebreak", fit_r)
  mi_levels <- as.integer(round(mean(mi_mix_levels)))
  rows[[length(rows) + 1]] <- data.frame(
    cycle = cy$cycle,
    file = cy$file,
    method = "mi_mice",
    score = unname(score_labels[["mi_mice"]]),
    n = fit_c$n,
    mix_levels = mi_levels,
    mix_min = NA_real_,
    mix_max = NA_real_,
    beta = beta_mi,
    se = se_mi,
    ci_low = ci_mi[1],
    ci_high = ci_mi[2],
    p = p_mi,
    full_range = beta_mi * (mi_levels - 1),
    beta_display = round(beta_mi, 2),
    full_range_display = round(beta_mi, 2) * (mi_levels - 1),
    stringsAsFactors = FALSE
  )
}

table1b <- do.call(rbind, rows)
bins <- do.call(rbind, bin_rows)
write.csv(
  table1b,
  file.path(output_dir, "table1b_bmi.csv"),
  row.names = FALSE
)
write.csv(
  bins,
  file.path(output_dir, "table1b_score_bins.csv"),
  row.names = FALSE
)
print_cols <- c(
  "cycle", "score", "n", "mix_levels", "beta",
  "ci_low", "ci_high", "full_range"
)
print(table1b[, print_cols], row.names = FALSE, digits = 4)
message("Wrote ", file.path(output_dir, "table1b_bmi.csv"))
