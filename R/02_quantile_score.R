# Shared helpers for quantile scores, ranks, and NHANES file reads.

num <- function(x) suppressWarnings(as.numeric(as.character(x)))

read_xpt_df <- function(path) {
  if (!file.exists(path)) {
    stop("Missing CDC file: ", path, ". Run R/01_download_nhanes.R first.")
  }
  as.data.frame(haven::read_xpt(path))
}

qgcomp_style_score <- function(x, q = 4L) {
  x <- num(x)
  cuts <- unique(as.numeric(stats::quantile(
    x,
    probs = seq(0, 1, length.out = q + 1),
    na.rm = TRUE,
    type = 7
  )))
  if (length(cuts) < 2) {
    return(rep(1L, length(x)))
  }
  as.integer(cut(x, breaks = cuts, include.lowest = TRUE, right = TRUE))
}

n_bins <- function(score) length(unique(score[is.finite(score)]))

qgcomp_style_bins <- function(x, q = 4L) {
  x <- num(x)
  x <- x[is.finite(x)]
  if (length(x) == 0) {
    return(list(n_bins = NA_integer_, occupancy = NA_character_))
  }
  cuts <- unique(as.numeric(stats::quantile(
    x,
    probs = seq(0, 1, length.out = q + 1),
    na.rm = TRUE,
    type = 7
  )))
  if (length(cuts) < 2) {
    return(list(n_bins = 1L, occupancy = as.character(length(x))))
  }
  binned <- cut(x, breaks = cuts, include.lowest = TRUE, right = TRUE)
  occ <- as.integer(table(binned))
  list(n_bins = length(occ), occupancy = paste(occ, collapse = "/"))
}

compound_lod <- function(x, flag) {
  x <- num(x)
  flag <- num(flag)
  detected <- x[flag == 0 & is.finite(x) & x > 0]
  if (length(detected) < 1) {
    stop("Cannot determine compound-specific LOD: no detected values.")
  }
  min(detected)
}

clip_below_lod <- function(x, flag, lod) {
  x <- num(x)
  flag <- num(flag)
  below <- which(flag == 1 & is.finite(x))
  if (length(below) == 0) {
    return(x)
  }
  cap <- lod * (1 - 1e-8)
  x[below] <- pmin(pmax(x[below], .Machine$double.eps), cap)
  x
}

rank_tiebreak_score <- function(x, flag, q = 4L) {
  x <- num(x)
  flag <- num(flag)
  key <- x
  below <- which(flag == 1)
  if (length(below) > 0) {
    key[below] <- min(x[flag == 0], na.rm = TRUE) - 1 +
      rank(stats::runif(length(below)), ties.method = "first") /
        (length(below) + 1)
  }
  r <- rank(key, ties.method = "average", na.last = "keep")
  qtile <- ceiling(q * r / sum(is.finite(r)))
  qtile[qtile < 1] <- 1L
  qtile[qtile > q] <- q
  as.integer(qtile)
}

summarize_below_lod <- function(
    flag, conc, cycle, file, compound, panel, q = 4L) {
  flag <- num(flag)
  conc <- num(conc)
  ok <- !is.na(flag)
  n <- sum(ok)
  n_below <- sum(flag[ok] == 1)
  share <- if (n > 0) n_below / n else NA_real_
  bins <- qgcomp_style_bins(conc[ok], q = q)
  share_pct <- if (panel == "primary") {
    round(100 * share, 2)
  } else {
    round(100 * share, 1)
  }
  data.frame(
    cycle = cycle,
    file = file,
    panel = panel,
    compound = compound,
    n = n,
    n_below = n_below,
    share_below = share,
    share_pct = share_pct,
    bins = bins$n_bins,
    bin_occupancy = bins$occupancy,
    collapsed = !is.na(share) && share >= (1 / q),
    stringsAsFactors = FALSE
  )
}
