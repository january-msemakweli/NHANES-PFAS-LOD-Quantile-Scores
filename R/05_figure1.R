# Figure 1. Reads Table 1A and Table 1B outputs only.

if (!exists("repo_root")) {
  if (file.exists(file.path("R", "00_paths.R"))) {
    source(file.path("R", "00_paths.R"))
  } else {
    source("00_paths.R")
  }
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

journal_font <- "Times New Roman"
ink <- "#2B2B2B"
steel <- "#2F5570"
steel_edge <- "#1C3548"
teal <- "#2F7A78"
teal_edge <- "#1B4F4E"
teal_open <- "#4F9694"
threshold_red <- "#9B2C2C"
collapse_band <- "#F6EBE3"
cool_blue <- "#2C5F8A"
mid_sand <- "#C4A46A"
warm_rust <- "#B5522A"

table1a <- read.csv(
  file.path(output_dir, "table1a_identification.csv"),
  stringsAsFactors = FALSE
)
table1b <- read.csv(
  file.path(output_dir, "table1b_bmi.csv"),
  stringsAsFactors = FALSE
)

cycle_levels <- c("2015-2016", "2017-2018", "2021-2023")
compound_levels <- c(
  "Total PFOA", "Total PFOS", "PFHxS", "PFNA",
  "PFDeA", "PFUA", "Me-PFOSA-AcOH"
)

panel_a <- table1a
panel_a$cycle <- factor(panel_a$cycle, levels = cycle_levels)
panel_a$compound_label <- factor(panel_a$compound, levels = rev(compound_levels))
panel_a$bin_label <- as.character(panel_a$bins)
panel_a$label_x <- ifelse(
  panel_a$share_below < 0.08,
  0.112,
  pmin(panel_a$share_below + 0.032, 0.86)
)
stopifnot(nrow(panel_a) == 21L)

method_levels <- c("collapsed", "rank_tiebreak", "mi_mice")
panel_b <- table1b
panel_b$cycle <- factor(panel_b$cycle, levels = rev(cycle_levels))
panel_b$method <- factor(panel_b$method, levels = method_levels)
stopifnot(nrow(panel_b) == 9L)

theme_journal <- theme_classic(
  base_size = 9,
  base_family = journal_font
) +
  theme(
    plot.tag = element_text(
      face = "bold",
      size = 12,
      family = journal_font,
      color = ink
    ),
    plot.tag.position = c(0.00, 1.00),
    axis.title = element_text(size = 9, color = ink),
    axis.text = element_text(size = 8, color = ink),
    axis.line = element_line(color = ink, linewidth = 0.3),
    axis.ticks = element_line(color = ink, linewidth = 0.3),
    strip.background = element_blank(),
    strip.text = element_text(size = 8.5, color = ink),
    legend.position = "none",
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    panel.grid = element_blank(),
    plot.margin = margin(10, 8, 6, 10)
  )

p_a <- ggplot(panel_a, aes(x = share_below, y = compound_label)) +
  annotate(
    "rect",
    xmin = 0.25,
    xmax = 0.92,
    ymin = -Inf,
    ymax = Inf,
    fill = collapse_band,
    alpha = 0.85
  ) +
  geom_vline(
    xintercept = 0.25,
    linetype = "dashed",
    color = threshold_red,
    linewidth = 0.55
  ) +
  geom_segment(
    aes(
      x = 0,
      xend = share_below,
      y = compound_label,
      yend = compound_label,
      color = share_below
    ),
    linewidth = 0.55,
    lineend = "round"
  ) +
  geom_point(
    aes(fill = share_below),
    shape = 21,
    size = 2.7,
    color = "#3A2A24",
    stroke = 0.45
  ) +
  geom_text(
    aes(x = label_x, label = bin_label),
    color = ink,
    family = journal_font,
    size = 2.45,
    hjust = 0
  ) +
  facet_wrap(~cycle, nrow = 1) +
  scale_color_gradientn(
    colours = c(cool_blue, mid_sand, warm_rust),
    limits = c(0, 0.80)
  ) +
  scale_fill_gradientn(
    colours = c(cool_blue, mid_sand, warm_rust),
    limits = c(0, 0.80)
  ) +
  scale_x_continuous(
    breaks = c(0, 0.25, 0.50, 0.75),
    labels = c("0", "0.25", "0.50", "0.75"),
    limits = c(0, 0.92),
    expand = expansion(mult = c(0.01, 0.02))
  ) +
  labs(
    tag = "A",
    x = "Share below the LOD (proportion)",
    y = NULL
  ) +
  theme_journal +
  theme(
    panel.spacing.x = unit(0.8, "lines"),
    axis.text.y = element_text(size = 7.5)
  )

p_b <- ggplot(
  panel_b,
  aes(
    x = beta,
    y = cycle,
    fill = method,
    color = method,
    shape = method
  )
) +
  geom_vline(xintercept = 0, color = "#5A5A5A", linewidth = 0.3) +
  geom_linerange(
    aes(xmin = ci_low, xmax = ci_high),
    position = position_dodge(width = 0.58),
    linewidth = 0.5
  ) +
  geom_point(
    position = position_dodge(width = 0.58),
    size = 2.7,
    stroke = 0.55
  ) +
  scale_fill_manual(
    values = c(
      collapsed = steel,
      rank_tiebreak = teal,
      mi_mice = "white"
    )
  ) +
  scale_color_manual(
    values = c(
      collapsed = steel_edge,
      rank_tiebreak = teal_edge,
      mi_mice = teal_open
    )
  ) +
  scale_shape_manual(
    values = c(
      collapsed = 21,
      rank_tiebreak = 22,
      mi_mice = 22
    )
  ) +
  scale_x_continuous(
    limits = c(-2.75, 0.12),
    breaks = c(-2.5, -2.0, -1.5, -1.0, -0.5, 0)
  ) +
  labs(
    tag = "B",
    x = expression(BMI~difference~(kg/m^2)~per~plain("1-unit")~mixture~score),
    y = "NHANES cycle"
  ) +
  theme_journal

fig <- p_a / p_b +
  plot_layout(heights = c(1.25, 1)) &
  theme(plot.background = element_rect(fill = "white", color = NA))

png_path <- file.path(output_dir, "figure1_identification_bmi.png")
pdf_path <- file.path(output_dir, "figure1_identification_bmi.pdf")
tif_path <- file.path(output_dir, "figure1_identification_bmi.tif")

ggsave(png_path, fig, width = 7.0, height = 6.2, dpi = 600, bg = "white", device = ragg::agg_png)
ggsave(pdf_path, fig, width = 7.0, height = 6.2, bg = "white", device = cairo_pdf)
ggsave(
  tif_path, fig, width = 7.0, height = 6.2, dpi = 600, bg = "white",
  device = ragg::agg_tiff, compression = "lzw"
)

message("Wrote ", png_path)
message("Wrote ", pdf_path)
message("Wrote ", tif_path)
