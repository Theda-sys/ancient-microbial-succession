# =============================================================================
# 02_revision_q22_coverage.R
#
# PURPOSE
#   why did Cyanobium and Chlorobium assemble poorly?
#   Too few reads, reads spread too sparsely, strain heterogeneity, or genome
#   characteristics (GC, repeats)?
#
#   This script separates the first two, which is the part the data can
#   actually decide. Under uniform (Poisson) coverage at mean depth d, the
#   expected fraction of the genome covered is 1 - exp(-d). Comparing the
#   observed breadth to that expectation says whether reads are spread evenly
#   (ratio near 1, so the limit is simply too few reads) or clumped into part
#   of the genome (ratio well below 1, so the limit is uneven distribution).
#
# REQUIRES
#   Supplementary_Table_S10.csv
#   (header is on row 3; the first two rows are the title block)
#
# DOES NOT TEST
#   GC content, repeat content, or strain heterogeneity. Those need the BAMs
#   and the reference genomes, neither of which is in this workspace.
# =============================================================================

suppressPackageStartupMessages({ library(tidyverse) })

# =============================================================================
# 0. EDIT HERE
# =============================================================================
s10_path   <- "Supplementary_Table_S10.csv"
out_tab    <- "revision_analyses"
out_fig    <- file.path(out_tab, "figures")

focal      <- c("Chlorobium", "Cyanobium", "Synechococcus",
                "Aeromonas", "Sulfuriferula")   # the five coverage-passing genera
min_depth  <- 0.05   # below this, breadth is too small for the ratio to mean much
clump_cut  <- 0.70   # observed/expected below this = clumped, above = even

cat("=== settings as used ===\n")
cat("  focal genera:", paste(focal, collapse = ", "), "\n")
cat("  min_depth   :", min_depth, "   clump_cut:", clump_cut, "\n\n")

# =============================================================================
# 1. Load
# =============================================================================
s10 <- read.csv(s10_path, skip = 2, check.names = FALSE) %>% as_tibble()
need <- c("genus","species","sample","EnvironmentCombined","Site_clean",
          "Ref_Length","Bases_Covered","mean_depth","breadth")
if (!all(need %in% names(s10))) stop("S10 is missing: ",
  paste(setdiff(need, names(s10)), collapse = ", "))

cov <- s10 %>%
  filter(!is.na(mean_depth), !is.na(breadth), mean_depth >= min_depth) %>%
  mutate(
    exp_breadth = 1 - exp(-mean_depth),          # Poisson expectation
    ratio       = breadth / exp_breadth,         # 1 = even, <1 = clumped
    evenness    = if_else(ratio < clump_cut, "clumped", "even or better")
  )
cat("rows with usable coverage (mean_depth >=", min_depth, "):", nrow(cov), "\n")
cat("genome-depth range:", sprintf("%.3f - %.3f\n", min(cov$mean_depth), max(cov$mean_depth)))

# =============================================================================
# 2. Focal genera
# =============================================================================
foc <- cov %>% filter(genus %in% focal)

cat("\n=== per-genus summary ===\n")
g <- foc %>% group_by(genus) %>%
  summarise(n_obs       = n(),
            med_depth   = median(mean_depth),
            med_breadth = median(breadth),
            med_exp     = median(exp_breadth),
            med_ratio   = median(ratio),
            pct_clumped = round(100 * mean(ratio < clump_cut), 1),
            .groups = "drop") %>% arrange(med_ratio)
print(as.data.frame(g), digits = 3)

cat("\n=== the two taxa named in R1 #22, per species ===\n")
sp <- foc %>% filter(genus %in% c("Chlorobium","Cyanobium","Synechococcus")) %>%
  group_by(genus, species) %>%
  summarise(n_obs = n(), med_depth = median(mean_depth),
            med_breadth = median(breadth), med_exp = median(exp_breadth),
            med_ratio = median(ratio), .groups = "drop") %>%
  arrange(genus, desc(n_obs))
print(as.data.frame(sp), digits = 3)

# =============================================================================
# 3. Context - how do the focal taxa compare with everything else?
# =============================================================================
cat("\n=== all genera with >= 10 observations, ranked by evenness ===\n")
allg <- cov %>% group_by(genus) %>% filter(n() >= 10) %>%
  summarise(n_obs = n(), med_depth = median(mean_depth),
            med_ratio = median(ratio), .groups = "drop") %>%
  arrange(med_ratio) %>%
  mutate(focal = genus %in% focal)
print(as.data.frame(head(allg, 12)), digits = 3)
cat("  ...\n")
print(as.data.frame(tail(allg, 6)), digits = 3)
cat(sprintf("\n  median ratio across all %d genera: %.2f\n",
            nrow(allg), median(allg$med_ratio)))

# =============================================================================
# 4. Plot
# =============================================================================
theme_cov <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")

p <- ggplot(cov, aes(mean_depth, breadth)) +
  geom_point(colour = "grey80", size = 0.7) +
  geom_point(data = foc, aes(colour = genus), size = 1.8) +
  stat_function(fun = function(x) 1 - exp(-x), colour = "black",
                linewidth = 0.5, linetype = 2) +
  scale_x_log10() +
  labs(x = "Mean coverage depth (log10)", y = "Genome breadth (fraction)",
       colour = NULL,
       title = "Dashed line = Poisson expectation for even coverage",
       subtitle = "Points on the line are depth-limited; points below are clumped") +
  theme_cov
ggsave(file.path(out_fig, "pQ22_breadth_vs_depth.svg"), p, width = 6.5, height = 4.5)
ggsave(file.path(out_fig, "pQ22_breadth_vs_depth.png"), p, width = 6.5, height = 4.5, dpi = 300)
cat("\n  wrote: pQ22_breadth_vs_depth.{svg,png}\n")

# =============================================================================
# 5. Records
# =============================================================================
write_tsv(foc,  file.path(out_tab, "DIAG_q22_focal_coverage_as_used.tsv"))
write_tsv(g,    file.path(out_tab, "DIAG_q22_genus_summary_as_used.tsv"))
write_tsv(sp,   file.path(out_tab, "DIAG_q22_species_summary_as_used.tsv"))
write_tsv(allg, file.path(out_tab, "DIAG_q22_all_genera_as_used.tsv"))
cat("  wrote 4 tables to", out_tab, "\n")


# =============================================================================
# 6. Polished coverage figure
# =============================================================================

cov_font <- "sans"  # Change to a font installed on the machine exporting the plot

theme_cov_12 <- function(font_family = "sans") {
  ggplot2::theme_bw(base_size = 12, base_family = font_family) +
    ggplot2::theme(
      axis.text = ggplot2::element_text(size = 12, colour = "black"),
      axis.title = ggplot2::element_text(size = 12),
      plot.title = ggplot2::element_text(size = 12, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 12),
      plot.caption = ggplot2::element_text(size = 12),
      legend.text = ggplot2::element_text(size = 12, face = "italic"),
      legend.title = ggplot2::element_text(size = 12),
      strip.text = ggplot2::element_text(size = 12),
      panel.border = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(
        colour = "grey90", linewidth = 0.3
      ),
      axis.line = ggplot2::element_line(colour = "grey35", linewidth = 0.3),
      legend.position = "bottom"
    )
}

cov_genus_colours <- c(
  Aeromonas      = "#343744",
  Chlorobium     = "#D44564",
  Cyanobium      = "#EC6A5C",
  Sulfuriferula  = "#DFAC5A",
  Synechococcus  = "#E98F76"
)

p_cov_12 <- p_cov_12 +
  ggplot2::scale_colour_manual(values = cov_genus_colours)

p_cov_12 <- p +
  theme_cov_12(cov_font) +
  ggplot2::labs(
    title = "Observed genome breadth versus Poisson expectation",
    subtitle = NULL,
    x = "Mean coverage depth (log scale)",
    y = "Genome breadth (fraction)"
  ) +
  ggplot2::guides(
    colour = ggplot2::guide_legend(nrow = 2, byrow = TRUE)
  )
p_cov_12 <- p_cov_12 +
  ggplot2::scale_colour_manual(values = cov_genus_colours)

dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

ggplot2::ggsave(
  filename = file.path(out_fig, "pQ22_breadth_vs_depth_12pt.svg"),
  plot = p_cov_12, device = "svg",
  width = 5, height = 4.5, units = "in"
)

ggplot2::ggsave(
  filename = file.path(out_fig, "pQ22_breadth_vs_depth_12pt.png"),
  plot = p_cov_12, device = "png",
  width = 5, height = 4.5, units = "in", dpi = 900,
)

print(p_cov_12)


# =============================================================================
# 6. Polished coverage figure (styling only; data, filters and tests unchanged)
#    Requires: ggplot2, dplyr (via tidyverse, loaded above); objects cov, foc
# =============================================================================

cov_font  <- "sans"   # set to a font installed on the exporting machine
# [NEEDS CONFIRMATION: font on Mac AND on Slurm/Linux]
txt_pt    <- 12
fig_w_in  <- 5.5      # width widened from 5 in for 2-row legend; adjust to journal column
fig_h_in  <- 4.5
png_dpi   <- 600      # 900 is rarely needed for this figure; change if journal requires

theme_cov_12 <- function(font_family = "sans", pt = 12) {
  theme_classic(base_size = pt, base_family = font_family) +
    theme(
      text               = element_text(size = pt, family = font_family),
      axis.text          = element_text(size = pt, colour = "black"),
      axis.title         = element_text(size = pt),
      legend.text        = element_text(size = pt, face = "italic"),  # genus names
      legend.title       = element_blank(),
      strip.text         = element_text(size = pt),
      panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      axis.line          = element_line(colour = "grey35", linewidth = 0.4),
      legend.position    = "bottom",
      legend.key.height  = unit(0.4, "cm")
    )
}

cov_genus_colours <- c(
  Aeromonas     = "#343744",
  Chlorobium    = "#D44564",
  Cyanobium     = "#EC6A5C",
  Sulfuriferula = "#DFAC5A",
  Synechococcus = "#E98F76"
)
cov_genus_shapes <- c(          # redundant cue so colour is not the only distinction
  Aeromonas = 16, Chlorobium = 17, Cyanobium = 15,
  Sulfuriferula = 18, Synechococcus = 3
)

foc_plot <- foc %>% mutate(genus = factor(genus, levels = names(cov_genus_colours)))

p_cov_12 <- ggplot(cov, aes(mean_depth, breadth)) +
  geom_point(colour = "grey80", size = 0.9) +
  geom_point(data = foc_plot, aes(colour = genus, shape = genus), size = 2.2) +
  stat_function(fun = function(x) 1 - exp(-x), colour = "black",
                linewidth = 0.5, linetype = 2) +
  scale_x_log10() +
  scale_colour_manual(values = cov_genus_colours) +
  scale_shape_manual(values = cov_genus_shapes) +
  labs(x = "Mean coverage depth (log scale)",
       y = "Genome breadth (fraction)") +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE),
         shape  = guide_legend(nrow = 2, byrow = TRUE)) +
  theme_cov_12(cov_font, txt_pt)

# Proposed caption: Observed genome breadth versus mean coverage depth per
# genome. Dashed line = expected breadth under uniform (Poisson) coverage,
# 1 - exp(-depth); points on the line are depth-limited, points below are
# clumped. Grey = all other genera; coloured = focal genera.

dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

ggsave(file.path(out_fig, "pQ22_breadth_vs_depth_12pt.svg"), p_cov_12,
       device = "svg", width = fig_w_in, height = fig_h_in, units = "in")
ggsave(file.path(out_fig, "pQ22_breadth_vs_depth_12pt.png"), p_cov_12,
       device = "png", width = fig_w_in, height = fig_h_in, units = "in", dpi = png_dpi)

print(p_cov_12)
