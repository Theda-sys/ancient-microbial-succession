# =============================================================================
# HEATMAP: per-genus z-scores across Transient samples (pE)
# =============================================================================
suppressPackageStartupMessages(library(tidyverse))

## ---- 0. Config -------------------------------------------------------------
heatE_font   <- "Arial"      # [NEEDS CONFIRMATION: font on Mac AND Slurm/Linux]
txt_pt       <- 12
z_clamp_abs  <- 3
heatE_w_in   <- 9
heatE_h_in   <- 3.5           # [NEEDS CONFIRMATION: rows = nlevels(heat_E$taxon_f); adjust height]
out_fig_dir  <- "~/Documents"
heatE_stem   <- "Heatmap14"

## ---- 1. Row order, direction groups, depth labels --------------------------
tax_levels <- levels(heat_E$taxon_f)
stopifnot(n_decr >= 0, n_decr <= length(tax_levels))

grp_levels <- c("Decreases with depth", "Increases with depth")
grp_lab    <- c("Decreases with depth" = "\u2193 decreases\nwith depth",
                "Increases with depth" = "\u2191 increases\nwith depth")

heat_E2 <- heat_E %>%
  mutate(row_id      = match(as.character(taxon_f), tax_levels),
         trend_group = factor(ifelse(row_id <= n_decr, grp_levels[1], grp_levels[2]),
                              levels = grp_levels))
stopifnot(!anyNA(heat_E2$row_id))

depth_lookup <- heat_E2 %>%
  distinct(sample_f, depth_mid_cm) %>%
  mutate(depth_lab = sprintf("%.0f", depth_mid_cm))

## ---- 2. Plot ---------------------------------------------------------------
pE <- ggplot(heat_E2, aes(x = sample_f, y = row_id, fill = z_clamp)) +
  geom_tile(colour = "grey60", linewidth = 0.15) +
  facet_grid(trend_group ~ Site_clean, scales = "free", space = "free",
             switch = "y", labeller = labeller(trend_group = grp_lab)) +
  scale_y_reverse(breaks = seq_along(tax_levels), labels = tax_levels,
                  expand = c(0, 0)) +                       # first level at the top
  scale_x_discrete(
    breaks = function(x) x[c(1, length(x))],                # first and last sample per site
    labels = function(b) depth_lookup$depth_lab[match(b, depth_lookup$sample_f)],
    expand = c(0, 0)) +
  scale_fill_gradient2(
    name     = "Per-genus z-score\n(across Transient samples)",
    low = "#075A3A", mid = "white", high = "#431C53", midpoint = 0,
    limits   = c(-z_clamp_abs, z_clamp_abs), oob = scales::squish,
    breaks   = c(-z_clamp_abs, 0, z_clamp_abs),
    labels   = c("\u2264 \u22123\n(low for genus)", "0\n(genus mean)",
                 "\u2265 +3\n(high for genus)"),
    guide    = guide_colorbar(title.position = "top", title.hjust = 0.5,
                              barheight = unit(3.6, "cm"), barwidth = unit(0.35, "cm"),
                              ticks.colour = "grey40", frame.colour = "grey70",
                              frame.linewidth = 0.3)) +
  labs(x = "Sediment depth (cm), shallow \u2192 deep within site", y = NULL) +
  theme_fig1 +
  theme(
    text              = element_text(size = txt_pt, family = heatE_font),
    axis.text.x       = element_text(size = txt_pt, colour = "black", angle = 0, hjust = 0.5),
    axis.text.y       = element_text(size = txt_pt, colour = "black", face = "italic"),
    axis.title        = element_text(size = txt_pt),
    strip.text.x      = element_text(size = txt_pt),
    strip.text.y.left = element_text(size = txt_pt, angle = 0, hjust = 1, lineheight = 0.9),
    strip.background  = element_blank(),
    strip.placement   = "outside",
    panel.border      = element_rect(colour = "grey70", fill = NA, linewidth = 0.4),
    panel.spacing.x   = unit(2, "pt"),
    panel.spacing.y   = unit(6, "pt"),
    legend.position   = "right",
    legend.title      = element_text(size = txt_pt, lineheight = 1.0),
    legend.text       = element_text(size = txt_pt, lineheight = 0.9),
    plot.margin       = margin(t = 2, r = 4, b = 2, l = 2)
  )

## ---- 3. Export -------------------------------------------------------------
dir.create(out_fig_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(out_fig_dir, paste0(heatE_stem, ".svg")), pE, device = "svg",
       width = heatE_w_in, height = heatE_h_in, units = "in")
ggsave(file.path(out_fig_dir, paste0(heatE_stem, ".png")), pE, device = "png",
       width = heatE_w_in, height = heatE_h_in, units = "in", dpi = 400, bg = "white")
print(pE)




# =============================================================================
# 5. Plot (LOO stability): styling only, no analytical changes
# Requires: tidyverse; objects loo_long (taxon, Site_clean, loo_rho),
#   loo_plot_df (taxon, Site_clean, full_rho, stability), y_div, theme_fig1,
#   save_panel(), robust_tag
# =============================================================================
txt_pt     <- 12
loo_font   <- "Arial"       # [NEEDS CONFIRMATION: font on Mac AND Slurm/Linux]
loo_w_in   <- 8.5          # was 5 in; 3 panels + 12 pt genus labels need more width
loo_h_in   <- 6.5          # [NEEDS CONFIRMATION: scale with number of genera]
underpowered_sites <- "J4" # [NEEDS CONFIRMATION: caption says J4, n = 5; or derive from n]

stab_cols <- c("Stable"            = "#7CC67E",
               "High LOO variance" = "#F8B849",
               "Sign unstable"     = "#FD4179")
stab_shapes <- c("Stable" = 21, "High LOO variance" = 22, "Sign unstable" = 23)

## Row order and direction groups. Assumes taxon is a factor with decreasing genera
## first, and y_div = n_decr + 0.5 (as in your hline). [NEEDS CONFIRMATION]
stopifnot(is.factor(loo_plot_df$taxon))
tax_levels <- levels(loo_plot_df$taxon)
y_div = n_decr + 0.5
n_decr_loo <- round(y_div - 0.5)
stopifnot(n_decr_loo >= 0, n_decr_loo <= length(tax_levels))

grp_levels <- c("Decreases with depth", "Increases with depth")
grp_lab    <- c("Decreases with depth" = "\u2193 decreases\nwith depth",
                "Increases with depth" = "\u2191 increases\nwith depth")
add_rows <- function(d) d %>%
  mutate(row_id      = match(as.character(taxon), tax_levels),
         trend_group = factor(ifelse(row_id <= n_decr_loo, grp_levels[1], grp_levels[2]),
                              levels = grp_levels))

loo_plot_df2 <- loo_plot_df %>% add_rows() %>%
  mutate(stability     = factor(stability, levels = names(stab_cols)),
         underpowered  = Site_clean %in% underpowered_sites)
loo_long2 <- loo_long %>% add_rows()
stopifnot(!anyNA(loo_plot_df2$row_id), !anyNA(loo_plot_df2$stability),
          !anyNA(loo_long2$row_id))

p_loo <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_point(data = loo_long2, aes(x = loo_rho, y = row_id),
             position = position_jitter(height = 0.2, width = 0, seed = 1),
             size = 1.1, shape = 16, colour = "grey45", alpha = 0.6) +
  geom_point(data = loo_plot_df2,
             aes(x = full_rho, y = row_id, fill = stability,
                 shape = stability, alpha = underpowered),
             size = 3, colour = "black", stroke = 0.4) +
  facet_grid(trend_group ~ Site_clean, scales = "free_y", space = "free_y",
             switch = "y", labeller = labeller(trend_group = grp_lab)) +
  scale_fill_manual(values = stab_cols, name = "LOO stability", drop = FALSE) +
  scale_shape_manual(values = stab_shapes, name = "LOO stability", drop = FALSE) +
  scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = 0.55), guide = "none") +
  scale_y_reverse(breaks = seq_along(tax_levels), labels = tax_levels,
                  expand = expansion(add = 0.6)) +
  scale_x_continuous(limits = c(-1.05, 1.05),
                     breaks = c(-1, -0.5, 0, 0.5, 1),
                     labels = c("\u22121", "\u22120.5", "0", "0.5", "1"),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Spearman \u03C1 (depth vs relative abundance)", y = NULL) +
  guides(fill  = guide_legend(override.aes = list(size = 3, alpha = 1)),
         shape = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme_fig1 +
  theme(
    text               = element_text(size = txt_pt, family = loo_font),
    axis.text.x        = element_text(size = txt_pt, colour = "black"),
    axis.text.y        = element_text(size = txt_pt, colour = "black", face = "italic"),
    axis.title         = element_text(size = txt_pt),
    strip.text.x       = element_text(size = txt_pt),
    strip.text.y.left  = element_text(size = txt_pt, angle = 0, hjust = 1, lineheight = 0.9),
    strip.background   = element_blank(),
    strip.placement    = "outside",
    panel.border       = element_rect(colour = "grey70", fill = NA, linewidth = 0.4),
    panel.spacing.x    = unit(4, "pt"),
    panel.spacing.y    = unit(6, "pt"),
    panel.grid.major.y = element_line(colour = "grey95", linewidth = 0.3),
    panel.grid.minor   = element_blank(),
    legend.position    = "bottom",
    legend.title       = element_text(size = txt_pt),
    legend.text        = element_text(size = txt_pt)
  )

# =============================================================================
# 6. Export
# =============================================================================
save_panel(p_loo, paste0("FigE_LOO_stability_", robust_tag), w = loo_w_in, h = loo_h_in)
print(p_loo)


# =============================================================================
# 5. Plot (LOO stability): styling only, no analytical changes
# Requires: tidyverse; objects loo_long (taxon, Site_clean, loo_rho),
#   loo_plot_df (taxon, Site_clean, full_rho, stability), y_div, theme_fig1,
#   save_panel(), robust_tag
# =============================================================================
txt_pt     <- 12
loo_font   <- "Arial"       # [NEEDS CONFIRMATION: font on Mac AND Slurm/Linux]
loo_w_in   <- 8.5          # was 5 in; 3 panels + 12 pt genus labels need more width
loo_h_in   <- 6.5          # [NEEDS CONFIRMATION: scale with number of genera]
underpowered_sites <- "J4" # [NEEDS CONFIRMATION: caption says J4, n = 5; or derive from n]

stab_cols <- c("Stable"            = "#7CC67E",
               "High LOO variance" = "#F8B849",
               "Sign unstable"     = "#FD4179")
stab_shapes <- c("Stable" = 18, "High LOO variance" = 15, "Sign unstable" = 17)

## Row order and direction groups. Assumes taxon is a factor with decreasing genera
## first, and y_div = n_decr + 0.5 (as in your hline). [NEEDS CONFIRMATION]
stopifnot(is.factor(loo_plot_df$taxon))
tax_levels <- levels(loo_plot_df$taxon)
n_decr_loo <- round(y_div - 0.5)
stopifnot(n_decr_loo >= 0, n_decr_loo <= length(tax_levels))

grp_levels <- c("Decreases with depth", "Increases with depth")
grp_lab    <- c("Decreases with depth" = "\u2193 decreases\nwith depth",
                "Increases with depth" = "\u2191 increases\nwith depth")
add_rows <- function(d) d %>%
  mutate(row_id      = match(as.character(taxon), tax_levels),
         trend_group = factor(ifelse(row_id <= n_decr_loo, grp_levels[1], grp_levels[2]),
                              levels = grp_levels))

loo_plot_df2 <- loo_plot_df %>% add_rows() %>%
  mutate(stability     = factor(stability, levels = names(stab_cols)),
         underpowered  = Site_clean %in% underpowered_sites)
loo_long2 <- loo_long %>% add_rows()
stopifnot(!anyNA(loo_plot_df2$row_id), !anyNA(loo_plot_df2$stability),
          !anyNA(loo_long2$row_id))

p_loo <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_point(data = loo_plot_df2,
             aes(x = full_rho, y = row_id, fill = stability,
                 shape = stability, alpha = underpowered),
             size = 2.4, colour = "black", stroke = 0.4) +
  geom_point(data = loo_long2, aes(x = loo_rho, y = row_id),
             position = position_jitter(height = 0.2, width = 0, seed = 1),
             size = 1, shape = 21, fill = "grey95", alpha = 0.2) +
  facet_grid(trend_group ~ Site_clean, scales = "free_y", space = "free_y",
             switch = "y", labeller = labeller(trend_group = grp_lab)) +
  scale_fill_manual(values = stab_cols, name = "LOO stability", drop = FALSE) +
  scale_shape_manual(values = stab_shapes, name = "LOO stability", drop = FALSE) +
  scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = 0.55), guide = "none") +
  scale_y_reverse(breaks = seq_along(tax_levels), labels = tax_levels,
                  expand = expansion(add = 0.6)) +
  scale_x_continuous(limits = c(-1.05, 1.05),
                     breaks = c(-1, -0.5, 0, 0.5, 1),
                     labels = c("\u22121", "\u22120.5", "0", "0.5", "1"),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Spearman \u03C1 (depth vs relative abundance)", y = NULL) +
  guides(fill  = guide_legend(override.aes = list(size = 3, alpha = 1)),
         shape = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme_fig1 +
  theme(
    text               = element_text(size = txt_pt, family = loo_font),
    axis.text.x        = element_text(size = txt_pt, colour = "black"),
    axis.text.y        = element_text(size = txt_pt, colour = "black", face = "italic"),
    axis.title         = element_text(size = txt_pt),
    strip.text.x       = element_text(size = txt_pt),
    strip.text.y.left  = element_text(size = txt_pt, angle = 0, hjust = 1, lineheight = 0.9),
    strip.background   = element_blank(),
    strip.placement    = "outside",
    panel.border       = element_rect(colour = "grey70", fill = NA, linewidth = 0.4),
    panel.spacing.x    = unit(4, "pt"),
    panel.spacing.y    = unit(6, "pt"),
    panel.grid.major.y = element_line(colour = "grey95", linewidth = 0.3),
    panel.grid.minor   = element_blank(),
    legend.position    = "bottom",
    legend.title       = element_text(size = txt_pt),
    legend.text        = element_text(size = txt_pt)
  )

# =============================================================================
# 6. Export
# =============================================================================
out_fig <- "~/Documents"

save_panel(p_loo, paste0("FigE_LOO_stability_", robust_tag), w = 7, h = 4)
print(p_loo)
