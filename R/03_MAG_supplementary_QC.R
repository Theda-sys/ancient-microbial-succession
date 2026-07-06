# ============================================================
# 04_MAG_supplementary_QC.R
# Supplementary figures S4–S8 for MAG authentication
# Companion to MAG_authentication_v2.R — run after STEPS 1–6
# Each panel saved as a separate PDF + SVG (no patchwork)
# ============================================================
suppressPackageStartupMessages({
  library(tidyverse)
  library(scales)
  library(ggrepel)
})

# ============================================================
# 0. Paths and shared aesthetics
# ============================================================
base_dir <- normalizePath("~/Documents/UiO/Stickelbacks/manuscript_final/MAGs/", mustWork = TRUE)
out_fig  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/figures" 
out_tab  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/tabels"
out_rds  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/dataframes"
my_tab   <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/my_tabels"
META_FILE  <- file.path(my_tab,"meta_clean.csv")
MAP_FILE   <- file.path(my_tab, "bin_name_mapping.tsv")
PD_COMBINED <- file.path(my_tab, "pydamage_all_contigs_combined.tsv")

env_order <- c("Marine", "Transient", "Freshwater")
cols_env  <- c(Marine = "#CD5C5C", Transient = "#71797E", Freshwater = "#4682B4")

# Shared theme — thin grey panel borders (grey70, 0.4px), no bold strips,
# no internal grid lines. Matches main-figure style.
theme_supp <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.border     = element_rect(colour = "black", linewidth = 0.4,
                                      fill = NA),
      panel.grid       = element_blank(),
      strip.background = element_rect(fill = "grey92", colour = NA),
      strip.text       = element_text(size = base_size - 1, face = "plain"),
      axis.ticks       = element_line(colour = "grey60", linewidth = 0.3),
      legend.position  = "right",
      legend.key.size  = unit(0.4, "cm"),
      legend.text      = element_text(size = base_size - 2),
      legend.title     = element_text(size = base_size - 1)
    )
}

save_supp <- function(plot, name, w, h) {
  ggsave(file.path(out_fig, paste0(name, ".png")),
         plot, width = w, height = h, dpi = 300)
  ggsave(file.path(out_fig, paste0(name, ".svg")),
         plot, width = w, height = h)
  message("Saved: ", name)
  invisible(NULL)
}

TABLES_DIR <- out_tab
SUPP_DIR   <- out_fig
ctot0_threshold <- 0.10

mark_fail <- function(x, failing) ifelse(x %in% failing,
                                         paste0(x, " \u2717"),
                                         as.character(x))

# ---- 1. Load everything from the snapshot (single source of truth) ----
snap        <- readRDS(file.path(out_rds, "MAG_authentication_snapshot.rds"))
mag_full    <- snap$mag_full
ancient_hq  <- snap$ancient_hq
# pd_filt     <- snap$pd_filt
pd_hc       <- snap$pd_hc
mag_ctot    <- snap$mag_ctot        # 26 candidate HC bins
hc_counts   <- snap$hc_counts
mag_ctot_hc <- read_csv(file.path(out_tab, "mag_ctot_hc.csv"),
                        show_col_types = FALSE)

if (is.null(ancient_hq))
  stop("ancient_hq missing from snapshot — regenerate snapshot in ",
       "MAG_authentication_v2.R before running this script.")

hc_bins    <- ancient_hq$bin        # 26 candidates
final_bins <- mag_ctot_hc$bin_first # 23 final
failing_bins <- mag_ctot_hc %>%
  filter(ctot0_mean < ctot0_threshold) %>%
  pull(bin_first)
failing_shorts <- mag_ctot_hc %>%
  filter(bin_first %in% failing_bins) %>%
  pull(short)

cat("HC bins (candidate):   ", length(hc_bins), "\n")
cat("Final HC bins:         ", length(final_bins), "\n")
cat("CtoT-0 failing bins:   ", length(failing_bins), "\n")

mag_ctot_all49 <- pd_filt %>%
  group_by(bin_first) %>%
  summarise(
    ctot0_mean   = weighted.mean(`CtoT-0`, nb_reads_aligned, na.rm = TRUE),
    ctot0_sd     = wsd(`CtoT-0`, nb_reads_aligned),
    ctot0_median = median(`CtoT-0`, na.rm = TRUE),
    n_contigs    = n_distinct(reference),
    .groups      = "drop"
  )
cat("mag_ctot_all49 bins:", nrow(mag_ctot_all49), "— expected 49\n")

mag_full$bin_first <- mag_full$bin
mag_status <- mag_full %>%
  left_join(mag_ctot_all49, by = "bin_first") %>%
  mutate(
    status = case_when(
      bin %in% final_bins   ~ "Final HC (n = 23)",
      bin %in% failing_bins ~ "CtoT-0 fail (n = 3)",
      TRUE                  ~ "Below MAG-level QC"
    ),
    status = factor(status, levels = c("Final HC (n = 23)",
                                       "CtoT-0 fail (n = 3)",
                                       "Below MAG-level QC"))
  )
stopifnot(nrow(mag_status) == 49)

# ---- S4A: SCG completeness vs weighted mean CtoT-0 (26 candidates) ----
hc_bins_df <- mag_status %>% filter(bin %in% hc_bins)
na_bins    <- hc_bins_df %>% filter(is.na(ctot0_mean.x))

pS4A <- ggplot(hc_bins_df,
               aes(x = SCG_completeness, y = ctot0_mean.x,
                   fill = EnvironmentCombined, shape = Site)) +
  geom_hline(yintercept = ctot0_threshold, linetype = "dashed",
             colour = "red3", linewidth = 0.4) +
  geom_vline(xintercept = 70, linetype = "dashed",
             colour = "grey50", linewidth = 0.4) +
  geom_rug(data = na_bins, aes(x = SCG_completeness),
           sides = "b", colour = "grey60", linewidth = 0.4,
           length = unit(0.03, "npc"), inherit.aes = FALSE) +
  geom_point(size = 3.2, alpha = 0.92, colour = "black", stroke = 0.5) +
  geom_point(data = filter(hc_bins_df, status == "CtoT-0 fail (n = 3)"),
             shape = 5, size = 5.0, colour = "red", stroke = 0.9,
             inherit.aes = FALSE,
             aes(x = SCG_completeness, y = ctot0_mean.x)) +
  annotate("text", x = 52, y = ctot0_threshold + 0.005,
           label = "CtoT-0 = 10% threshold", hjust = 0,
           size = 2.6, colour = "red3") +
  annotate("text", x = 52, y = 0.005,
           label = paste0("Grey rug = ", nrow(na_bins),
                          " bins with no qualifying contigs in PyDamage"),
           hjust = 0, size = 2.4, colour = "grey50") +
  scale_fill_manual(values = cols_env, drop = FALSE, name = "Environment",
                    na.value = "grey85",
                    guide = guide_legend(override.aes = list(shape = 21, colour = "black", size = 3), order = 1)) +
  scale_shape_manual(values = c(J1 = 21, J3 = 24, J4 = 22), name = "Site",
                     guide = guide_legend(override.aes = list(fill = "grey70", colour = "black", size = 3), order = 2)) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, NA),
                     expand = expansion(mult = c(0.02, 0.05))) +
  labs(x = "SCG completeness (%)", y = "Weighted mean CtoT-0 (5\u2032 terminal C\u2192T)") +
  theme_supp(12) +
  theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
        axis.title = element_text(size = 12))

save_supp(pS4A, "pS4A_completeness_vs_ctot0_all49", w = 4.5, h = 3.25)

# ---- S4B bars: damage_model_p vs CtoT-0 (26 candidates) ----
bars_long <- mag_ctot %>%
  left_join(ancient_hq %>% select(bin, mag_damage_p), by = c("bin_first" = "bin")) %>%
  mutate(fail = bin_first %in% failing_bins,
         short_lab = mark_fail(short, failing_shorts),
         short_lab = fct_reorder(short_lab, ctot0_mean)) %>%
  select(bin_first, short_lab, environment, fail, mag_damage_p, ctot0_mean, ctot0_sd) %>%
  pivot_longer(c(mag_damage_p, ctot0_mean), names_to = "metric", values_to = "value") %>%
  mutate(metric = factor(metric, levels = c("mag_damage_p", "ctot0_mean"),
                         labels = c("PyDamage damage_model_p\n(fitted asymptote, threshold >= 0.5)",
                                    "Weighted mean CtoT-0\n(raw observed terminal C->T, threshold >= 0.10)")))

write_csv(bars_long, file.path(out_tab, "supp_S4B_damage_vs_ctot0_bars_long.csv"))
