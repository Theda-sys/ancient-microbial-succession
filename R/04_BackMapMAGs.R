# 05_MAG_backmap_dbRDA.R  —  CORRECTED VERSION
# MAG-level backmapping → partial dbRDA on Jøssavannet sedaDNA
# =============================================================================
# Inputs:
#   BackMap/all_idxstats_long.tsv                  sample × contig × mapped × len
#   BackMap/combined_flagstat_totals.tsv           sample × total_reads × mapped_reads
#   MAG_clustering_taxonomy_snapshot.rds           23 HC MAG IDs + GTDB taxonomy
#   ../../dataframes/meta_ord37_clean.csv          sample metadata (37-sample subset)
#
# Key corrections vs previous draft:
#   1. RPM normalised to library total reads (flagstat), not MAG-mapped reads
#   2. dbRDA permutations restricted within site blocks; by = "margin"
#   3. Hellinger transform paired with Euclidean distance (= Hellinger distance,
#      Legendre & Gallagher 2001 Oecologia 129:271)
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(permute)
})

# ── Paths ─────────────────────────────────────────────────────────────────────
base_dir <- normalizePath("~/Documents/UiO/Stickelbacks/manuscript_final/MAGs/", mustWork = TRUE)
out_fig  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/figures" 
out_tab  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/tabels"
out_rds  <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/dataframes"
my_tab   <- "/Users/tubartol/Documents/UiO/Stickelbacks/manuscript_final/my_tabels"
META_CSV  <- file.path(my_tab,"meta_ord37_clean.csv")
TAX_SNAP   <- file.path(out_rds, "MAG_clustering_taxonomy_snapshot.rds")

cols_env  <- c(Marine = "#CD5C5C", Transient = "#71797E", Freshwater = "#4682B4")
env_order <- c("Marine", "Transient", "Freshwater")

# Single authoritative theme object — theme_fig1 is an alias
theme_st <- theme_bw(base_size = 12) +
  theme(
    panel.grid       = element_blank(),
    axis.text        = element_text(size = 12),
    strip.background = element_rect(fill = "grey92", colour = NA),
    strip.text       = element_text(size = 11, face = "bold"),
    legend.text      = element_text(size = 10),
    legend.title     = element_text(size = 10, face = "bold")
  )
theme_fig1 <- theme_st   # alias for consistency with other scripts


# =============================================================================
# SECTION 1: idxstats + flagstat → per-MAG RPM matrix
# =============================================================================

# 1a — Per-sample library totals (denominator for RPM)
flagstat <- read_tsv(
  file.path(my_tab, "combined_flagstat_totals.tsv"),
  show_col_types = FALSE
) %>%
  select(sample, total_reads, mapped_reads)

cat("Flagstat samples:", nrow(flagstat), "\n")
cat("Library size range:",
    sprintf("%.1f–%.1f M reads\n",
            min(flagstat$total_reads) / 1e6,
            max(flagstat$total_reads) / 1e6))

# 1b — Per-contig idxstats counts → roll up to MAG
idx_raw <- read.table(
  file.path(my_tab, "all_idxstats_long.tsv"),
  col.names = c("sample", "contig", "mapped", "contig_len"),
  sep = "",
  header = FALSE,
  stringsAsFactors = FALSE
) %>%
  mutate(mag_id = sub("__k141.*$", "", contig))

cat("idxstats rows:", nrow(idx_raw), "\n")
cat("Unique MAG IDs in idxstats:", n_distinct(idx_raw$mag_id), "\n")
cat("Unique samples in idxstats:", n_distinct(idx_raw$sample), "\n")

# 1c — Confirmed HC MAGs from taxonomy snapshot
tax_snap   <- readRDS(TAX_SNAP)
mag_hc_tax <- tax_snap$mag_hc_tax
confirmed_ids <- unique(mag_hc_tax$bin)

cat("Confirmed HC MAGs:", length(confirmed_ids), "\n")

unmatched <- setdiff(unique(idx_raw$mag_id), confirmed_ids)
if (length(unmatched) > 0) {
  # Most rows in idxstats will be from MAGs we drop (e.g. * line, or non-HC).
  # Quantify the impact rather than just warning.
  drop_rows <- sum(idx_raw$mag_id %in% unmatched)
  cat(sprintf("Dropping %d idxstats rows from %d non-HC / unmatched MAG IDs\n",
              drop_rows, length(unmatched)))
}

# 1d — Aggregate to per-sample × per-MAG counts and genome lengths
mag_counts <- idx_raw %>%
  filter(mag_id %in% confirmed_ids) %>%
  group_by(sample, mag_id) %>%
  summarise(mapped = sum(mapped), .groups = "drop")

mag_lengths <- idx_raw %>%
  filter(mag_id %in% confirmed_ids) %>%
  group_by(mag_id) %>%
  summarise(genome_len_bp = sum(contig_len), .groups = "drop")

# Sanity: every idxstats sample must have a flagstat entry
missing_flagstat <- setdiff(unique(mag_counts$sample), flagstat$sample)
if (length(missing_flagstat) > 0) {
  cat("WARNING — samples in idxstats without flagstat totals:\n")
  print(missing_flagstat)
  stop("Cannot compute RPM without library totals. Build flagstat for these samples.")
}

# 1e — Normalise: RPM = (mapped_to_MAG / total_library_reads) × 1e6
#                 RPKM = RPM scaled by genome length in kb
mag_norm <- mag_counts %>%
  left_join(mag_lengths, by = "mag_id") %>%
  left_join(flagstat,    by = "sample") %>%
  mutate(
    rpk  = mapped / (genome_len_bp / 1000),
    rpm  = (mapped / total_reads) * 1e6,
    rpkm = rpk / (total_reads / 1e6)
  ) %>%
  select(sample, mag_id, mapped, rpk, rpm, rpkm)

# 1f — Wide matrices for downstream
mag_mat_rpm <- mag_norm %>%
  select(sample, mag_id, rpm) %>%
  pivot_wider(names_from = mag_id, values_from = rpm, values_fill = 0) %>%
  column_to_rownames("sample") %>%
  as.matrix()

mag_mat_rpkm <- mag_norm %>%
  select(sample, mag_id, rpkm) %>%
  pivot_wider(names_from = mag_id, values_from = rpkm, values_fill = 0) %>%
  column_to_rownames("sample") %>%
  as.matrix()

cat(sprintf("MAG matrix: %d samples × %d MAGs\n",
            nrow(mag_mat_rpm), ncol(mag_mat_rpm)))

# Diagnostic: per-sample row sums should VARY (proof the normalisation is fixed)
cat("\nPer-sample RPM totals (should vary, not all 1e6):\n")
print(summary(rowSums(mag_mat_rpm)))

# saveRDS(
#   as.data.frame(mag_mat_rpm) %>% rownames_to_column("sample"),
#   file.path(my_tab, "MAG_backmap_abundance_matrix_RPM.rds")
# )

# =============================================================================
# SECTION 1b: mapping QC table
# =============================================================================
mag_mapped <- mag_counts %>%
  group_by(sample) %>%
  summarise(mapped_to_MAGs = sum(mapped), .groups = "drop")

mapping_qc <- flagstat %>%
  left_join(mag_mapped, by = "sample") %>%
  mutate(
    pct_MAGs_of_total  = (mapped_to_MAGs / total_reads)  * 100,
    pct_MAGs_of_mapped = (mapped_to_MAGs / mapped_reads) * 100
  ) %>%
  arrange(desc(mapped_to_MAGs))

cat("\n── Mapping QC ──\n")
cat(sprintf("Samples: %d\n", nrow(mapping_qc)))
cat(sprintf("Median %% library mapping to 23 MAGs: %.3f%%\n",
            median(mapping_qc$pct_MAGs_of_total, na.rm = TRUE)))
cat(sprintf("Range: %.4f–%.3f%%\n",
            min(mapping_qc$pct_MAGs_of_total, na.rm = TRUE),
            max(mapping_qc$pct_MAGs_of_total, na.rm = TRUE)))

# write_csv(mapping_qc, file.path(out_tab, "MAG_backmap_mapping_QC.csv"))


# =============================================================================
# SECTION 2: Sample metadata alignment
# =============================================================================
meta_raw <- read.csv(META_CSV)
meta_raw$X <- NULL

cat("\nMetadata columns:\n")
print(colnames(meta_raw))

# BAM sample names from minimap2 are doubled: SAMPLE_SAMPLE
meta <- meta_raw %>%
  mutate(sample_dup = paste0(sample, "_", sample))

# saveRDS(meta, file.path(my_tab, "MAG_meta.rds"))

# Hard sanity checks BEFORE filtering — surface naming mismatches
miss_in_mat  <- setdiff(meta$sample_dup, rownames(mag_mat_rpm))
miss_in_meta <- setdiff(rownames(mag_mat_rpm), meta$sample_dup)

cat(sprintf("Metadata samples not in MAG matrix: %d\n", length(miss_in_mat)))
if (length(miss_in_mat)  > 0) print(miss_in_mat)
cat(sprintf("MAG matrix samples not in metadata: %d\n", length(miss_in_meta)))
if (length(miss_in_meta) > 0) print(miss_in_meta)

# Restrict both to the intersection, in matching order
common <- intersect(rownames(mag_mat_rpm), meta$sample_dup)
cat(sprintf("Analysis set: %d samples\n", length(common)))

mag_mat_rpm <- mag_mat_rpm[common, , drop = FALSE]

meta <- meta %>%
  filter(sample_dup %in% common) %>%
  mutate(
    environment = factor(EnvironmentCombined, levels = env_order),
    site        = factor(Site_clean),
    depth_cm    = depth_mid_cm
  ) %>%
  arrange(match(sample_dup, rownames(mag_mat_rpm))) %>%
  as.data.frame()
rownames(meta) <- meta$sample_dup

stopifnot(identical(rownames(mag_mat_rpm), rownames(meta)))

# Missingness checks
cat("\nMissing values:\n")
cat(sprintf("  environment: %d\n", sum(is.na(meta$environment))))
cat(sprintf("  depth_cm:    %d\n", sum(is.na(meta$depth_cm))))
cat(sprintf("  site:        %d\n", sum(is.na(meta$site))))

cat("\nEnvironment × Site crosstab:\n")
print(table(meta$environment, meta$site, useNA = "ifany"))

mapping_qc %>%
  left_join(meta %>% select(sample = sample_dup, site), by = "sample") %>%
  group_by(site) %>%
  summarise(median_pct = median(pct_MAGs_of_total),
            min_pct = min(pct_MAGs_of_total),
            max_pct = max(pct_MAGs_of_total), n = n())
# =============================================================================
# SECTION 3: Hellinger transform + partial dbRDA (env | site, depth | site)
# =============================================================================

# Drop zero-coverage samples if any (none expected after Section 2 alignment)
zero_rows <- rowSums(mag_mat_rpm) == 0
if (any(zero_rows)) {
  cat(sprintf("Dropping %d samples with zero MAG coverage\n", sum(zero_rows)))
  mag_mat_rpm <- mag_mat_rpm[!zero_rows, , drop = FALSE]
  meta        <- meta[!zero_rows, ]
  stopifnot(identical(rownames(mag_mat_rpm), rownames(meta)))
}

# Hellinger transform (Legendre & Gallagher 2001)
mag_hell <- decostand(mag_mat_rpm, method = "hellinger")

cat(sprintf("\nFinal analysis set: %d samples × %d MAGs\n",
            nrow(mag_hell), ncol(mag_hell)))

# Hellinger + Euclidean distance = Hellinger distance (clean, interpretable)
dbrda_env <- dbrda(
  mag_hell ~ environment + Condition(site),
  data = meta,
  dist = "euclidean"
)

dbrda_dep <- dbrda(
  mag_hell ~ depth_cm + Condition(site),
  data = meta,
  dist = "euclidean"
)

# Restricted permutations: shuffle within site blocks (Anderson 2001 Austral Ecol)
set.seed(42)
h <- how(nperm = 9999, blocks = meta$site)

perm_env <- anova(dbrda_env, permutations = h, by = "terms")
perm_dep <- anova(dbrda_dep, permutations = h, by = "terms")

# R²: constrained / total inertia (default vegan reporting)
r2_env <- RsquareAdj(dbrda_env)$r.squared
r2_dep <- RsquareAdj(dbrda_dep)$r.squared

cat("\n════════════════════════════════════════════════════════════════\n")
cat("  MAG-level partial dbRDA (Hellinger distance)\n")
cat(sprintf("  n = %d samples × %d MAGs\n", nrow(mag_hell), ncol(mag_hell)))
cat("  Permutations: 9,999, restricted within site blocks\n")
cat("════════════════════════════════════════════════════════════════\n")
cat(sprintf("Environment | site  →  F = %.2f,  P = %.4f,  R² = %.1f%%\n",
            perm_env[1, "F"], perm_env[1, "Pr(>F)"], r2_env * 100))
cat(sprintf("Depth       | site  →  F = %.2f,  P = %.4f,  R² = %.1f%%\n",
            perm_dep[1, "F"], perm_dep[1, "Pr(>F)"], r2_dep * 100))
cat("════════════════════════════════════════════════════════════════\n\n")

# NB: comparison numbers from the Kraken2 (genus-level) dbRDA should be
# regenerated with the SAME permutation strata and distance choice
# before any side-by-side claim is made in the manuscript.
# [TODO Kraken2: apply blocks = site, dist = "euclidean" on Hellinger,
#  then update the comparison paragraph in Results.]

dbrda_results <- tibble(
  term         = c("Environment | site", "Depth | site"),
  F_stat       = c(perm_env[1, "F"], perm_dep[1, "F"]),
  p_value      = c(perm_env[1, "Pr(>F)"], perm_dep[1, "Pr(>F)"]),
  R2_pct       = c(r2_env * 100, r2_dep * 100),
  n_samples    = nrow(meta),
  n_features   = ncol(mag_hell),
  feature_type = "MAG RPM, Hellinger transformed",
  distance     = "Euclidean (= Hellinger distance)",
  permutations = "9999, blocks = site",
  test_type    = "marginal (Type III)"
)

# write_csv(dbrda_results, file.path(out_tab, "MAG_backmap_dbRDA_results.csv"))

# Save a snapshot for the downstream sections (6, 7) to consume
# saveRDS(
#   list(
#     mag_mat_rpm  = mag_mat_rpm,
#     mag_mat_rpkm = mag_mat_rpkm,
#     mag_hell     = mag_hell,
#     meta         = meta,
#     dbrda_env    = dbrda_env,
#     dbrda_dep    = dbrda_dep,
#     perm_env     = perm_env,
#     perm_dep     = perm_dep,
#     flagstat     = flagstat,
#     mapping_qc   = mapping_qc
#   ),
#   file.path(out_rds, "MAG_backmap_section3_snapshot.rds")
# )
# =============================================================================
# SECTION 4: dbRDA ordination plot
# =============================================================================

scores_sites <- scores(dbrda_env, display = "sites", choices = 1:2)

ord_df <- as.data.frame(scores_sites) %>%
  rownames_to_column("sample_dup") %>%
  left_join(meta %>% select(sample_dup, sample, environment, site, depth_norm),
            by = "sample_dup")

eig        <- eigenvals(dbrda_env)
total_var  <- sum(eig)
dbRDA1_pct <- 100 * eig[1] / total_var
dbRDA2_pct <- 100 * eig[2] / total_var

p_ord <- ggplot(ord_df, aes(x = dbRDA1, y = dbRDA2)) +
  stat_ellipse(
    aes(colour = environment, group = environment),
    type = "t", level = 0.75, linewidth = 0.5
  ) +
  geom_point(aes(fill = environment, shape = site),
             size = 3, alpha = 0.9, colour = "grey20", stroke = 0.3) +
  scale_fill_manual(values = cols_env, name = "Environment") +
  scale_colour_manual(values = cols_env, guide = "none") +
  scale_shape_manual(values = c(J1 = 21, J3 = 22, J4 = 24), name = "Site") +
  labs(
    title = "Partial dbRDA — MAG abundance profiles",
    subtitle = sprintf(
      "23 authenticated MAGs  \u2022  Environment \u2502 site:  F = %.2f,  P = %.4f,  R\u00B2 = %.1f%%  \u2022  n = %d",
      perm_env[1, "F"], perm_env[1, "Pr(>F)"], r2_env * 100, nrow(meta)
    ),
    x = sprintf("dbRDA1 (%.1f%%)", dbRDA1_pct),
    y = sprintf("dbRDA2 (%.1f%%)", dbRDA2_pct)
  ) +
  theme_fig1 +
  theme(
    plot.title    = element_text(size = 11),
    plot.subtitle = element_text(size = 8, colour = "grey30")
  )

# ggsave(file.path(out_fig, "MAG_backmap_dbRDA_ordination.png"),
#        p_ord, width = 6, height = 4, dpi = 300)
# ggsave(file.path(out_fig, "MAG_backmap_dbRDA_ordination.svg"),
#        p_ord, width = 6, height = 4)

## 1) Site scores
scores_sites <- scores(dbrda_env, display = "sites", choices = 1:2)

ord_df <- as.data.frame(scores_sites) %>%
  rownames_to_column("sample_dup") %>%
  left_join(
    meta %>% select(sample_dup, sample, environment, site, depth_norm),
    by = "sample_dup"
  )

## 2) Axis percentages
## Use constrained eigenvalues only, and drop negative ones for the annotation
eig_con <- eigenvals(dbrda_env, constrained = TRUE)
eig_pos <- eig_con[eig_con > 0]

dbRDA1_pct <- 100 * eig_pos[1] / sum(eig_pos)
dbRDA2_pct <- 100 * eig_pos[2] / sum(eig_pos)

## 3) Order environments for the arrow path
env_order <- c("Marine", "Transient", "Freshwater")

cent_env <- ord_df %>%
  mutate(environment = factor(environment, levels = env_order)) %>%
  group_by(environment) %>%
  summarise(
    dbRDA1 = mean(dbRDA1, na.rm = TRUE),
    dbRDA2 = mean(dbRDA2, na.rm = TRUE),
    n = dplyr::n(),
    .groups = "drop"
  ) %>%
  arrange(environment)

cent_arrows <- cent_env %>%
  mutate(
    dbRDA1_end = lead(dbRDA1),
    dbRDA2_end = lead(dbRDA2)
  ) %>%
  filter(!is.na(dbRDA1_end))

## 4) Plot
depth_gradient_colours <- c("#fde0dd", "#fa9fb5", "#c51b8a", "#49006a")
# light pink (shallow/recent) → dark purple (deep/ancient)

depth_fill_scale <- function(...) {
  scale_fill_gradientn(
    colours  = depth_gradient_colours,
    na.value = "grey70",
    name     = "Norm. depth\n(within site)",
    limits   = c(0, 1),
    breaks   = c(0, 0.5, 1),
    labels   = c("shallow\n(recent)", "mid", "deep\n(ancient)"),
    guide    = guide_colorbar(
      barheight      = 4,
      barwidth       = 0.8,
      title.position = "top",
      order          = 1
    ),
    ...
  )
}


p_ord2 <- ggplot(ord_df, aes(x = dbRDA1, y = dbRDA2)) +
  
  stat_ellipse(
    aes(colour = environment, group = environment),
    type = "t",
    level = 0.75,
    linewidth = 0.5,
    linetype = "dashed",
    alpha = 0.7
  ) +
  
  geom_segment(
    data = cent_arrows,
    aes(
      x = dbRDA1, y = dbRDA2,
      xend = dbRDA1_end, yend = dbRDA2_end
    ),
    inherit.aes = FALSE,
    linewidth = 2.6,
    colour = "white",
    lineend = "round",
    arrow = arrow(length = unit(0.25, "cm"), type = "closed")
  ) +
  
  geom_segment(
    data = cent_arrows,
    aes(
      x = dbRDA1, y = dbRDA2,
      xend = dbRDA1_end, yend = dbRDA2_end,
      colour = environment
    ),
    inherit.aes = FALSE,
    linewidth = 1.2,
    lineend = "round",
    arrow = arrow(length = unit(0.20, "cm"), type = "closed")
  ) +
  
  geom_point(
    aes(fill = depth_norm, shape = site),
    size = 3,
    alpha = 0.95,
    colour = "grey20",
    stroke = 0.35
  ) +
  
  geom_point(
    data = cent_env,
    aes(x = dbRDA1, y = dbRDA2, colour = environment),
    inherit.aes = FALSE,
    shape = 3,
    size = 4,
    stroke = 1.2
  ) +
  
  ggrepel::geom_label_repel(
    data = cent_env,
    aes(
      x = dbRDA1, y = dbRDA2,
      label = paste0(environment, "\n(n=", n, ")"),
      colour = environment
    ),
    inherit.aes = FALSE,
    size = 3,
    fontface = "bold",
    fill = scales::alpha("white", 0.85),
    label.size = 0.2,
    box.padding = 0.5,
    label.padding = unit(0.15, "cm"),
    show.legend = FALSE
  ) +
  
  scale_colour_manual(values = cols_env, name = "Environment") +
  depth_fill_scale() +    # replaces scale_fill_identity — produces legend
  scale_shape_manual(
    values = c(J1 = 21, J3 = 24, J4 = 22),
    name = "Site"
  ) +
  
  labs(
    x = sprintf("dbRDA1 (%.1f%%)", dbRDA1_pct),
    y = sprintf("dbRDA2 (%.1f%%)", dbRDA2_pct)
  ) +
  
  theme_fig1 +
  theme(axis.text = element_text(size = 12),
    legend.position = "none"
  )

# ggsave(
#   file.path(out_fig, "MAG_backmap_dbRDA_ordination_improved_noLeg.png"),
#   p_ord2, w = 3, h = 3, dpi = 300
# )

# ggsave(
#   file.path(out_fig, "MAG_backmap_dbRDA_ordination_improved_noLeg.svg"),
#   p_ord2, w = 3, h = 3
# )

# =============================================================================
# SECTION 6: MAG-level depth tests
#
# Level 0: depth-range diagnostic (site confounding)
# Level 1: PERMANOVA (Transient: depth + site, marginal, Hellinger distance)
# Level 4: within-site stratified Mantel  (BC on raw RPM)
# Level 5: distance to Marine / Freshwater centroids  (BC on raw RPM)
# =============================================================================
# 
# # Site palette (define once if not in your global setup)
# if (!exists("cols_site")) {
#   cols_site <- c(J1 = "#1B9E77", J3 = "#D95F02", J4 = "#7570B3")  # ColorBrewer Dark2
# }
# 
# # ── Level 0: depth-range diagnostic ──────────────────────────────────────────
# trans_meta_mag <- meta %>% filter(environment == "Transient")
# 
# depth_site_check_mag <- trans_meta_mag %>%
#   group_by(site) %>%
#   summarise(
#     n          = n(),
#     depth_min  = min(depth_cm),
#     depth_max  = max(depth_cm),
#     depth_mean = round(mean(depth_cm), 1),
#     .groups    = "drop"
#   )
# 
# cat("\n── Depth ranges per site (Transient, MAG profiles) ──\n")
# print(depth_site_check_mag)
# cat("Ranges are non-overlapping → depth and site are confounded within Transient.\n",
#     "Within-site stratified Mantel (Level 4) is the unconfounded primary test.\n\n")
# 
# p_depth_ranges_mag <- trans_meta_mag %>%
#   ggplot(aes(x = depth_cm, y = reorder(site, as.numeric(site)), fill = site)) +
#   geom_errorbarh(
#     data = depth_site_check_mag,
#     aes(xmin = depth_min, xmax = depth_max,
#         y = reorder(site, depth_mean)),
#     height = 0.25, linewidth = 1.0, colour = "grey25",
#     inherit.aes = FALSE
#   ) +
#   geom_jitter(height = 0.12, size = 3, alpha = 0.85,
#               pch = 21, colour = "grey25", stroke = 0.3) +
#   scale_fill_manual(values = cols_site, guide = "none") +
#   labs(
#     x = "Sediment depth (cm)", y = "Site",
#     caption = paste0(
#       "Transient samples (MAG profiles, n=", nrow(trans_meta_mag), ").\n",
#       "Within Transient, depth ranges do not overlap across sites."
#     )
#   ) +
#   theme_fig1
# 
# # ggsave(file.path(out_fig, "MAG_FigS_depth_site_ranges.png"),
# #        p_depth_ranges_mag, width = 3.2, height = 2.8, dpi = 300)
# 
# 
# # ── Level 1: PERMANOVA on Transient (depth + site, marginal) ─────────────────
# mag_trans      <- mag_mat_rpm[trans_meta_mag$sample_dup, , drop = FALSE]
# mag_trans_hell <- decostand(mag_trans, "hellinger")
# 
# # Hellinger distance = Euclidean on Hellinger-transformed values
# dist_trans <- vegdist(mag_trans_hell, method = "euclidean")
# 
# set.seed(42)
# perm_trans_mag <- adonis2(
#   dist_trans ~ depth_cm + site,
#   data         = trans_meta_mag,
#   permutations = 9999,
#   by           = "margin"
# )
# 
# cat("\n── PERMANOVA (Transient, by = margin, Hellinger distance) ──\n")
# print(perm_trans_mag)
# 
# # write_csv(
# #   as.data.frame(perm_trans_mag) %>% rownames_to_column("term"),
# #   file.path(out_fig, "MAG_PERMANOVA_Transient_depth_site.csv")
# # )
# 
# # ── Level 4: Within-site stratified Mantel ───────────────────────────────────
# bc_full_mag    <- as.matrix(vegdist(mag_mat_rpm, method = "bray"))
# sites_vec_mag  <- unique(trans_meta_mag$site)
# 
# within_site_pairs_mag <- do.call(rbind, lapply(sites_vec_mag, function(s) {
#   samp_s <- trans_meta_mag$sample_dup[trans_meta_mag$site == s]
#   if (length(samp_s) < 2) return(NULL)
#   
#   idx <- combn(seq_along(samp_s), 2)
#   s1  <- samp_s[idx[1, ]]
#   s2  <- samp_s[idx[2, ]]
#   
#   data.frame(
#     site       = s,
#     s1         = s1,
#     s2         = s2,
#     bc_dist    = mapply(function(a, b) bc_full_mag[a, b], s1, s2),
#     depth_dist = abs(
#       trans_meta_mag$depth_cm[match(s1, trans_meta_mag$sample_dup)] -
#         trans_meta_mag$depth_cm[match(s2, trans_meta_mag$sample_dup)]
#     ),
#     stringsAsFactors = FALSE
#   )
# }))
# 
# cat("── Within-site pairs built (MAG) ──\n")
# print(within_site_pairs_mag %>% count(site))
# cat(sprintf("Total pairs: %d  |  zero-depth pairs: %d  |  NA bc_dist: %d\n",
#             nrow(within_site_pairs_mag),
#             sum(within_site_pairs_mag$depth_dist == 0),
#             sum(is.na(within_site_pairs_mag$bc_dist))))
# 
# # Stratified permutation test: depth permuted WITHIN site blocks only
# set.seed(42)
# n_perm_mag <- 9999
# 
# obs_r_mag <- cor(within_site_pairs_mag$depth_dist,
#                  within_site_pairs_mag$bc_dist,
#                  method = "spearman")
# 
# perm_r_mag <- replicate(n_perm_mag, {
#   perm_depth <- ave(within_site_pairs_mag$depth_dist,
#                     within_site_pairs_mag$site,
#                     FUN = function(x) sample(x))
#   cor(perm_depth, within_site_pairs_mag$bc_dist, method = "spearman")
# })
# 
# p_val_mag <- mean(abs(perm_r_mag) >= abs(obs_r_mag))
# 
# cat(sprintf("\n── Pooled within-site stratified Mantel (MAG) ──\n"))
# cat(sprintf("Spearman r:  %.4f\n", obs_r_mag))
# cat(sprintf("p-value:     %.4f  (n_perm = %d)\n", p_val_mag, n_perm_mag))
# 
# # write_csv(
# #   tibble(
# #     test         = "within_site_stratified_mantel_MAG",
# #     r            = obs_r_mag,
# #     p            = p_val_mag,
# #     permutations = n_perm_mag,
# #     n_pairs      = nrow(within_site_pairs_mag),
# #     note         = "depth permuted within site blocks only"
# #   ),
# #   file.path(out_fig, "MAG_Mantel_withinSite_stratified.csv")
# # )
# 
# # Per-site Spearman (cor.test for nominal p-values)
# site_cors_mag <- within_site_pairs_mag %>%
#   group_by(site) %>%
#   summarise(
#     n_pairs    = n(),
#     r_spearman = cor(depth_dist, bc_dist, method = "spearman"),
#     p_value    = tryCatch(
#       cor.test(depth_dist, bc_dist, method = "spearman", exact = FALSE)$p.value,
#       error = function(e) NA_real_
#     ),
#     .groups = "drop"
#   )
# 
# cat("\n── Per-site Spearman (MAG, depth-dist vs BC-dist) ──\n")
# print(as.data.frame(site_cors_mag), digits = 3)
# # write_csv(site_cors_mag, file.path(out_tab, "MAG_Mantel_withinSite_perSite.csv"))
# 
# # Within-site Mantel scatter — robust annotation positioning via Inf placement
# site_mantel_anno_mag <- site_cors_mag %>%
#   mutate(
#     label = sprintf(
#       "%s: r=%.2f, p=%s (n=%d pairs)",
#       site,
#       r_spearman,
#       ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value)),
#       n_pairs
#     )
#   )
# 
# pooled_label <- sprintf(
#   "Pooled within-site Mantel\nr = %.3f,  p = %.4f  (n=%d pairs, %d perms)",
#   obs_r_mag, p_val_mag, nrow(within_site_pairs_mag), n_perm_mag
# )
# 
# site_mantel_anno_mag <- site_cors_mag %>%
#   mutate(
#     label = sprintf("%s: r=%.2f, p=%s (n=%d pairs)",
#                     site, r_spearman,
#                     ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value)),
#                     n_pairs),
#     vjust_val = -0.5 - 1.5 * (as.numeric(factor(site)) - 1)
#   )


# p_within_mantel_mag <- ggplot(
#   within_site_pairs_mag,
#   aes(x = depth_dist, y = bc_dist, colour = site, shape = site, fill = site)
# ) +
#   geom_smooth(method = "lm", se = TRUE,
#               linewidth = 0.7, alpha = 0.12, show.legend = FALSE) +
#   geom_point(colour = "grey25", alpha = 0.7, size = 2, stroke = 0.3) +
#   scale_colour_manual(values = cols_site, name = "Site") +
#   scale_fill_manual(values = cols_site, guide = "none") +
#   scale_shape_manual(values = c(J1 = 21, J3 = 22, J4 = 24), name = "Site") +
#   annotate("label",
#            x = -Inf, y = Inf, hjust = -0.05, vjust = 1.2,
#            label = pooled_label,
#            size = 2.8, colour = "grey15",
#            fill = alpha("white", 0.85), label.size = 0.2,
#            lineheight = 1.0) +
#   # inside the plot:
#   geom_text(
#     data = site_mantel_anno_mag,
#     aes(label = label, colour = site, vjust = vjust_val),
#     x = Inf, y = -Inf, hjust = 1.05,
#     size = 2.7, fontface = "italic",
#     inherit.aes = FALSE, show.legend = FALSE
#   )+
#   labs(
#     title    = "Within-site depth–community distance (MAG profiles)",
#     subtitle = "Transient samples; site confound removed by within-site pairing",
#     x = "Depth distance within site (cm)",
#     y = "Bray-Curtis dissimilarity"
#   ) +
#   theme_fig1 +
#   theme(legend.position = "none")
# 
# ggsave(file.path(FIG_DIR, "MAG_FigS_within_site_mantel.png"),
#        p_within_mantel_mag, width = 4, height = 3.2, dpi = 300)

# # ── Level 5: distance to Marine / Freshwater centroids per site ──────────────
# marine_by_site_mag <- meta %>%
#   filter(environment == "Marine") %>%
#   group_by(site) %>%
#   summarise(refs = list(sample_dup), .groups = "drop")
# 
# fresh_by_site_mag <- meta %>%
#   filter(environment == "Freshwater") %>%
#   group_by(site) %>%
#   summarise(refs = list(sample_dup), .groups = "drop")
# 
# get_refs_mag <- function(lookup, site_val) {
#   idx <- which(as.character(lookup$site) == as.character(site_val))
#   if (length(idx) == 0) character(0) else lookup$refs[[idx]]
# }
# 
# # Transient samples only
# dist_corrected_mag <- lapply(seq_len(nrow(trans_meta_mag)), function(i) {
#   s      <- trans_meta_mag$sample_dup[i]
#   site_i <- as.character(trans_meta_mag$site[i])
#   
#   d_mar <- {
#     r <- get_refs_mag(marine_by_site_mag, site_i)
#     if (length(r) > 0) mean(bc_full_mag[s, r, drop = FALSE]) else NA_real_
#   }
#   d_fw <- {
#     r <- get_refs_mag(fresh_by_site_mag, site_i)
#     if (length(r) > 0) mean(bc_full_mag[s, r, drop = FALSE]) else NA_real_
#   }
#   
#   mar_frac <- if (!is.na(d_mar) && !is.na(d_fw)) {
#     (1 - d_mar) / ((1 - d_mar) + (1 - d_fw))
#   } else NA_real_
#   
#   data.frame(
#     sample          = s,
#     site            = site_i,
#     depth_mid_cm    = trans_meta_mag$depth_cm[i],
#     mean_bc_marine  = round(d_mar, 3),
#     mean_bc_fresh   = round(d_fw, 3),
#     marine_fraction = round(mar_frac, 3),
#     has_marine_ref  = !is.na(d_mar)
#   )
# }) %>% bind_rows()
# 
# corrected_site_cor_mag <- dist_corrected_mag %>%
#   filter(has_marine_ref) %>%
#   group_by(site) %>%
#   summarise(
#     n            = n(),
#     rho_mar_frac = suppressWarnings(
#       cor(marine_fraction, depth_mid_cm,
#           method = "spearman", use = "complete.obs")
#     ),
#     p_mar_frac   = suppressWarnings(
#       cor.test(marine_fraction, depth_mid_cm,
#                method = "spearman", exact = FALSE)$p.value
#     ),
#     rho_fresh    = suppressWarnings(
#       cor(mean_bc_fresh, depth_mid_cm,
#           method = "spearman", use = "complete.obs")
#     ),
#     p_fresh      = suppressWarnings(
#       cor.test(mean_bc_fresh, depth_mid_cm,
#                method = "spearman", exact = FALSE)$p.value
#     ),
#     .groups = "drop"
#   )
# 
# cat("\n── Centroid correlations within site (MAG, Transient only) ──\n")
# print(as.data.frame(corrected_site_cor_mag))
# 
# write_csv(dist_corrected_mag,
#           file.path(TAB_DIR, "MAG_DistToCentroids.csv"))
# write_csv(corrected_site_cor_mag,
#           file.path(TAB_DIR, "MAG_CentroidCorrelation_withinSite.csv"))
# 
# # J1 fallback: no Marine reference at J1 → FW-distance correlation only
# j1_df_mag <- dist_corrected_mag %>% filter(site == "J1")
# ct_j1_mag <- suppressWarnings(
#   cor.test(j1_df_mag$mean_bc_fresh, j1_df_mag$depth_mid_cm,
#            method = "spearman", exact = FALSE)
# )
# cat(sprintf("J1 (no Marine ref): FW distance vs depth  rho=%.3f, p=%.4f  (n=%d)\n",
#             ct_j1_mag$estimate, ct_j1_mag$p.value, nrow(j1_df_mag)))
# 
# # ── All samples per site (Marine + Transient + Freshwater) ───────────────────
# 
# build_succession_mag <- function(site_id) {
#   mar_ref <- meta$sample_dup[
#     meta$site == site_id & meta$environment == "Marine"
#   ]
#   fw_ref  <- meta$sample_dup[
#     meta$site == site_id & meta$environment == "Freshwater"
#   ]
#   
#   df <- meta %>%
#     filter(site == site_id) %>%
#     arrange(depth_cm)
#   
#   df$dist_marine <- if (length(mar_ref) > 0)
#     rowMeans(bc_full_mag[df$sample_dup, mar_ref, drop = FALSE]) else NA_real_
#   
#   df$dist_freshwater <- if (length(fw_ref) > 0)
#     rowMeans(bc_full_mag[df$sample_dup, fw_ref, drop = FALSE]) else NA_real_
#   
#   df$marine_frac <- if (length(mar_ref) > 0 && length(fw_ref) > 0)
#     round((1 - df$dist_marine) /
#             ((1 - df$dist_marine) + (1 - df$dist_freshwater)), 3) else NA_real_
#   
#   df
# }
# 
# succession_all_mag <- bind_rows(
#   build_succession_mag("J1"),
#   build_succession_mag("J3"),
#   build_succession_mag("J4")
# ) %>%
#   mutate(
#     environment = factor(environment, levels = env_order),
#     site        = factor(site, levels = c("J3", "J4", "J1"))
#   )
# 
# write_csv(succession_all_mag,
#           file.path(TAB_DIR, "MAG_Succession_allSamples.csv"))
# 
# # Helper to format labels for J3/J4
# fmt_ann <- function(row) {
#   sprintf(
#     "marine frac: \u03c1=%.2f, p=%s\nFW dist: \u03c1=%.2f, p=%s",
#     row$rho_mar_frac,
#     ifelse(row$p_mar_frac < 0.001, "<0.001", sprintf("%.3f", row$p_mar_frac)),
#     row$rho_fresh,
#     ifelse(row$p_fresh    < 0.001, "<0.001", sprintf("%.3f", row$p_fresh))
#   )
# }
# 
# ann_df_mag <- corrected_site_cor_mag %>%
#   filter(site %in% c("J3", "J4")) %>%
#   rowwise() %>%
#   mutate(label = fmt_ann(pick(everything()))) %>%
#   ungroup() %>%
#   mutate(site = factor(site, levels = c("J3", "J4", "J1")))
# 
# ann_df_mag_J3 <- ann_df_mag %>% filter(site == "J3")
# ann_df_mag_J4 <- ann_df_mag %>% filter(site == "J4")
# 
# # ── J3: marine similarity fraction vs depth ──────────────────────────────────
# p_J3_frac_mag <- succession_all_mag %>%
#   filter(site == "J3", !is.na(marine_frac)) %>%
#   ggplot(aes(x = depth_cm, y = marine_frac, fill = environment)) +
#   geom_hline(yintercept = 0.5, linetype = "dotted",
#              colour = "grey55", linewidth = 0.4) +
#   geom_smooth(aes(group = 1),
#               method = "lm", se = TRUE,
#               colour = "grey25", fill = "grey75",
#               linewidth = 0.6, alpha = 0.15, linetype = "dashed") +
#   geom_point(size = 3, alpha = 0.9, pch = 21,
#              colour = "grey25", stroke = 0.3) +
#   geom_text(
#     data = ann_df_mag_J3,
#     aes(label = label),
#     x = -Inf, y = -Inf, hjust = -0.05, vjust = -0.2,
#     inherit.aes = FALSE,
#     size = 2.6, colour = "grey25", fontface = "italic"
#   ) +
#   scale_fill_manual(values = cols_env, name = "Environment") +
#   labs(
#     x = "Sediment depth (cm)",
#     y = "Marine similarity fraction (MAG Bray–Curtis)",
#     subtitle = sprintf("J3 (n=%d)", sum(succession_all_mag$site == "J3" &
#                                           !is.na(succession_all_mag$marine_frac)))
#   ) +
#   theme_fig1 +
#   theme(
#     legend.position = "none",
#     axis.text.x = element_text(angle = 45, hjust = 1),
#     strip.text = element_text(size = 10.5)
#   )
# 
# ggsave(file.path(FIG_DIR, "MAG_Fig1D_succession_J3.svg"),
#        p_J3_frac_mag, width = 2.5, height = 2.5)
# ggsave(file.path(FIG_DIR, "MAG_Fig1D_succession_J3.png"),
#        p_J3_frac_mag, width = 2.5, height = 2.5, dpi = 300)
# 
# # ── J4: marine similarity fraction vs depth ──────────────────────────────────
# p_J4_frac_mag <- succession_all_mag %>%
#   filter(site == "J4", !is.na(marine_frac)) %>%
#   ggplot(aes(x = depth_cm, y = marine_frac, fill = environment)) +
#   geom_hline(yintercept = 0.5, linetype = "dotted",
#              colour = "grey55", linewidth = 0.4) +
#   geom_smooth(aes(group = 1),
#               method = "lm", se = TRUE,
#               colour = "grey25", fill = "grey75",
#               linewidth = 0.6, alpha = 0.15, linetype = "dashed") +
#   geom_point(size = 3, alpha = 0.9, pch = 21,
#              colour = "grey25", stroke = 0.3) +
#   geom_text(
#     data = ann_df_mag_J4,
#     aes(label = label),
#     x = -Inf, y = -Inf, hjust = -0.05, vjust = -0.2,
#     inherit.aes = FALSE,
#     size = 2.6, colour = "grey25", fontface = "italic"
#   ) +
#   scale_fill_manual(values = cols_env, name = "Environment") +
#   labs(
#     x = "Sediment depth (cm)",
#     y = "Marine similarity fraction (MAG Bray–Curtis)",
#     subtitle = sprintf("J4 (n=%d)", sum(succession_all_mag$site == "J4" &
#                                           !is.na(succession_all_mag$marine_frac)))
#   ) +
#   theme_fig1 +
#   theme(
#     legend.position = "none",
#     axis.text.x = element_text(angle = 45, hjust = 1),
#     strip.text = element_text(size = 10.5)
#   )
# 
# ggsave(file.path(FIG_DIR, "MAG_Fig1D_succession_J4.svg"),
#        p_J4_frac_mag, width = 2.5, height = 2.5)
# ggsave(file.path(FIG_DIR, "MAG_Fig1D_succession_J4.png"),
#        p_J4_frac_mag, width = 2.5, height = 2.5, dpi = 300)
# 
# 
# j1_df_mag <- dist_corrected_mag %>% filter(site == "J1")
# ct_j1_mag <- suppressWarnings(
#   cor.test(j1_df_mag$mean_bc_fresh, j1_df_mag$depth_mid_cm,
#            method = "spearman", exact = FALSE)
# )
# 
# # ── J1: freshwater similarity / distance only (no Marine reference) ──────────
# p_j1_mag  <- succession_all_mag %>%
#   filter(site == "J1") %>%
#   ggplot(aes(x = depth_cm, y = dist_freshwater, fill = environment)) +
#   geom_smooth(method = "lm", se = TRUE,
#               colour = "grey25", fill = "grey75",
#               linewidth = 0.6, alpha = 0.15, linetype = "dashed") +
#   geom_point(size = 3, alpha = 0.9, pch = 21,
#              colour = "grey25", stroke = 0.3) +
#   annotate(
#     "text",
#     x = -Inf, y = Inf, hjust = -0.05, vjust = 1.2,
#     label = sprintf(
#       "FW dist vs depth\n\u03c1=%.2f, p=%s  (n=%d)\n(no Marine ref at J1)",
#       ct_j1_mag$estimate,
#       ifelse(ct_j1_mag$p.value < 0.001, "<0.001",
#              sprintf("%.3f", ct_j1_mag$p.value)),
#       nrow(j1_df_mag)
#     ),
#     size = 2.6, colour = "grey25", fontface = "italic",
#     lineheight = 1.0
#   ) +
#   scale_fill_manual(values = cols_env, name = "Environment") +
#   labs(
#     x = "Sediment depth (cm)",
#     y = "Bray–Curtis distance to Freshwater centroid",
#     subtitle = sprintf("J1 (n=%d, no Marine reference)", nrow(j1_df_mag))
#   ) +
#   theme_fig1 +
#   theme(
#     legend.position = "none",
#     axis.text.x = element_text(angle = 45, hjust = 1),
#     strip.text = element_text(size = 10.5)
#   )
# 
# ggsave(file.path(FIG_DIR, "MAG_Fig1D_succession_J1.svg"),
#        p_j1_mag, width = 2.5, height = 2.5)
# ggsave(file.path(FIG_DIR, "MAG_Fig1D_succession_J1.png"),
#        p_j1_mag, width = 2.5, height = 2.5, dpi = 300)
# 
# # ── Save Section 6 snapshot for downstream / manuscript ──────────────────────
# saveRDS(
#   list(
#     perm_trans_mag        = perm_trans_mag,
#     within_site_pairs_mag = within_site_pairs_mag,
#     site_cors_mag         = site_cors_mag,
#     pooled_mantel         = list(r = obs_r_mag, p = p_val_mag,
#                                  n_pairs = nrow(within_site_pairs_mag),
#                                  n_perm  = n_perm_mag),
#     dist_corrected_mag    = dist_corrected_mag,
#     corrected_site_cor_mag = corrected_site_cor_mag,
#     j1_fw_only            = list(rho = unname(ct_j1_mag$estimate),
#                                  p   = ct_j1_mag$p.value,
#                                  n   = nrow(j1_df_mag)),
#     succession_all_mag    = succession_all_mag
#   ),
#   file.path(TAB_DIR, "MAG_backmap_section6_snapshot.rds")
# )
# 
# cat("\nSection 6 complete. Snapshot written.\n")
# cat("→ Replace stale manuscript paragraphs with the numbers above.\n")
# 
# 
# # cleaned plots 
# # ---------------- MAG: Level 4 — within-site stratified Mantel (match sediment style) ----
# 
# # Bray–Curtis on MAG matrix (already computed above)
# bc_full_mag <- as.matrix(vegdist(mag_mat_rpm, method = "bray"))
# 
# sites_vec_mag <- unique(trans_meta_mag$site)
# 
# within_site_pairs_mag <- do.call(rbind, lapply(sites_vec_mag, function(s) {
#   samp_s <- trans_meta_mag$sample_dup[trans_meta_mag$site == s]
#   cat(sprintf("MAG site %s: %d samples\n", s, length(samp_s)))
#   if (length(samp_s) < 2) return(NULL)
#   
#   idx <- combn(seq_along(samp_s), 2)
#   s1  <- samp_s[idx[1, ]]
#   s2  <- samp_s[idx[2, ]]
#   
#   bc_vec <- mapply(function(a, b) bc_full_mag[a, b], s1, s2)
#   depth_vec <- abs(
#     trans_meta_mag$depth_cm[match(s1, trans_meta_mag$sample_dup)] -
#       trans_meta_mag$depth_cm[match(s2, trans_meta_mag$sample_dup)]
#   )
#   
#   data.frame(
#     site       = s,
#     s1         = s1,
#     s2         = s2,
#     bc_dist    = bc_vec,
#     depth_dist = depth_vec,
#     stringsAsFactors = FALSE
#   )
# }))
# 
# cat("\n=== MAG within-site pairs built ===\n")
# cat(sprintf("Total pairs: %d\n", nrow(within_site_pairs_mag)))
# print(within_site_pairs_mag %>% count(site))
# cat(sprintf("NAs in bc_dist:    %d\n", sum(is.na(within_site_pairs_mag$bc_dist))))
# cat(sprintf("NAs in depth_dist: %d\n", sum(is.na(within_site_pairs_mag$depth_dist))))
# cat(sprintf("Zero depth pairs:  %d\n",
#             sum(within_site_pairs_mag$depth_dist == 0)))
# 
# set.seed(42)
# n_perm_mag <- 9999
# 
# obs_r_mag <- cor(within_site_pairs_mag$depth_dist,
#                  within_site_pairs_mag$bc_dist,
#                  method = "spearman")
# 
# perm_r_mag <- replicate(n_perm_mag, {
#   perm_depth <- ave(within_site_pairs_mag$depth_dist,
#                     within_site_pairs_mag$site,
#                     FUN = function(x) sample(x))
#   cor(perm_depth, within_site_pairs_mag$bc_dist, method = "spearman")
# })
# 
# p_val_mag <- mean(abs(perm_r_mag) >= abs(obs_r_mag))
# 
# cat("\n=== MAG within-site stratified Mantel ===\n")
# cat(sprintf("Observed Spearman r: %.4f\n", obs_r_mag))
# cat(sprintf("Permutation p-value: %.4f  (n_perm = %d)\n",
#             p_val_mag, n_perm_mag))
# 
# write_csv(
#   tibble(
#     test         = "within_site_stratified_mantel_MAG",
#     r            = obs_r_mag,
#     p            = p_val_mag,
#     permutations = n_perm_mag,
#     n_pairs      = nrow(within_site_pairs_mag),
#     note         = "depth permuted within site blocks only"
#   ),
#   file.path(TAB_DIR, "MAG_Mantel_withinSite_stratified.csv")
# )
# 
# site_cors_mag <- within_site_pairs_mag %>%
#   group_by(site) %>%
#   summarise(
#     n_pairs    = n(),
#     r_spearman = cor(depth_dist, bc_dist, method = "spearman"),
#     p_value    = tryCatch(
#       cor.test(depth_dist, bc_dist, method = "spearman", exact = FALSE)$p.value,
#       error = function(e) NA_real_
#     ),
#     .groups = "drop"
#   )
# write_csv(site_cors_mag,
#           file.path(TAB_DIR, "MAG_Mantel_withinSite_perSite.csv"))
# 
# cat("\n=== MAG per-site Spearman r (depth vs BC distance) ===\n")
# print(as.data.frame(site_cors_mag), digits = 3)
# 
# # --- Plot: enforce same look and axis ranges as sediment 'p_within_mantel' ----
# x_max_mag <- max(within_site_pairs_mag$depth_dist, na.rm = TRUE)
# y_max_mag <- max(within_site_pairs_mag$bc_dist,    na.rm = TRUE)
# 
# site_mantel_anno_mag <- within_site_pairs_mag %>%
#   group_by(site) %>%
#   summarise(
#     r_site = cor(bc_dist, depth_dist, method = "spearman"),
#     p_site = tryCatch(
#       cor.test(bc_dist, depth_dist, method = "spearman", exact = FALSE)$p.value,
#       error = function(e) NA_real_
#     ),
#     n      = n(),
#     .groups = "drop"
#   ) %>%
#   mutate(
#     label = sprintf(
#       "%s: r=%.2f, p=%s (n=%d)",
#       site, r_site,
#       ifelse(p_site < 0.001, "<0.001", sprintf("%.3f", p_site)),
#       n
#     ),
#     y_pos = c(0.16, 0.22, 0.28)[match(site, c("J1", "J3", "J4"))]
#   )
# 
# p_within_mantel_mag <- ggplot(
#   within_site_pairs_mag,
#   aes(x = depth_dist, y = bc_dist, colour = site, shape = site)
# ) +
#   geom_smooth(
#     aes(group = site, fill = site),
#     method      = "lm",
#     se          = TRUE,
#     linewidth   = 0.8,
#     alpha       = 0.12,
#     show.legend = FALSE
#   ) +
#   geom_point(aes(fill = site),
#              colour = "black",
#              alpha  = 0.55,
#              size   = 2) +
#   geom_text(
#     data  = site_mantel_anno_mag,
#     aes(x = x_max_mag * 0.98,
#         y = y_pos,
#         label = label,
#         colour = site),
#     hjust       = 1,
#     size        = 3,
#     fontface    = "italic",
#     show.legend = FALSE
#   ) +
#   annotate(
#     "label",
#     x          = 1,
#     y          = y_max_mag * 0.97,
#     hjust      = 0,
#     vjust      = 1,
#     size       = 3.2,
#     colour     = "grey10",
#     fill       = alpha("white", 0.8),
#     label.size = 0.25,
#     label      = sprintf(
#       "Pooled within-site Mantel\nr = %.3f,  p = %.4f  (n=%d pairs, %d perms)",
#       obs_r_mag, p_val_mag, nrow(within_site_pairs_mag), n_perm_mag
#     )
#   ) +
#   scale_colour_manual(values = cols_site, name = "Site") +
#   scale_fill_manual(values = cols_site, guide = "none") +
#   scale_shape_manual(values = c(J1 = 21, J3 = 22, J4 = 24), name = "Site") +
#   labs(
#     title    = "Within-site depth–community distance (MAG profiles)",
#     subtitle = "Transient environment only — site confound removed by stratification",
#     x        = "Depth distance within site (cm)",
#     y        = "Bray–Curtis dissimilarity",
#     caption  = paste0(
#       "Each point = one pair of Transient samples from the same site (MAG community).  ",
#       "Spearman r and p per site from cor.test(); pooled r and p from stratified ",
#       "permutation test (depth shuffled within site blocks only, 9,999 permutations).  ",
#       "Lines = per-site OLS fits with 95% CI.  ",
#       "Screening only — no aDNA damage authentication."
#     )
#   ) +
#   theme_fig1 +
#   theme(
#     plot.caption   = element_text(size = 7, colour = "grey50", lineheight = 1.3),
#     legend.position = "none"
#   )
# 
# save_panel(p_within_mantel_mag, "MAG_FigS_within_site_mantel", w = 3, h = 3)

# ---------------- MAG: Level 5 — distance to Marine/FW centroids (succession) ----
# meta columns: sample, Site_clean, EnvironmentCombined, depth_mid_cm, sample_dup

# # Within-site Marine and Freshwater reference sets
# marine_by_site_mag <- meta %>%
#   filter(EnvironmentCombined == "Marine") %>%
#   group_by(Site_clean) %>%
#   summarise(refs = list(sample_dup), .groups = "drop")
# 
# fresh_by_site_mag <- meta %>%
#   filter(EnvironmentCombined == "Freshwater") %>%
#   group_by(Site_clean) %>%
#   summarise(refs = list(sample_dup), .groups = "drop")
# 
# get_refs_mag <- function(lookup, site_val) {
#   idx <- which(as.character(lookup$Site_clean) == as.character(site_val))
#   if (length(idx) == 0) character(0) else lookup$refs[[idx]]
# }
# 
# # Transient meta for MAGs — must use EnvironmentCombined + Site_clean + depth_mid_cm
# trans_meta_mag <- meta %>% filter(EnvironmentCombined == "Transient")
# 
# # Transient-only depth correlations (within-site)
# dist_corrected_mag <- lapply(seq_len(nrow(trans_meta_mag)), function(i) {
#   s      <- trans_meta_mag$sample_dup[i]
#   site_i <- as.character(trans_meta_mag$Site_clean[i])
#   
#   d_mar <- {
#     r <- get_refs_mag(marine_by_site_mag, site_i)
#     if (length(r) > 0) mean(bc_full_mag[s, r, drop = FALSE]) else NA_real_
#   }
#   d_fw <- {
#     r <- get_refs_mag(fresh_by_site_mag, site_i)
#     if (length(r) > 0) mean(bc_full_mag[s, r, drop = FALSE]) else NA_real_
#   }
#   
#   mar_frac <- if (!is.na(d_mar) && !is.na(d_fw)) {
#     (1 - d_mar) / ((1 - d_mar) + (1 - d_fw))
#   } else NA_real_
#   
#   data.frame(
#     sample          = s,
#     Site_clean      = site_i,
#     depth_mid_cm    = trans_meta_mag$depth_mid_cm[i],
#     mean_bc_marine  = round(d_mar, 3),
#     mean_bc_fresh   = round(d_fw,  3),
#     marine_fraction = round(mar_frac, 3),
#     has_marine_ref  = !is.na(d_mar)
#   )
# }) %>% bind_rows()
# 
# corrected_site_cor_mag <- dist_corrected_mag %>%
#   filter(has_marine_ref) %>%
#   group_by(Site_clean) %>%
#   summarise(
#     n            = n(),
#     rho_mar_frac = suppressWarnings(
#       cor(marine_fraction, depth_mid_cm, method = "spearman",
#           use = "complete.obs")
#     ),
#     p_mar_frac   = suppressWarnings(
#       cor.test(marine_fraction, depth_mid_cm,
#                method = "spearman", exact = FALSE)$p.value
#     ),
#     rho_fresh    = suppressWarnings(
#       cor(mean_bc_fresh, depth_mid_cm, method = "spearman",
#           use = "complete.obs")
#     ),
#     p_fresh      = suppressWarnings(
#       cor.test(mean_bc_fresh, depth_mid_cm,
#                method = "spearman", exact = FALSE)$p.value
#     ),
#     .groups = "drop"
#   )
# 
# write_csv(dist_corrected_mag,
#           file.path(TAB_DIR, "MAG_DistToCentroids.csv"))
# write_csv(corrected_site_cor_mag,
#           file.path(TAB_DIR, "MAG_CentroidCorrelation_withinSite.csv"))
# 
# # J1 FW-only correlation
# j1_df_mag <- dist_corrected_mag %>% filter(Site_clean == "J1")
# ct_j1_mag <- suppressWarnings(
#   cor.test(j1_df_mag$mean_bc_fresh, j1_df_mag$depth_mid_cm,
#            method = "spearman", exact = FALSE)
# )
# 
# # --- Build full succession object for MAGs, matching sediment version -------
# build_succession_mag <- function(site_id) {
#   mar_ref <- meta$sample_dup[
#     meta$Site_clean == site_id & meta$EnvironmentCombined == "Marine"
#   ]
#   fw_ref  <- meta$sample_dup[
#     meta$Site_clean == site_id & meta$EnvironmentCombined == "Freshwater"
#   ]
#   
#   df <- meta %>%
#     filter(Site_clean == site_id) %>%
#     arrange(depth_mid_cm)
#   
#   df$dist_marine <- if (length(mar_ref) > 0)
#     rowMeans(bc_full_mag[df$sample_dup, mar_ref, drop = FALSE]) else NA_real_
#   
#   df$dist_freshwater <- if (length(fw_ref) > 0)
#     rowMeans(bc_full_mag[df$sample_dup, fw_ref, drop = FALSE]) else NA_real_
#   
#   df$marine_frac <- if (length(mar_ref) > 0 && length(fw_ref) > 0)
#     round((1 - df$dist_marine) /
#             ((1 - df$dist_marine) + (1 - df$dist_freshwater)), 3) else NA_real_
#   
#   df
# }
# 
# succession_all_mag <- bind_rows(
#   build_succession_mag("J3"),
#   build_succession_mag("J4"),
#   build_succession_mag("J1")
# ) %>%
#   mutate(
#     EnvironmentCombined = factor(EnvironmentCombined, levels = env_order),
#     Site_clean          = factor(Site_clean, levels = c("J3", "J4", "J1"))
#   )
# 
# write_csv(succession_all_mag,
#           file.path(TAB_DIR, "MAG_Succession_allSamples.csv"))
# 
# # ---------------- MAG: Level 5 — distance to Marine/FW centroids (succession) ----
# # meta columns: sample, Site_clean, EnvironmentCombined, depth_mid_cm, sample_dup
# 
# # ... keep your existing code above here unchanged (marine_by_site_mag, fresh_by_site_mag,
# # get_refs_mag, trans_meta_mag, dist_corrected_mag, corrected_site_cor_mag, j1_df_mag,
# # ct_j1_mag, build_succession_mag, succession_all_mag, etc.) ...
# 
# # ---- Shared settings: y-limits and dashed horizontal line -------------------
# y_lim_ko <- c(0.3, 1.0)
# 
# # Helper to format labels
# fmt_ann_ko <- function(row) {
#   sprintf(
#     "marine frac: \u03c1=%.2f, p=%s\nFW dist: \u03c1=%.2f, p=%s",
#     row$rho_mar_frac,
#     ifelse(row$p_mar_frac < 0.001, "<0.001", sprintf("%.3f", row$p_mar_frac)),
#     row$rho_fresh,
#     ifelse(row$p_fresh    < 0.001, "<0.001", sprintf("%.3f", row$p_fresh))
#   )
# }
# 
# ann_df_ko <- corrected_site_cor_ko %>%
#   filter(site %in% c("J3", "J4")) %>%
#   rowwise() %>%
#   mutate(label = fmt_ann_ko(pick(everything()))) %>%
#   ungroup() %>%
#   mutate(site = factor(site, levels = c("J3", "J4", "J1")))
# 
# ann_df_ko_J3 <- ann_df_ko %>% filter(site == "J3")
# ann_df_ko_J4 <- ann_df_ko %>% filter(site == "J4")
# 
# # ── J3 KO: marine similarity fraction vs depth ───────────────────────────────
# p_J3_frac_ko <- succession_all_ko %>%
#   filter(site == "J3", !is.na(marine_frac)) %>%
#   ggplot(aes(x = depth_cm, y = marine_frac, fill = environment)) +
#   geom_hline(yintercept = 0.5, linetype = "dotted",
#              colour = "grey55", linewidth = 0.5) +
#   geom_smooth(
#     aes(group = 1),
#     method    = "lm", se = TRUE,
#     colour    = "grey20", fill = "grey70",
#     linewidth = 0.7, alpha = 0.15, linetype = "dashed"
#   ) +
#   geom_point(size = 3, alpha = 0.9, pch = 24,        # triangles
#              colour = "grey25", stroke = 0.3) +
#   geom_text(
#     data        = ann_df_ko_J3,
#     aes(label   = label),
#     x           = min(succession_all_ko$depth_cm[succession_all_ko$site == "J3"]),
#     y           = y_lim_ko[1],
#     hjust       = 0, vjust = 0,
#     inherit.aes = FALSE,
#     size        = 2.6, colour = "grey25", fontface = "italic"
#   ) +
#   scale_fill_manual(values = cols_env, name = "Environment") +
#   scale_y_continuous(
#     limits = y_lim_ko,
#     breaks = seq(0.3, 1.0, by = 0.1)
#   ) +
#   labs(
#     x = "Sediment depth (cm)",
#     y = "Marine similarity fraction (KO Hellinger)",
#     subtitle = sprintf(
#       "J3 (n=%d)",
#       sum(succession_all_ko$site == "J3" & !is.na(succession_all_ko$marine_frac))
#     )
#   ) +
#   theme_fig1 +
#   theme(
#     legend.position = "none",
#     axis.text.x     = element_text(angle = 45, hjust = 1)
#   )
# 
# ggsave(file.path(FIG_DIR, "KO_succession_J3_2.svg"),
#        p_J3_frac_ko, width = 2.5, height = 2.5)
# ggsave(file.path(FIG_DIR, "KO_succession_J3_2.png"),
#        p_J3_frac_ko, width = 2.5, height = 2.5, dpi = 300)
# 
# # ── J4 KO: marine similarity fraction vs depth ───────────────────────────────
# p_J4_frac_ko <- succession_all_ko %>%
#   filter(site == "J4", !is.na(marine_frac)) %>%
#   ggplot(aes(x = depth_cm, y = marine_frac, fill = environment)) +
#   geom_hline(yintercept = 0.5, linetype = "dotted",
#              colour = "grey55", linewidth = 0.5) +
#   geom_smooth(
#     aes(group = 1),
#     method    = "lm", se = TRUE,
#     colour    = "grey20", fill = "grey70",
#     linewidth = 0.7, alpha = 0.15, linetype = "dashed"
#   ) +
#   geom_point(size = 3, alpha = 0.9, pch = 22,        # squares
#              colour = "grey25", stroke = 0.3) +
#   geom_text(
#     data        = ann_df_ko_J4,
#     aes(label   = label),
#     x           = min(succession_all_ko$depth_cm[succession_all_ko$site == "J4"]),
#     y           = y_lim_ko[1],
#     hjust       = 0, vjust = 0,
#     inherit.aes = FALSE,
#     size        = 2.6, colour = "grey25", fontface = "italic"
#   ) +
#   scale_fill_manual(values = cols_env, name = "Environment") +
#   scale_y_continuous(
#     limits = y_lim_ko,
#     breaks = seq(0.3, 1.0, by = 0.1)
#   ) +
#   labs(
#     x = "Sediment depth (cm)",
#     y = "Marine similarity fraction (KO Hellinger)",
#     subtitle = sprintf(
#       "J4 (n=%d)",
#       sum(succession_all_ko$site == "J4" & !is.na(succession_all_ko$marine_frac))
#     )
#   ) +
#   theme_fig1 +
#   theme(
#     legend.position = "none",
#     axis.text.x     = element_text(angle = 45, hjust = 1)
#   )
# 
# ggsave(file.path(FIG_DIR, "KO_succession_J4_2.svg"),
#        p_J4_frac_ko, width = 2.5, height = 2.5)
# ggsave(file.path(FIG_DIR, "KO_succession_J4_2.png"),
#        p_J4_frac_ko, width = 2.5, height = 2.5, dpi = 300)
# 
# # ── J1 KO: FW similarity fraction vs depth (no Marine ref) ───────────────────
# j1_ko <- succession_all_ko %>%
#   filter(site == "J1") %>%
#   mutate(fw_similarity = 1 - dist_freshwater)
# 
# # ct_j1_ko should be computed earlier from dist_corrected_ko; re-use it here.
# 
# p_J1_fw_ko <- j1_ko %>%
#   ggplot(aes(x = depth_cm, y = fw_similarity, fill = environment)) +
#   geom_hline(yintercept = 0.5, linetype = "dotted",
#              colour = "grey55", linewidth = 0.5) +
#   geom_smooth(
#     method    = "lm", se = TRUE,
#     colour    = "grey20", fill = "grey70",
#     linewidth = 0.7, alpha = 0.15, linetype = "dashed"
#   ) +
#   geom_point(size = 3, alpha = 0.9, pch = 21,        # circles
#              colour = "grey25", stroke = 0.3) +
#   annotate(
#     "text",
#     x       = min(j1_ko$depth_cm),
#     y       = y_lim_ko[2] * 0.97,
#     hjust   = 0, vjust = 1,
#     size    = 2.8,
#     colour  = "grey20",
#     fontface = "italic",
#     label   = sprintf(
#       "FW dist: \u03c1=%.2f, p=%s\n(no Marine ref at J1)",
#       ct_j1_ko$estimate,
#       ifelse(ct_j1_ko$p.value < 0.001,
#              "<0.001", sprintf("%.3f", ct_j1_ko$p.value))
#     )
#   ) +
#   scale_fill_manual(values = cols_env, name = "Environment") +
#   scale_y_continuous(
#     limits = y_lim_ko,
#     breaks = seq(0.3, 1.0, by = 0.1)
#   ) +
#   labs(
#     x = "Sediment depth (cm)",
#     y = "Freshwater similarity fraction (KO Hellinger)",
#     subtitle = sprintf(
#       "J1 (n=%d, freshwater-only endmember)", nrow(j1_ko)
#     )
#   ) +
#   theme_fig1 +
#   theme(
#     legend.position = "none",
#     axis.text.x     = element_text(angle = 45, hjust = 1)
#   )
# 
# ggsave(file.path(FIG_DIR, "KO_succession_J1_2.svg"),
#        p_J1_fw_ko, width = 2.5, height = 2.5)
# ggsave(file.path(FIG_DIR, "KO_succession_J1_2.png"),
#        p_J1_fw_ko, width = 2.5, height = 2.5, dpi = 300)
# =============================================================================
# SECTION 7: per-MAG depth response — Stouffer meta-analysis + diagnostics
#
# Strategy:
#   1. Per-site Spearman of MAG RPM vs sediment depth (Transient only)
#   2. Stouffer combine across sites where per-site n ≥ 5 (primary)
#                                  and n ≥ 3 (sensitivity)
#   3. BH adjust across MAGs
#   4. Site-adjusted LM as orthogonal robustness check
#   5. Rank-violation diagnostic for Stouffer-significant MAGs
#   6. (Optional) downstream heatmap of all 23 MAGs grouped by direction
# =============================================================================
# Floor for the per-site Spearman test
N_PRIMARY <- 5   # primary analysis
N_SENS    <- 3   # sensitivity supplementary

# ── 7.0  Long-format MAG × sample table (Transient only, non-zero RPM) ───────

mag_trans_long <- mag_mat_rpm[trans_meta_mag$sample_dup, , drop = FALSE] %>%
  as.data.frame() %>%
  rownames_to_column("sample") %>%
  pivot_longer(-sample, names_to = "bin", values_to = "rpm") %>%
  left_join(
    trans_meta_mag %>% select(sample = sample_dup, site, depth_cm),
    by = "sample"
  ) %>%
  filter(rpm > 0)

cat(sprintf("\nMAG × Transient long table: %d non-zero rows\n",
            nrow(mag_trans_long)))

# ── 7.1  Per-site Spearman correlations ──────────────────────────────────────

per_site_cor <- function(min_n) {
  mag_trans_long %>%
    group_by(site, bin) %>%
    summarise(
      n_samples = n_distinct(sample),
      rho_site = suppressWarnings(
        cor(rpm, depth_cm, method = "spearman", use = "complete.obs")
      ),
      p_site = suppressWarnings(
        cor.test(rpm, depth_cm, method = "spearman", exact = FALSE)$p.value
      ),
      .groups = "drop"
    ) %>%
    filter(
      n_samples >= min_n,
      !is.na(rho_site),
      is.finite(rho_site),
      abs(rho_site) < 1.0   # drop degenerate perfect-correlation cases
    )
}

mag_site_cor_primary <- per_site_cor(N_PRIMARY)
mag_site_cor_sens    <- per_site_cor(N_SENS)

cat(sprintf("MAG-site tests at n>=%d: %d (primary)\n",
            N_PRIMARY, nrow(mag_site_cor_primary)))
cat(sprintf("MAG-site tests at n>=%d: %d (sensitivity)\n",
            N_SENS,    nrow(mag_site_cor_sens)))

# write_csv(mag_site_cor_primary,
#           file.path(out_tab, "MAG_perSite_Spearman_primary_n5.csv"))
# write_csv(mag_site_cor_sens,
#           file.path(out_tab, "MAG_perSite_Spearman_sensitivity_n3.csv"))

# ── 7.2  Stouffer meta-analysis across sites ─────────────────────────────────
stouffer_combine <- function(site_cor_df) {
  site_cor_df %>%
    group_by(bin) %>%
    filter(n() >= 2) %>%  # require ≥2 sites per MAG
    summarise(
      n_sites    = n(),
      sites_used = paste(sort(as.character(site)), collapse = "+"),
      # Fisher-z pooled effect (mean_rho)
      mean_rho   = tanh(mean(atanh(rho_site), na.rm = TRUE)),
      stouffer_z = {
        z_i <- qnorm(1 - pmax(p_site, 1e-10) / 2) * sign(rho_site)
        sum(z_i, na.rm = TRUE) / sqrt(n())
      },
      .groups = "drop"
    ) %>%
    mutate(
      stouffer_p = 2 * pnorm(-abs(stouffer_z)),
      p_adj      = p.adjust(stouffer_p, method = "BH"),
      direction  = if_else(mean_rho > 0,
                           "Increases with depth",
                           "Decreases with depth")
    ) %>%
    arrange(p_adj, desc(abs(mean_rho)))
}

stouffer_mag      <- stouffer_combine(mag_site_cor_primary)
stouffer_mag_sens <- stouffer_combine(mag_site_cor_sens)

cat(sprintf(
  "\nStouffer-combined MAGs (>=2 sites at n>=%d): %d\n",
  N_PRIMARY, nrow(stouffer_mag)
))
cat(sprintf(
  "Stouffer-combined MAGs (>=2 sites at n>=%d): %d  [sensitivity]\n",
  N_SENS, nrow(stouffer_mag_sens)
))

stouffer_mag_sig <- stouffer_mag %>% filter(p_adj < 0.10)

cat(sprintf("MAG Stouffer BH<0.10 (primary): %d\n", nrow(stouffer_mag_sig)))
if (nrow(stouffer_mag_sig) > 0) {
  cat("\nStouffer-significant MAGs (primary, n>=5 per site):\n")
  print(as.data.frame(stouffer_mag_sig), digits = 3)
}

# write_csv(stouffer_mag,
#           file.path(out_tab, "MAG_withinSite_Stouffer_primary.csv"))
# write_csv(stouffer_mag_sens,
#           file.path(out_tab, "MAG_withinSite_Stouffer_sensitivity_n3.csv"))

# ── 7.3  Site-adjusted LM robustness check ───────────────────────────────────
mag_lm <- mag_trans_long %>%
  group_by(bin) %>%
  filter(n_distinct(site) >= 2, n_distinct(sample) >= 8) %>%
  group_modify(~ {
    fit <- tryCatch(lm(rpm ~ depth_cm + site, data = .x),
                    error = function(e) NULL)
    if (is.null(fit)) {
      return(tibble(depth_coef = NA_real_, depth_p = NA_real_))
    }
    co <- summary(fit)$coefficients
    if (!"depth_cm" %in% rownames(co)) {
      return(tibble(depth_coef = NA_real_, depth_p = NA_real_))
    }
    tibble(
      depth_coef = co["depth_cm", "Estimate"],
      depth_p    = co["depth_cm", "Pr(>|t|)"]
    )
  }) %>%
  ungroup() %>%
  filter(!is.na(depth_p)) %>%
  mutate(p_adj_lm = p.adjust(depth_p, method = "BH"))

cat(sprintf(
  "\nMAGs testable in site-adjusted LM (>=2 sites, >=8 samples): %d\n",
  nrow(mag_lm)
))

# write_csv(mag_lm, file.path(out_tab, "MAG_withinSite_LM.csv"))

# Robustness flag: Stouffer BH<0.10 AND LM BH<0.10
lm_sig_mags <- mag_lm %>%
  filter(p_adj_lm < 0.10) %>%
  pull(bin)

stouffer_mag <- stouffer_mag %>%
  left_join(mag_lm %>% select(bin, depth_coef, depth_p, p_adj_lm),
            by = "bin") %>%
  mutate(robust = bin %in% lm_sig_mags & bin %in% stouffer_mag_sig$bin)

cat(sprintf(
  "Robust MAGs (Stouffer BH<0.10 + LM BH<0.10): %d\n",
  sum(stouffer_mag$robust, na.rm = TRUE)
))

if (any(stouffer_mag$robust, na.rm = TRUE)) {
  cat("\nRobust MAGs:\n")
  print(stouffer_mag %>% filter(robust) %>% as.data.frame(), digits = 3)
}

# write_csv(stouffer_mag,
#           file.path(out_tab, "MAG_withinSite_Stouffer_primary_withLM.csv"))

# ── 7.4  Rank-violation diagnostic for Stouffer-significant MAGs ─────────────
# NOTE: This is intentionally strict — it tests how close each bin × site
#       is to a *perfect* monotone rank relationship, not just Spearman r.

if (nrow(stouffer_mag_sig) > 0) {
  
  rank_check_mag <- mag_trans_long %>%
    filter(bin %in% stouffer_mag_sig$bin) %>%
    group_by(bin, site) %>%
    mutate(
      rank_depth   = rank(depth_cm, ties.method = "average"),
      rank_rpm     = rank(rpm,      ties.method = "average"),
      n_here       = n(),
      # For each site, compute the expected rank_rpm under perfect monotonicity
      # given the site's own rho sign
      rho_local    = suppressWarnings(cor(rank_depth, rank_rpm, method = "spearman")),
      expected_rpm = if_else(rho_local >= 0, rank_depth, n_here + 1 - rank_depth),
      violation    = abs(expected_rpm - rank_rpm) > 0.5
    ) %>%
    summarise(
      n_samples     = n(),
      n_violations  = sum(violation),
      frac_violated = round(n_violations / n_samples, 2),
      .groups = "drop"
    )
  
  rank_check_mag_wide <- rank_check_mag %>%
    pivot_wider(
      id_cols    = bin,
      names_from = site,
      values_from = c(n_samples, n_violations, frac_violated),
      names_glue = "{.value}_{site}"
    ) %>%
    left_join(
      stouffer_mag_sig %>%
        select(bin, mean_rho, stouffer_z, p_adj, direction),
      by = "bin"
    ) %>%
    rowwise() %>%
    mutate(
      max_frac_violated = max(c_across(starts_with("frac_violated_")),
                              na.rm = TRUE),
      noise_flag = case_when(
        max_frac_violated >= 0.80 ~
          "HIGH NOISE — direction only, not gradient",
        max_frac_violated >= 0.50 ~
          "MODERATE NOISE — directional but noisy",
        TRUE ~ "ACCEPTABLE"
      )
    ) %>%
    ungroup() %>%
    arrange(max_frac_violated)
  
  cat("\n── Rank-violation check (Stouffer-sig MAGs) ──\n")
  print(
    rank_check_mag_wide %>%
      select(bin, mean_rho, direction, max_frac_violated, noise_flag),
    n = Inf
  )
  
  # write_csv(rank_check_mag_wide,
  #           file.path(out_tab, "MAG_DIAG_rankviolations.csv"))
}

loo_stability <- mag_trans_long %>%
  filter(bin %in% stouffer_mag_sig$bin) %>%
  group_by(bin, site) %>%
  filter(n() >= 4) %>%  # need ≥4 to drop one and still have ≥3
  summarise(
    n_samples = n(),
    rho_full  = cor(rpm, depth_cm, method = "spearman"),
    loo_rhos  = list(sapply(seq_len(n()), function(i)
      cor(rpm[-i], depth_cm[-i], method = "spearman"))),
    .groups = "drop"
  ) %>%
  mutate(
    rho_loo_min   = sapply(loo_rhos, min),
    rho_loo_max   = sapply(loo_rhos, max),
    sign_flips    = sapply(loo_rhos, function(r) sign(min(r)) != sign(max(r))),
    rho_loo_range = rho_loo_max - rho_loo_min
  ) %>%
  select(-loo_rhos)

# =============================================================================
# 7.5  Heatmap of all 23 MAGs, grouped by depth-trend direction
# =============================================================================

# --- Taxonomy labels --------------------------------------------------------
mag_tax <- read.csv("../Tabels_MAGS/taxonomy/gtdb_all_summary.csv") %>%
  mutate(bin = user_genome) %>%
  mutate(
    gtdb_genus   = ifelse(is.na(gtdb_genus)   | gtdb_genus   == "", NA, gtdb_genus),
    gtdb_species = ifelse(is.na(gtdb_species) | gtdb_species == "", NA, gtdb_species)
  )

mag_labels <- tibble(bin = colnames(mag_mat_rpm)) %>%
  left_join(
    mag_tax %>% select(bin, gtdb_genus, gtdb_species, gtdb_phylum, domain),
    by = "bin"
  ) %>%
  mutate(
    # Short tag for disambiguating same-genus rows
    short_bin = sub(".*_(bin\\.\\d+)$", "\\1", bin),
    short_bin = ifelse(short_bin == bin,
                       substr(bin, nchar(bin) - 5, nchar(bin)),
                       short_bin),
    display = case_when(
      !is.na(gtdb_species) ~ paste0(gtdb_species, " [", short_bin, "]"),
      !is.na(gtdb_genus)   ~ paste0(gtdb_genus,   " [", short_bin, "]"),
      !is.na(gtdb_phylum)  ~ paste0(gtdb_phylum,  " [", short_bin, "]"),
      TRUE                 ~ paste0(domain,       " [", short_bin, "]")
    )
  )

missing_tax <- setdiff(colnames(mag_mat_rpm), mag_labels$bin)
if (length(missing_tax) > 0) {
  cat("WARNING — MAGs missing from taxonomy table:\n"); print(missing_tax)
}

# --- One canonical ordering of all 23 MAGs ----------------------------------
mag_order_df <- mag_labels %>%
  left_join(stouffer_mag %>% select(bin, mean_rho, p_adj, robust), by = "bin") %>%
  mutate(
    trend_group = case_when(
      is.na(mean_rho) ~ "Not testable",
      mean_rho < 0    ~ "Decreases with depth",
      mean_rho > 0    ~ "Increases with depth"
    ),
    trend_group = factor(trend_group,
                         levels = c("Decreases with depth",
                                    "Increases with depth",
                                    "Not testable")),
    is_sig = !is.na(p_adj) & p_adj < 0.10,
    label  = case_when(
      is_sig & (!is.na(robust) & robust) ~ paste0(display, " **"),
      is_sig                             ~ paste0(display, " *"),
      TRUE                                ~ display
    )
  ) %>%
  arrange(trend_group, mean_rho) %>%
  mutate(row_id = row_number())

n_decr <- sum(mag_order_df$trend_group == "Decreases with depth")
n_incr <- sum(mag_order_df$trend_group == "Increases with depth")
n_unt  <- sum(mag_order_df$trend_group == "Not testable")
n_sig  <- sum(mag_order_df$is_sig)

cat(sprintf("\nHeatmap composition: %d total | %d decreasing | %d increasing | %d not testable | %d sig (*)\n",
            nrow(mag_order_df), n_decr, n_incr, n_unt, n_sig))

# --- Sample order: by site (J1, J3, J4), shallow → deep within site ---------
sample_meta_plot <- trans_meta_mag %>%
  mutate(site = factor(site, levels = c("J1", "J3", "J4"))) %>%
  arrange(site, depth_cm) %>%
  mutate(depth_lab = sprintf("%.0f", depth_cm))

sample_order_mag <- sample_meta_plot$sample_dup

# --- Heatmap long-form (z-scored per MAG across Transient samples) ----------
heat_mag_all <- mag_mat_rpm[sample_order_mag, mag_order_df$bin, drop = FALSE] %>%
  as.data.frame() %>%
  rownames_to_column("sample_dup") %>%
  pivot_longer(-sample_dup, names_to = "bin", values_to = "rpm") %>%
  left_join(sample_meta_plot %>% select(sample_dup, site, depth_cm, depth_lab),
            by = "sample_dup") %>%
  left_join(mag_order_df %>% select(bin, label, row_id, trend_group, is_sig),
            by = "bin") %>%
  group_by(bin) %>%
  mutate(
    z       = as.numeric(scale(rpm)),
    z_clamp = pmax(pmin(z, 3), -3)
  ) %>%
  ungroup() %>%
  mutate(sample_f = factor(sample_dup, levels = sample_order_mag))

# --- Group divider y-positions ----------------------------------------------
divider_lines <- c(
  if (n_decr > 0 && n_incr > 0)        n_decr + 0.5,
  if (n_decr + n_incr < nrow(mag_order_df)) n_decr + n_incr + 0.5
)

# --- Left strip showing trend-group bands -----------------------------------
trend_strip <- mag_order_df %>%
  group_by(trend_group) %>%
  summarise(y_min = min(row_id), y_max = max(row_id), .groups = "drop") %>%
  mutate(label = recode(trend_group,
                        "Decreases with depth" = "\u2193 decreases\nwith depth",
                        "Increases with depth" = "\u2191 increases\nwith depth",
                        "Not testable"         = "not\ntestable"))

p_strip <- ggplot(trend_strip) +
  geom_rect(aes(xmin = 0, xmax = 1,
                ymin = y_min - 0.5, ymax = y_max + 0.5,
                fill = trend_group), alpha = 0.55) +
  geom_text(aes(x = 0.5, y = (y_min + y_max) / 2, label = label),
            size = 2.7, fontface = "italic",
            colour = "grey15", lineheight = 0.9) +
  scale_fill_manual(values = c(
    "Decreases with depth" = "#C7E1D4",
    "Increases with depth" = "#E1D4EC",
    "Not testable"         = "grey92"
  ), guide = "none") +
  scale_y_reverse(limits = c(nrow(mag_order_df) + 0.5, 0.5),
                  expand = c(0, 0)) +
  scale_x_continuous(expand = c(0, 0)) +
  theme_void()

# --- Main heatmap -----------------------------------------------------------
p_main <- ggplot(heat_mag_all,
                 aes(x = sample_f, y = row_id, fill = z_clamp)) +
  geom_tile(colour = "darkgrey", linewidth = 0.15) +
  facet_grid(~ site, scales = "free_x", space = "free_x") +
  geom_hline(yintercept = divider_lines,
             colour = "grey25", linewidth = 0.4, linetype = "dashed") +
  scale_y_reverse(
    breaks = mag_order_df$row_id,
    labels = mag_order_df$label,
    expand = c(0, 0)
  ) +
  scale_x_discrete(
    # Show depth value at first and last sample of each facet only
    breaks = function(x) x[c(1, length(x))],
    labels = function(b) sample_meta_plot$depth_lab[match(b, sample_meta_plot$sample_dup)],
    expand = c(0, 0)
  ) +
  scale_fill_gradient2(
    name = "z-score\nper MAG",
    low = "#075A3A", mid = "white", high = "#431C53",
    midpoint = 0, limits = c(-3, 3), oob = scales::squish,
    breaks = c(-3, 0, 3),
    labels = c("\u2264 -3", "0", "\u2265 +3"),
    guide = guide_colorbar(
      barheight = unit(3.2, "cm"), barwidth = unit(0.3, "cm"),
      frame.colour = "grey70", frame.linewidth = 0.3,
      ticks.colour = "grey40"
    )
  ) +
  labs(x = "Sediment depth (cm), shallow \u2192 deep within site",
       y = NULL) +
  theme_fig1 +
  theme(
    axis.text.x      = element_text(size = 12, angle = 0, hjust = 0.5),
    axis.text.y      = element_text(size = 12, face = "italic"),
    strip.background = element_rect(fill = "grey95", colour = NA),
    strip.text       = element_text(size = 10, face = "plain"),
    panel.border     = element_rect(colour = "grey70", fill = NA,
                                    linewidth = 0.4),
    panel.spacing.x  = unit(2, "pt"),
    legend.position  = "right",
    legend.title     = element_text(size = 9, lineheight = 1.0),
    legend.text      = element_text(size = 8)
  )

# --- Assemble strip + heatmap -----------------------------------------------
p_mag_heat_all <- p_strip + p_main +
  plot_layout(widths = c(0.10, 1)) +
  plot_annotation(
    title    = "MAG abundance across Transient samples",
    subtitle = sprintf(
      "%d authenticated MAGs; rows ordered by within-site depth trend (Stouffer meta-analysis). * BH-p<0.10; ** also LM-robust.",
      nrow(mag_order_df)
    ),
    theme = theme(
      plot.title    = element_blank(),
      plot.subtitle = element_blank()
    )
  )

# ggsave(file.path(out_fig, "MAG_heatmap_allMAGs_trendgrouped.png"),
#        p_mag_heat_all, width = 9, height = 6, dpi = 300)
# ggsave(file.path(out_fig, "MAG_heatmap_allMAGs_trendgrouped.svg"),
#        p_mag_heat_all, width = 9, height = 6)

cat("Heatmap saved.\n")
# significant overall depth trend across sites under your BH<0.10 threshold.
# ── 7.6  Save Section 7 snapshot for manuscript ──────────────────────────────
saveRDS(
  list(
    stouffer_mag         = stouffer_mag,
    stouffer_mag_sens    = stouffer_mag_sens,
    stouffer_mag_sig     = stouffer_mag_sig,
    mag_lm               = mag_lm,
    mag_order_df         = mag_order_df,
    rank_check           = if (exists("rank_check_mag_wide")) rank_check_mag_wide else NULL,
    settings = list(
      n_primary = N_PRIMARY,
      n_sens    = N_SENS,
      bh_thresh = 0.10
    )
  ),
  file.path(out_rds, "MAG_backmap_section7_snapshot.rds")
)


suppressPackageStartupMessages(library(tidyverse))

snap <- readRDS(file.path(out_rds,"MAG_clustering_taxonomy_snapshot.rds"))
mht  <- snap$mag_hc_tax   # already joins QC + GTDB + cluster

lookup <- mht %>%
  distinct(bin, bin_short, domain, gtdb_phylum, gtdb_class, gtdb_order,
           gtdb_family, gtdb_genus, gtdb_species, cluster,
           EnvironmentCombined, CtoT0_mean) %>%
  mutate(
    lowest_defined_taxon = coalesce(gtdb_genus, gtdb_family, gtdb_order,
                                    gtdb_class, gtdb_phylum, "Unclassified"),
    lowest_defined_rank  = case_when(
      !is.na(gtdb_genus)  ~ "genus",
      !is.na(gtdb_family) ~ "family",
      !is.na(gtdb_order)  ~ "order",
      !is.na(gtdb_class)  ~ "class",
      !is.na(gtdb_phylum) ~ "phylum",
      TRUE                ~ "unknown"
    )
  ) %>%
  arrange(desc(domain == "Archaea"),
          gtdb_phylum, gtdb_class, gtdb_order, gtdb_family, gtdb_genus) %>%
  mutate(
    mag_num      = sprintf("%02d", row_number()),
    mag_id       = paste0("JvnMAG_", mag_num),
    display_name = paste0(lowest_defined_taxon, " sp. JvnMAG-", mag_num),
    short_tag    = paste0(str_sub(lowest_defined_taxon, 1, 6), "-", mag_num)
  ) %>%
  mutate(mag_id_assembly = bin) %>%
  select(mag_id, mag_id_assembly, bin_short, display_name, short_tag,
         cluster, domain, gtdb_phylum:gtdb_species,
         lowest_defined_rank, lowest_defined_taxon,
         EnvironmentCombined, CtoT0_mean)

# write_tsv(lookup, file.path(out_tab, "MAG_taxonomy_lookup.tsv"))
# saveRDS(lookup,   file.path(out_rds,"MAG_taxonomy_lookup.rds"))

# Print the three Stouffer-significant MAGs with display names:
stouffer_bins <- c("MaxBin2.SRR27862436.006",
                   "MaxBin2.SRR27753741.009",
                   "MetaBAT2.SRR27753744.3")
lookup %>% filter(bin_short %in% stouffer_bins) %>%
  select(bin_short, display_name, gtdb_phylum, gtdb_class, gtdb_genus)

# =============================================================================
# SECTION 9: Build Supplementary Table S22 — MAG backmapping
# =============================================================================
# Assumes the following are in memory:
#   idx_raw           : long idxstats (cols: sample, mag_id, mapped_reads, ...)
#   mag_mat_rpm       : 37 × 23 matrix, RPM
#   mag_mat_rpkm      : 37 × 23 matrix, RPKM
#   mapping_qc        : per-sample mapping summary
#   stouffer_mag      : per-MAG Stouffer + LM results
#   loo_stability     : per-MAG LOO stability per site
#   common            : the 37 analysis sample IDs
#   meta              : metadata table (cols sample_dup, Site, EnvironmentCombined, depth_cm, ...)
#   snap              : the clustering/taxonomy snapshot from script 04
# =============================================================================

suppressPackageStartupMessages({
  library(openxlsx)
  library(tidyverse)
})

OUT_TAB <- "../2551_Tables/backmap/"
dir.create(OUT_TAB, showWarnings = FALSE, recursive = TRUE)

# ── Load lookup ─────────────────────────────────────────────────────────────
lookup <- readRDS(file.path(out_rds, "MAG_taxonomy_lookup.rds"))

# Helper: long MEGAHIT name → bin_short  (matches your script 04 convention)
to_bin_short <- function(x) {
  sub("^MEGAHIT-(.*)Refined-(SRR[0-9]+)_\\2\\.", "\\1.\\2.", x)
}

key_display <- setNames(lookup$display_name, lookup$bin_short)
rename_mag  <- function(x) unname(key_display[to_bin_short(x)])

# ── Build raw counts matrix (only if not already present) ───────────────────
# CHECK: confirm the count column name in idx_raw — adjust 'mapped_reads' if needed
if (!exists("mag_mat_raw")) {
  mag_mat_raw <- idx_raw %>%
    group_by(sample, mag_id) %>%
    summarise(raw = sum(mapped), .groups = "drop") %>%
    pivot_wider(names_from = mag_id, values_from = raw, values_fill = 0) %>%
    column_to_rownames("sample") %>%
    as.matrix()
  mag_mat_raw <- mag_mat_raw[common, colnames(mag_mat_rpm), drop = FALSE]
}

# Helper: rename matrix columns to display_name and order JvnMAG-01..23
rename_and_order <- function(mat) {
  colnames(mat) <- rename_mag(colnames(mat))
  ord <- intersect(lookup$display_name, colnames(mat))
  mat[, ord, drop = FALSE]
}

# ── S22a: MAG inventory (taxonomy + QC + backmapping summaries) ─────────────
abun_summary <- tibble(
  bin_short          = to_bin_short(colnames(mag_mat_raw)),
  total_mapped_reads = colSums(mag_mat_raw),
  n_samples_detected = colSums(mag_mat_raw > 0),
  prevalence_pct     = round(100 * n_samples_detected / nrow(mag_mat_raw), 1),
  mean_rpkm          = round(colMeans(mag_mat_rpkm), 2),
  max_rpkm           = round(apply(mag_mat_rpkm, 2, max), 2)
)

# Pull MAG-level QC from the taxonomy snapshot
# CHECK: column names in snap$mag_hc_tax — adjust if different
mag_qc <- snap$mag_hc_tax %>%
  mutate(bin_short = to_bin_short(bin)) %>%
  select(bin_short,
         any_of(c("completeness", "redundancy", "contamination",
                  "genome_size", "Genome_Size",
                  "n_contigs", "N_contigs", "contigs",
                  "n50", "N50",
                  "damage_model_p", "CtoT0_mean", "CtoT0_sd"))) %>%
  distinct()

S22a_MAG_inventory <- lookup %>%
  left_join(abun_summary, by = "bin_short") %>%
  left_join(mag_qc,       by = "bin_short") %>%
  arrange(mag_id)

# ── S22b: Per-sample mapping QC ─────────────────────────────────────────────
S22b_mapping_QC <- mapping_qc %>%
  left_join(
    meta %>% select(sample = sample_dup, site, environment, depth_cm),
    by = "sample"
  ) %>%
  mutate(
    included_in_analysis = sample %in% common,
    exclusion_reason = case_when(
      included_in_analysis              ~ "—",
      !sample %in% meta$sample_dup      ~ "no environmental metadata",
      TRUE                              ~ "other"
    )
  ) %>%
  arrange(desc(included_in_analysis), site, depth_cm)

# ── S22c–e: MAG × sample matrices ───────────────────────────────────────────
S22c_raw_counts <- as_tibble(rename_and_order(mag_mat_raw),  rownames = "sample")
S22d_RPM        <- as_tibble(rename_and_order(mag_mat_rpm),  rownames = "sample")
S22e_RPKM       <- as_tibble(rename_and_order(mag_mat_rpkm), rownames = "sample")

# ── S22f: Per-MAG depth associations (Stouffer + LM) ────────────────────────
# CHECK: 'bin' is the column in stouffer_mag holding the long MEGAHIT name
S22f_depth_associations <- stouffer_mag %>%
  mutate(display_name = rename_mag(bin)) %>%
  select(display_name, everything(), -any_of("bin")) %>%
  arrange(p_adj)

# ── S22g: LOO stability ─────────────────────────────────────────────────────
S22g_loo_stability <- loo_stability %>%
  mutate(display_name = rename_mag(bin)) %>%
  select(display_name, site, everything(), -any_of("bin"))

# ── Write multi-sheet xlsx + parallel TSVs ──────────────────────────────────
tables <- list(
  S22a_MAG_inventory       = S22a_MAG_inventory,
  S22b_mapping_QC          = S22b_mapping_QC,
  S22c_raw_counts          = S22c_raw_counts,
  S22d_RPM                 = S22d_RPM,
  S22e_RPKM                = S22e_RPKM,
  S22f_depth_associations  = S22f_depth_associations,
  S22g_loo_stability       = S22g_loo_stability
)

wb <- createWorkbook()
walk2(names(tables), tables, function(nm, df) {
  addWorksheet(wb, nm)
  writeData(wb, nm, df)
  setColWidths(wb, nm, cols = seq_len(ncol(df)), widths = "auto")
  freezePane(wb, nm, firstActiveRow = 2)
})
saveWorkbook(wb,
             file.path(out_tab, "Supplementary_Table_S22_MAG_backmapping.xlsx"),
             overwrite = TRUE)

walk2(tables, paste0(names(tables), ".tsv"),
      ~ write_tsv(.x, file.path(out_tab, .y)))





# =============================================================================
# MAG backmapping QC: breadth of coverage vs mean depth
# Input: samtools coverage output per (sample × contig), aggregated to MAG
# =============================================================================

# ── Load coverage data ──────────────────────────────────────────────────────
# OPTION A — single combined file (likely from your pipeline)
COVERAGE_FILE <- file.path(BACKMAP_DIR, "all_coverage_long.tsv")

coverage_raw <- read_tsv(
  COVERAGE_FILE,
  show_col_types = FALSE,
  col_types = cols(
    sample    = col_character(),
    contig    = col_character(),
    startpos  = col_integer(),
    endpos    = col_integer(),
    numreads  = col_integer(),
    covbases  = col_integer(),
    coverage  = col_double(),
    meandepth = col_double(),
    meanbaseq = col_double(),
    meanmapq  = col_double()
  )
)

# Add MAG ID and contig length
coverage_raw <- coverage_raw %>%
  mutate(
    mag_id     = sub("__k141.*$", "", contig),
    contig_len = endpos - startpos + 1
  )

cat(sprintf("Coverage rows: %d  |  MAGs: %d  |  samples: %d\n",
            nrow(coverage_raw),
            n_distinct(coverage_raw$mag_id),
            n_distinct(coverage_raw$sample)))

# ── Aggregate contig-level coverage to MAG level ────────────────────────────
# Mean depth at MAG level: weighted by contig length (correct way to roll up)
# Breadth at MAG level: covered_bases / total_bases
mag_coverage <- coverage_raw %>%
  filter(mag_id %in% confirmed_ids) %>%
  group_by(sample, mag_id) %>%
  summarise(
    n_contigs       = n(),
    total_bases     = sum(contig_len),
    covered_bases   = sum(covbases),
    breadth_pct     = 100 * covered_bases / total_bases,
    mean_depth_wt   = sum(meandepth * contig_len) / sum(contig_len),
    median_depth    = median(meandepth),
    total_mapped    = sum(numreads),
    .groups = "drop"
  )

cat(sprintf("\nMAG QC table: %d (sample × MAG) rows\n", nrow(mag_coverage)))
cat("Breadth %% summary:\n"); print(summary(mag_coverage$breadth_pct))
cat("Mean depth ×  summary:\n"); print(summary(mag_coverage$mean_depth_wt))

# ── Join with metadata + taxonomy ───────────────────────────────────────────
mag_qc_long <- mag_coverage %>%
  left_join(
    meta %>% select(sample = sample_dup, site, environment, depth_cm),
    by = "sample"
  ) %>%
  left_join(
    lookup %>% select(mag_id_assembly, display_name,
                      gtdb_phylum, gtdb_class, domain),
    by = c("mag_id" = "mag_id_assembly")
  ) %>%
  filter(!is.na(environment))    # restrict to the 37-sample analysis set

cat(sprintf("\nAnalysis QC set: %d points\n", nrow(mag_qc_long)))

write_csv(mag_qc_long,
          file.path(TAB_DIR, "MAG_backmap_breadth_depth_QC.csv"))

# ── Plot: breadth vs depth, faceted by GTDB phylum ──────────────────────────
p_qc <- ggplot(mag_qc_long,
               aes(x = mean_depth_wt, y = breadth_pct,
                   fill = environment, shape = site)) +
  geom_hline(yintercept = c(50, 90), linetype = "dashed",
             colour = "grey55", linewidth = 0.3) +
  geom_vline(xintercept = c(1, 10), linetype = "dashed",
             colour = "grey55", linewidth = 0.3) +
  geom_point(size = 2.2, alpha = 0.85,
             colour = "grey20", stroke = 0.3) +
  scale_x_log10(
    labels = scales::label_number(accuracy = 0.01),
    breaks = c(0.01, 0.1, 1, 10, 100, 1000)
  ) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  scale_fill_manual(values = cols_env, name = "Environment") +
  scale_shape_manual(values = c(J1 = 21, J3 = 22, J4 = 24), name = "Site") +
  facet_wrap(~ gtdb_phylum, ncol = 4) +
  labs(
    x = "Mean depth of coverage (\u00D7, log\u2081\u2080)",
    y = "Breadth of coverage (% bases \u2265 1\u00D7)",
    title = "MAG backmapping QC \u2014 breadth versus mean depth",
    subtitle = sprintf(
      "%d (sample \u00D7 MAG) points across %d MAGs and %d samples. Dashed: 50%% / 90%% breadth, 1\u00D7 / 10\u00D7 depth.",
      nrow(mag_qc_long),
      n_distinct(mag_qc_long$mag_id),
      n_distinct(mag_qc_long$sample)
    )
  ) +
  theme_fig1 +
  theme(
    plot.subtitle = element_text(size = 8, colour = "grey30",
                                 lineheight = 1.2),
    axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 12),
    legend.position = "bottom",
    legend.box      = "horizontal",
    strip.text      = element_text(size = 8.5, face = "bold")
  ) +
  guides(
    fill  = guide_legend(override.aes = list(shape = 21, size = 3)),
    shape = guide_legend(override.aes = list(fill  = "grey60", size = 3))
  )

FIG_DIR <- "~/Documents/UiO/Stickelbacks/Manuscript/2551_Figures/MAG/BackMap"
ggsave(file.path(FIG_DIR, "MAG_backmap_QC_breadth_vs_depth.png"),
       p_qc, width = 8, height = 8, dpi = 300)
ggsave(file.path(FIG_DIR, "MAG_backmap_QC_breadth_vs_depth.svg"),
       p_qc, width = 8, height = 8)

# ── Per-MAG QC summary table (for supplementary) ────────────────────────────
mag_qc_summary <- mag_qc_long %>%
  group_by(mag_id, display_name, gtdb_phylum, gtdb_class) %>%
  summarise(
    n_samples_present     = sum(total_mapped > 0),
    median_breadth_pct    = round(median(breadth_pct), 1),
    iqr_breadth_pct       = paste(round(quantile(breadth_pct,
                                                 c(0.25, 0.75)), 1),
                                  collapse = "\u2013"),
    median_depth_x        = round(median(mean_depth_wt), 3),
    max_depth_x           = round(max(mean_depth_wt), 3),
    n_samples_breadth50   = sum(breadth_pct >= 50),
    n_samples_breadth90   = sum(breadth_pct >= 90),
    .groups = "drop"
  ) %>%
  arrange(desc(median_breadth_pct))

cat("\n── Per-MAG QC summary ──\n")
print(mag_qc_summary, n = Inf)

write_csv(mag_qc_summary,
          file.path(TAB_DIR, "MAG_backmap_per_MAG_QC_summary.csv"))

# Long-format RPM for just the three Stouffer-significant MAGs, Transient only
trans_samples <- meta %>%
  filter(EnvironmentCombined == "Transient") %>%
  select(sample_dup, Site_clean, depth_mid_cm)

key_from_stouffer <- str_extract(stouffer_bins, "SRR\\d+\\.\\d+")
key_from_cols     <- str_extract(colnames(mag_mat_rpm), "SRR\\d+\\.\\d+$")

sig_cols <- colnames(mag_mat_rpm)[ key_from_cols %in% key_from_stouffer ]

stopifnot(length(sig_cols) == 3)
print(sig_cols)

# match the bin column names in mag_mat_rpm to the short bin names

# --- attach readable MAG names from lookup, matching on the SRR key ----------
lookup_keyed <- lookup %>%
  mutate(srr_key = str_extract(bin_short, "SRR\\d+\\.\\d+$")) %>%
  select(srr_key, display_name, gtdb_phylum)

panel_df <- as.data.frame(mag_mat_rpm) %>%
  rownames_to_column("sample_dup") %>%
  select(sample_dup, all_of(sig_cols)) %>%
  pivot_longer(-sample_dup, names_to = "bin", values_to = "rpm") %>%
  inner_join(trans_samples, by = "sample_dup") %>%
  mutate(srr_key = str_extract(bin, "SRR\\d+\\.\\d+$")) %>%
  left_join(lookup_keyed, by = "srr_key")

stouffer_mag <- readr::read_csv(file.path("../competetive_mapping_cluster_tabels/2551_Tables/backmap/MAG_withinSite_Stouffer_primary_withLM.csv"))
# direction from stouffer_mag (bin holds the long MEGAHIT name)
dir_lookup <- stouffer_mag %>%
  filter(bin %in% sig_cols) %>%
  transmute(bin, direction = ifelse(mean_rho < 0, "decreases", "increases"))
panel_df <- panel_df %>% left_join(dir_lookup, by = "bin")

# --- guard: catch failed joins before plotting -------------------------------
if (any(is.na(panel_df$display_name))) {
  panel_df %>% filter(is.na(display_name)) %>%
    distinct(bin, srr_key) %>% print()
  stop("display_name join failed for the bins above — check lookup$bin_short format")
}

p_traj <- ggplot(panel_df, aes(depth_mid_cm, rpm, colour = Site_clean)) +
  geom_point(size = 2) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.8,
              colour = "grey30", aes(group = 1)) +
  facet_wrap(~ display_name, scales = "free", nrow = 1) +
  scale_colour_manual(values = c(J1 = "#4682B4", J3 = "#71797E", J4 = "#CD5C5C"),
                      name = "Core") +
  labs(x = "Sediment depth (cm)", y = "MAG abundance (RPM)") +
  theme_bw(base_size = 13) +
  theme(
    strip.text       = element_text(size = 11, face = "italic"),
    panel.grid.minor = element_blank(),
    plot.background  = element_rect(fill = "white", colour = NA),
    legend.position  = "bottom"
  )

robust_keys <- c("SRR27862436.006", "SRR27753744.3")   # UBA1268, UBA8941

heat_two <- heat_mag_all %>%
  mutate(srr_key = str_extract(bin, "SRR\\d+\\.\\d+$")) %>%
  filter(srr_key %in% robust_keys) %>%
  group_by(bin, site) %>%                         # rank within each core
  mutate(rank_in_core = rank(rpm) / n()) %>%      # 0–1, deep-vs-shallow position
  ungroup() %>%
  mutate(row2 = if_else(srr_key == "SRR27753744.3", 1, 2),
         mag_lab = str_remove(label, "\\s*\\*+$"))        # drop the * / ** asterisks

# clean two-row y labels
row_labs <- heat_two %>% distinct(row2, mag_lab) %>% arrange(row2)

p_two <- ggplot(heat_two, aes(x = sample_f, y = row2, fill = z_clamp)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  facet_grid(~ site, scales = "free_x", space = "free_x") +
  scale_y_reverse(breaks = row_labs$row2, labels = row_labs$mag_lab,
                  expand = c(0, 0)) +
  scale_x_discrete(
    breaks = function(x) x[c(1, length(x))],
    labels = function(b) sample_meta_plot$depth_lab[match(b, sample_meta_plot$sample_dup)],
    expand = c(0, 0)
  ) +
  scale_fill_gradient2(
    name = "abundance\n(z-score)",
    low = "#1D9E75", mid = "white", high = "#7F77DD",
    midpoint = 0, limits = c(-3, 3), oob = scales::squish,
    breaks = c(-3, 0, 3), labels = c("low", "0", "high")
  ) +
  labs(x = "Sediment depth (cm), shallow \u2192 deep within core", y = NULL) +
  theme_bw(base_size = 13) +
  theme(
    axis.text.x      = element_text(size = 11),
    axis.text.y      = element_text(size = 12, face = "italic"),
    strip.background = element_rect(fill = "grey95", colour = NA),
    strip.text       = element_text(size = 11),
    panel.grid       = element_blank(),
    panel.spacing.x  = unit(3, "pt"),
    plot.background  = element_rect(fill = "white", colour = NA),
    legend.position  = "right"
  )

ggsave(file.path(FIG_DIR, "poster_MAG_zstrip_2robust.png"),
       p_two, width = 8, height = 2.4, dpi = 300, bg = "white")
ggsave(file.path(FIG_DIR, "poster_MAG_zstrip_2robust.pdf"),
       p_two, width = 8, height = 2.4, bg = "white")