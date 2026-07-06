# Rule for future normalisation decisions
# When projecting MAG-level annotations onto samples via matrix multiplication: The KO density denominator must make MAGs of different sizes comparable in the same units as the RPM numerator. The correct hierarchy is:

# Use genome length in kb (count / genome_len_kb) — genes per kb. This is scale-invariant across genome sizes and directly interpretable as functional gene density.

# Genome size must come from the binning tool (mag_full$size or CheckM2 Genome_Size), not from filtered contig subsets. PyDamage-filtered contigs give falsely small apparent sizes for fragmented MAGs.

# Always check genes_per_kb after joining — expected range 0.8–1.3 for prokaryotes. Anything outside 0.5–2.0 indicates a unit error or a wrong join.

# =============================================================================
# 06_KO_depth_analysis.R  — KofamScan KO profiles → depth analysis
# =============================================================================
suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(permute)
  library(patchwork)
})

# =============================================================================
# SECTION 0: Paths and constants
# =============================================================================

KOFAM_DIR <- "~/Documents/UiO/Stickelbacks/Manuscript/2551_Tables/BackMap/kofam_for_local"
SNAP_MAG_PATH <- "../Tabels_MAGS/combined_qc/combined_all_chunks/MAG_authentication_snapshot.rds"
SNAP_BM_PATH  <- "../competetive_mapping_cluster_tabels/2551_Tables/backmap/MAG_backmap_section3_snapshot.rds"
FIG_DIR <- "../2551_Figures/kofam/"
TAB_DIR <- "../2551_Tables/kofam/"

dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(TAB_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(TAB_DIR, "parsed"), showWarnings = FALSE, recursive = TRUE)

cols_env  <- c(Marine = "#CD5C5C", Transient = "#71797E", Freshwater = "#4682B4")
env_order <- c("Marine", "Transient", "Freshwater")
cols_site <- c(J1 = "#E69F00", J3 = "#009E73", J4 = "#CC79A7")

theme_fig1 <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        plot.title    = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 9, colour = "grey30"))

# =============================================================================
# SECTION 1: Load snapshots + genome sizes
# =============================================================================

if (!file.exists(SNAP_MAG_PATH)) stop("MAG snapshot not found: ", SNAP_MAG_PATH)
if (!file.exists(SNAP_BM_PATH))  stop("Backmap snapshot not found: ", SNAP_BM_PATH)

snap_mag     <- readRDS(SNAP_MAG_PATH)
snap_backmap <- readRDS(SNAP_BM_PATH)

mag_mat_rpm <- snap_backmap$mag_mat_rpm
meta        <- snap_backmap$meta

cat(sprintf("RPM matrix:   %d samples × %d MAGs\n", nrow(mag_mat_rpm), ncol(mag_mat_rpm)))
cat(sprintf("Metadata:     %d rows\n", nrow(meta)))
stopifnot(identical(sort(rownames(mag_mat_rpm)), sort(rownames(meta))))

# ── Genome sizes from binning stats ──────────────────────────────────────────
# Use mag_full$size (from binning tool, all contigs including short ones).
# Do NOT use all_binned_contigs: PyDamage filters remove short contigs, giving
# falsely small genome sizes for fragmented MAGs (confirmed: r=0.40 with gene
# fraction before this fix). With 5.2x genome size range, kb-density is mandatory.

stopifnot("size" %in% colnames(snap_mag$mag_full))

genome_stats <- snap_mag$mag_full %>%
  filter(bin %in% colnames(mag_mat_rpm)) %>%
  select(bin, genome_bp = size) %>%
  mutate(genome_len_kb = genome_bp / 1000)

if (median(genome_stats$genome_bp) < 100000)
  stop("genome_bp median < 100kb — 'size' column may be in kb not bp.")

tiny <- genome_stats %>% filter(genome_len_kb < 200)
if (nrow(tiny) > 0) {
  cat("WARNING: MAGs < 200 kb — verify these are genuine streamlined organisms:\n")
  print(tiny)
}

cat(sprintf(
  "Genome sizes: %d MAGs | %.0f – %.0f kb | median %.0f kb | ratio %.1fx\n",
  nrow(genome_stats),
  min(genome_stats$genome_len_kb), max(genome_stats$genome_len_kb),
  median(genome_stats$genome_len_kb),
  max(genome_stats$genome_len_kb) / min(genome_stats$genome_len_kb)
))

# =============================================================================
# SECTION 2: Load KofamScan output + deduplicate
# =============================================================================

ko_mat_density <- read_csv(
  file.path("../competetive_mapping_cluster_tabels/2551_Tables/kofam/", "parsed/ko_matrix_density.csv"),
  show_col_types = FALSE
) %>%
  column_to_rownames("bin") %>%
  as.matrix()

cat(sprintf("KO density matrix: %d MAGs × %d KOs\n",
            nrow(ko_mat_density), ncol(ko_mat_density)))

# Load ko_long for single-MAG flagging (Section 5d)
ko_long <- read_csv(
  file.path("../competetive_mapping_cluster_tabels/2551_Tables/kofam/", "parsed/ko_hits_all.csv"),
  show_col_types = FALSE
)

# =============================================================================
# SECTION 3: Build sample × KO matrix
# =============================================================================
# Projection: sample × KO = (sample × MAG_RPM) %*% (MAG × KO_density_per_kb)
# KO density = KO_count / genome_len_kb (NOT count/n_genes — see normalisation
# note in Section 0 comments). Verified: r(gene_frac, kb_density) < 0.85 for
# this dataset due to 5.2x genome size range — correction is material.

common_mags <- intersect(rownames(ko_mat_density), colnames(mag_mat_rpm))
cat(sprintf("MAGs in RPM matrix:    %d\n", ncol(mag_mat_rpm)))
cat(sprintf("MAGs in KO matrix:     %d\n", nrow(ko_mat_density)))
cat(sprintf("MAGs used in product:  %d\n", length(common_mags)))

if (length(common_mags) < ncol(mag_mat_rpm))
  cat(sprintf("  WARNING: %d RPM MAGs missing from KO matrix\n",
              ncol(mag_mat_rpm) - length(common_mags)))
if (length(common_mags) == 0)
  stop("No common MAGs between RPM and KO matrices — check bin name matching.")

ko_sample_mat <- as.matrix(mag_mat_rpm[, common_mags]) %*%
  ko_mat_density[common_mags, ]

cat(sprintf("Sample × KO matrix: %d samples × %d KOs\n",
            nrow(ko_sample_mat), ncol(ko_sample_mat)))

# Drop zero-variance KOs
ko_var     <- apply(ko_sample_mat, 2, var)
n_zero_var <- sum(ko_var == 0)
ko_sample_mat <- ko_sample_mat[, ko_var > 0, drop = FALSE]
cat(sprintf("Dropped %d zero-variance KOs → %d retained\n",
            n_zero_var, ncol(ko_sample_mat)))

# Prevalence filter: KO must be non-zero in >= 3 samples
# Rationale: prevents z-score instability in heatmap and inflated Spearman
# correlations from near-constant KOs
ko_prev <- colSums(ko_sample_mat > 0)
ko_sample_mat <- ko_sample_mat[, ko_prev >= 3, drop = FALSE]
cat(sprintf("After prevalence filter (>=3 samples): %d KOs\n", ncol(ko_sample_mat)))

cat("\nSample KO-weighted row-sum stats:\n")
print(summary(rowSums(ko_sample_mat)))

# write_csv(
#   as.data.frame(ko_sample_mat) %>% rownames_to_column("sample"),
#   file.path(TAB_DIR, "KO_sample_matrix.csv")
# )

# =============================================================================
# SECTION 4: Partial dbRDA — all samples
# =============================================================================

stopifnot(all(rownames(ko_sample_mat) %in% rownames(meta)))
meta_aligned <- meta[rownames(ko_sample_mat), ]
stopifnot(identical(rownames(ko_sample_mat), rownames(meta_aligned)))

ko_hell <- decostand(ko_sample_mat, method = "hellinger")

dbrda_ko_env <- dbrda(ko_hell ~ environment + Condition(site),
                      data = meta_aligned, dist = "euclidean")
dbrda_ko_dep <- dbrda(ko_hell ~ depth_cm + Condition(site),
                      data = meta_aligned, dist = "euclidean")

set.seed(42)
h <- how(nperm = 9999, blocks = meta_aligned$site)

perm_ko_env <- anova(dbrda_ko_env, permutations = h, by = "term")
perm_ko_dep <- anova(dbrda_ko_dep, permutations = h, by = "term")

# Report adjusted R² — unadjusted always > 0 and increases with predictors
r2_ko_env <- RsquareAdj(dbrda_ko_env)$adj.r.squared
r2_ko_dep <- RsquareAdj(dbrda_ko_dep)$adj.r.squared

cat("\n════════════════════════════════════════\n")
cat("  KO-level partial dbRDA (Hellinger, adj. R²)\n")
cat(sprintf("  %d samples × %d KOs\n", nrow(ko_hell), ncol(ko_hell)))
cat("════════════════════════════════════════\n")
cat(sprintf("Environment | site  F=%.2f  P=%.4f  adj.R²=%.1f%%\n",
            perm_ko_env[1,"F"], perm_ko_env[1,"Pr(>F)"], r2_ko_env * 100))
cat(sprintf("Depth       | site  F=%.2f  P=%.4f  adj.R²=%.1f%%\n",
            perm_ko_dep[1,"F"], perm_ko_dep[1,"Pr(>F)"], r2_ko_dep * 100))
cat("════════════════════════════════════════\n")
cat(sprintf("\nMAG-level dbRDA (adj. R², for comparison):\n"))
cat(sprintf("Environment | site  adj.R²=%.1f%%\n",
            RsquareAdj(snap_backmap$dbrda_env)$adj.r.squared * 100))
cat(sprintf("Depth       | site  adj.R²=%.1f%%\n",
            RsquareAdj(snap_backmap$dbrda_dep)$adj.r.squared * 100))

write_csv(
  tibble(
    term         = c("Environment | site", "Depth | site"),
    F_stat       = c(perm_ko_env[1,"F"],       perm_ko_dep[1,"F"]),
    p_value      = c(perm_ko_env[1,"Pr(>F)"],  perm_ko_dep[1,"Pr(>F)"]),
    adj_R2_pct   = c(r2_ko_env * 100,          r2_ko_dep * 100),
    n_samples    = nrow(meta_aligned),
    n_KOs        = ncol(ko_hell),
    normalisation = "KO count / genome_len_kb × MAG RPM, Hellinger",
    distance     = "Euclidean on Hellinger-transformed matrix",
    permutations = "9999, blocks = site"
  ),
  file.path(TAB_DIR, "KO_dbRDA_results.csv")
)



scores_sites <- scores(dbrda_ko_env, display = "sites", choices = 1:2)

ord_df <- as.data.frame(scores_sites) %>%
  rownames_to_column("sample_dup") %>%
  left_join(meta %>% select(sample_dup, sample, environment, site, depth_norm),
            by = "sample_dup")

eig        <- eigenvals(dbrda_ko_env)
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
    title = "Partial dbRDA — kofam profiles",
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

ggsave(file.path(FIG_DIR, "KO_backmap_dbRDA_ordination.png"),
       p_ord, width = 6, height = 4, dpi = 300)
ggsave(file.path(FIG_DIR, "KO_backmap_dbRDA_ordination.svg"),
       p_ord, width = 6, height = 4)

## 1) Site scores
scores_sites <- scores(dbrda_ko_env, display = "sites", choices = 1:2)

ord_df <- as.data.frame(scores_sites) %>%
  rownames_to_column("sample_dup") %>%
  left_join(
    meta %>% select(sample_dup, sample, environment, site, depth_norm),
    by = "sample_dup"
  )

## 2) Axis percentages
## Use constrained eigenvalues only, and drop negative ones for the annotation
eig_con <- eigenvals(dbrda_ko_env, constrained = TRUE)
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

ggsave(
  file.path(FIG_DIR, "KO_backmap_dbRDA_ordination_improved_noLeg.png"),
  p_ord2, w = 3, h = 3, dpi = 300
)

ggsave(
  file.path(FIG_DIR, "KO_backmap_dbRDA_ordination_improved_noLeg.svg"),
  p_ord2, w = 3, h = 3
)

# =============================================================================
# SECTION 5: Within-site stratified Mantel (Transient only)
# =============================================================================

trans_meta_ko <- meta_aligned %>% filter(environment == "Transient")
ko_trans      <- ko_sample_mat[trans_meta_ko$sample_dup, , drop = FALSE]
ko_trans_hell <- decostand(ko_trans, "hellinger")
bc_ko         <- as.matrix(vegdist(ko_trans_hell, method = "bray"))

within_site_pairs_ko <- do.call(rbind, lapply(unique(trans_meta_ko$site), function(s) {
  samp_s <- trans_meta_ko$sample_dup[trans_meta_ko$site == s]
  if (length(samp_s) < 2) return(NULL)
  idx <- combn(seq_along(samp_s), 2)
  s1  <- samp_s[idx[1,]]; s2 <- samp_s[idx[2,]]
  data.frame(
    site       = s, s1 = s1, s2 = s2,
    bc_dist    = mapply(function(a, b) bc_ko[a, b], s1, s2),
    depth_dist = abs(
      trans_meta_ko$depth_cm[match(s1, trans_meta_ko$sample_dup)] -
        trans_meta_ko$depth_cm[match(s2, trans_meta_ko$sample_dup)]
    ), stringsAsFactors = FALSE
  )
}))

# Per-site correlations are the primary result — pooled is context only
site_cors_ko <- within_site_pairs_ko %>%
  group_by(site) %>%
  summarise(
    r_site = cor(depth_dist, bc_dist, method = "spearman"),
    n_pairs = n(),
    .groups = "drop"
  )
cat("\nPer-site Mantel correlations (primary result):\n")
print(site_cors_ko)

set.seed(42)
obs_r_ko <- cor(within_site_pairs_ko$depth_dist,
                within_site_pairs_ko$bc_dist, method = "spearman")

perm_r_ko <- replicate(9999, {
  pd <- ave(within_site_pairs_ko$depth_dist, within_site_pairs_ko$site,
            FUN = function(x) sample(x))
  cor(pd, within_site_pairs_ko$bc_dist, method = "spearman")
})
p_val_ko <- mean(abs(perm_r_ko) >= abs(obs_r_ko))

cat(sprintf("\nKO within-site Mantel (pooled, permuted within site):\n"))
cat(sprintf("  r=%.4f, p=%.4f  (n=%d pairs)\n",
            obs_r_ko, p_val_ko, nrow(within_site_pairs_ko)))
cat("  NOTE: pooled r is summary statistic only — report per-site above\n")

# =============================================================================
# SECTION 6: KO-level within-site depth analysis (genus-parallel workflow)
# =============================================================================
# NOTE: This section mirrors the genus Stouffer + LOO workflow from Fig1E.
# Rank-violation diagnostics reveal that 85% of genera and 95% of KOs show
# non-monotonic depth relationships → signals are site-level biomarkers, not
# within-site depth gradients. See interpretation at end.

# ── 6a. Transient long table with presence threshold ─────────────────────────
ko_trans_long <- ko_sample_mat[trans_meta_ko$sample_dup, ] %>%
  as.data.frame() %>%
  rownames_to_column("sample") %>%
  pivot_longer(-sample, names_to = "KO", values_to = "abund") %>%
  left_join(
    trans_meta_ko %>% select(sample = sample_dup, site, depth_cm),
    by = "sample"
  ) %>%
  group_by(KO) %>%
  mutate(
    # Define "present" as above 25th percentile (genus equivalent: relAb > 0)
    present = abund > quantile(abund, 0.25)
  ) %>%
  ungroup()

cat(sprintf("\nKO × Transient long table: %d rows (%d KOs × %d samples)\n",
            nrow(ko_trans_long),
            n_distinct(ko_trans_long$KO),
            n_distinct(ko_trans_long$sample)))

# ── 6b. Per-site Spearman (require n_present >= 5 per site) ─────────────────
ko_site_cor <- ko_trans_long %>%
  group_by(site, KO) %>%
  summarise(
    n_samples = n_distinct(sample),
    n_present = sum(present),
    rho_site  = suppressWarnings(
      cor(abund, depth_cm, method = "spearman", use = "complete.obs")
    ),
    p_site = suppressWarnings(
      cor.test(abund, depth_cm, method = "spearman", exact = FALSE)$p.value
    ),
    .groups = "drop"
  ) %>%
  filter(
    n_present >= 5,
    !is.na(rho_site),
    is.finite(rho_site),
    abs(rho_site) < 1.0
  )

cat(sprintf("KO-site pairs passing n_present >= 5: %d\n", nrow(ko_site_cor)))
cat(sprintf("Unique KOs with >= 1 testable site: %d\n", n_distinct(ko_site_cor$KO)))

# ── 6c. Stouffer meta-analysis (genus-identical) ─────────────────────────────
stouffer_ko <- ko_site_cor %>%
  group_by(KO) %>%
  filter(n() >= 2) %>%
  summarise(
    n_sites    = n(),
    sites_used = paste(sort(as.character(site)), collapse = "+"),
    mean_rho   = tanh(mean(atanh(rho_site), na.rm = TRUE)),
    stouffer_z = sum(
      qnorm(1 - pmax(p_site, .Machine$double.eps) / 2) * sign(rho_site),
      na.rm = TRUE
    ) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(
    stouffer_p = 2 * pnorm(-abs(stouffer_z)),
    p_adj      = p.adjust(stouffer_p, method = "BH"),
    direction  = if_else(mean_rho > 0, "Increases with depth",
                         "Decreases with depth"),
    robust = FALSE
  ) %>%
  arrange(p_adj, desc(abs(mean_rho)))

stouffer_ko_sig <- stouffer_ko %>% filter(p_adj < 0.10)
cat(sprintf("\nKO Stouffer BH<0.10: %d KOs (of %d tested)\n",
            nrow(stouffer_ko_sig), nrow(stouffer_ko)))

# ── 6d. Single-MAG flag ──────────────────────────────────────────────────────
if (!exists("ko_long")) {
  ko_long <- read_csv(
    file.path(TAB_DIR, "parsed/ko_hits_all.csv"),
    show_col_types = FALSE
  )
}

ko_mag_counts <- ko_long %>%
  group_by(KO) %>%
  summarise(n_mags = n_distinct(bin), .groups = "drop")

stouffer_ko <- stouffer_ko %>%
  left_join(ko_mag_counts, by = "KO") %>%
  mutate(
    single_mag = n_mags == 1,
    mag_flag   = if_else(single_mag, "single_MAG_only", "multi_MAG")
  )

cat(sprintf("Single-MAG KOs (all Stouffer):    %d / %d\n",
            sum(stouffer_ko$single_mag, na.rm = TRUE), nrow(stouffer_ko)))
cat(sprintf("Single-MAG KOs (BH<0.10):         %d / %d\n",
            sum(stouffer_ko$single_mag & stouffer_ko$p_adj < 0.10, na.rm = TRUE),
            nrow(stouffer_ko_sig)))

# ── 6e. Site-adjusted LM (genus-identical) ───────────────────────────────────
ko_lm <- ko_trans_long %>%
  filter(KO %in% stouffer_ko_sig$KO) %>%
  group_by(KO) %>%
  filter(n_distinct(site) >= 2, n() >= 8) %>%
  group_modify(~ {
    fit <- tryCatch(
      lm(log1p(abund) ~ depth_cm + site, data = .x),
      error = function(e) NULL
    )
    if (is.null(fit)) return(tibble(depth_coef = NA_real_, depth_p = NA_real_))
    co <- summary(fit)$coefficients
    if (!"depth_cm" %in% rownames(co))
      return(tibble(depth_coef = NA_real_, depth_p = NA_real_))
    tibble(
      depth_coef = co["depth_cm", "Estimate"],
      depth_p    = co["depth_cm", "Pr(>|t|)"]
    )
  }) %>%
  ungroup() %>%
  filter(!is.na(depth_p)) %>%
  mutate(p_adj_lm = p.adjust(depth_p, method = "BH"))

lm_sig_kos <- ko_lm %>% filter(p_adj_lm < 0.10) %>% pull(KO)

stouffer_ko <- stouffer_ko %>%
  left_join(ko_lm %>% select(KO, depth_coef, depth_p, p_adj_lm), by = "KO") %>%
  mutate(
    robust = KO %in% lm_sig_kos & KO %in% stouffer_ko_sig$KO,
    lm_direction = if_else(depth_coef > 0, "Increases with depth",
                           "Decreases with depth"),
    direction_agree = direction == lm_direction
  )

n_disagree <- sum(stouffer_ko$robust & !stouffer_ko$direction_agree, na.rm = TRUE)
if (n_disagree > 0) {
  cat(sprintf("WARNING: %d Stouffer/LM direction disagreements — excluded\n",
              n_disagree))
  stouffer_ko <- stouffer_ko %>%
    mutate(robust = robust & direction_agree)
}

stouffer_ko_sig    <- stouffer_ko %>% filter(p_adj < 0.10)
stouffer_ko_multi  <- stouffer_ko %>% filter(!single_mag, p_adj < 0.10)
stouffer_ko_robust <- stouffer_ko %>% filter(robust)

cat(sprintf("Robust KOs (Stouffer + LM BH<0.10, direction agreed): %d\n",
            nrow(stouffer_ko_robust)))

# write_csv(stouffer_ko,        file.path(TAB_DIR, "KO_withinSite_Stouffer.csv"))
# write_csv(stouffer_ko_sig,    file.path(TAB_DIR, "KO_withinSite_Stouffer_sig.csv"))
# write_csv(stouffer_ko_multi,  file.path(TAB_DIR, "KO_withinSite_Stouffer_multiMAG_sig.csv"))
# write_csv(stouffer_ko_robust, file.path(TAB_DIR, "KO_withinSite_Stouffer_robust.csv"))

# ── 6f. Rank-violation diagnostic ───────────────────────────────────────────
robust_kos <- stouffer_ko_robust %>% pull(KO)

rank_check_ko <- ko_trans_long %>%
  filter(KO %in% robust_kos) %>%
  arrange(KO, site, depth_cm) %>%
  group_by(KO, site) %>%
  mutate(
    rank_depth = rank(depth_cm, ties.method = "average"),
    rank_abund = rank(abund,    ties.method = "average"),
    violation  = abs(rank_depth - rank_abund) > 0.5
  ) %>%
  summarise(
    n             = n(),
    n_violations  = sum(violation),
    frac_violated = round(n_violations / n, 2),
    n_present     = sum(present),
    .groups       = "drop"
  )

rank_check_ko_wide <- rank_check_ko %>%
  pivot_wider(
    id_cols     = KO,
    names_from  = site,
    values_from = c(n, n_violations, frac_violated, n_present),
    names_glue  = "{.value}_{site}"
  ) %>%
  left_join(
    stouffer_ko_robust %>% select(KO, mean_rho, stouffer_z, p_adj, direction),
    by = "KO"
  ) %>%
  rowwise() %>%
  mutate(
    max_frac_violated = max(c_across(starts_with("frac_violated_")),
                            na.rm = TRUE),
    mean_frac_violated = mean(c_across(starts_with("frac_violated_")),
                              na.rm = TRUE),
    flag = case_when(
      max_frac_violated >= 0.80 ~ "HIGH NOISE",
      max_frac_violated >= 0.50 ~ "MODERATE NOISE",
      TRUE                      ~ "ACCEPTABLE"
    )
  ) %>%
  ungroup() %>%
  arrange(max_frac_violated)

cat("\n── KO rank-violation summary ──\n")
print(
  rank_check_ko_wide %>%
    count(flag) %>%
    mutate(pct = round(100 * n / sum(n), 1))
)

cat(sprintf("Robust KOs with ACCEPTABLE rank violations: %d / %d\n",
            sum(rank_check_ko_wide$flag == "ACCEPTABLE"),
            nrow(rank_check_ko_wide)))

# write_csv(rank_check_ko_wide,
#           file.path(TAB_DIR, "DIAG_rankviolations_robust_KO.csv"))

# ── 6g. LOO stability ────────────────────────────────────────────────────────
loo_stability_ko <- ko_trans_long %>%
  filter(KO %in% robust_kos) %>%
  group_by(KO, site) %>%
  group_modify(~ {
    df <- .x %>% arrange(depth_cm)
    n  <- nrow(df)
    if (n < 5) return(tibble(full_rho = NA, loo_rho_min = NA,
                             loo_rho_max = NA, loo_rho_sd = NA,
                             loo_sign_stable = NA))
    full_rho <- cor(df$depth_cm, df$abund, method = "spearman")
    loo_rhos <- sapply(seq_len(n), function(i) {
      cor(df$depth_cm[-i], df$abund[-i], method = "spearman")
    })
    tibble(
      full_rho        = round(full_rho, 3),
      loo_rho_min     = round(min(loo_rhos), 3),
      loo_rho_max     = round(max(loo_rhos), 3),
      loo_rho_sd      = round(sd(loo_rhos),  3),
      loo_sign_stable = all(sign(loo_rhos) == sign(full_rho))
    )
  }) %>%
  ungroup()

# write_csv(loo_stability_ko,
#           file.path(TAB_DIR, "DIAG_LOO_stability_robust_KO.csv"))


# =============================================================================
# SECTION 6: KEGG pathway + BRITE aggregation
# =============================================================================

# ── 6a. Load KEGG pathway map ─────────────────────────────────────────────────
pathway_ko_file <- file.path(KOFAM_DIR, "kegg_pathway_ko.tsv")

if (!file.exists(pathway_ko_file)) {
  cat("Downloading KEGG pathway-KO mapping...\n")
  download.file(
    "https://rest.kegg.jp/link/ko/pathway",
    destfile = pathway_ko_file, method = "curl",
    extra = "--max-time 60", quiet = FALSE
  )
}

pw_ko <- read_tsv(
  pathway_ko_file,
  col_names = c("pathway", "KO"),
  show_col_types = FALSE
) %>%
  mutate(
    pathway = str_remove(pathway, "^path:"),
    KO      = str_remove(KO, "^ko:")
  ) %>%
  filter(str_detect(pathway, "^map"))

cat(sprintf("KEGG pathway map: %d pairs, %d pathways\n",
            nrow(pw_ko), n_distinct(pw_ko$pathway)))
cat(sprintf("Stouffer KOs with any pathway annotation: %.1f%%\n",
            100 * mean(stouffer_ko$KO %in% pw_ko$KO)))

# Exclude uninformative overview maps
overview_maps <- c("map01100", "map01110", "map01120", "map01130",
                   "map01200", "map01210", "map01230")
pw_ko_specific <- pw_ko %>% filter(!pathway %in% overview_maps)

# ── 6b. Pathway-level Stouffer (multi-MAG, specific maps, >= 3 KOs) ──────────

pw_stouffer <- stouffer_ko %>%
  filter(!single_mag) %>%
  left_join(pw_ko_specific, by = "KO") %>%
  filter(!is.na(pathway)) %>%
  group_by(pathway) %>%
  summarise(
    n_KO_tested = n(),
    n_KO_sig    = sum(p_adj < 0.10),
    n_KO_robust = sum(robust, na.rm = TRUE),
    mean_rho    = mean(mean_rho, na.rm = TRUE),
    pathway_z   = sum(stouffer_z, na.rm = TRUE) / sqrt(n()),
    .groups     = "drop"
  ) %>%
  mutate(
    pathway_p = 2 * pnorm(-abs(pathway_z)),
    p_adj_pw  = p.adjust(pathway_p, method = "BH"),
    direction = if_else(mean_rho > 0, "Increases with depth",
                        "Decreases with depth")
  ) %>%
  filter(n_KO_tested >= 3) %>%
  arrange(p_adj_pw, desc(n_KO_sig))

pw_stouffer_sig <- pw_stouffer %>% filter(p_adj_pw < 0.10)

cat(sprintf("\nPathway Stouffer BH<0.10: %d / %d tested (multi-MAG, >= 3 KOs)\n",
            nrow(pw_stouffer_sig), nrow(pw_stouffer)))
cat("NOTE: pathway p-values are not calibrated (non-independent KOs) —\n")
cat("use n_KO_robust as primary evidence, p_adj_pw for ranking only.\n")

# write_csv(pw_stouffer,     file.path(TAB_DIR, "KO_pathway_Stouffer.csv"))
# write_csv(pw_stouffer_sig, file.path(TAB_DIR, "KO_pathway_Stouffer_sig.csv"))

# ── 6c. KEGG BRITE hierarchy ─────────────────────────────────────────────────
kegg_brite_path <- file.path(KOFAM_DIR, "kegg_brite.rds")

if (!file.exists(kegg_brite_path)) {
  cat("Downloading KEGG BRITE hierarchy...\n")
  tmp <- tempfile()
  download.file(
    "https://www.kegg.jp/kegg-bin/download_htext?htext=br08901.keg&format=htext",
    destfile = tmp, quiet = FALSE, method = "curl",
    extra = "--max-time 60"
  )
  lines     <- readLines(tmp)
  brite_top <- NA_character_
  brite_sub <- NA_character_
  rows      <- list()
  for (ln in lines) {
    if      (startsWith(ln, "A"))
      brite_top <- trimws(gsub("<[^>]+>", "", sub("^A\\s*", "", ln)))
    else if (startsWith(ln, "B"))
      brite_sub <- trimws(gsub("<[^>]+>", "", sub("^B\\s*", "", ln)))
    else if (grepl("^C\\s+\\d{5}", ln)) {
      map_id <- paste0("map", regmatches(ln, regexpr("\\d{5}", ln)))
      name   <- trimws(sub("^C\\s+\\d{5}\\s+", "", ln))
      rows   <- c(rows, list(data.frame(
        pathway = map_id, name = name,
        brite_top = brite_top, brite_sub = brite_sub,
        stringsAsFactors = FALSE
      )))
    }
  }
  brite_df <- bind_rows(rows) %>%
    mutate(
      brite_top = trimws(gsub("<[^>]+>", "", brite_top)),
      brite_sub = trimws(gsub("<[^>]+>", "", brite_sub))
    )
  cat(sprintf("BRITE maps parsed: %d\n", nrow(brite_df)))
  saveRDS(brite_df, kegg_brite_path)
  write_tsv(brite_df, sub("\\.rds$", ".tsv", kegg_brite_path))
} else {
  brite_df <- readRDS(kegg_brite_path)
  cat(sprintf("BRITE cache loaded: %d maps\n", nrow(brite_df)))
}

# ── 6d. Annotate pathways ─────────────────────────────────────────────────────
pw_sig_annotated <- pw_stouffer_sig %>%
  left_join(brite_df %>% select(pathway, name, brite_top, brite_sub),
            by = "pathway") %>%
  arrange(brite_top, brite_sub, p_adj_pw)

cat("\n── Significant pathways by BRITE top-level ──\n")
print(
  pw_sig_annotated %>%
    count(brite_top, direction) %>%
    arrange(desc(n)),
  n = 30
)

cat("\n── Top 30 significant pathways ──\n")
print(
  pw_sig_annotated %>%
    select(pathway, name, brite_top, n_KO_tested, n_KO_sig,
           n_KO_robust, mean_rho, p_adj_pw, direction) %>%
    head(30),
  n = 30
)

brite_summary <- pw_sig_annotated %>%
  filter(!is.na(brite_top)) %>%
  group_by(brite_top, direction) %>%
  summarise(
    n_pathways     = n(),
    top_pathway    = name[which.min(p_adj_pw)],
    top_p          = min(p_adj_pw),
    mean_rho_group = mean(mean_rho, na.rm = TRUE),
    .groups        = "drop"
  ) %>%
  arrange(direction, desc(n_pathways))

cat("\n── BRITE top-level summary ──\n")
print(brite_summary, n = 30)

# ── 6e. Unannotated significant multi-MAG KOs ────────────────────────────────
ko_no_pathway <- stouffer_ko_multi %>%
  filter(!KO %in% pw_ko$KO) %>%
  left_join(ko_defs, by = "KO") %>%
  arrange(p_adj, desc(abs(mean_rho)))

cat(sprintf("\nSignificant multi-MAG KOs with no pathway annotation: %d\n",
            nrow(ko_no_pathway)))
if (nrow(ko_no_pathway) > 0) {
  print(ko_no_pathway %>%
          select(KO, KO_definition, n_mags, mean_rho, p_adj, direction) %>%
          head(20), n = 20)
  write_csv(ko_no_pathway,
            file.path(TAB_DIR, "KO_sig_no_pathway_annotation.csv"))
}

# =============================================================================
# SECTION 7: Snapshot
# =============================================================================

saveRDS(
  list(
    ko_sample_mat      = ko_sample_mat,
    ko_trans_hell      = ko_trans_hell,
    stouffer_ko        = stouffer_ko,
    stouffer_ko_sig    = stouffer_ko_sig,
    stouffer_ko_multi  = stouffer_ko_multi,
    stouffer_ko_robust = stouffer_ko_robust,
    pw_stouffer        = pw_stouffer,
    pw_stouffer_sig    = pw_stouffer_sig,
    pw_sig_annotated   = pw_sig_annotated,
    brite_summary      = brite_summary,
    rank_check_ko_wide = rank_check_ko_wide,
    dbrda_ko_env       = dbrda_ko_env,
    dbrda_ko_dep       = dbrda_ko_dep,
    perm_ko_env        = perm_ko_env,
    perm_ko_dep        = perm_ko_dep
  ),
  file.path(TAB_DIR, "KO_section_snapshot.rds")
)
cat("\nSnapshot saved.\n")


# Pick 10 highest-|rho| robust KOs
top10_robust <- stouffer_ko_robust %>%
  arrange(desc(abs(mean_rho))) %>%
  head(10) %>%
  pull(KO)

# Plot abundance vs depth for each, faceted by site
diag_long <- ko_trans_long %>%
  filter(KO %in% top10_robust) %>%
  left_join(stouffer_ko_robust %>% select(KO, mean_rho, direction),
            by = "KO") %>%
  mutate(
    ko_label = paste0(KO, " (ρ=", sprintf("%.2f", mean_rho), ")")
  )

library(ggplot2)
ggplot(diag_long, aes(x = depth_cm, y = abund, colour = site)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.5) +
  facet_wrap(~ ko_label, scales = "free_y", ncol = 3) +
  scale_colour_manual(values = cols_site) +
  labs(title = "Top 10 robust KOs — actual depth relationships",
       x = "Depth (cm)", y = "KO abundance (MAG-weighted RPM)") +
  theme_bw()

ggsave(file.path(FIG_DIR, "DIAG_top10_robust_depth_scatter.png"),
       width = 10, height = 8, dpi = 300)

# =============================================================================
# Curated KO subset analyses (environment-focused)
# =============================================================================
ANNOT_DIR <- "../2551_Tables/kofam/"

# ── 4a. Load curated stress and sediment redox KO annotations ─────────────────

stress_bias <- read_tsv(
  file.path(ANNOT_DIR, "251210_stress_biogeo_KO_annotations_envBias.tsv"),
  show_col_types = FALSE
) %>%
  distinct(KO, .keep_all = TRUE) %>%
  filter(!KO %in% c(
    "K21667","K21668","K21669","K21670",  # 4HB/HP outliers
    "K11014","K11015","K11016",          # weird MFS
    "K13805","K20197"                    # uninformative
  ))

sediment_bias <- read_tsv(
  file.path(ANNOT_DIR, "251210_sediment_KO_annotations_envBias.tsv"),
  show_col_types = FALSE
) %>%
  distinct(KO, .keep_all = TRUE) %>%
  filter(
    !KO %in% c(
      "K14139","K14140","K14141","K14142",
      "K14143","K14144","K14145"
    ),
    Env_bias == "Core_redox_or_C_fix"
  ) %>%
  mutate(pathway = case_when(
    grepl("nitrat|nitrit|nitrous|nitric oxide|hydrazine|nitrogenase",
          Name, ignore.case = TRUE) ~ "Nitrogen_cycling",
    grepl("sulfat|sulfite|thiosulf|sulfur-oxidiz",
          Name, ignore.case = TRUE) ~ "Sulfur_cycling",
    grepl("methyl-coenzyme|methane monooxygenase",
          Name, ignore.case = TRUE) ~ "Methanogenesis",
    grepl("RuBisCO|ribulose|phosphoribulokinase|ATP-citrate|acetyl-CoA synthase|carbon-monoxide dehydrogenase|3-hydroxypropionate|4-hydroxybutyryl",
          Name, ignore.case = TRUE) ~ "Carbon_fixation",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(pathway))

# ── 4b. Intersect with KO_sample_mat ─────────────────────────────────────────

stress_kos   <- intersect(colnames(ko_sample_mat), stress_bias$KO)
sediment_kos <- intersect(colnames(ko_sample_mat), sediment_bias$KO)

cat(sprintf(
  "\nStress KOs:   %d requested | %d found in MAG matrix | %d missing\n",
  nrow(stress_bias), length(stress_kos),
  nrow(stress_bias) - length(stress_kos)
))
cat(sprintf(
  "Sediment KOs: %d requested | %d found in MAG matrix | %d missing\n",
  nrow(sediment_bias), length(sediment_kos),
  nrow(sediment_bias) - length(sediment_kos)
))

# Export curated KO lists for supplement
# write_csv(stress_bias,   file.path(TAB_DIR, "KO_curated_stress_annotations.csv"))
# write_csv(sediment_bias, file.path(TAB_DIR, "KO_curated_sediment_redox_annotations.csv"))

# ── 4c. Build long tables and per-sample class summaries ─────────────────────

ko_stress   <- ko_sample_mat[, stress_kos,   drop = FALSE]
ko_sediment <- ko_sample_mat[, sediment_kos, drop = FALSE]

ko_stress_long <- ko_stress %>%
  as.data.frame() %>%
  rownames_to_column("sample_dup") %>%
  pivot_longer(-sample_dup, names_to = "KO", values_to = "KO_rpm") %>%
  left_join(stress_bias %>% select(KO, Name, Env_bias), by = "KO") %>%
  left_join(meta %>% select(sample_dup, environment, site, depth_cm),
            by = "sample_dup") %>%
  mutate(environment = factor(environment, levels = env_order))

ko_sediment_long <- ko_sediment %>%
  as.data.frame() %>%
  rownames_to_column("sample_dup") %>%
  pivot_longer(-sample_dup, names_to = "KO", values_to = "KO_rpm") %>%
  left_join(sediment_bias %>% select(KO, Name, Env_bias, pathway), by = "KO") %>%
  left_join(meta %>% select(sample_dup, environment, site, depth_cm),
            by = "sample_dup") %>%
  mutate(environment = factor(environment, levels = env_order))

# Per-sample class-level summaries (for stress and redox subsets)
ko_class_rpm <- ko_stress_long %>%
  group_by(sample_dup, environment, site, depth_cm, Env_bias) %>%
  summarise(
    sum_KO_rpm   = sum(KO_rpm, na.rm = TRUE),
    n_KO_present = n_distinct(KO[KO_rpm > 0]),
    .groups      = "drop"
  )

redox_class_rpm <- ko_sediment_long %>%
  group_by(sample_dup, environment, site, depth_cm, pathway) %>%
  summarise(
    sum_KO_rpm   = sum(KO_rpm, na.rm = TRUE),
    n_KO_present = n_distinct(KO[KO_rpm > 0]),
    .groups      = "drop"
  )

# # write_csv(ko_class_rpm,
#           file.path(TAB_DIR, "KO_curated_stress_class_by_sample.csv"))
# # write_csv(redox_class_rpm,
#           file.path(TAB_DIR, "KO_curated_redox_class_by_sample.csv"))

# =============================================================================
# SECTION 4e (optional diagnostics): Redox KOs ~ depth
# =============================================================================
# NOTE: These depth correlations are low power and structurally confounded,
#       kept as diagnostics only. Do not interpret as robust depth trends.

redox_depth_cor <- redox_class_rpm %>%
  group_by(pathway, site) %>%
  summarise(
    n     = n(),
    rho   = suppressWarnings(
      cor(sum_KO_rpm, depth_cm, method = "spearman",
          use = "complete.obs")
    ),
    p_raw = suppressWarnings(
      cor.test(sum_KO_rpm, depth_cm, method = "spearman",
               exact = FALSE)$p.value
    ),
    .groups = "drop"
  ) %>%
  mutate(p_adj_BH = p.adjust(p_raw, method = "BH")) %>%
  arrange(pathway, site)

cat("\n── Redox pathway ~ depth_cm (Spearman, per site — diagnostics only) ──\n")
print(redox_depth_cor, n = Inf)
# write_csv(redox_depth_cor,
#           file.path(TAB_DIR, "KO_redox_depth_spearman_diagnostic.csv"))

redox_depth_pooled <- redox_class_rpm %>%
  group_by(pathway) %>%
  summarise(
    n     = n(),
    rho   = suppressWarnings(
      cor(sum_KO_rpm, depth_cm, method = "spearman",
          use = "complete.obs")
    ),
    p_raw = suppressWarnings(
      cor.test(sum_KO_rpm, depth_cm, method = "spearman",
               exact = FALSE)$p.value
    ),
    .groups = "drop"
  ) %>%
  mutate(p_adj_BH = p.adjust(p_raw, method = "BH"))

cat("\n── Redox pathway ~ depth_cm (pooled, interpret cautiously) ──\n")
print(redox_depth_pooled)
# write_csv(redox_depth_pooled,
#           file.path(TAB_DIR, "KO_redox_depth_spearman_pooled_diagnostic.csv"))

# =============================================================================
# SECTION 4f: Stress KOs — environment differences (J3+J4 only)
# =============================================================================

ko_class_j3j4 <- ko_class_rpm %>%
  filter(site %in% c("J3", "J4"))

kw_envbias <- ko_class_j3j4 %>%
  group_by(Env_bias) %>%
  rstatix::kruskal_test(sum_KO_rpm ~ environment) %>%
  ungroup() %>%
  mutate(p_adj_BH = p.adjust(p, method = "BH")) %>%
  arrange(p_adj_BH)

cat("\n── KW: stress KO class ~ environment (J3+J4) ──\n")
print(kw_envbias)

# write_csv(kw_envbias,
#           file.path(TAB_DIR, "KO_stress_KW_environment_J3J4.csv"))

sig_classes <- kw_envbias %>%
  filter(p_adj_BH < 0.10) %>%
  pull(Env_bias)

dunn_envbias <- NULL
direction_check <- NULL

if (length(sig_classes) > 0) {
  dunn_envbias <- ko_class_j3j4 %>%
    filter(Env_bias %in% sig_classes) %>%
    group_by(Env_bias) %>%
    rstatix::dunn_test(sum_KO_rpm ~ environment,
                       p.adjust.method = "BH") %>%
    ungroup()
  cat("\n── Dunn post-hoc ──\n")
  print(dunn_envbias)
  
  direction_check <- ko_class_j3j4 %>%
    filter(Env_bias %in% sig_classes) %>%
    group_by(Env_bias, environment) %>%
    summarise(median_rpm = median(sum_KO_rpm), .groups = "drop") %>%
    pivot_wider(names_from = environment, values_from = median_rpm)
  cat("\n── Median RPM by environment (significant classes) ──\n")
  print(direction_check)
  
  write_csv(dunn_envbias,
            file.path(TAB_DIR, "KO_stress_Dunn_environment_J3J4.csv"))
  write_csv(direction_check,
            file.path(TAB_DIR, "KO_stress_environment_median_by_class_J3J4.csv"))
} else {
  cat("\nNo Env_bias classes significant at BH < 0.10\n")
}

# =============================================================================
# SECTION 4g: Hybrid_brackish elevated in Transient? (J3+J4)
# =============================================================================

ko_class_transient <- ko_class_rpm %>%
  filter(site %in% c("J3", "J4")) %>%
  mutate(trans_vs_stable = if_else(environment == "Transient",
                                   "Transient", "Stable"))

wilcox_trans <- ko_class_transient %>%
  group_by(Env_bias) %>%
  rstatix::wilcox_test(sum_KO_rpm ~ trans_vs_stable,
                       comparisons = list(c("Transient", "Stable"))) %>%
  ungroup() %>%
  mutate(p_adj_BH = p.adjust(p, method = "BH"))

wilcox_r <- ko_class_transient %>%
  group_by(Env_bias) %>%
  rstatix::wilcox_effsize(sum_KO_rpm ~ trans_vs_stable) %>%
  ungroup()

cat("\n── Wilcoxon Transient vs Stable (J3+J4) ──\n")
print(wilcox_trans)
cat("\n── Effect sizes (Transient vs Stable) ──\n")
print(wilcox_r)

# write_csv(wilcox_trans,
#           file.path(TAB_DIR, "KO_stress_Wilcox_transient_vs_stable_J3J4.csv"))
# write_csv(wilcox_r,
#           file.path(TAB_DIR, "KO_stress_Wilcox_effectsizes_J3J4.csv"))

# =============================================================================
# SECTION 4h (optional diagnostics): Depth ~ stress KO class (Transient only)
# =============================================================================

depth_cor_stress <- ko_class_rpm %>%
  filter(environment == "Transient") %>%
  group_by(Env_bias, site) %>%
  summarise(
    n     = n(),
    rho   = suppressWarnings(
      cor(sum_KO_rpm, depth_cm, method = "spearman",
          use = "complete.obs")
    ),
    p_raw = suppressWarnings(
      cor.test(sum_KO_rpm, depth_cm, method = "spearman",
               exact = FALSE)$p.value
    ),
    .groups = "drop"
  ) %>%
  filter(n >= 4) %>%
  mutate(p_adj_BH = p.adjust(p_raw, method = "BH")) %>%
  arrange(Env_bias, site)

cat("\n── Depth ~ stress KO class (Spearman, Transient, n>=4; diagnostics only) ──\n")
print(depth_cor_stress, n = Inf)

# write_csv(depth_cor_stress,
#           file.path(TAB_DIR, "KO_stress_depth_spearman_transient_diagnostic.csv"))

# =============================================================================
# SECTION 4i: Figures — functional class distributions (environment)
# =============================================================================

# Panel A/B: stress classes (Core redox/C-fix & non-specific osmo) by environment

core_redox_max <- ko_class_j3j4 %>%
  filter(Env_bias == "Core_redox_or_C_fix") %>%
  pull(sum_KO_rpm) %>%
  max(na.rm = TRUE)

sig_bar_y  <- core_redox_max * 1.05
sig_text_y <- core_redox_max * 1.12

env_class_plot <- ko_class_j3j4 %>%
  filter(Env_bias %in% c("Core_redox_or_C_fix", "Non_specific_osmo")) %>%
  mutate(
    panel_label = recode(
      Env_bias,
      "Core_redox_or_C_fix" = "Core redox / C-fixation KOs",
      "Non_specific_osmo"   = "Non-specific osmostress KOs"
    )
  )

has_dunn <- !is.null(dunn_envbias) && nrow(dunn_envbias) > 0
dunn_sig <- if (has_dunn) {
  dunn_envbias %>%
    filter(Env_bias == "Core_redox_or_C_fix",
           group1 == "Transient", group2 == "Freshwater")
} else {
  NULL
}

p_envclass <- ggplot(env_class_plot,
                     aes(x = environment, y = sum_KO_rpm,
                         fill = environment)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.55, linewidth = 0.4,
               colour = "grey30") +
  geom_beeswarm(aes(shape = site), size = 2.2, alpha = 0.85,
                colour = "grey20", stroke = 0.3, cex = 1.8) +
  facet_wrap(~ panel_label, scales = "free_y", ncol = 2) +
  { if (!is.null(dunn_sig) && nrow(dunn_sig) > 0) {
    list(
      geom_segment(
        data = tibble(
          panel_label = "Core redox / C-fixation KOs",
          x = 2, xend = 3, y = sig_bar_y, yend = sig_bar_y
        ),
        aes(x = x, xend = xend, y = y, yend = yend),
        inherit.aes = FALSE, colour = "grey20", linewidth = 0.4
      ),
      annotate(
        "text", x = 2.5, y = sig_text_y,
        label = sprintf("p[adj]==%.3f", dunn_sig$p.adj[1]),
        parse = TRUE, size = 2.8, colour = "grey20"
      )
    )
  }} +
  scale_fill_manual(values = cols_env, guide = "none") +
  scale_shape_manual(values = c(J1 = 21, J3 = 22, J4 = 24), name = "Site") +
  scale_x_discrete(limits = env_order) +
  labs(x = NULL, y = "MAG-weighted KO abundance (RPM)") +
  theme_fig1 +
  theme(axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        strip.text  = element_text(size = 8.5),
        legend.position = "right")

# Panel C: redox pathway breakdown by environment (J3+J4)

redox_j3j4 <- redox_class_rpm %>%
  filter(site %in% c("J3", "J4")) %>%
  mutate(pathway = factor(
    pathway,
    levels = c("Carbon_fixation", "Nitrogen_cycling",
               "Sulfur_cycling",  "Methanogenesis")
  ))

p_redox_breakdown <- ggplot(redox_j3j4,
                            aes(x = environment, y = sum_KO_rpm,
                                fill = environment)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5, linewidth = 0.35,
               colour = "grey35") +
  geom_beeswarm(aes(shape = site), size = 1.8, alpha = 0.8,
                colour = "grey20", stroke = 0.25, cex = 1.5) +
  facet_wrap(~ pathway, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = cols_env, guide = "none") +
  scale_shape_manual(values = c(J1 = 21, J3 = 22, J4 = 24), name = "Site") +
  scale_x_discrete(limits = env_order) +
  labs(x = NULL, y = "MAG-weighted KO abundance (RPM)") +
  theme_fig1 +
  theme(axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        strip.text  = element_text(size = 8.5),
        legend.position = "right")



# ggsave(file.path(FIG_DIR, "KO_functional_class_p_envclass.png"),
#        p_envclass, width = 7 , height = 3, dpi = 300)
# ggsave(file.path(FIG_DIR, "KO_functional_class_p_envclass.svg"),
#        p_envclass, width = 5.7, height = 3)
# 
# ggsave(file.path(FIG_DIR, "KO_functional_class_p_redox_breakdown.png"),
#        p_redox_breakdown, width = 10 , height = 3, dpi = 300)
# ggsave(file.path(FIG_DIR, "KO_functional_class_p_redox_breakdown.svg"),
#        p_redox_breakdown, width = 10, height = 3)

# =============================================================================
# SECTION 5: KO-level environment-class associations (no depth)
# =============================================================================

stopifnot(identical(rownames(ko_sample_mat), rownames(meta_aligned)))

ko_env_long <- ko_sample_mat %>%
  as.data.frame() %>%
  rownames_to_column("sample_dup") %>%
  pivot_longer(-sample_dup, names_to = "KO", values_to = "abund") %>%
  left_join(
    meta_aligned %>% select(sample_dup, environment, site),
    by = "sample_dup"
  ) %>%
  mutate(environment = factor(environment, levels = env_order))

ko_env_prev <- ko_env_long %>%
  group_by(KO) %>%
  summarise(n_nonzero = sum(abund > 0), .groups = "drop")

ko_env_long_filt <- ko_env_long %>%
  inner_join(ko_env_prev %>% filter(n_nonzero >= 5), by = "KO")

ko_kw_env <- ko_env_long_filt %>%
  group_by(KO) %>%
  rstatix::kruskal_test(abund ~ environment) %>%
  ungroup() %>%
  mutate(p_adj_BH = p.adjust(p, method = "BH")) %>%
  arrange(p_adj_BH)

cat("\n── KO ~ environment (Kruskal-Wallis, all sites) ──\n")
print(ko_kw_env %>% filter(p_adj_BH < 0.10) %>% head(30))

# write_csv(ko_kw_env,
#           file.path(TAB_DIR, "KO_environment_KW_allSites.csv"))

# =============================================================================
# SECTION 6: Pathway / BRITE environment summaries
# =============================================================================

ko_env_sig <- ko_kw_env %>%
  filter(p_adj_BH < 0.10) %>%
  select(KO, p_env = p, p_adj_env = p_adj_BH)

pw_ko_env <- stouffer_ko %>%     # Provides n_mags, single_mag, etc.
  left_join(ko_env_sig, by = "KO") %>%
  left_join(pw_ko_specific, by = "KO") %>%
  filter(!is.na(pathway)) %>%
  mutate(is_env_sig = !is.na(p_adj_env) & p_adj_env < 0.10)

pw_env_summary <- pw_ko_env %>%
  group_by(pathway) %>%
  summarise(
    n_KO_with_env_test = sum(!is.na(p_env)),
    n_KO_env_sig       = sum(is_env_sig, na.rm = TRUE),
    frac_env_sig       = ifelse(
      n_KO_with_env_test > 0,
      n_KO_env_sig / n_KO_with_env_test,
      NA_real_
    ),
    .groups = "drop"
  ) %>%
  filter(n_KO_with_env_test >= 3) %>%
  arrange(desc(frac_env_sig), desc(n_KO_env_sig))

cat("\n── Pathways with high fraction of environment-associated KOs ──\n")
print(head(pw_env_summary, 30))

# write_csv(pw_env_summary,
#           file.path(TAB_DIR, "KO_pathway_environment_enrichment_summary.csv"))

# Annotate with BRITE; optionally drop irrelevant top-level categories
brite_exclude_top <- c("Human Diseases", "Drug Development")

pw_env_annot <- pw_env_summary %>%
  left_join(
    brite_df %>% select(pathway, name, brite_top, brite_sub),
    by = "pathway"
  ) %>%
  arrange(brite_top, desc(frac_env_sig), desc(n_KO_env_sig))

# write_csv(pw_env_annot,
#           file.path(TAB_DIR, "KO_pathway_environment_enrichment_annotated_full.csv"))

pw_env_annot_clean <- pw_env_annot %>%
  filter(is.na(brite_top) | !brite_top %in% brite_exclude_top)

# write_csv(pw_env_annot_clean,
#           file.path(TAB_DIR, "KO_pathway_environment_enrichment_annotated_clean.csv"))

cat("\n── BRITE-level summary of environment-associated pathways (clean) ──\n")
brite_env_summary <- pw_env_annot_clean %>%
  filter(!is.na(brite_top)) %>%
  group_by(brite_top) %>%
  summarise(
    n_pathways       = n(),
    top_pathway      = name[which.max(frac_env_sig)],
    top_frac_env_sig = max(frac_env_sig, na.rm = TRUE),
    .groups          = "drop"
  ) %>%
  arrange(desc(n_pathways))

print(brite_env_summary, n = 30)
# write_csv(brite_env_summary,
#           file.path(TAB_DIR, "KO_BRITE_toplevel_environment_summary_clean.csv"))

# Ensure alignment
stopifnot(identical(rownames(ko_hell), rownames(meta_aligned)))

# Full Bray-Curtis in KO space (Hellinger distances ~ BC on original)
bc_full_ko <- as.matrix(vegdist(ko_hell, method = "bray"))

# Transient subset for KO
trans_meta_ko <- meta_aligned %>%
  filter(environment == "Transient") %>%
  arrange(site, depth_cm)

# Marine and Freshwater reference sets per site (same as MAG block but for KO)
marine_by_site_ko <- meta_aligned %>%
  filter(environment == "Marine") %>%
  group_by(site) %>%
  summarise(refs = list(sample_dup), .groups = "drop")

fresh_by_site_ko <- meta_aligned %>%
  filter(environment == "Freshwater") %>%
  group_by(site) %>%
  summarise(refs = list(sample_dup), .groups = "drop")

get_refs_ko <- function(lookup, site_val) {
  idx <- which(as.character(lookup$site) == as.character(site_val))
  if (length(idx) == 0) character(0) else lookup$refs[[idx]]
}

# ── KO Succession: distance to Marine / Fresh centroids (Transient only) ─────

dist_corrected_ko <- lapply(seq_len(nrow(trans_meta_ko)), function(i) {
  s      <- trans_meta_ko$sample_dup[i]
  site_i <- as.character(trans_meta_ko$site[i])
  
  d_mar <- {
    r <- get_refs_ko(marine_by_site_ko, site_i)
    if (length(r) > 0) mean(bc_full_ko[s, r, drop = FALSE]) else NA_real_
  }
  d_fw <- {
    r <- get_refs_ko(fresh_by_site_ko, site_i)
    if (length(r) > 0) mean(bc_full_ko[s, r, drop = FALSE]) else NA_real_
  }
  
  mar_frac <- if (!is.na(d_mar) && !is.na(d_fw)) {
    (1 - d_mar) / ((1 - d_mar) + (1 - d_fw))
  } else NA_real_
  
  data.frame(
    sample          = s,
    site            = site_i,
    depth_cm        = trans_meta_ko$depth_cm[i],
    mean_bc_marine  = round(d_mar, 3),
    mean_bc_fresh   = round(d_fw, 3),
    marine_fraction = round(mar_frac, 3),
    has_marine_ref  = !is.na(d_mar)
  )
}) %>% bind_rows()

# Per-site correlations of marine_fraction_KO vs depth and FW distance vs depth
corrected_site_cor_ko <- dist_corrected_ko %>%
  filter(has_marine_ref) %>%
  group_by(site) %>%
  summarise(
    n            = n(),
    rho_mar_frac = suppressWarnings(
      cor(marine_fraction, depth_cm,
          method = "spearman", use = "complete.obs")
    ),
    p_mar_frac   = suppressWarnings(
      cor.test(marine_fraction, depth_cm,
               method = "spearman", exact = FALSE)$p.value
    ),
    rho_fresh    = suppressWarnings(
      cor(mean_bc_fresh, depth_cm,
          method = "spearman", use = "complete.obs")
    ),
    p_fresh      = suppressWarnings(
      cor.test(mean_bc_fresh, depth_cm,
               method = "spearman", exact = FALSE)$p.value
    ),
    .groups = "drop"
  )

cat("\n── Centroid correlations within site (KO, Transient only) ──\n")
print(as.data.frame(corrected_site_cor_ko))

# write_csv(dist_corrected_ko,
#           file.path(TAB_DIR, "KO_DistToCentroids_Transient.csv"))
# write_csv(corrected_site_cor_ko,
#           file.path(TAB_DIR, "KO_CentroidCorrelation_withinSite_Transient.csv"))

# J1 fallback: likely no Marine at J1 → FW distance only
j1_df_ko <- dist_corrected_ko %>% filter(site == "J1")
if (nrow(j1_df_ko) > 0) {
  ct_j1_ko <- suppressWarnings(
    cor.test(j1_df_ko$mean_bc_fresh, j1_df_ko$depth_cm,
             method = "spearman", exact = FALSE)
  )
  cat(sprintf(
    "J1 (no Marine ref): KO FW distance vs depth  rho=%.3f, p=%.4f  (n=%d)\n",
    ct_j1_ko$estimate, ct_j1_ko$p.value, nrow(j1_df_ko)
  ))
}

# ── KO Succession: all samples per site (Marine + Transient + Fresh) ─────────

build_succession_ko <- function(site_id) {
  mar_ref <- meta_aligned$sample_dup[
    meta_aligned$site == site_id & meta_aligned$environment == "Marine"
  ]
  fw_ref  <- meta_aligned$sample_dup[
    meta_aligned$site == site_id & meta_aligned$environment == "Freshwater"
  ]
  
  df <- meta_aligned %>%
    filter(site == site_id) %>%
    arrange(depth_cm)
  
  df$dist_marine <- if (length(mar_ref) > 0) {
    rowMeans(bc_full_ko[df$sample_dup, mar_ref, drop = FALSE])
  } else NA_real_
  
  df$dist_freshwater <- if (length(fw_ref) > 0) {
    rowMeans(bc_full_ko[df$sample_dup, fw_ref, drop = FALSE])
  } else NA_real_
  
  df$marine_frac <- if (length(mar_ref) > 0 && length(fw_ref) > 0) {
    round((1 - df$dist_marine) /
            ((1 - df$dist_marine) + (1 - df$dist_freshwater)), 3)
  } else NA_real_
  
  df
}

succession_all_ko <- bind_rows(
  build_succession_ko("J1"),
  build_succession_ko("J3"),
  build_succession_ko("J4")
) %>%
  mutate(
    environment = factor(environment, levels = env_order),
    site        = factor(site, levels = c("J3", "J4", "J1"))
  )

# write_csv(succession_all_ko,
#           file.path(TAB_DIR, "KO_Succession_allSamples.csv"))


reg_paths <- c("map02020", "map02024", "map02010")  # Two-component, QS, ABC

reg_ko_sets <- pw_ko_specific %>%
  filter(pathway %in% reg_paths) %>%
  distinct(KO, pathway)

# Intersect with KO matrix
reg_kos <- intersect(colnames(ko_sample_mat), reg_ko_sets$KO)

ko_reg <- ko_sample_mat[, reg_kos, drop = FALSE]

ko_reg_long <- ko_reg %>%
  as.data.frame() %>%
  rownames_to_column("sample_dup") %>%
  pivot_longer(-sample_dup, names_to = "KO", values_to = "KO_rpm") %>%
  left_join(reg_ko_sets, by = "KO") %>%
  left_join(meta %>% select(sample_dup, environment, site, depth_cm),
            by = "sample_dup") %>%
  mutate(
    environment = factor(environment, levels = env_order),
    reg_class = recode(pathway,
                       "map02020" = "Two_component",
                       "map02024" = "Quorum_sensing",
                       "map02010" = "ABC_transporters")
  )

# Aggregate per sample and regulatory class
reg_class_rpm <- ko_reg_long %>%
  group_by(sample_dup, environment, site, depth_cm, reg_class) %>%
  summarise(
    sum_KO_rpm   = sum(KO_rpm, na.rm = TRUE),
    n_KO_present = n_distinct(KO[KO_rpm > 0]),
    .groups      = "drop"
  )

# write_csv(reg_class_rpm,
#           file.path(TAB_DIR, "KO_regulation_class_by_sample.csv"))

# Restrict to J3+J4
reg_class_j3j4 <- reg_class_rpm %>%
  filter(site %in% c("J3", "J4"))

# KW: reg_class ~ environment
kw_reg_env <- reg_class_j3j4 %>%
  group_by(reg_class) %>%
  rstatix::kruskal_test(sum_KO_rpm ~ environment) %>%
  ungroup() %>%
  mutate(p_adj_BH = p.adjust(p, method = "BH")) %>%
  arrange(p_adj_BH)

cat("\n── KW: regulatory KO class ~ environment (J3+J4) ──\n")
print(kw_reg_env)

# write_csv(kw_reg_env,
#           file.path(TAB_DIR, "KO_regulation_KW_environment_J3J4.csv"))

# Transient vs Stable (Marine+Freshwater)
reg_class_transient <- reg_class_rpm %>%
  filter(site %in% c("J3", "J4")) %>%
  mutate(trans_vs_stable = if_else(environment == "Transient",
                                   "Transient", "Stable"))

wilcox_reg_trans <- reg_class_transient %>%
  group_by(reg_class) %>%
  rstatix::wilcox_test(sum_KO_rpm ~ trans_vs_stable,
                       comparisons = list(c("Transient", "Stable"))) %>%
  ungroup() %>%
  mutate(p_adj_BH = p.adjust(p, method = "BH")) %>%
  arrange(p_adj_BH)

wilcox_reg_r <- reg_class_transient %>%
  group_by(reg_class) %>%
  rstatix::wilcox_effsize(sum_KO_rpm ~ trans_vs_stable) %>%
  ungroup()

cat("\n── Wilcoxon Transient vs Stable (J3+J4, regulatory classes) ──\n")
print(wilcox_reg_trans)
cat("\n── Effect sizes (regulatory classes) ──\n")
print(wilcox_reg_r)

# write_csv(wilcox_reg_trans,
#           file.path(TAB_DIR, "KO_regulation_Wilcox_transient_vs_stable_J3J4.csv"))
# write_csv(wilcox_reg_r,
#           file.path(TAB_DIR, "KO_regulation_Wilcox_effectsizes_J3J4.csv"))





# Sanity: ko_long should be present from Section 2; reload if missing
if (!exists("ko_long")) {
  ko_long <- read_csv(
    file.path(TAB_DIR, "parsed/ko_hits_all.csv"),
    show_col_types = FALSE
  )
}

pathway_mag_carriers <- pw_ko_specific %>%
  inner_join(ko_long %>% distinct(bin, KO),
             by = "KO", relationship = "many-to-many") %>%
  group_by(pathway) %>%
  summarise(
    n_MAG_carriers     = n_distinct(bin),
    mags_with_pathway  = paste(sort(unique(bin)), collapse = ";"),
    .groups = "drop"
  )

# Augment all three pathway-level tables
pw_stouffer      <- pw_stouffer      %>% left_join(pathway_mag_carriers, by = "pathway")
pw_stouffer_sig  <- pw_stouffer      %>% filter(p_adj_pw < 0.10)
pw_sig_annotated <- pw_sig_annotated %>% left_join(pathway_mag_carriers, by = "pathway")

# Re-export
# write_csv(pw_stouffer,      file.path(TAB_DIR, "KO_pathway_Stouffer.csv"))
# write_csv(pw_stouffer_sig,  file.path(TAB_DIR, "KO_pathway_Stouffer_sig.csv"))
# write_csv(pw_sig_annotated, file.path(TAB_DIR, "KO_pathway_sig_annotated.csv"))

# Quick diagnostic
cat(sprintf(
  "\nMAG-carrier summary across %d BH-sig pathways:\n  min=%d  median=%d  max=%d\n",
  nrow(pw_stouffer_sig),
  min(pw_stouffer_sig$n_MAG_carriers,    na.rm = TRUE),
  median(pw_stouffer_sig$n_MAG_carriers, na.rm = TRUE),
  max(pw_stouffer_sig$n_MAG_carriers,    na.rm = TRUE)
))

cat("\nTop 10 pathways by n_KO_robust, with carrier counts:\n")
pw_stouffer_sig %>%
  arrange(desc(n_KO_robust), p_adj_pw) %>%
  select(pathway, n_KO_tested, n_KO_sig, n_KO_robust, n_MAG_carriers,
         mean_rho, p_adj_pw, direction) %>%
  head(10) %>%
  print(width = Inf)

# "10/96 · 23 MAGs" for map02020 (Two-component system) reads as: 96 KOs in this pathway were tested, 10 passed the robustness gate, and across all 96 tested KOs, all 23 MAGs encode at least one of them.
# That's why almost every top pathway shows 23 MAGs — core housekeeping pathways (cofactor biosynthesis, two-component, ABC transporters, central carbon metabolism) are universal across prokaryote pangenomes. A MAG encoding 1 KO of 96 in two-component signalling counts the same as a MAG encoding all 96. For manuscript framing this is weak evidence of "multi-MAG signal".


# This is what's actually interesting: of the KOs in a pathway that pass our depth-Stouffer + LM gates, how many MAGs encode at least one of them? If 10 robust KOs in map02020 come from 20 of 23 MAGs, that's truly distributed signal. If they come from 3 MAGs, the pathway-level Z is essentially proxying for a small subset of bins.

# ── Stronger MAG-carrier metrics: at the sig/robust-KO level ────────────────
mags_per_pw_sig <- pw_ko_specific %>%
  inner_join(stouffer_ko_sig %>% select(KO), by = "KO") %>%
  inner_join(ko_long %>% distinct(bin, KO),
             by = "KO", relationship = "many-to-many") %>%
  group_by(pathway) %>%
  summarise(
    n_MAGs_carrying_sig_KOs = n_distinct(bin),
    .groups = "drop"
  )

mags_per_pw_robust <- pw_ko_specific %>%
  inner_join(stouffer_ko %>% filter(robust) %>% select(KO), by = "KO") %>%
  inner_join(ko_long %>% distinct(bin, KO),
             by = "KO", relationship = "many-to-many") %>%
  group_by(pathway) %>%
  summarise(
    n_MAGs_carrying_robust_KOs = n_distinct(bin),
    .groups = "drop"
  )

pw_stouffer <- pw_stouffer %>%
  left_join(mags_per_pw_sig,    by = "pathway") %>%
  left_join(mags_per_pw_robust, by = "pathway") %>%
  mutate(
    n_MAGs_carrying_sig_KOs    = replace_na(n_MAGs_carrying_sig_KOs, 0L),
    n_MAGs_carrying_robust_KOs = replace_na(n_MAGs_carrying_robust_KOs, 0L)
  )

pw_stouffer_sig  <- pw_stouffer %>% filter(p_adj_pw < 0.10)
pw_sig_annotated <- pw_sig_annotated %>%
  left_join(mags_per_pw_sig,    by = "pathway") %>%
  left_join(mags_per_pw_robust, by = "pathway") %>%
  mutate(
    n_MAGs_carrying_sig_KOs    = replace_na(n_MAGs_carrying_sig_KOs, 0L),
    n_MAGs_carrying_robust_KOs = replace_na(n_MAGs_carrying_robust_KOs, 0L)
  )

# write_csv(pw_stouffer,      file.path(TAB_DIR, "KO_pathway_Stouffer.csv"))
# write_csv(pw_stouffer_sig,  file.path(TAB_DIR, "KO_pathway_Stouffer_sig.csv"))
# write_csv(pw_sig_annotated, file.path(TAB_DIR, "KO_pathway_sig_annotated.csv"))

# Top 10 with all three carrier metrics
cat("\nTop 10 pathways (n_robust descending) with full carrier counts:\n")
pw_stouffer_sig %>%
  arrange(desc(n_KO_robust), p_adj_pw) %>%
  select(pathway,
         n_KO_tested, n_KO_sig, n_KO_robust,
         n_MAG_carriers,            # any-KO match (generous)
         n_MAGs_carrying_sig_KOs,   # encodes ≥1 Stouffer-sig KO
         n_MAGs_carrying_robust_KOs, # encodes ≥1 robust KO (primary evidence)
         mean_rho, p_adj_pw) %>%
  head(10) %>%
  print(width = Inf)

# ── Housekeeping vs response annotation (heuristic, BRITE+pathway based) ────
# Tags pathways whose abundance changes likely reflect biomass differences
# rather than environmental functional response. This is a manual heuristic;
# the underlying table retains all pathways so reviewers can filter their way.

housekeeping_brite_top <- c("Genetic Information Processing")

housekeeping_pathways <- c(
  "map00230",  # Purine metabolism
  "map00240",  # Pyrimidine metabolism
  "map00970",  # Aminoacyl-tRNA biosynthesis
  "map01240",  # Biosynthesis of cofactors (broad; mostly housekeeping)
  "map01250",  # Biosynthesis of nucleotide sugars
  "map00670",  # One carbon pool by folate
  "map00010",  # Glycolysis / Gluconeogenesis (core)
  "map00020",  # Citrate cycle (TCA)
  "map00051"   # Fructose/mannose metabolism (core sugar processing)
)

pw_stouffer <- pw_stouffer %>%
  left_join(brite_df %>% select(pathway, brite_top), by = "pathway") %>%
  mutate(
    is_housekeeping = (brite_top %in% housekeeping_brite_top) |
      (pathway %in% housekeeping_pathways)
  )

pw_sig_annotated <- pw_sig_annotated %>%
  mutate(
    is_housekeeping = (brite_top %in% housekeeping_brite_top) |
      (pathway %in% housekeeping_pathways)
  )

# Re-export
# write_csv(pw_stouffer,      file.path(TAB_DIR, "KO_pathway_Stouffer_removed.csv"))
# write_csv(pw_sig_annotated, file.path(TAB_DIR, "KO_pathway_sig_annotated_removed.csv"))

# Quick diagnostic
cat("\n── Housekeeping vs response split (BH-significant pathways) ──\n")
pw_sig_annotated %>%
  count(is_housekeeping, direction) %>%
  print()

cat("\nTop 10 non-housekeeping pathways by n_KO_robust:\n")
pw_sig_annotated %>%
  filter(!is_housekeeping) %>%
  arrange(desc(n_KO_robust), p_adj_pw) %>%
  select(pathway, name, n_KO_tested, n_KO_sig, n_KO_robust,
         n_MAGs_carrying_robust_KOs, mean_rho, p_adj_pw, direction) %>%
  head(10) %>%
  print(width = Inf)

# ── Figure X-D: top depth-trending KEGG pathways ────────────────────────────
# Filtered: BH-sig, >=1 robust KO, multi-MAG support, exclude irrelevant BRITE
# top-levels for sedaDNA (Human Diseases / Drug Development are KEGG
# misclassifications of bacterial pathways).

top_pw <- pw_sig_annotated %>%
  filter(
    !brite_top %in% c("Human Diseases", "Drug Development"),
    n_KO_robust >= 1
  ) %>%
  arrange(brite_top, desc(n_KO_robust), p_adj_pw) %>%
  slice_head(n = 30) %>%
  mutate(
    name_short = str_trunc(name, 36),
    pw_label   = paste0(name_short, " (", pathway, ")"),
    pw_label   = fct_reorder(pw_label, n_KO_robust),
    annot_text = sprintf(
      "%d/%d \u00B7 %d/23 MAGs",
      n_KO_robust, n_KO_tested,
      n_MAGs_carrying_robust_KOs
    )
  )

x_max <- max(top_pw$n_KO_tested) * 1.32

p_pathway <- ggplot(top_pw, aes(y = pw_label)) +
  # Background bar — total KOs tested in pathway
  geom_col(aes(x = n_KO_tested), fill = "grey88", width = 0.62) +
  # Mid layer — Stouffer-significant KOs (faded direction colour)
  geom_col(aes(x = n_KO_sig, fill = direction),
           alpha = 0.35, width = 0.62) +
  # Foreground — robust KOs (full saturation)
  geom_col(aes(x = n_KO_robust, fill = direction),
           alpha = 1.0, width = 0.62) +
  # Right-anchored annotation
  geom_text(
    aes(x = n_KO_tested + 1.5, label = annot_text),
    hjust = 0, size = 2.4, colour = "grey25"
  ) +
  facet_grid(brite_top ~ ., scales = "free_y", space = "free_y",
             switch = "y") +
  scale_fill_manual(
    values = c("Increases with depth" = "#5E3C99",
               "Decreases with depth" = "#075A3A"),
    name = "Depth direction"
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0)),
    limits = c(0, x_max),
    breaks = scales::pretty_breaks(n = 5)
  ) +
  labs(
    x = "KOs in pathway",
    y = NULL,
    title = "Top depth-trending KEGG pathways with multi-MAG support",
    subtitle = paste(
      "Filled bar = robust KOs (Stouffer + LM, BH p < 0.10); faded =",
      "Stouffer-significant; grey = total tested.",
      "Right-of-bar: n_robust / n_tested \u00B7 n_MAGs encoding.",
      "Pathway p-values used for ranking only (KOs non-independent within",
      "pathway)."
    )
  ) +
  theme_fig1 +
  theme(
    strip.text.y.left = element_text(angle = 0, hjust = 0,
                                     size = 8.5, face = "bold"),
    strip.background  = element_rect(fill = "grey95", colour = NA),
    strip.placement   = "outside",
    panel.spacing.y   = unit(2, "pt"),
    axis.text.y       = element_text(size = 8),
    axis.title.x      = element_text(size = 8.5),
    panel.grid.major.y = element_blank(),
    legend.position   = "bottom",
    plot.subtitle     = element_text(size = 7.5, colour = "grey30",
                                     lineheight = 1.2)
  )

# ggsave(file.path("../2551_Figures/kofam/KO_pathway_top_depth_trending.png"),
#        p_pathway, width = 11, height = 8.5, dpi = 300)
# ggsave(file.path("../2551_Figures/kofam/KO_pathway_top_depth_trending.svg"),
#        p_pathway, width = 11, height = 8.5)


